"""
Unit tests for exporting observations to the files of other tools.
"""

import tempfile
import unittest
from datetime import datetime, timedelta, timezone
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
from shapely.geometry import Point, Polygon, box

from tatc.export import to_cf_netcdf, to_ioda

xr = pytest.importorskip("xarray")
netCDF4 = pytest.importorskip("netCDF4")

START = datetime(2026, 1, 1, 6, tzinfo=timezone.utc)


def _observations():
    """Observations of points (one at a height) and a region, with values."""
    return gpd.GeoDataFrame(
        {
            "epoch": [START + timedelta(seconds=s) for s in (0, 90.4, 3600)],
            "satellite": ["a", "a", "b"],
            "platform_alt": [60.0, 80.0, np.nan],
            "platform_az": [10.0, 200.0, 30.0],
            "solar_alt": [30.0, 40.0, 50.0],
            "solar_az": [100.0, 110.0, 120.0],
            "temperature": [280.0, 281.5, np.nan],
            "temperature_observed": [280.4, 281.1, np.nan],
            "temperature_error_std": [0.5, 0.6, 0.7],
            "flag": [0, 1, 0],
            "valid_obs": [True, True, False],
        },
        geometry=[Point(10, 20, 1500), Point(-30, -5), box(0, 0, 2, 2)],
        crs="EPSG:4326",
    )


def _export_ioda(observations, *groups, **arguments):
    """Exports observations and reads the variables of groups, by name."""
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "observations.nc4"
        to_ioda(observations, path, **arguments)
        with netCDF4.Dataset(path) as dataset:
            return {
                name: (variable[:], getattr(variable, "units", None))
                for group in groups
                for name, variable in dataset[group].variables.items()
            }


class TestCFNetCDF(unittest.TestCase):
    """
    Unit tests for `to_cf_netcdf`.
    """

    def test_round_trip(self):
        """A CF point file holds the observations' places, times, and values."""
        observations = _observations()
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "observations.nc"
            dataset = to_cf_netcdf(
                observations,
                path,
                attributes={"temperature": {"units": "K"}},
                global_attributes={"title": "test"},
            )
            with xr.open_dataset(path, engine="netcdf4") as read:
                self.assertEqual(read.attrs["featureType"], "point")
                self.assertEqual(read.attrs["title"], "test")
                np.testing.assert_allclose(read.lat[:2], [20, -5])
                self.assertTrue(0 <= float(read.lat[2]) <= 2)
                np.testing.assert_allclose(read.height[0], 1500)
                self.assertTrue(np.isnan(read.height[1]))
                self.assertEqual(read.temperature.attrs["units"], "K")
                self.assertTrue(np.isnan(read.temperature[2]))
                np.testing.assert_array_equal(read.time.values, dataset.time.values)
                self.assertEqual(
                    read.height.attrs["standard_name"],
                    "height_above_reference_ellipsoid",
                )
        # numeric columns by default, not booleans or names
        self.assertIn("flag", dataset)
        self.assertNotIn("valid_obs", dataset)
        self.assertNotIn("satellite", dataset)

    def test_selected_variables(self):
        """Only selected columns are exported, which must exist."""
        dataset = to_cf_netcdf(_observations(), variables=["temperature"])
        self.assertEqual(list(dataset.data_vars), ["temperature"])
        self.assertNotIn("height", to_cf_netcdf(_observations().iloc[1:]).coords)
        with self.assertRaisesRegex(ValueError, "no columns"):
            to_cf_netcdf(_observations(), variables=["missing"])

    def test_height_column(self):
        """A column named as the height coordinate (as of sampled profiles) is not
        exported as a variable when points at heights give the coordinate."""
        observations = _observations().assign(height=[1500.0, 2000.0, np.nan])
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "profiles.nc"
            dataset = to_cf_netcdf(observations, path)
            with xr.open_dataset(path, engine="netcdf4") as read:
                np.testing.assert_allclose(read.height[0], 1500)
                self.assertTrue(np.isnan(read.height[1]))
        self.assertIn("height", dataset.coords)
        self.assertNotIn("height", dataset.data_vars)
        self.assertIn("temperature", dataset.data_vars)
        with self.assertRaisesRegex(ValueError, "reserved"):
            to_cf_netcdf(observations, variables=["height"])
        # without points at heights, the column is a variable
        dataset = to_cf_netcdf(observations.iloc[1:])
        self.assertNotIn("height", dataset.coords)
        np.testing.assert_allclose(dataset.height[0], 2000)

    def test_sampled_profiles(self):
        """Profiles sampled at points at heights are exported."""
        # pylint: disable=import-outside-toplevel
        from shapely.geometry import MultiPoint

        from tatc.analysis import sample_profiles

        heights = np.array([1000.0, 5000.0, 10000.0])
        field = xr.DataArray(
            np.broadcast_to(heights[None, :, None, None] / 1000, (2, 3, 3, 3)),
            dims=("time", "height", "lat", "lon"),
            coords={
                "time": [
                    np.datetime64("2026-01-01T06"),
                    np.datetime64("2026-01-01T07"),
                ],
                "height": heights,
                "lat": [-1.0, 0.0, 1.0],
                "lon": [-1.0, 0.0, 1.0],
            },
            name="T",
        )
        observations = gpd.GeoDataFrame(
            {"epoch": [START] * 2},
            geometry=[MultiPoint([(0, 0, 2000.0), (0.2, 0, 7500.0)]), Point(0, 0)],
            crs="EPSG:4326",
        )
        profiles = sample_profiles(observations, field)
        dataset = to_cf_netcdf(profiles)
        np.testing.assert_allclose(dataset.height[:2], [2000, 7500])
        np.testing.assert_allclose(dataset["T"][:2], [2.0, 7.5])
        self.assertNotIn("height", dataset.data_vars)

    def test_missing_time(self):
        """An observation without a time has a missing time."""
        observations = _observations()
        observations["epoch"] = observations["epoch"].astype(object)
        observations.loc[1, "epoch"] = None
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "observations.nc"
            dataset = to_cf_netcdf(observations, path)
            self.assertTrue(np.isnat(dataset.time.values[1]))
            with xr.open_dataset(path, engine="netcdf4") as read:
                self.assertTrue(np.isnat(read.time.values[1]))
                np.testing.assert_array_equal(
                    read.time.values[[0, 2]], dataset.time.values[[0, 2]]
                )

    def test_projected(self):
        """Observations of a projected coordinate system are exported at their
        longitudes and latitudes."""
        expected = to_cf_netcdf(_observations())
        dataset = to_cf_netcdf(_observations().to_crs("EPSG:3857"))
        for name in ("lon", "lat", "height"):
            np.testing.assert_allclose(dataset[name], expected[name], atol=1e-3)

    def test_missing_geometry(self):
        """Observations with a missing or empty geometry have missing places."""
        observations = _observations()
        observations.geometry = [None, Point(), Polygon()]
        dataset = to_cf_netcdf(observations)
        self.assertTrue(np.isnan(dataset.lon).all())
        self.assertTrue(np.isnan(dataset.lat).all())
        self.assertNotIn("height", dataset.coords)

    def test_durations(self):
        """Durations are exported in seconds, and are missing if unknown."""
        observations = _observations().assign(
            access=pd.to_timedelta([60, None, 1.5], unit="s")
        )
        self.assertNotIn("access", to_cf_netcdf(observations))
        dataset = to_cf_netcdf(observations, variables="access")
        np.testing.assert_array_equal(dataset.access, [60, np.nan, 1.5])
        self.assertEqual(dataset.access.attrs["units"], "s")

    def test_invalid_columns(self):
        """Columns that are not numbers, and attributes of missing columns, are
        rejected."""
        for column in ("satellite", "epoch"):
            with self.assertRaisesRegex(ValueError, f"'{column}'.*must have numbers"):
                to_cf_netcdf(_observations(), variables=[column])
        with self.assertRaisesRegex(ValueError, "no columns"):
            to_cf_netcdf(_observations(), attributes={"temp": {"units": "K"}})


class TestIODA(unittest.TestCase):
    """
    Unit tests for `to_ioda`.
    """

    def test_layout(self):
        """An IODA file holds the groups, names, types, and fill values of JEDI."""
        observations = _observations()
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "observations.nc4"
            to_ioda(
                observations,
                path,
                variables={"temperature_observed": "airTemperature"},
                qc={"temperature_observed": "flag"},
                units={"temperature_observed": "K"},
            )
            with netCDF4.Dataset(path) as dataset:
                self.assertEqual(len(dataset.dimensions["Location"]), 3)
                self.assertEqual(
                    set(dataset.groups), {"MetaData", "ObsValue", "ObsError", "PreQC"}
                )
                meta = dataset["MetaData"]
                self.assertEqual(meta["dateTime"].dtype, np.int64)
                self.assertEqual(
                    meta["dateTime"].units, "seconds since 1970-01-01T00:00:00Z"
                )
                epoch = int(START.timestamp())
                np.testing.assert_array_equal(
                    meta["dateTime"][:], [epoch, epoch + 90, epoch + 3600]
                )
                np.testing.assert_allclose(meta["sensorZenithAngle"][:2], [30, 10])
                self.assertTrue(np.ma.is_masked(meta["sensorZenithAngle"][2]))
                np.testing.assert_allclose(meta["solarZenithAngle"][:], [60, 50, 40])
                np.testing.assert_allclose(meta["height"][0], 1500)
                value = dataset["ObsValue"]["airTemperature"]
                self.assertEqual(value.dtype, np.float32)
                self.assertEqual(value.units, "K")
                np.testing.assert_allclose(value[:2], [280.4, 281.1], rtol=1e-6)
                self.assertAlmostEqual(
                    float(value._FillValue), 9.969209968386869e36, delta=1e30
                )
                self.assertTrue(np.ma.is_masked(value[2]))
                np.testing.assert_allclose(
                    dataset["ObsError"]["airTemperature"][:], [0.5, 0.6, 0.7], rtol=1e-6
                )
                qc = dataset["PreQC"]["airTemperature"]
                self.assertEqual(qc.dtype, np.int32)
                np.testing.assert_array_equal(qc[:], [0, 1, 0])
                location = dataset["Location"]
                self.assertEqual(location.dtype, np.int64)
                np.testing.assert_array_equal(location[:], [0, 1, 2])

    def test_ioda_attributes(self):
        """An IODA file has the layout attributes and string types of ioda's
        own files (as h5py, like ioda, reads them from HDF5)."""
        h5py = pytest.importorskip("h5py")

        def is_vlen_string(target, name):
            attribute = h5py.h5a.open(target.id, name.encode())
            kind = attribute.get_type()
            return (
                isinstance(kind, h5py.h5t.TypeStringID)
                and kind.is_variable_str()
                and attribute.get_space().shape == (1,)
            )

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "observations.nc4"
            to_ioda(
                _observations(),
                path,
                variables={"temperature_observed": "airTemperature"},
                units={"temperature_observed": "K"},
                global_attributes={"platform": "test", "nchannels": 1},
            )
            with h5py.File(path, "r") as file:
                self.assertEqual(list(file.attrs["_ioda_layout"]), ["ObsGroup"])
                version = file.attrs["_ioda_layout_version"]
                self.assertEqual(version.dtype, np.int32)
                np.testing.assert_array_equal(version, [0])
                for name in ("_ioda_layout", "converter", "platform"):
                    self.assertTrue(is_vlen_string(file, name), name)
                np.testing.assert_array_equal(file.attrs["nchannels"], [1])
                location = file["Location"]
                self.assertEqual(location.dtype, np.int64)
                self.assertTrue(h5py.h5ds.is_scale(location.id))
                for name in (
                    "MetaData/dateTime",
                    "MetaData/latitude",
                    "ObsValue/airTemperature",
                ):
                    self.assertTrue(is_vlen_string(file[name], "units"), name)
                    self.assertEqual(file[name].dims[0][0].name, "/Location")

    def test_profiles(self):
        """The observations of profiles are numbered by their observation."""
        observations = _observations().assign(observation=[4, 4, 7])
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "profiles.nc4"
            to_ioda(
                observations,
                path,
                variables={"temperature": "airTemperature"},
                metadata={"platform_az": "platformAzimuth", "flag": "flagNumber"},
                units={"platform_az": "degree"},
            )
            with netCDF4.Dataset(path) as dataset:
                sequence = dataset["MetaData"]["sequenceNumber"]
                np.testing.assert_array_equal(sequence[:], [0, 0, 1])
                # ioda's validator prohibits units for sequence numbers
                self.assertNotIn("units", sequence.ncattrs())
                azimuth = dataset["MetaData"]["platformAzimuth"]
                self.assertEqual(azimuth.units, "degree")
                # metadata without units has none
                self.assertNotIn("units", dataset["MetaData"]["flagNumber"].ncattrs())
                # the error of "temperature" is found by its name
                self.assertIn("airTemperature", dataset["ObsError"].variables)

    def test_missing_columns(self):
        """Exported columns must exist."""
        with self.assertRaisesRegex(ValueError, "no columns"):
            to_ioda(_observations(), "unused.nc4", variables={"missing": "x"})

    def test_missing_time(self):
        """An observation without a time has the fill value of its time."""
        observations = _observations()
        observations["epoch"] = observations["epoch"].astype(object)
        observations.loc[1, "epoch"] = None
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "observations.nc4"
            to_ioda(observations, path, variables={"temperature": "airTemperature"})
            with netCDF4.Dataset(path) as dataset:
                variable = dataset["MetaData"]["dateTime"]
                variable.set_auto_mask(False)
                epoch = int(START.timestamp())
                np.testing.assert_array_equal(
                    variable[:], [epoch, -9223372036854775806, epoch + 3600]
                )
                self.assertEqual(variable._FillValue, -9223372036854775806)

    def test_projected(self):
        """Observations of a projected coordinate system are exported at their
        longitudes and latitudes."""
        read = _export_ioda(
            _observations().to_crs("EPSG:3857"),
            "MetaData",
            variables={"temperature": "airTemperature"},
        )
        np.testing.assert_allclose(read["longitude"][0][:2], [10, -30], rtol=1e-6)
        np.testing.assert_allclose(read["latitude"][0][:2], [20, -5], rtol=1e-6)

    def test_metadata_types(self):
        """Metadata of integers are integers, with their missing values, and
        durations are in seconds."""
        observations = _observations().assign(
            identifier=pd.array([2**24 + 1, None, 3], dtype="Int64"),
            large=[2**40 + 1, 2, 3],
            # the fill value of int32, which would be read as missing
            fill=[-(2**31) + 1, 2, 3],
            access=pd.to_timedelta([60, None, 1.5], unit="s"),
        )
        read = _export_ioda(
            observations,
            "MetaData",
            variables={"temperature": "airTemperature"},
            metadata={
                "identifier": "satelliteIdentifier",
                "large": "large",
                "fill": "fill",
                "valid_obs": "valid",
                "access": "duration",
            },
        )
        identifier, large = read["satelliteIdentifier"][0], read["large"][0]
        self.assertEqual(identifier.dtype, np.int32)
        self.assertEqual(identifier.tolist(), [2**24 + 1, None, 3])
        self.assertEqual(large.dtype, np.int64)
        self.assertEqual(large.tolist(), [2**40 + 1, 2, 3])
        self.assertEqual(read["fill"][0].tolist(), [-(2**31) + 1, 2, 3])
        self.assertEqual(read["valid"][0].dtype, np.int32)
        self.assertEqual(read["valid"][0].tolist(), [1, 1, 0])
        self.assertEqual(read["duration"][0].tolist(), [60, None, 1.5])
        self.assertEqual(read["duration"][1], "s")

    def test_categorical_metadata(self):
        """Metadata of categories are of the type of the categories, with
        their missing values."""
        for values, expected, dtype in (
            ([2**24 + 1, None, 3], [2**24 + 1, None, 3], np.int32),
            ([2**40 + 1, None, 3], [2**40 + 1, None, 3], np.int64),
            ([1, 2, 3], [1, 2, 3], np.int32),
            ([True, None, False], [1, None, 0], np.int32),
            ([True, True, False], [1, 1, 0], np.int32),
            ([0.5, None, 3], [0.5, None, 3], np.float32),
            (
                pd.to_datetime([START, None, START], utc=True),
                [int(START.timestamp()), None, int(START.timestamp())],
                np.int64,
            ),
            (pd.to_timedelta([60, None, 1.5], unit="s"), [60, None, 1.5], np.float32),
        ):
            with self.subTest(values=values):
                read = _export_ioda(
                    _observations().assign(category=pd.Categorical(values)),
                    "MetaData",
                    variables={"temperature": "airTemperature"},
                    metadata={"category": "category"},
                )["category"][0]
                self.assertEqual(read.dtype, dtype)
                self.assertEqual(read.tolist(), expected)

    def test_channels(self):
        """Columns of the channels of a variable make one variable by location and
        channel, in the order of their numbers, beside those without channels."""
        observations = _observations().assign(
            tb22_observed=[250.0, 251.0, 252.0],
            tb3_observed=[230.0, np.nan, 232.0],
            tb3_error_std=0.5,
            emissivity=[0.9, 0.8, 0.7],
        )
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "radiances.nc4"
            to_ioda(
                observations,
                path,
                variables={
                    "tb22_observed": "brightnessTemperature",
                    "tb3_observed": "brightnessTemperature",
                    "emissivity": "emissivity",
                    "temperature": "airTemperature",
                },
                qc={"tb22_observed": "flag"},
                units={"tb22_observed": "K", "tb3_observed": "K"},
                channels={
                    "tb22_observed": 22,
                    "tb3_observed": np.int64(3),
                    "emissivity": 5,
                },
            )
            with netCDF4.Dataset(path) as dataset:
                # ioda finds the index of each channel by the dimension's values
                self.assertEqual(dataset["Channel"].dtype, np.int32)
                self.assertEqual(dataset["Channel"][:].tolist(), [3, 5, 22])
                number = dataset["MetaData"]["sensorChannelNumber"]
                self.assertEqual(number.dtype, np.int32)
                self.assertEqual(number.dimensions, ("Channel",))
                self.assertEqual(number[:].tolist(), [3, 5, 22])
                self.assertNotIn("units", number.ncattrs())
                value = dataset["ObsValue"]["brightnessTemperature"]
                self.assertEqual(value.dimensions, ("Location", "Channel"))
                self.assertEqual((value.dtype, value.units), (np.float32, "K"))
                self.assertEqual(
                    value[:].tolist(),
                    [[230, None, 250], [None, None, 251], [232, None, 252]],
                )
                np.testing.assert_allclose(
                    dataset["ObsValue"]["emissivity"][:, 1], [0.9, 0.8, 0.7]
                )
                # the errors and flags of only some channels
                self.assertEqual(
                    dataset["ObsError"]["brightnessTemperature"][:].tolist(),
                    [[0.5, None, None]] * 3,
                )
                self.assertEqual(
                    dataset["PreQC"]["brightnessTemperature"][:].tolist(),
                    [[None, None, 0], [None, None, 1], [None, None, 0]],
                )
                self.assertNotIn("emissivity", dataset["ObsError"].variables)
                self.assertEqual(
                    dataset["ObsValue"]["airTemperature"].dimensions, ("Location",)
                )

    def test_one_channel(self):
        """A variable of one channel has the dimension of channels, too."""
        read = _export_ioda(
            _observations(),
            "ObsValue",
            variables={"temperature": "brightnessTemperature"},
            channels={"temperature": 7},
        )
        self.assertEqual(read["brightnessTemperature"][0].shape, (3, 1))

    def test_text_metadata(self):
        """Metadata of text are strings, as given, with empty text if missing."""
        text = ["00123", None, "Zürich"]
        observations = _observations().assign(
            object=np.array(text, dtype=object),
            string=pd.array(text, dtype="string"),
            category=pd.Categorical(text),
            # text of digits only is text, too
            digits=["01", "2", "03"],
        )
        names = {name: name for name in ("object", "string", "category", "digits")} | {
            "satellite": "satellite"
        }
        arguments = {
            "variables": {"temperature": "airTemperature"},
            "metadata": names,
        }
        read = _export_ioda(observations, "MetaData", **arguments)
        for name in ("object", "string", "category"):
            with self.subTest(name=name):
                self.assertEqual(read[name][0].tolist(), ["00123", "", "Zürich"])
                self.assertIsNone(read[name][1])
        self.assertEqual(read["digits"][0].tolist(), ["01", "2", "03"])
        self.assertEqual(read["satellite"][0].tolist(), ["a", "a", "b"])
        # without observations
        empty = _export_ioda(observations.iloc[:0], "MetaData", **arguments)
        for name in names:
            with self.subTest(name=name):
                self.assertEqual(len(empty[name][0]), 0)
                self.assertEqual(empty[name][0].dtype, object)

    def test_unknown_metadata(self):
        """Metadata of objects that are all missing are text, as those of other
        files are, unless they have units or another type."""
        missing = np.array([None] * 3, dtype=object)
        read = _export_ioda(
            _observations().assign(
                station=missing,
                category=pd.Categorical(missing),
                speed=missing,
                number=missing.astype(float),
            ),
            "MetaData",
            variables={"temperature": "airTemperature"},
            metadata={
                name: name for name in ("station", "category", "speed", "number")
            },
            units={"speed": "m s-1"},
        )
        for name in ("station", "category"):
            self.assertEqual(read[name][0].tolist(), ["", "", ""])
        for name in ("speed", "number"):
            self.assertEqual(read[name][0].dtype, np.float32)
            self.assertEqual(read[name][0].tolist(), [None] * 3)

    def test_text_type(self):
        """Text is of variable-length strings, with a fill value, as in ioda."""
        h5py = pytest.importorskip("h5py")
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "stations.nc4"
            to_ioda(
                _observations(),
                path,
                variables={"temperature": "airTemperature"},
                metadata={"satellite": "stationIdentification"},
            )
            with h5py.File(path, "r") as file:
                station = file["MetaData/stationIdentification"]
                self.assertTrue(station.id.get_type().is_variable_str())
                self.assertEqual(station.dims[0][0].name, "/Location")
                self.assertIn("_FillValue", station.attrs)

    def test_time_metadata(self):
        """Metadata of times are in seconds, as the times of observations."""
        times = [START, None, START + timedelta(seconds=1.6)]
        epoch = int(START.timestamp())
        read = _export_ioda(
            _observations().assign(
                launch=pd.to_datetime(times, utc=True),
                release=np.array(times, dtype=object),
            ),
            "MetaData",
            variables={"temperature": "airTemperature"},
            metadata={"launch": "launchTime", "release": "releaseTime"},
        )
        for name in ("launchTime", "releaseTime"):
            values, units = read[name]
            self.assertEqual(values.dtype, np.int64)
            self.assertEqual(values.tolist(), [epoch, None, epoch + 2])
            self.assertEqual(units, "seconds since 1970-01-01T00:00:00Z")

    def test_missing_observation(self):
        """Values of no profile have a missing sequence number."""
        read = _export_ioda(
            _observations().assign(observation=[7, np.nan, 4]),
            "MetaData",
            variables={"temperature": "airTemperature"},
        )
        self.assertEqual(read["sequenceNumber"][0].tolist(), [1, None, 0])

    def test_invalid_arguments(self):
        """Invalid arguments are rejected before a file is replaced."""
        valid = {"variables": {"temperature": "airTemperature"}}
        both = {"variables": {"temperature": "x", "temperature_observed": "x"}}
        invalid = {
            "that are not variables": [
                {"errors": {"temperature_observed": "temperature_error_std"}},
                {"qc": {"temp": "flag"}},
                {"channels": {"solar_alt": 1}},
            ],
            "no columns": [{"units": {"temp": "K"}}],
            "more than one variable": [
                {"metadata": {"flag": "latitude"}},
                {"variables": {"temperature": "x", "temperature_observed": "x"}},
                # of the same channel, and of a channel and none
                both | {"channels": {"temperature": 1, "temperature_observed": 1}},
                both | {"channels": {"temperature": 1}},
                {
                    "channels": {"temperature": 1},
                    "metadata": {"flag": "sensorChannelNumber"},
                },
            ],
            "must be an int32 integer": [
                {"channels": {"temperature": number}}
                for number in (1.0, True, -1, 2**31, "1", None)
            ],
            "different units": [
                both
                | {
                    "channels": {"temperature": 1, "temperature_observed": 2},
                    "units": {"temperature": "K"},
                },
            ],
            "both text and other values": [{"metadata": {"mixed": "station"}}],
            "are in seconds since": [
                {"metadata": {"epoch": "launchTime"}, "units": {"epoch": "s"}},
            ],
            "must have numbers": [
                {"variables": {"satellite": "x"}},
                {"variables": {"epoch": "x"}},
            ],
            "must not have a group": [
                {"variables": {"temperature": "ObsValue/airTemperature"}},
            ],
            "must be int32 integers": [
                {"qc": {"temperature": "temperature_error_std"}},
                {"qc": {"temperature": "huge"}},
            ],
            "beyond those of int64": [{"metadata": {"huge": "huge"}}],
        }
        observations = _observations().assign(
            huge=np.array([2**64 - 1, 2, 3], dtype=np.uint64),
            mixed=["12", 3, None],
        )
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "observations.nc4"
            to_ioda(observations, path, **valid)
            content = path.read_bytes()
            for message, cases in invalid.items():
                for arguments in cases:
                    with self.subTest(arguments=arguments):
                        with self.assertRaisesRegex(ValueError, message):
                            to_ioda(observations, path, **(valid | arguments))
            # an attribute that netCDF4 rejects while the file is written
            with self.assertRaisesRegex(TypeError, "attribute"):
                to_ioda(observations, path, **valid, global_attributes={"start": START})
            self.assertEqual(path.read_bytes(), content)
