import importlib.util
import unittest
from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd
import shapely
from scipy.integrate import quad, solve_ivp

from tatc.analysis import (
    collect_occultations,
    collect_ro_observations,
    refract_occultations,
    sample_profiles,
)
from tatc.analysis._refraction import find_rays, get_atmospheres
from tatc.schemas import CircularOrbit, OccultationReceiver, Satellite
from tatc.schemas.air._paths import get_radius_of_curvature
from tatc.utils import compute_refractivity
from tatc.utils.refraction import (
    REFERENCE_REFRACTIVITY,
    REFERENCE_REFRACTIVITY_SCALE_HEIGHT,
)

HAS_XARRAY = importlib.util.find_spec("xarray") is not None

START = datetime(2026, 7, 1, tzinfo=timezone.utc)
RADIUS = 6371e3
SURFACE, SCALE = 300e-6, 7e3
HEIGHTS = np.arange(0, 100e3, 100.0)


def _index(height):
    """The refractive index of an exponential atmosphere."""
    return 1 + SURFACE * np.exp(-height / SCALE)


def _satellites(count=6):
    receiver = Satellite(
        name="R",
        orbit=CircularOrbit(mean_altitude=550e3, inclination=70, epoch=START),
        instruments=[OccultationReceiver(name="RO")],
    )
    transmitters = [
        Satellite(
            name=f"T{i}",
            orbit=CircularOrbit(
                mean_altitude=20180e3,
                inclination=55,
                right_ascension_ascending_node=60 * i,
                true_anomaly=50 * i,
                epoch=START,
            ),
        )
        for i in range(count)
    ]
    return receiver, transmitters


class TestRefractivity(unittest.TestCase):
    def test_values(self):
        """
        Tests that the refractivity is that of Smith and Weintraub, of dry and
        moist air, and of the variables of a dataset.
        """
        self.assertAlmostEqual(
            compute_refractivity(101325, 288.15), 77.6 * 1013.25 / 288.15, places=9
        )
        # a partial pressure of water vapor of 20 hPa
        humidity = 0.622 * 20 / (1000 - 0.378 * 20)
        expected = 77.6 * 1000 / 300 + 3.73e5 * 20 / 300**2
        self.assertAlmostEqual(
            compute_refractivity(1000e2, 300, humidity), expected, places=9
        )

    @unittest.skipUnless(HAS_XARRAY, "requires xarray")
    def test_variables(self):
        """
        Tests that the refractivity of variables of a dataset is a variable.
        """
        import xarray as xr  # pylint: disable=import-outside-toplevel

        pressure = xr.DataArray([1000e2, 500e2], dims="level")
        found = compute_refractivity(pressure, pressure * 0 + 300, 0.01)
        self.assertEqual(found.dims, ("level",))
        self.assertAlmostEqual(
            float(found[0]), compute_refractivity(1000e2, 300, 0.01), places=9
        )


class TestRays(unittest.TestCase):
    def setUp(self):
        self.atmospheres = get_atmospheres(
            HEIGHTS[None], 1e6 * (_index(HEIGHTS) - 1)[None], np.array([RADIUS])
        )

    def test_bending_angles(self):
        """
        Tests that bending angles are those of the Abel integral of an
        exponential atmosphere.
        """
        for height in (0, 1e3, 5e3, 10e3, 20e3, 40e3):
            impact = (RADIUS + height) * _index(height)

            def integrand(s, height=height, impact=impact):
                # (by the square root of the height above, without a singularity)
                z = height + s**2
                index = _index(z)
                gradient = -SURFACE / SCALE * np.exp(-z / SCALE) / index
                along = ((RADIUS + z) * index) ** 2 - impact**2
                return -4 * impact * s * gradient / np.sqrt(along)

            expected = quad(integrand, 1e-9, 350, limit=400)[0]
            found = np.interp(
                impact - RADIUS,
                self.atmospheres.impact_heights[0],
                self.atmospheres.bending_angles[0],
            )
            self.assertLess(abs(found / expected - 1), 0.005, height)

    def test_traced_rays(self):
        """
        Tests that rays between satellites are those traced step by step, by
        the gradient of the refractive index, from their tangent points.
        """

        def bend(_, state):
            position, direction = state[:2], state[2:]
            distance = np.hypot(*position)
            index = _index(distance - RADIUS)
            gradient = -(index - 1) / SCALE * position / distance
            return [
                *direction,
                *((gradient - (gradient @ direction) * direction) / index),
            ]

        def leave(altitude):
            def event(_, state):
                return np.hypot(*state[:2]) - (RADIUS + altitude)

            event.terminal = True
            return event

        for height in (2e3, 8e3, 25e3):
            ends = [
                solve_ivp(
                    bend,
                    (0, 1e8),
                    [0, RADIUS + height, side, 0],
                    events=leave(altitude),
                    max_step=20e3,
                    rtol=1e-10,
                    atol=1e-3,
                ).y[:, -1]
                for altitude, side in ((550e3, -1.0), (20200e3, 1.0))
            ]
            angles = [np.arctan2(abs(x), y) for x, y, *_ in ends]
            directions = [np.arctan2(-y, abs(x)) for *_, x, y in ends]
            rays = find_rays(
                self.atmospheres,
                np.array([0]),
                np.array([RADIUS]),
                np.array([RADIUS + 550e3]),
                np.array([RADIUS + 20200e3]),
                np.array([sum(angles)]),
            )
            self.assertAlmostEqual(rays.heights[0], height, delta=15)
            self.assertLess(abs(rays.bending_angles[0] / sum(directions) - 1), 0.005)
            self.assertAlmostEqual(rays.angles[0], angles[0], delta=1e-5)
            self.assertAlmostEqual(
                rays.impact_parameters[0], (RADIUS + height) * _index(height), delta=15
            )

    def test_edges(self):
        """
        Tests that the Earth blocks rays below the lowest level, and that those
        above every level are straight.
        """
        low, high = np.full(3, RADIUS + 550e3), np.full(3, RADIUS + 20200e3)
        lowest = self.atmospheres.impact_heights[0, 0] + RADIUS
        limit = (
            np.arccos(lowest / low[0])
            + np.arccos(lowest / high[0])
            + self.atmospheres.bending_angles[0, 0]
        )
        rays = find_rays(
            self.atmospheres,
            np.zeros(3, dtype=int),
            np.full(3, RADIUS),
            low,
            high,
            np.array([limit + 1e-6, limit - 1e-6, 1.6]),
        )
        self.assertTrue(np.isnan(rays.heights[0]))
        self.assertAlmostEqual(rays.heights[1], 0, delta=5)
        self.assertEqual(rays.bending_angles[2], 0)
        line = np.sqrt(low[0] ** 2 + high[0] ** 2 - 2 * low[0] * high[0] * np.cos(1.6))
        self.assertAlmostEqual(
            rays.heights[2],
            low[0] * high[0] * np.sin(1.6) / line - RADIUS,
            places=5,
        )

    def test_profiles(self):
        """
        Tests that the order of levels, and those that are not known, do not
        matter, and that a profile without levels has no refraction.
        """
        values = 1e6 * (_index(HEIGHTS) - 1)
        rng = np.random.default_rng(0)
        order = rng.permutation(len(HEIGHTS))
        missing = values.copy()
        missing[5:400:2] = np.nan
        # (as noise makes them, high in retrieved profiles)
        missing[900:950:2] = -0.001
        found = get_atmospheres(
            np.stack([HEIGHTS, HEIGHTS[order], HEIGHTS]),
            np.stack([missing, values[order], np.full(len(values), np.nan)]),
            np.full(3, RADIUS),
        )
        for row in (0, 1):
            np.testing.assert_allclose(
                found.bending_angles[row], self.atmospheres.bending_angles[0], rtol=1e-6
            )
        self.assertTrue(np.isnan(found.bending_angles[2]).all())

    def test_duct(self):
        """
        Tests that no ray has its tangent point within a duct or just below it,
        and that heights increase with impact parameters across it.
        """
        values = 1e6 * (_index(HEIGHTS) - 1)
        # a fall of 40 N-units over 200 m, more than the curve of the Earth
        values -= 40 * np.clip((HEIGHTS - 1000) / 200, 0, 1) * np.exp(-HEIGHTS / SCALE)
        atmospheres = get_atmospheres(HEIGHTS[None], values[None], np.array([RADIUS]))
        impact = (RADIUS + HEIGHTS) * (1 + 1e-6 * values)
        self.assertLess(np.diff(impact)[10:12].max(), 0)
        self.assertTrue((np.diff(atmospheres.impact_heights) >= 0).all())
        # below it, rays still cross all of its change of refractivity
        for height in (200, 600):
            level = int(height / 100)
            along = height + np.linspace(0, 10, 20001)[1:] ** 2
            along = np.r_[along, np.arange(along[-1] + 1, 80e3, 1.0)]
            index = np.interp(along, HEIGHTS, values) * 1e-6 + 1
            middles = (along[1:] + along[:-1]) / 2
            across = (RADIUS + middles) * (
                np.interp(middles, HEIGHTS, values) * 1e-6 + 1
            )
            expected = np.sum(
                -2
                * impact[level]
                * np.diff(np.log(index))
                / np.sqrt(across**2 - impact[level] ** 2)
            )
            found = atmospheres.bending_angles[0, int(height / 200)]
            self.assertLess(abs(found / expected - 1), 0.03, height)
        angles = np.linspace(1.68, 1.8, 40001)
        rays = find_rays(
            atmospheres,
            np.zeros(len(angles), dtype=int),
            np.full(len(angles), RADIUS),
            np.full(len(angles), RADIUS + 550e3),
            np.full(len(angles), RADIUS + 20200e3),
            angles,
        )
        found = rays.heights[np.isfinite(rays.heights)]
        self.assertGreater(len(found), 1000)
        self.assertFalse(np.any((found > 1020) & (found < 1180)))
        self.assertTrue(np.all(np.diff(found) < 0))

    def test_thin_ducts(self):
        """
        Tests that no ray has its tangent point within ducts that are thinner
        than the levels of an atmosphere, or at the surface, and that they do
        not change the rays of other atmospheres.
        """
        heights = np.arange(0, 60e3, 10.0)
        smooth = 1e6 * (_index(heights) - 1)
        profiles = [smooth]
        for ducts in (
            [(1030, 100, 20)],
            [(0, 60, 15)],
            [(730, 40, 10), (2210, 90, 25)],
        ):
            values = smooth.copy()
            for bottom, depth, fall in ducts:
                values -= fall * np.clip((heights - bottom) / depth, 0, 1)
            profiles.append(np.where(heights < 20e3, values, smooth))
        profiles = np.array(profiles)
        atmospheres = get_atmospheres(
            np.broadcast_to(heights, profiles.shape),
            profiles,
            np.full(len(profiles), RADIUS),
        )
        alone = get_atmospheres(heights[None], smooth[None], np.array([RADIUS]))
        np.testing.assert_allclose(
            atmospheres.bending_angles[0, : alone.heights.shape[1]],
            alone.bending_angles[0],
            rtol=1e-12,
        )
        angles = np.linspace(1.68, 1.8, 40001)
        for row, values in enumerate(profiles):
            rays = find_rays(
                atmospheres,
                np.full(len(angles), row),
                np.full(len(angles), RADIUS),
                np.full(len(angles), RADIUS + 550e3),
                np.full(len(angles), RADIUS + 20200e3),
                angles,
            )
            found = rays.heights[np.isfinite(rays.heights)]
            found = found[found < 15e3]
            self.assertGreater(len(found), 1000)
            impact = (RADIUS + heights) * (1 + 1e-6 * values)
            least = np.minimum.accumulate(impact[::-1])[::-1]
            trapped = impact > least + 0.01
            self.assertEqual(trapped.any(), row > 0)
            # (between two levels that are trapped)
            level = np.floor(found / 10).astype(int)
            self.assertFalse(np.any(trapped[level] & trapped[level + 1]), row)


class TestRefractOccultations(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.receiver, cls.transmitters = _satellites()
        cls.end = START + timedelta(hours=8)
        cls.occultations = collect_occultations(
            cls.receiver, cls.transmitters, START, cls.end
        )
        cls.rays = refract_occultations(
            cls.occultations, cls.receiver, cls.transmitters
        )

    def _refract(self, *args, **options):
        return refract_occultations(
            self.occultations, self.receiver, self.transmitters, *args, **options
        )

    @staticmethod
    def _get_surface(latitude, days):
        """The refractivity at sea level of a field."""
        return (300 + latitude) * (1 + 0.2 * days)

    def _field(self):
        import xarray as xr  # pylint: disable=import-outside-toplevel

        heights = np.arange(0, 70e3, 500.0)
        latitude = np.linspace(-90, 90, 19)
        # an atmosphere that is denser toward the north, and later
        times = [START, START + timedelta(days=1)]
        surface = self._get_surface(latitude, np.array([[0.0], [1.0]]))
        values = surface[:, None, :, None] * np.exp(-heights / 7e3)[:, None, None]
        return xr.DataArray(
            np.broadcast_to(values, (len(times), len(heights), 19, 36)),
            dims=("time", "level", "lat", "lon"),
            coords={
                "time": pd.DatetimeIndex(times).tz_localize(None),
                "level": ("level", heights, {"units": "m"}),
                "lat": latitude,
                "lon": np.arange(-180, 180, 10.0),
            },
        )

    def test_columns(self):
        """
        Tests the columns of rays, in the order of the occultations and time.
        """
        self.assertGreater(len(self.occultations), 20)
        self.assertEqual(
            list(self.rays.columns),
            [
                "occultation",
                "receiver",
                "instrument",
                "transmitter",
                "is_rising",
                "time",
                "geometry",
                "height",
                "straight_height",
                "impact_parameter",
                "radius_of_curvature",
                "bending_angle",
                "tp_tx_azimuth",
            ],
        )
        self.assertEqual(self.rays.crs, "EPSG:4326")
        self.assertTrue(self.rays["occultation"].is_monotonic_increasing)
        for key, rays in self.rays.groupby("occultation"):
            row = self.occultations.loc[key]
            self.assertEqual(set(rays["transmitter"]), {row["transmitter"]})
            self.assertTrue(rays["time"].between(row["start"], row["end"]).all())
            steps = rays["time"].diff().dropna().dt.total_seconds()
            self.assertTrue(((steps > 0) & (steps < 1.000001)).all())
            # the tangent points of a rising occultation rise
            climbs = rays["height"].diff().dropna()
            self.assertTrue(((climbs > 0) == row["is_rising"]).all())
        np.testing.assert_array_equal(
            shapely.get_z(self.rays.geometry), self.rays.height
        )
        empty = refract_occultations(
            self.occultations.iloc[:0], self.receiver, self.transmitters
        )
        self.assertEqual(list(empty.columns), list(self.rays.columns))
        for name in self.rays.columns.drop("time"):
            self.assertEqual(empty[name].dtype, self.rays[name].dtype, name)

    def test_heights(self):
        """
        Tests that rays are above the straight lines, by more the lower they
        are, and nearly the same high in the atmosphere, where the tangent
        points are at the same place, and that bent ones are toward the
        receiver.
        """
        rise = self.rays["height"] - self.rays["straight_height"]
        self.assertGreater(rise.min(), 0)
        at = {h: self.rays["height"].between(h - 500, h + 500) for h in (5e3, 10e3)}
        self.assertTrue(rise[at[5e3]].between(22e3, 34e3).all())
        self.assertTrue(rise[at[10e3]].between(10e3, 18e3).all())
        high = self.rays["height"] > 55e3
        self.assertGreater(high.sum(), 20)
        self.assertLess(rise[high].max(), 100)
        self.assertGreater(self.rays["height"].min(), 0)
        np.testing.assert_allclose(
            self.rays["radius_of_curvature"],
            get_radius_of_curvature(self.rays.geometry.y, self.rays["tp_tx_azimuth"]),
            atol=1000,
        )
        impact = self.rays["impact_parameter"] - self.rays["radius_of_curvature"]
        refractivity = REFERENCE_REFRACTIVITY * np.exp(
            -self.rays["height"] / REFERENCE_REFRACTIVITY_SCALE_HEIGHT
        )
        np.testing.assert_allclose(
            impact - self.rays["height"],
            6371e3 * 1e-6 * refractivity,
            rtol=0.01,
            atol=1,
        )

    def test_places(self):
        """
        Tests that rays high in the atmosphere are at the tangent points of
        the straight lines, and low ones toward the receiver from them (whose
        transmitter is farther), by half of the bending angle less the share
        of the line beyond the tangent point.
        """
        straight = {}
        for key, row in self.occultations.iterrows():
            points = shapely.get_coordinates(row.geometry, include_z=True)
            straight[key] = points
        coarse = self._refract(time_step=timedelta(seconds=10))
        checked = 0
        for ray in coarse.itertuples():
            points = straight[ray.occultation]
            k = np.argmin(np.abs(points[:, 2] - ray.straight_height))
            self.assertAlmostEqual(points[k, 2], ray.straight_height, delta=0.1)
            x, y = np.radians(points[k, :2]), np.radians(
                [ray.geometry.x, ray.geometry.y]
            )
            east = (y[0] - x[0] + np.pi) % (2 * np.pi) - np.pi
            moved = 6371e3 * np.array([east * np.cos(x[1]), y[1] - x[1]])
            azimuth = np.radians(ray.tp_tx_azimuth)
            along = moved @ [np.sin(azimuth), np.cos(azimuth)]
            across = moved @ [np.cos(azimuth), -np.sin(azimuth)]
            if abs(points[k, 1]) < 75:
                # (0.5 - 0.9 or so of the bending angle)
                expected = -0.40 * np.radians(ray.bending_angle) * 6371e3
                self.assertAlmostEqual(along, expected, delta=0.12 * abs(expected) + 50)
                self.assertLess(abs(across), 0.05 * abs(expected) + 20)
                checked += 1
        self.assertGreater(checked, 100)

    def test_profile(self):
        """
        Tests that a profile for all occultations, of any levels, gives the
        rays of its atmosphere, and none below its lowest level.
        """
        heights = np.arange(0, 60e3, 250.0)
        profile = pd.Series(
            REFERENCE_REFRACTIVITY
            * np.exp(-heights / REFERENCE_REFRACTIVITY_SCALE_HEIGHT),
            index=heights,
        )
        found = self._refract(profile)
        self.assertEqual(len(found), len(self.rays))
        np.testing.assert_allclose(found["height"], self.rays["height"], atol=3)
        found = self._refract(profile[profile.index >= 2000])
        self.assertGreater(found["height"].min(), 2000)
        self.assertLess(found["height"].min(), 2500)
        self.assertLess(len(found), len(self.rays))

    @unittest.skipUnless(HAS_XARRAY, "requires xarray")
    def test_field(self):
        """
        Tests that each occultation has the profile of a field at its place,
        and that heights of the levels may be given.
        """
        import xarray as xr  # pylint: disable=import-outside-toplevel

        field = self._field()
        rays = self._refract(field, method="linear")
        for key in self.occultations.index[::5]:
            near = rays[(rays["occultation"] == key) & (rays["height"] < 6e3)]
            if len(near) == 0:
                continue
            latitude = np.interp(5e3, *_sorted(near["height"], near.geometry.y))
            days = (near["time"].mean() - pd.Timestamp(START)) / pd.Timedelta(days=1)
            radius = near["radius_of_curvature"] + near["height"]
            found = 1e6 * (near["impact_parameter"] / radius - 1)
            expected = self._get_surface(latitude, days) * np.exp(-near["height"] / 7e3)
            np.testing.assert_allclose(found, expected, rtol=1e-3)
        levels = field.assign_coords(level=np.arange(field.sizes["level"])[::-1])
        heights = xr.DataArray(
            field["level"].to_numpy() / 1e3,
            dims="level",
            coords={"level": levels["level"]},
            attrs={"units": "km"},
        )
        given = self._refract(levels, heights, method="linear")
        np.testing.assert_allclose(given["height"], rays["height"], atol=1e-6)
        renamed = field.rename(level="altitude", lat="y", lon="x", time="when")
        names = {"level": "altitude", "lat": "y", "lon": "x", "time": "when"}
        given = self._refract(renamed, method="linear", dimensions=names)
        np.testing.assert_allclose(given["height"], rays["height"], atol=1e-6)

    @unittest.skipUnless(HAS_XARRAY, "requires xarray")
    def test_sampled_field(self):
        """
        Tests that a field samples at the heights of rays.
        """
        field = self._field()
        samples = sample_profiles(self.rays, field, name="n", method="linear")
        self.assertEqual(len(samples), len(self.rays))
        np.testing.assert_array_equal(samples["height"], self.rays["height"])
        days = (samples["time"] - pd.Timestamp(START)) / pd.Timedelta(days=1)
        surface = self._get_surface(samples.geometry.y, days)
        expected = surface * np.exp(-samples["height"] / 7e3)
        np.testing.assert_allclose(samples["n"], expected, rtol=0.01)

    @unittest.skipUnless(HAS_XARRAY, "requires xarray")
    def test_field_time_step(self):
        """
        Tests that the profile of each occultation, from a field that varies
        between the cells of its grid, does not depend on the time step.
        """
        import xarray as xr  # pylint: disable=import-outside-toplevel

        heights = np.arange(0, 70e3, 500.0)
        surface = np.random.default_rng(0).uniform(250, 350, (180, 360))
        field = xr.DataArray(
            np.exp(-heights / 7e3)[:, None, None] * surface,
            dims=("level", "lat", "lon"),
            coords={
                "level": ("level", heights, {"units": "m"}),
                "lat": np.arange(-89.5, 90),
                "lon": np.arange(-179.5, 180),
            },
        ).expand_dims(time=[pd.Timestamp(START).tz_localize(None)])
        field = xr.concat(
            [field, field.assign_coords(time=field["time"] + np.timedelta64(1, "D"))],
            dim="time",
        )

        def get_surface(seconds):
            """The refractivity at the surface that the rays of each show."""
            rays = self._refract(field, time_step=timedelta(seconds=seconds))
            rays = rays[rays["height"] < 20e3]
            radius = rays["radius_of_curvature"] + rays["height"]
            values = 1e6 * (rays["impact_parameter"] / radius - 1)
            values *= np.exp(rays["height"] / 7e3)
            return values.groupby(rays["occultation"]).median()

        expected = get_surface(1)
        self.assertGreater(expected.std(), 10)
        for seconds in (0.7, 10, 30):
            found = get_surface(seconds)
            self.assertGreater(len(found), 20)
            np.testing.assert_allclose(found, expected[found.index], rtol=2e-3)

    @unittest.skipUnless(HAS_XARRAY, "requires xarray")
    def test_field_elsewhere(self):
        """
        Tests that occultations beyond the times of a field have no rays, with
        a warning, whether its heights are a coordinate or a field as well.
        """
        import xarray as xr  # pylint: disable=import-outside-toplevel

        field = self._field()
        heights = xr.ones_like(field) * field["level"]
        heights.attrs["units"] = "m"
        given = self._refract(field, heights)
        self.assertEqual(len(given), len(self._refract(field)))
        self.assertGreater(len(given), 0)
        later = {"time": field["time"] + np.timedelta64(30, "D")}
        for others in (None, heights.assign_coords(later)):
            with self.assertWarnsRegex(UserWarning, "no ray"):
                found = self._refract(field.assign_coords(later), others)
            self.assertEqual(len(found), 0)
            self.assertEqual(list(found.columns), list(self.rays.columns))

    def test_lost_occultations(self):
        """
        Tests that an occultation without a ray is left out, with a warning if
        by the refractivity given.
        """
        profile = pd.Series([100.0, 1.0], index=[30e3, 60e3])
        low = collect_ro_observations(
            self.receiver,
            self.transmitters,
            START,
            self.end,
            range_elevation=(-200e3, 0),
        )
        with self.assertWarnsRegex(UserWarning, "no ray"):
            found = refract_occultations(low, self.receiver, self.transmitters, profile)
        self.assertEqual(len(found), 0)
        self.assertNotIn("instrument", found)

    def test_invalid(self):
        """
        Tests the errors of satellites that are missing or not those of the
        occultations, and of a time step that is not positive.
        """
        with self.assertRaisesRegex(ValueError, "do not include"):
            refract_occultations(
                self.occultations, self.receiver, self.transmitters[:2]
            )
        others = [
            t.model_copy(update={"orbit": self.transmitters[0].orbit})
            for t in self.transmitters
        ]
        with self.assertRaisesRegex(ValueError, "orbits"):
            refract_occultations(self.occultations, self.receiver, others)
        with self.assertRaisesRegex(ValueError, "time_step"):
            self._refract(time_step=timedelta(0))

    @unittest.skipUnless(HAS_XARRAY, "requires xarray")
    def test_invalid_field(self):
        """
        Tests the errors of a field without a vertical dimension or heights.
        """
        field = self._field()
        with self.assertRaisesRegex(ValueError, "vertical"):
            self._refract(field[:, 0].drop_vars("level"))
        with self.assertRaisesRegex(ValueError, "no coordinate"):
            self._refract(field.drop_vars("level"))
        expected = self._refract(field)
        field["level"] = field["level"].assign_attrs(units="hPa")
        with self.assertRaisesRegex(ValueError, "'level'.*'hPa'.*`heights`"):
            self._refract(field)
        del field["level"].attrs["units"]
        with self.assertWarnsRegex(UserWarning, "no units"):
            found = self._refract(field)
        np.testing.assert_array_equal(found["height"], expected["height"])


def _sorted(x, y):
    order = np.argsort(np.asarray(x))
    return np.asarray(x)[order], np.asarray(y)[order]


if __name__ == "__main__":
    unittest.main()
