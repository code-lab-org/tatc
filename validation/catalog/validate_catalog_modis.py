"""
Validates the MODIS catalog entry against the 1 km geolocation products of Terra and
Aqua, using the exact values of the entry through public TAT-C methods. The tests of
pixels follow `ValidateDriftMODIS`, on whose day of Terra data the entry's angles were
fitted, and those of sizes and spacing follow `ValidateSampleSizes`; the tests of
passes are this script's own, following an earlier version of `ValidateDriftMODIS`.
Running on that day checks the shared tests against the notebooks, while running on a
day at least 30 days from it tests the fitted angles on data held out from the fit.

The notebooks do not test the swath's width or area, which the standard requires. The
observed width is the length through the frames of a scan, midway between its first
and last detectors, and the observed area is the union of the cells between those
lines over one orbit. Unlike the earlier notebook, the reference time of a pass includes the
time within a scan of its frame, since MODIS sweeps the Earth in about 0.45 s.

The entry is fitted on Terra. On Aqua, results are reported as a transfer to a sibling
platform, which does not count toward the entry's validation.

Needs the `validation` extra and a NASA Earthdata login:

    python validation/catalog/validate_catalog_modis.py <data directory> 2026-10-04 --fit
    python validation/catalog/validate_catalog_modis.py <data directory> 2026-10-04
    python validation/catalog/validate_catalog_modis.py <data directory> 2026-11-05
    python validation/catalog/validate_catalog_modis.py <data directory> 2026-11-05 \
        --platform aqua

With `--fit`, it measures the angles of the entry's configurations instead, as
`ValidateDriftMODIS` did, on Terra's day of the fit: the roll and pitch of the first
and last detectors (inertial frame) at every fourth sampled frame of every 40th scan
of every sixth granule, from the reported position and velocity of the spacecraft,
moved to the time of each frame. The frames are sampled one after another from the
right, at the interval of their spacing in the scan period (the double-sided mirror
turning the view through 360 deg in a scan), which the products, timing only a scan's
center, do not give; fitting it together with a yaw checks it. The scan angle is
fitted as a line in the frame, whose slope is the spacing of the frames and whose
value at the scan's center is the roll; the yaw is that at which the detectors' mean
pitch does not drift across the scan, the pitch is their mean pitch near the center,
and the along-track extent is the median difference of the detectors' pitch. It prints
them, with the values derived from them, without writing.

Without a day, it takes that of the entry's record (or, with `--fit`, of the fit),
and `--configuration` tests one configuration. The element sets, with epochs about
two days after the days of data, are registered in `elements/element_sets.yml`.

With `--write`, it writes the entry's validation record and, on Terra, the reduced
fixture from which unit tests recompute the results.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import concurrent.futures
import json
import pathlib
from datetime import datetime, timedelta

import earthaccess
import h5py
import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree
from skyfield.api import wgs84
from skyfield.framelib import itrs
from skyfield.positionlib import Geocentric
from skyfield.units import Distance, Velocity

from tatc.catalog.metrics import summarize
from tatc.generation import generate_points_fibonacci_lattice
from tatc.constants import timescale
from tatc.schemas import GeneralPerturbationsOrbit
from tatc.utils import VelocityFrame, compute_view_angles
from validation_io import (
    FIXTURES,
    TO_GEODETIC,
    RemoteFile,
    ScanLattice,
    build_grid,
    compute_published_errors,
    compute_spacing_ratios,
    ecef,
    login_earthdata,
    match_passes,
    normalize,
    parse_run,
    pick_passes,
    predict_passes,
    recompute_passes,
    score_published,
    score_swath_area,
    up,
    write_results,
)

FIXTURE_PATH = FIXTURES / "modis.npz"

PRODUCTS = {"terra": "MOD03", "aqua": "MYD03"}
GEO = "HDFEOS/SWATHS/MODIS_Swath_Type_GEO/"
N_FRAMES = 1354
FRAMES = np.r_[np.arange(0, N_FRAMES, 8), N_FRAMES - 1]
N_DETECTORS = 10
FRAME_PERIOD = 0.45 / 1354
CENTER_FRAME = 676.5
SCAN_PERIOD = 1.477
# seconds of International Atomic Time since 1993-01-01, when it led UTC by 27 s, not
# the current 37 s
TAI93_EPOCH = pd.Timestamp("1993-01-01", tz="UTC") - pd.Timedelta(seconds=10)
TIME_STEPS = (SCAN_PERIOD, 30, 120)
ORBIT_MARGIN = 120
PASS_RADIUS = 30e3
SWATH, PIXELS = "swath", "pixels"
GATED = (
    "pass_recall",
    "pass_precision",
    "epoch_p95",
    "swath_width_median",
    "footprint_iou_median",
)
# published footprints: instrument, altitude (km), inclination (deg), scan angle
# (deg), and sizes along and across track (km), from NASA LAADS
PUBLISHED_FOOTPRINTS = (
    ("MODIS", 705, 98.2, 0, 1.0, 1.0),
    ("MODIS", 705, 98.2, 55.0, 2.0, 4.8),
)
PIXEL_SCAN_STRIDE, SPACING_SCAN_STRIDE, WIDTH_SCAN_STRIDE = 200, 240, 10
FIXTURE_PASSES, FIXTURE_PIXELS, FIXTURE_SPACING = 60, 200, 200


def reduce_granule(url: str, session, directory: pathlib.Path) -> pathlib.Path:
    """
    Reduces a granule to its scan times, navigation, and first and last detectors of
    every scan at every eighth frame, or finds it in a cache.
    """
    path = directory / (pathlib.PurePosixPath(url).stem + ".npz")
    if path.exists():
        return path
    with h5py.File(RemoteFile(url, session, block_size=2**20), "r") as f:
        n_scans = len(f["EV center time"])
        rows = np.sort(
            np.r_[
                np.arange(n_scans) * N_DETECTORS,
                np.arange(n_scans) * N_DETECTORS + N_DETECTORS - 1,
            ]
        )

        def grid(name: str) -> np.ndarray:
            values = f[GEO + name][:][rows][:, FRAMES].astype(np.float32)
            values[values <= -999] = np.nan
            return values.reshape(n_scans, 2, len(FRAMES))

        arrays = {
            "time": f["EV center time"][:],
            "position": f["orb_pos"][:],
            "velocity": f["orb_vel"][:],
            "latitude": grid("Geolocation Fields/Latitude"),
            "longitude": grid("Geolocation Fields/Longitude"),
            "height": grid("Data Fields/Height"),
        }
    # written whole, so that an interrupted download leaves no partial granule
    temporary = path.with_suffix(".tmp.npz")
    np.savez_compressed(temporary, **arrays)
    temporary.replace(path)
    return path


def load_day(platform: str, day: datetime, directory: pathlib.Path) -> dict:
    """Downloads and reduces the geolocation of a day, or loads it from a cache."""
    product = PRODUCTS[platform]
    path = directory / f"{product}_{day:%Y%m%d}.npz"
    if not path.exists():
        login_earthdata()
        session = earthaccess.get_requests_https_session()
        items = requests.get(
            "https://cmr.earthdata.nasa.gov/search/granules.umm_json",
            params={
                "short_name": product,
                "version": "7",
                "temporal": f"{day:%Y-%m-%d}T00:00:00Z,{day:%Y-%m-%d}T23:59:59Z",
                "page_size": 300,
            },
            timeout=120,
        ).json()["items"]
        urls = sorted(
            next(
                link["URL"]
                for link in item["umm"]["RelatedUrls"]
                if link["URL"].startswith("https://data.laads")
            )
            for item in items
        )
        granules = directory / f"{product}_{day:%Y%m%d}"
        granules.mkdir(parents=True, exist_ok=True)
        with concurrent.futures.ThreadPoolExecutor(6) as pool:
            paths = list(
                pool.map(lambda url: reduce_granule(url, session, granules), urls)
            )
        arrays: dict[str, list] = {}
        for granule in sorted(paths):
            with np.load(granule) as data:
                for key in data.files:
                    arrays.setdefault(key, []).append(data[key])
        np.savez_compressed(path, **{k: np.concatenate(v) for k, v in arrays.items()})
        print(f"{product}: {len(urls)} granules", flush=True)
    return dict(np.load(path))


class Reference(ScanLattice):
    """
    A day of MODIS scans, with what is derived from them: a lattice of the frames
    midway between the first and last detectors, in which the observed area is
    found (passes are found otherwise).
    """

    def __init__(self, data: dict[str, np.ndarray]):
        position = data["position"].astype(float)
        good = (
            (np.linalg.norm(position, axis=1) > 6e6)
            & (data["time"] > 0)
            & np.all(np.isfinite(data["latitude"]), axis=(1, 2))
            & np.all(np.isfinite(data["longitude"]), axis=(1, 2))
        )
        self.n_dropped = int(np.sum(~good))
        self.position = position[good]
        self.time = TAI93_EPOCH + pd.to_timedelta(data["time"][good], unit="s")
        self.lat = data["latitude"][good].astype(float)
        self.lon = data["longitude"][good].astype(float)
        self.height = np.nan_to_num(data["height"][good].astype(float))
        # midway between the first and last detectors, to which scan times refer
        self.center = (ecef(self.lon, self.lat).sum(axis=1)) / 2
        self.unit = normalize(up(self.lon, self.lat).sum(axis=1))
        self.seconds = (self.time - self.time[0]).total_seconds().to_numpy()
        period = np.diff(self.seconds)
        self.is_next_contiguous = period < 1.5 * SCAN_PERIOD
        self.gaps = [
            (self.time[i], self.time[i + 1]) for i in np.nonzero(period > 60)[0]
        ]
        self.scan_period = float(np.median(period))

    def observe_passes(self, points, radius: float = PASS_RADIUS) -> pd.DataFrame:
        """
        Finds the passes on which MODIS observed points, as an earlier version of
        `ValidateDriftMODIS` did: the nearest sampled pixel of the first detectors,
        excluding the outermost frames, within a distance (m). Gets their times, and
        those at the scan's center.
        """
        n_scans, n_frames = self.lat.shape[0], len(FRAMES)
        xyz = ecef(self.lon[:, 0], self.lat[:, 0], self.height[:, 0]).reshape(-1, 3)
        point_xyz = ecef(points.geometry.x.to_numpy(), points.geometry.y.to_numpy())
        rows = []
        tree = cKDTree(xyz)
        hits_of_points = tree.query_ball_point(point_xyz, radius, workers=-1)
        for p, hits in enumerate(hits_of_points):
            if not hits:
                continue
            hits = np.array(hits)
            hits = hits[np.argsort(self.seconds[hits // n_frames])]
            seconds = self.seconds[hits // n_frames]
            for group in np.split(hits, np.nonzero(np.diff(seconds) > 600)[0] + 1):
                nearest = group[
                    np.argmin(np.linalg.norm(xyz[group] - point_xyz[p], axis=-1))
                ]
                scan, column = np.divmod(nearest, n_frames)
                if column in (0, n_frames - 1):
                    continue
                before = int(min(scan, n_scans - 2))
                a, b = self.center[before, column], self.center[before + 1, column]
                fraction = np.dot(point_xyz[p] - a, b - a) / np.dot(b - a, b - a)
                center = self.seconds[before] + fraction * (
                    self.seconds[before + 1] - self.seconds[before]
                )
                offset = (FRAMES[column] - CENTER_FRAME) * FRAME_PERIOD
                rows.append(
                    {
                        "point_id": p,
                        "time": self.time[0]
                        + timedelta(seconds=float(center + offset)),
                        "center_time": self.time[0] + timedelta(seconds=float(center)),
                    }
                )
        return pd.DataFrame(rows).astype({"point_id": "int64"})

    def contiguous_scans(self) -> np.ndarray:
        """Gets the scans whose neighbors are one scan period before and after."""
        period = np.diff(self.seconds)
        regular = np.abs(period - self.scan_period) < 0.01
        return np.nonzero(regular[:-1] & regular[1:])[0] + 1

    def observe_area(self, orbit, grid):
        """
        Gets the cells compared over one orbit from noon of the day of the middle
        scan (as a day's granules can begin on the previous day), and which of them
        MODIS observed.
        """
        return self.observe_orbit(
            orbit,
            grid,
            ORBIT_MARGIN,
            begin=self.time[len(self.time) // 2].floor("D") + pd.Timedelta(hours=12),
            floor=True,
        )


def score_swath_width(reference: Reference, instrument) -> float:
    """Gets the median absolute difference (km) from the width through the frames."""
    scans = np.arange(0, len(reference.time), WIDTH_SCAN_STRIDE)
    center = reference.center[scans]
    observed = np.sum(np.linalg.norm(np.diff(center, axis=1), axis=-1), axis=1)
    altitude = TO_GEODETIC.transform(*reference.position[scans].T)[2]
    predicted = np.vectorize(instrument.get_swath_width)(altitude)
    print(
        f"swath width: observed {np.median(observed) / 1e3:.2f} km, "
        f"predicted {np.median(predicted) / 1e3:.2f} km",
        flush=True,
    )
    return float(np.median(np.abs(predicted - observed))) / 1e3


def measure_pixels(reference: Reference, satellite, day: datetime) -> np.ndarray:
    """
    Gets rows of seconds from the start of the day, frame, along-track pixel, terrain
    height (m), position difference (km), and the pixel's latitude and longitude, for
    the first and last detectors of a sample of scans, projected at the times of
    their frames (offset from the center times of the scans, whose seconds the rows
    give; see `PointedInstrument.get_pixel_time_offset`).
    """
    scans = np.arange(0, len(reference.time), PIXEL_SCAN_STRIDE)
    instrument = satellite.get_instrument(0)
    times = [t.floor("us").to_pydatetime() for t in reference.time[scans]]
    orbit = satellite.orbit.to_gp_orbit()
    seconds = (reference.time[scans] - pd.Timestamp(day)).total_seconds().to_numpy()
    rows = []
    for j, frame in enumerate(FRAMES):
        offset = timedelta(seconds=instrument.get_pixel_time_offset(int(frame)))
        frame_times = [time + offset for time in times]
        track = orbit.get_orbit_track(frame_times)
        # TAT-C numbers pixels from the right of the motion, as MODIS numbers frames,
        # and along track from the most forward, which is the last detector
        for row, pixel in ((0, N_DETECTORS - 1), (1, 0)):
            height = reference.height[scans, row, j]
            lat, lon = reference.lat[scans, row, j], reference.lon[scans, row, j]
            position = instrument.compute_projected_pixel_position(
                track, int(frame), pixel
            )
            predicted_lon = position.longitude.degrees
            predicted_lat = position.latitude.degrees
            # elevation is a single value, so pixels on terrain are projected singly
            for k in np.nonzero(height)[0]:
                position = instrument.compute_projected_pixel_position(
                    orbit.get_orbit_track(frame_times[k]),
                    int(frame),
                    pixel,
                    elevation=float(height[k]),
                )
                predicted_lon[k] = position.longitude.degrees
                predicted_lat[k] = position.latitude.degrees
            difference = np.linalg.norm(
                ecef(predicted_lon, predicted_lat) - ecef(lon, lat),
                axis=-1,
            )
            rows.append(
                np.stack(
                    [
                        seconds,
                        np.full(len(scans), frame),
                        np.full(len(scans), pixel),
                        height,
                        difference / 1e3,
                        lat,
                        lon,
                    ],
                    axis=-1,
                )
            )
    return np.concatenate(rows)


def measure_spacing(reference: Reference) -> tuple[pd.DatetimeIndex, np.ndarray]:
    """
    Measures the spacing of the first detectors of scans as `ValidateSampleSizes` does:
    across the scan, from half the distance between the frames on either side, and
    along track, the detector pitch or, if larger, the advance per detector. Gets the
    times, and rows of latitude, longitude, along-track and cross-track spacing (km).
    """
    scans = reference.contiguous_scans()[::SPACING_SCAN_STRIDE]
    xyz = ecef(reference.lon, reference.lat)
    first, last, following = xyz[scans, 0], xyz[scans, 1], xyz[scans + 1, 0]
    pitch = np.linalg.norm(last - first, axis=-1) / (N_DETECTORS - 1) / 1e3
    advance = np.linalg.norm(following - first, axis=-1) / N_DETECTORS / 1e3
    cross = np.full(pitch.shape, np.nan)
    cross[:, 1:-1] = (
        np.linalg.norm(first[:, 2:] - first[:, :-2], axis=-1)
        / (FRAMES[2:] - FRAMES[:-2])
        / 1e3
    )
    rows = np.stack(
        [
            reference.lat[scans, 0].ravel(),
            reference.lon[scans, 0].ravel(),
            np.fmax(pitch, advance).ravel(),
            cross.ravel(),
        ],
        axis=-1,
    )
    times = pd.DatetimeIndex(np.repeat(reference.time[scans], len(FRAMES)))
    keep = np.isfinite(rows[:, 3])
    return times[keep], rows[keep]


def validate_pixels(run, reference: Reference, orbit, tle) -> None:
    """
    Scores the sample size configuration, and writes its results if the run writes:
    as a transfer, on a platform on which the configuration was not tested.
    """
    entry, day = run.entry, run.day
    within, largest = score_published(
        compute_published_errors(entry, PIXELS, PUBLISHED_FOOTPRINTS)
    )
    print(
        f"published dimensions: {within:.1f}% within 3%, largest error {largest:.2f}%"
    )
    satellite = entry.to_satellite(orbit, configuration=PIXELS, platform=run.platform)
    pixels = measure_pixels(reference, satellite, day)
    median = summarize(pixels[:, 4])["median"]
    p95 = summarize(pixels[:, 4])["p95"]
    print(f"pixel position: median {median:.3f} km, 95th percentile {p95:.3f} km")
    for frame in (0, 680, 1353):
        chosen = pixels[:, 1] == min(FRAMES, key=lambda f: abs(f - frame))
        print(f"  frame {frame}: median {np.median(pixels[chosen, 4]):.2f} km")
    times, rows = measure_spacing(reference)
    names = ["MODIS"] * len(rows)
    along, cross = compute_spacing_ratios(satellite, names, times, rows)
    print(f"spacing, predicted / measured: {along:.4f} along, {cross:.4f} across")
    if not run.write:
        return
    fixture = fixture_metrics = None
    if not run.transfer:
        rng = np.random.default_rng(3)
        picks = rng.choice(len(rows), FIXTURE_SPACING, replace=False)
        fixture_along, fixture_cross = compute_spacing_ratios(
            satellite, ["MODIS"] * len(picks), times[picks], rows[picks]
        )
        reduced = pixels[rng.choice(len(pixels), FIXTURE_PIXELS, replace=False)]
        fixture = {
            "tle": np.array(tle),
            "day": np.array(day.isoformat()),
            "pixels": reduced,
            "spacing": rows[picks],
            "spacing_seconds": (times[picks] - pd.Timestamp(day))
            .total_seconds()
            .to_numpy(),
        }
        fixture_metrics = {
            "sample_size_within_3pct": within,
            "pixel_position_median": summarize(reduced[:, 4])["median"],
            "spacing_along_ratio_median": fixture_along,
            "spacing_cross_ratio_median": fixture_cross,
        }
    write_results(
        run,
        PIXELS,
        reference="Footprints published by NASA LAADS; MOD03 geolocation",
        metrics=[
            {"name": "sample_size_within_3pct", "value": within},
            {"name": "sample_size_largest_error", "value": largest},
            {"name": "pixel_position_median", "value": median},
            {"name": "pixel_position_p95", "value": p95},
            {"name": "spacing_along_ratio_median", "value": along},
            {"name": "spacing_cross_ratio_median", "value": cross},
        ],
        transfer_metrics={
            "pixel_position_median": median,
            "pixel_position_p95": p95,
            "spacing_along_ratio_median": along,
            "spacing_cross_ratio_median": cross,
        },
        fixture=fixture,
        fixture_path=FIXTURE_PATH,
        fixture_metrics=fixture_metrics,
    )


def validate_swath(run, reference: Reference, orbit, tle) -> None:
    """
    Scores the swath configuration, and writes its results if the run writes: as a
    transfer, on a platform on which the configuration was not tested.
    """
    entry, day = run.entry, run.day

    def satellite_for(time_step: float):
        return entry.to_satellite(
            orbit, configuration=SWATH, time_step=time_step, platform=run.platform
        )

    satellite = satellite_for(SCAN_PERIOD)
    points = generate_points_fibonacci_lattice(500e3)
    observed = reference.observe_passes(points)
    start = reference.time[0].floor("us").to_pydatetime() - timedelta(
        seconds=SCAN_PERIOD
    )
    end = reference.time[-1].floor("us").to_pydatetime() + timedelta(
        seconds=SCAN_PERIOD
    )
    predicted = predict_passes(points, satellite, 0, start, end, reference.gaps)
    results = match_passes(predicted, observed)
    at_center = match_passes(
        predicted, observed.drop(columns="time").rename(columns={"center_time": "time"})
    )
    print(
        "at scan centers, as in the earlier notebook: "
        f"median {at_center['epoch_median']:.3f} s, p95 {at_center['epoch_p95']:.3f} s",
        flush=True,
    )
    results["swath_width_median"] = score_swath_width(
        reference, satellite.instruments[0]
    )
    print(json.dumps(results), flush=True)
    grid = build_grid()
    first, last, compared, covered = reference.observe_area(orbit, grid)
    results["footprint_iou_median"] = score_swath_area(
        satellite_for, 0, first, last, TIME_STEPS, grid, compared, covered
    )
    print(json.dumps(results), flush=True)
    if not run.write:
        return
    fixture = fixture_metrics = None
    if not run.transfer:
        passes = pick_passes(points, observed, day, FIXTURE_PASSES)
        fixture = {
            "tle": np.array(tle),
            "day": np.array(day.isoformat()),
            "passes": passes,
        }
        fixture_metrics = recompute_passes(satellite, 0, day, passes)
    write_results(
        run,
        SWATH,
        reference="MOD03 geolocation",
        metrics=[{"name": name, "value": float(results[name])} for name in GATED],
        transfer_metrics={name: results[name] for name in GATED},
        fixture=fixture,
        fixture_path=FIXTURE_PATH,
        fixture_metrics=fixture_metrics,
    )


def fit(platform: str, day: datetime, directory: pathlib.Path) -> None:
    """
    Prints the interval between the samples of frames, scan angles, and along-track
    extent of the detectors, measured from the reduced granules of a day as
    `ValidateDriftMODIS` measured them, with each frame seen from the spacecraft at
    its time (moved from its reported position at the scan's time by its Earth-fixed
    velocity). The interval is that at which the detectors' mean pitch does not drift
    across the scan, as the products give only the time of a scan's center.
    """
    paths = sorted((directory / f"{PRODUCTS[platform]}_{day:%Y%m%d}").glob("*.npz"))
    samples: dict[str, list] = {}
    for path in paths[::6]:
        with np.load(path) as granule:
            if "velocity" not in granule.files:
                raise SystemExit(
                    f"{path} has no velocity: remove the day's reduced granules and "
                    "download them again"
                )
            position = granule["position"].astype(float)
            valid = np.all(np.isfinite(position), axis=1) & (
                np.linalg.norm(position, axis=1) > 6e6
            )
            for scan in np.nonzero(valid)[0][5::40]:
                for column in range(0, len(FRAMES), 4):
                    for key, value in (
                        ("seconds", float(granule["time"][scan])),
                        ("position", position[scan]),
                        ("velocity", granule["velocity"][scan].astype(float)),
                        ("frame", FRAMES[column]),
                        *(
                            (k, granule[k][scan, :, column].astype(float))
                            for k in ("latitude", "longitude", "height")
                        ),
                    ):
                        samples.setdefault(key, []).append(value)
    data = {key: np.array(value) for key, value in samples.items()}
    finite = np.all(np.isfinite(data["latitude"]), axis=1) & np.all(
        np.isfinite(data["longitude"]), axis=1
    )
    data = {key: value[finite] for key, value in data.items()}
    data["height"] = np.nan_to_num(data["height"])
    centered = data["frame"] - CENTER_FRAME

    def angles(interval: float, yaw: float = 0) -> tuple[np.ndarray, np.ndarray]:
        # the roll and pitch of the first and last detectors (inertial frame) in a
        # view yawed by an angle, from the spacecraft at the time of each frame
        offset = centered * interval
        track = Geocentric.from_time_and_frame_vectors(
            timescale.tai(1993, 1, 1, 0, 0, 27 + data["seconds"] + offset),
            itrs,
            Distance(m=(data["position"] + data["velocity"] * offset[:, None]).T),
            Velocity(km_per_s=data["velocity"].T / 1e3),
        )
        rolls, pitches = zip(
            *(
                compute_view_angles(
                    track,
                    wgs84.latlon(
                        data["latitude"][:, detector],
                        data["longitude"][:, detector],
                        data["height"][:, detector],
                    ),
                    velocity_frame=VelocityFrame.INERTIAL,
                    yaw_angle=yaw,
                )
                for detector in (0, 1)
            )
        )
        return np.array(rolls), np.array(pitches)

    def drift(interval: float, yaw: float = 0) -> float:
        # the slope (deg per frame) of the detectors' mean pitch across the scan
        _, pitch = angles(interval, yaw)
        return float(np.polyfit(centered, pitch.mean(axis=0), 1)[0])

    # the interval between frames from their spacing: the double-sided mirror turns
    # the view through 360 deg in a scan period
    roll, pitch = angles(0)
    interval = np.polyfit(centered, roll.mean(axis=0), 1)[0] * SCAN_PERIOD / 360
    # as a check, the interval and a yaw fitted together: the pitch of the frames
    # seen at their times changes with the interval as `rate`, and that of a yaw as
    # the sine of the scan angle
    _, timed = angles(interval)
    rate = (timed.mean(axis=0) - pitch.mean(axis=0)) / interval
    basis = np.stack(
        [rate, np.sin(np.radians(roll.mean(axis=0))), np.ones(len(rate))], axis=1
    )
    joint, *_ = np.linalg.lstsq(basis, pitch.mean(axis=0), rcond=None)
    # the yaw at which the pitch does not drift across the scan: two secant steps
    yaw, previous = 0.0, 0.1
    for _ in range(2):
        slope, earlier = drift(interval, yaw), drift(interval, previous)
        yaw, previous = yaw - slope * (yaw - previous) / (slope - earlier), yaw
    roll, pitch = angles(interval, yaw)
    nadir = np.abs(centered) < 50
    nadir_pitch = float(np.median(pitch.mean(axis=0)[nadir]))
    roll, extent = roll.mean(axis=0), pitch[1] - pitch[0]
    spacing, offset = np.polyfit(centered, roll, 1)
    residual = roll - (spacing * centered + offset)
    detectors = float(np.median(extent))
    print(
        f"{len(paths[::6])} of {len(paths)} granules, {len(roll)} samples; interval "
        f"between frames {interval * 1e6:.2f} us, from frame 0 on the right (fitted "
        f"alone, {timing_only(drift, interval) * 1e6:.2f} us; with a yaw, "
        f"{-joint[0] * 1e6:.2f} us); pixel_group_interval {-interval:.9f} (one frame "
        f"per group)"
    )
    print(
        f"yaw_angle {yaw:+.4f} deg (drift {drift(interval, yaw):+.2e} deg per frame); "
        f"mean pitch of the detectors near nadir {nadir_pitch:+.4f} deg"
    )
    print(
        f"scan angle = {spacing:.5f} deg x (frame - {CENTER_FRAME}) {offset:+.4f} deg, "
        f"residual 95th percentile {np.percentile(np.abs(residual), 95):.3f} deg"
    )
    print(
        f"scan angles {spacing * -CENTER_FRAME + offset:.2f} to "
        f"{spacing * CENTER_FRAME + offset:.2f} deg"
    )
    print(
        f"swath: field_of_regard {(N_FRAMES - 1) * round(spacing, 5):.3f} "
        f"({N_FRAMES - 1} frame spacings); pixels: cross_track_field_of_view "
        f"{N_FRAMES * round(spacing, 5):.3f}, roll_angle {offset:.4f}"
    )
    print(
        f"along-track extent of detectors 1 to 10: {detectors:.4f} deg; "
        f"along_track_field_of_view {round(detectors, 4) * N_DETECTORS / (N_DETECTORS - 1):.4f}"
    )


def timing_only(drift, interval: float) -> float:
    """Gets the interval at which the pitch does not drift, without a yaw."""
    at_zero, at_interval = drift(0), drift(interval)
    return interval * at_zero / (at_zero - at_interval)


def main() -> None:
    """Validates the entry on a day of data, or fits its angles."""
    run = parse_run(
        "modis",
        __doc__,
        add_arguments=lambda parser: parser.add_argument(
            "--download-only",
            action="store_true",
            help="download and reduce the day's data, without validating",
        ),
    )
    if run.fit:
        load_day(run.platform, run.day, run.directory)
        fit(run.platform, run.day, run.directory)
        return
    tle = run.element_set()
    orbit = GeneralPerturbationsOrbit.from_tle(tle)
    data = load_day(run.platform, run.day, run.directory)
    if run.download_only:
        return
    reference = Reference(data)
    print(
        f"{run.platform}, {run.day:%Y-%m-%d}: {tle[0][:32]}; "
        f"{len(reference.time)} scans, {reference.n_dropped} dropped, "
        f"{len(reference.gaps)} gaps over a minute, "
        f"median scan period {reference.scan_period:.4f} s",
        flush=True,
    )
    if PIXELS in run.configurations:
        validate_pixels(run, reference, orbit, tle)
    if SWATH in run.configurations:
        validate_swath(run, reference, orbit, tle)


if __name__ == "__main__":
    main()
