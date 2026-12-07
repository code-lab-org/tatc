"""
Validates the IASI-NG catalog entry against Metop-SG A1's IASI-NG Level 1c product (in
BUFR, EO:EUM:DAT:0892, of the EUMETSAT Data Store), using the exact values of the
entry through public TAT-C methods (see `scanner.py` for the scoring). Each scan holds
14 fields of regard, every field of regard at its own time, 0.819 s apart, in scans
every 15.56 s, each an array of four by four pixels. The swath is compared at the
centers of the fields of regard; the pixel configuration models the 16 pixels of each
field of regard (as pixel groups, in the angles of the scan), sampled at the time of
their field of regard, and each is compared with the product's pixel.

The product does not record the satellite's position, so positions come from the
element set nearest each day, at the times of the scans. The entry's scan angles are
fitted on one day (run with `--fit`), with the interval between the samples of fields of
regard that of the product's times, and the spacing and rotation of the pixels of a
field of regard measured in the angles of the scan from the satellite at its time
(see `scanner.fit_pixel_groups`); running on a day at least 30 days from it tests the
fitted angles on data held out from the fit. As a day of the product is about 40
GB, a run reads the first `HOURS` hours of a day.

Needs the `validation` extra and a login to the EUMETSAT Data Store
(`eumdac auth --interactive`). The swath's angles were fitted on 2026-10-19 and the
pixel configuration's on 2026-11-18, and both tested on 2026-12-05:

    python validation/catalog/validate_catalog_iasi_ng.py <data directory> 2026-11-18 --fit
    python validation/catalog/validate_catalog_iasi_ng.py <data directory> 2026-12-05

It also validates the entry's sample size configuration (`fields_of_regard`),
following `ValidateSampleSizes`: the projected pixels are compared with the product's
pixels, and their mean spacing with that measured from the centers of the fields of
regard (see `scanner.measure_group_spacing`). The only published
pixel, at nadir in the IASI-NG Science Plan, is compared without the gate.

Without a day, it takes that of the entry's record (or, with `--fit`, of the fit). The
element sets are those of the files in `elements/` (or of a file given with
`--elements`). With `--write`, it writes the entry's validation record and the reduced
fixture from which unit tests recompute the results.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import pathlib
from datetime import datetime, timedelta

import numpy as np
from skyfield.framelib import itrs

import pandas as pd

from tatc.constants import timescale
from tatc.schemas import GeneralPerturbationsOrbit
import scanner
from validation_io import (
    FIXTURES,
    TO_GEODETIC,
    download_eumetsat,
    ecef,
    parse_run,
)

COLLECTION = "EO:EUM:DAT:0892"
FIELDS_OF_REGARD, PIXELS = 14, 16
# the product's fields of regard, in the order of their times, each four by four pixels
LAYOUT = scanner.PixelGroups(FIELDS_OF_REGARD, PIXELS, 4, 4, from_left=True)
SCAN_PERIOD = 15.561
# the published width (deg) of a pixel, 12 km at nadir from 835 km
PIXEL_WIDTH = 0.8234
# the hours read from the start of a day, about two orbits
HOURS = 3.5
# the published pixel at nadir: instrument, altitude (km), inclination (deg), scan
# angle (deg), and sizes along and across track (km), from Table 2.1 of the IASI-NG
# Science Plan (which states no altitude), compared without the gate, as the pixel
# width comes from it
PUBLISHED_FOOTPRINTS = (("IASI-NG", 835, 98.7, 0, 12, 12),)
SETUP = scanner.Setup(
    swath="swath",
    beams="fields_of_regard",
    size_instrument="IASI-NG",
    published_footprints=PUBLISHED_FOOTPRINTS,
    fixture_path=FIXTURES / "iasi_ng.npz",
    reference="IASI-NG Level 1c (EO:EUM:DAT:0892, BUFR), centers of the fields of "
    f"regard, first {HOURS} hours of the day",
    published_reference="Nadir pixel of the IASI-NG Science Plan (not gated); "
    "pixel positions of the IASI-NG Level 1c (EO:EUM:DAT:0892, BUFR), first "
    f"{HOURS} hours of the day",
    time_steps=(SCAN_PERIOD, 32, 128),
    pass_radius=150,
    point_spacing=500e3,
    # a few hours of scans of 14 fields of regard of 16 pixels
    pixel_stride=10,
    spacing_stride=20,
    gate_published=False,
)


def read_scans(path: pathlib.Path, day: datetime) -> list[tuple]:
    """
    Reads the scans of a file (one in each message): the times of each scan's fields
    of regard (seconds from the start of a day), the latitudes and longitudes of the
    centers of their pixels, and those of their pixels (by field of regard and pixel,
    in the product's order).
    """
    # imported here, as only the scripts of products in BUFR need it
    import eccodes  # pylint: disable=import-outside-toplevel

    scans = []
    with open(path, "rb") as f:
        while (message := eccodes.codes_bufr_new_from_file(f)) is not None:
            try:
                eccodes.codes_set(message, "unpack", 1)
                fov = eccodes.codes_get_array(message, "fieldOfViewNumber")
                if len(fov) != FIELDS_OF_REGARD * PIXELS:
                    continue
                order = np.argsort(fov)
                date = [
                    int(eccodes.codes_get_array(message, key)[0])
                    for key in ("year", "month", "day", "hour", "minute")
                ]
                base = (datetime(*date, tzinfo=day.tzinfo) - day).total_seconds()
                seconds = eccodes.codes_get_array(message, "second")[order]
                # the message gives one minute, so seconds that pass a minute
                # start again from 0
                seconds = seconds + 60 * np.cumsum(np.r_[0, np.diff(seconds) < 0])
                latitude = eccodes.codes_get_array(message, "latitude")[order]
                longitude = eccodes.codes_get_array(message, "longitude")[order]
                # the center of each field of regard's pixels, on the ellipsoid
                center = (
                    ecef(longitude, latitude)
                    .reshape(FIELDS_OF_REGARD, PIXELS, 3)
                    .mean(axis=1)
                )
                lon, lat, _ = TO_GEODETIC.transform(*center.T)
                scans.append(
                    (
                        base + seconds.reshape(FIELDS_OF_REGARD, PIXELS)[:, 0],
                        np.asarray(lat),
                        np.asarray(lon),
                        latitude.reshape(FIELDS_OF_REGARD, PIXELS),
                        longitude.reshape(FIELDS_OF_REGARD, PIXELS),
                    )
                )
            finally:
                eccodes.codes_release(message)
    return scans


def load_day(run, day: datetime, orbit) -> dict:
    """
    Downloads and reads the scans of the first hours of a day, with the satellite's
    geodetic position at the times of their middles from the orbit, or loads them
    from a cache (unless it lacks the positions of the pixels).
    """
    path = run.directory / f"iasi_ng_{day:%Y%m%d}.npz"
    if path.exists():
        data = dict(np.load(path))
        if "pixel_lat" in data:
            return data
    files = download_eumetsat(
        COLLECTION,
        day,
        day + timedelta(hours=HOURS),
        run.directory / f"iasing_{day:%Y%m%d}",
        match="SGA1-IAS-1C-RAD",
        entry=".bin",
    )
    scans = {}
    for file in files:
        for scan in read_scans(file, day):
            if 0 <= scan[0][0] < HOURS * 3600:
                scans[round(scan[0][0], 3)] = scan
    keys = sorted(scans)
    beam_time = np.array([scans[k][0] for k in keys])
    middle = beam_time.mean(axis=1)
    times = timescale.from_datetimes(
        [day + timedelta(seconds=float(s)) for s in middle]
    )
    position = orbit.to_gp_orbit().get_orbit_track_at_time(times).frame_xyz(itrs).m
    lon, lat, alt = TO_GEODETIC.transform(*position)
    data = {
        "time": middle,
        "beam_time": beam_time,
        "lat": np.array([scans[k][1] for k in keys]),
        "lon": np.array([scans[k][2] for k in keys]),
        "pixel_lat": np.array([scans[k][3] for k in keys], dtype=np.float32),
        "pixel_lon": np.array([scans[k][4] for k in keys], dtype=np.float32),
        "sc_lat": np.asarray(lat),
        "sc_lon": np.asarray(lon),
        "sc_alt": np.asarray(alt),
    }
    np.savez_compressed(path, granules=len(files), **data)
    print(f"{len(files)} files, {len(keys)} scans", flush=True)
    return data


class Reference(scanner.Reference):
    """
    A day of IASI-NG scans, whose beams are the fields of regard (at their times), with
    the positions of their pixels.
    """

    def measure_pixels(self, satellite, index: int, setup, _frame) -> np.ndarray:
        """
        Gets rows of seconds from the start of the day, cross-track pixel index,
        position difference (km) from the product's pixel, that pixel's latitude and
        longitude, and the along-track pixel index, for the pixels of a sample of
        scans, projected at the times of their fields of regard (offset from the
        middle times of the scans, whose seconds the rows give; see
        `scanner.measure_group_pixels`).
        """
        scans = np.arange(0, len(self.time), setup.pixel_stride)
        return scanner.measure_group_pixels(
            satellite.get_instrument(index),
            satellite.orbit.to_gp_orbit(),
            [t.floor("us").to_pydatetime() for t in self.time[scans]],
            self.seconds[scans],
            self.pixel_lat[scans],
            self.pixel_lon[scans],
            LAYOUT,
        )

    def measure_spacing(self, setup):
        """
        Measures the mean spacing of the pixels (see `scanner.measure_group_spacing`),
        closer within a field of regard than between fields of regard, from the
        centers of the fields of regard at their times.
        """
        times = pd.Timestamp(self.day).tz_convert(None).to_datetime64() + (
            self.beam_seconds * 1e9
        ).astype("timedelta64[ns]")
        return scanner.measure_group_spacing(
            self.lat,
            self.lon,
            times,
            self.contiguous_scans()[:: setup.spacing_stride],
            LAYOUT.cross,
            LAYOUT.lines,
        )


def fit_pixels(reference: Reference) -> None:
    """
    Measures the values of the pixel configuration (see `scanner.fit_pixel_groups`),
    from the satellite's position at the middle of each scan, with the product's
    interval between the samples of fields of regard.
    """
    scans = reference.contiguous_scans()
    interval = float(np.median(np.diff(reference.beam_seconds, axis=1)))
    scanner.fit_pixel_groups(
        ecef(reference.pixel_lon[scans], reference.pixel_lat[scans]),
        reference.position[scans],
        reference.velocity("earth_fixed")[scans],
        LAYOUT,
        PIXEL_WIDTH,
        interval,
    )


def main() -> None:
    """Validates the entry on a day of data, or fits its angles."""
    run = parse_run("iasi_ng", __doc__)
    tle = run.element_set()
    print(f"element set: {tle[0][:32]}", flush=True)
    orbit = GeneralPerturbationsOrbit.from_tle(tle)
    reference = Reference(run.day, load_day(run, run.day, orbit), SCAN_PERIOD)
    print(
        f"{run.day:%Y-%m-%d}: {len(reference.time)} scans, "
        f"{len(reference.gaps)} gaps over a minute",
        flush=True,
    )
    if run.fit:
        for frame in ("earth_fixed", "inertial"):
            scanner.fit(reference, frame)
        fit_pixels(reference)
        return
    if SETUP.beams in run.configurations:
        scanner.validate_beams(SETUP, run, reference, orbit, tle)
    if SETUP.swath in run.configurations:
        scanner.validate_swath(SETUP, run, reference, orbit, tle)


if __name__ == "__main__":
    main()
