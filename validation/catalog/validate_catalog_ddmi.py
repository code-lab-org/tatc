"""
Validates the DDMI catalog entry (the GNSS reflectometry receivers of CYGNSS) against
CYGNSS's Level 1 data (CYGNSS Level 1 Science Data Record, version 3.2, at PO.DAAC:
https://doi.org/10.5067/CYGNS-L1X32), read as subsets of variables from NASA
Earthdata's OPeNDAP server, using the exact values of the entry through public TAT-C
methods. The data record each reflection tracked every half second: its transmitter's
PRN, specular point, the direction of the specular point in the spacecraft's body,
the antenna's gain toward it, and the spacecraft's position and attitude.

* Each receiver's element sets are kept on a day if they are within `MAX_ERROR` km
  (median) of its recorded positions.
* The reflections recorded every `INTERVAL` seconds are matched with the entry's
  reflections of every GPS transmitter (with every reflection its thresholds allow) at
  the same time and PRN (`reflection_recall`), whose specular points are compared
  with the recorded ones (`specular_position_median`).
* On spacecraft at the cataloged attitude (a roll within `MAX_ROLL` degrees of zero;
  CYGNSS rolls some spacecraft by 10 or 16 degrees for days), the recorded
  reflections are matched with those the entry's receiver tracks with its channels
  (`reflection_tracked`). Reflections seen but not recorded are not errors, as the
  receiver chooses among them.

The antennas come from `--fit`, on a day of data: each antenna's gain recorded toward
the specular points it received, binned by the angle off nadir (1 degree) and azimuth
(2 degrees) of the body, to which a parabolic beam is fitted by least squares,
weighted by the count of each bin, over the bins within `FIT_RANGE` dB of the peak,
with the least binned gain as the beam's minimum gain. This needs only the recorded
directions and gains, not orbits. Running on days at least 30 days from the fit tests
it on data held out from the fit.

Needs a NASA Earthdata login (see `archives.login_earthdata`) and the `validation`
extra:

    python validation/catalog/validate_catalog_ddmi.py <data directory> 2026-11-12 --fit
    python validation/catalog/validate_catalog_ddmi.py <data directory> 2026-12-13 2026-12-14

Without a day, it takes those of the entry's record (or, with `--fit`, of the fit).
The subsets of each spacecraft and day (about 45 MB each) are kept in the data
directory. The element sets of the receivers and transmitters of each day are in the
files of `ELEMENT_FILES`. With `--write`, it writes the entry's validation record and
the reduced fixture from which unit tests recompute the results.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import importlib.util
import json
import re
from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from pyproj import Geod
from scipy.optimize import least_squares

from tatc.catalog import get_system
from tatc.schemas import GeneralPerturbationsOrbit, ReceiverAntenna, Satellite
from tatc.utils import read_element_sets
from tatc._core.ellipsoid import itrs_rotation
from tatc._core.time import to_time_from_offsets
from validation_io import REPOSITORY, parse_run
from validation_io.archives import get_with_retries, login_earthdata
from validation_io.records import write_results

CONFIGURATION = "reflections"
NOTEBOOK_ELEMENTS = REPOSITORY / "docs" / "validation" / "limb_and_space" / "elements"
# the notebook's script of CYGNSS's subsets, whose variables and readers this shares
_SPEC = importlib.util.spec_from_file_location(
    "build_cygnss_records",
    NOTEBOOK_ELEMENTS.parent / "cygnss" / "build_cygnss_records.py",
)
cygnss = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(cygnss)
# the files of element sets of each day's receivers and transmitters
ELEMENT_FILES = {
    day: [NOTEBOOK_ELEMENTS / f"{name}_2026-12-15.3le" for name in ("cygnss", "gps")]
    for day in ("2026-12-13", "2026-12-14")
}
# the antennas of the data (`ddm_ant`), by the names of the entry's antennas
ANTENNAS = {"starboard": 2, "port": 3}
# the seconds between the reflections compared
INTERVAL = 10
# the largest median distance (km) of a receiver's element set from its recorded
# positions on a day
MAX_ERROR = 20
# the largest roll (degrees) of a spacecraft at the cataloged attitude
MAX_ROLL = 1
# the range (dB) below the peak of the bins to which a beam is fitted
FIT_RANGE = 15
FIXTURE_SAMPLES = 60
# the times of spacecraft at the cataloged attitude whose recorded reflections the
# fixture holds, with every GPS transmitter, to test the reflections tracked
FIXTURE_TIMES = 40
N_JOBS = 8
GEOD = Geod(ellps="WGS84")


def download(day: datetime, directory) -> list:
    """
    Downloads the subsets of the granules of a day that are not in the directory
    (logging in to Earthdata only for those), and gets their paths.
    """
    # pylint: disable-next=import-outside-toplevel
    import earthaccess

    directory.mkdir(parents=True, exist_ok=True)
    paths = []
    session = None
    for name in cygnss.granules(f"{day:%Y-%m-%d}"):
        path = directory / (name + ".nc4")
        if not path.exists():
            if session is None:
                login_earthdata()
                session = earthaccess.get_requests_https_session()
            url = (
                "https://opendap.earthdata.nasa.gov/collections/"
                f"{cygnss.COLLECTION}/granules/{name}.dap.nc4?dap4.ce="
                + ";".join("/" + v for v in cygnss.VARIABLES)
            )
            path.write_bytes(get_with_retries(url, session=session).content)
            print(f"{name}: downloaded", flush=True)
        paths.append(path)
    return paths


def read(path, names) -> dict:
    """The variables of a subset, as arrays, with the seconds of the day of each sample."""
    return {**cygnss.read(path, names), "seconds": cygnss.seconds_of(path)}


def fit_antennas(paths) -> list[ReceiverAntenna]:
    """Fits a parabolic beam to each antenna's gains recorded on a day."""
    frames = []
    for path in paths:
        values = read(
            path, ["sp_theta_body", "sp_az_body", "sp_rx_gain", "ddm_ant", "prn_code"]
        )
        valid = (
            (values["prn_code"] > 0)
            & np.isfinite(values["sp_rx_gain"])
            & (values["sp_rx_gain"] > -50)
        )
        frames.append(
            pd.DataFrame(
                {
                    "antenna": values["ddm_ant"][valid].astype(int),
                    "off_nadir": np.clip(
                        np.floor(values["sp_theta_body"][valid]), 0, 89
                    )
                    + 0.5,
                    "azimuth": (np.floor(values["sp_az_body"][valid] / 2) * 2) % 360
                    + 1.0,
                    "gain": values["sp_rx_gain"][valid],
                }
            )
        )
    bins = (
        pd.concat(frames, ignore_index=True)
        .groupby(["antenna", "off_nadir", "azimuth"])
        .gain.agg(["median", "size"])
        .reset_index()
    )
    min_gain = round(float(bins["median"].min()), 1)
    antennas = []
    for name, code in ANTENNAS.items():
        table = bins[bins.antenna == code]
        keep = table[table["median"] > table["median"].max() - FIT_RANGE]
        weight = np.sqrt(keep["size"].to_numpy(float))
        side = 90 if name == "starboard" else 270

        def residual(x, keep=keep, weight=weight):
            beam = ReceiverAntenna(
                peak_gain=x[0],
                beamwidth=x[1],
                boresight_off_nadir=x[2],
                boresight_azimuth=x[3] % 360,
                min_gain=-60,
            )
            return weight * (
                beam.get_gain(keep.off_nadir.to_numpy(), keep.azimuth.to_numpy())
                - keep["median"].to_numpy()
            )

        fit = least_squares(
            residual,
            [15, 50, 25, side],
            bounds=([0, 5, 0, side - 60], [30, 150, 80, side + 60]),
        )
        rms = float(np.sqrt(np.sum(fit.fun**2) / np.sum(weight**2)))
        print(
            json.dumps(
                {
                    name: {
                        "bins": len(table),
                        "fitted_bins": len(keep),
                        "rms_db": round(rms, 2),
                        "recorded_peak_dbi": round(float(table["median"].max()), 2),
                    }
                }
            ),
            flush=True,
        )
        antennas.append(
            ReceiverAntenna(
                name=name,
                peak_gain=round(fit.x[0], 1),
                beamwidth=round(fit.x[1], 1),
                boresight_off_nadir=round(fit.x[2], 1),
                boresight_azimuth=round(fit.x[3] % 360, 1),
                min_gain=min_gain,
            )
        )
    return antennas


def orbit_error(satellite, values) -> float:
    """The median distance (km) of a satellite's orbit from the recorded positions."""
    k = np.arange(0, len(values["seconds"]), 1200)
    k = k[np.isfinite(values["seconds"][k]) & np.isfinite(values["sc_pos_x"][k])]
    day = values["day"]
    times = to_time_from_offsets(day, values["seconds"][k])
    position = np.einsum(
        "ijn,jn->in",
        itrs_rotation(times),
        np.asarray(satellite.orbit.get_orbit_track_at_time(times).position.m),
    )
    recorded = np.stack([values[f"sc_pos_{c}"][k] for c in "xyz"])
    return float(np.median(np.linalg.norm(position - recorded, axis=0)) / 1e3)


def compare(sounding, receiver, transmitters, day, recorded, tracked) -> pd.DataFrame:
    """
    The recorded reflections of a receiver on a day, with whether they were seen,
    the distance (km) of the seen specular points from the recorded, and (if
    `tracked`) whether they were tracked.
    """
    # pylint: disable=too-many-arguments,too-many-positional-arguments
    keys = ["second", "transmitter"]
    end = day + timedelta(days=1)
    step = timedelta(seconds=INTERVAL)
    seen = sounding.collect_observations(
        receiver, transmitters, day, end, time_step=step, tracked=False
    )
    seen["second"] = (
        (seen.time - pd.Timestamp(day)).dt.total_seconds().round().astype(int)
    )
    seen["longitude"], seen["latitude"] = seen.geometry.x, seen.geometry.y
    matched = recorded.merge(
        pd.DataFrame(seen[keys + ["longitude", "latitude"]]), on=keys, how="left"
    )
    matched["seen"] = matched.longitude.notna()
    matched["distance"] = np.nan
    found = matched.seen.to_numpy()
    matched.loc[found, "distance"] = (
        GEOD.inv(
            matched.longitude[found],
            matched.latitude[found],
            matched.true_longitude[found],
            matched.true_latitude[found],
        )[2]
        / 1e3
    )
    if tracked:
        kept = sounding.collect_observations(
            receiver, transmitters, day, end, time_step=step, tracked=True
        )
        kept["second"] = (
            (kept.time - pd.Timestamp(day)).dt.total_seconds().round().astype(int)
        )
        matched = matched.merge(
            pd.DataFrame(kept[keys]).assign(tracked=True), on=keys, how="left"
        )
        matched["tracked"] = matched.tracked.fillna(False).astype(bool)
    else:
        matched["tracked"] = np.nan
    return matched


def main() -> None:
    """Validates the entry on days of data, or fits its antennas."""
    # pylint: disable=too-many-locals,too-many-statements
    run = parse_run("ddmi", __doc__, many_days=True)
    sounding = run.entry.configurations[CONFIGURATION].sounding
    if run.fit:
        paths = [path for day in run.days for path in download(day, run.directory)]
        antennas = fit_antennas(paths)
        print(
            json.dumps(
                {
                    "antennas": [
                        antenna.model_dump(
                            include={
                                "name",
                                "peak_gain",
                                "beamwidth",
                                "boresight_off_nadir",
                                "boresight_azimuth",
                                "min_gain",
                            }
                        )
                        for antenna in antennas
                    ],
                    "spacecraft": sorted(
                        {cygnss.spacecraft_of(path) for path in paths}
                    ),
                }
            )
        )
        return

    system = get_system("cygnss")
    platforms = {int(s.name[-2:]): s for s in system.spacecraft}
    errors, lines = {}, {}
    jobs = []
    for day in run.days:
        key = f"{day:%Y-%m-%d}"
        if key not in ELEMENT_FILES:
            raise SystemExit(
                f"no element sets of {key}: add their files to ELEMENT_FILES"
            )
        element_sets = read_element_sets(*ELEMENT_FILES[key])
        gps = [
            Satellite(
                name=f"PRN {prn:02d}", orbit=GeneralPerturbationsOrbit.from_tle(tle)
            )
            for prn, tle in _gps_by_prn(ELEMENT_FILES[key][1], element_sets).items()
        ]
        for path in download(day, run.directory):
            model = cygnss.spacecraft_of(path)
            spacecraft = platforms[model]
            values = read(
                path,
                [
                    "sp_lat",
                    "sp_lon",
                    "prn_code",
                    "sc_roll",
                    "prn_fig_of_merit",
                    *(f"sc_pos_{c}" for c in "xyz"),
                ],
            )
            values["day"] = day
            tle = element_sets[spacecraft.norad_id]
            receiver = Satellite(
                name=spacecraft.id, orbit=GeneralPerturbationsOrbit.from_tle(tle)
            )
            error = orbit_error(receiver, values)
            roll = float(np.degrees(np.nanmedian(values["sc_roll"])))
            errors[f"{spacecraft.id} {key}"] = {
                "orbit_error_km": round(error, 2),
                "roll_deg": round(roll, 1),
            }
            if error > MAX_ERROR:
                continue
            index = cygnss.every(values["seconds"], INTERVAL)
            recorded = pd.DataFrame(
                [
                    {
                        "receiver": spacecraft.id,
                        "day": key,
                        "second": int(round(values["seconds"][i])),
                        "transmitter": f"PRN {int(values['prn_code'][i, slot]):02d}",
                        "figure_of_merit": values["prn_fig_of_merit"][i, slot],
                        "true_longitude": (values["sp_lon"][i, slot] + 180) % 360 - 180,
                        "true_latitude": values["sp_lat"][i, slot],
                    }
                    for i in index
                    for slot in range(values["prn_code"].shape[1])
                    if values["prn_code"][i, slot] > 0
                    and np.isfinite(values["sp_lat"][i, slot])
                ]
            )
            at_attitude = abs(roll) <= MAX_ROLL
            lines[spacecraft.id] = tle
            jobs.append((receiver, gps, day, recorded, at_attitude))
    print(json.dumps({"receivers": errors}), flush=True)
    results = Parallel(n_jobs=N_JOBS)(
        delayed(compare)(sounding, receiver, gps, day, recorded, at_attitude)
        for receiver, gps, day, recorded, at_attitude in jobs
    )
    compared = pd.concat(results, ignore_index=True)
    seen = compared[compared.seen]
    at_attitude = compared[compared.tracked.notna()]
    tracked = at_attitude.tracked.astype(bool)
    by_receiver = {
        f"{receiver} {day}": {
            "recorded": len(group),
            "recall": round(100 * group.seen.mean(), 2),
            "position_median_km": round(float(group.distance.median()), 2),
            "tracked": (
                round(100 * group.tracked.astype(float).mean(), 2)
                if group.tracked.notna().all()
                else None
            ),
        }
        for (receiver, day), group in compared.groupby(["receiver", "day"])
    }
    print(json.dumps({"by_receiver": by_receiver}), flush=True)
    metrics = {
        "reflection_recall": float(100 * compared.seen.mean()),
        "specular_position_median": float(seen.distance.median()),
        "specular_position_p95": float(np.percentile(seen.distance, 95)),
        "reflection_tracked": float(100 * tracked.mean()),
        "reflection_tracked_merit": float(
            100 * tracked[at_attitude.figure_of_merit > 0].mean()
        ),
        "recorded_reflections": float(len(compared)),
        "tracked_compared": float(len(at_attitude)),
    }
    print(json.dumps({CONFIGURATION: metrics}), flush=True)
    if not run.write:
        return

    # a sample of the seen reflections, whose specular points tests recompute, and
    # of the times of spacecraft at the cataloged attitude, whose recorded
    # reflections tests compare with those tracked of every GPS transmitter
    rng = np.random.default_rng(int(run.day.strftime("%Y%m%d")))
    sample = seen.iloc[np.sort(rng.choice(len(seen), FIXTURE_SAMPLES, replace=False))]
    times = at_attitude[["receiver", "day", "second"]].drop_duplicates()
    times = times.iloc[np.sort(rng.choice(len(times), FIXTURE_TIMES, replace=False))]
    recorded_at = at_attitude.merge(times, on=["receiver", "day", "second"])
    gps_lines = _gps_by_prn(
        ELEMENT_FILES[f"{run.day:%Y-%m-%d}"][1],
        read_element_sets(*ELEMENT_FILES[f"{run.day:%Y-%m-%d}"]),
    )
    every_lines = {
        **lines,
        **{f"PRN {prn:02d}": tle for prn, tle in gps_lines.items()},
    }
    used = sorted(
        set(sample.receiver)
        | set(times.receiver)
        | {f"PRN {prn:02d}" for prn in gps_lines}
    )
    fixture = {
        "satellites": np.array(used),
        "element_sets": np.array(["\n".join(every_lines[k]) for k in used]),
        "receiver": sample.receiver.to_numpy(str),
        "transmitter": sample.transmitter.to_numpy(str),
        # the days of the data (for the samples of Earth orientation), and of each row
        "day": np.array(f"{run.days[0]:%Y-%m-%d}"),
        "day_last": np.array(f"{run.days[-1]:%Y-%m-%d}"),
        "row_day": sample.day.to_numpy(str),
        "true_seconds": sample.second.to_numpy(float),
        "true_longitude": sample.true_longitude.to_numpy(float),
        "true_latitude": sample.true_latitude.to_numpy(float),
        # the recorded reflections (receivers, days, seconds, and transmitters) at
        # the times of spacecraft at the cataloged attitude
        "tracked_receiver": recorded_at.receiver.to_numpy(str),
        "tracked_day": recorded_at.day.to_numpy(str),
        "tracked_seconds": recorded_at.second.to_numpy(float),
        "tracked_transmitter": recorded_at.transmitter.to_numpy(str),
    }
    # the results on the fixture, computed as tests do
    satellites = {
        name: Satellite(
            name=name, orbit=GeneralPerturbationsOrbit.from_tle(every_lines[name])
        )
        for name in used
    }
    distances = []
    for row in sample.itertuples():
        time = datetime.fromisoformat(row.day).replace(tzinfo=timezone.utc) + timedelta(
            seconds=float(row.second)
        )
        found = sounding.collect_observations(
            satellites[row.receiver],
            satellites[row.transmitter],
            time,
            time + timedelta(seconds=1),
            time_step=timedelta(seconds=1),
            tracked=False,
        )
        point = found.geometry.iloc[0]
        distances.append(
            GEOD.inv(point.x, point.y, row.true_longitude, row.true_latitude)[2] / 1e3
        )
    gps = [satellites[name] for name in used if name.startswith("PRN ")]
    tracked_flags = []
    for (receiver, day, second), group in recorded_at.groupby(
        ["receiver", "day", "second"]
    ):
        time = datetime.fromisoformat(day).replace(tzinfo=timezone.utc) + timedelta(
            seconds=float(second)
        )
        found = sounding.collect_observations(
            satellites[receiver],
            gps,
            time,
            time + timedelta(seconds=1),
            time_step=timedelta(seconds=1),
        )
        tracked_flags.extend(group.transmitter.isin(found.transmitter))
    write_results(
        run,
        CONFIGURATION,
        reference="CYGNSS Level 1 Science Data Record, version 3.2 (PO.DAAC, OPeNDAP "
        "subsets): reflections tracked, specular points, spacecraft positions and "
        "attitudes",
        metrics=metrics,
        fixture=fixture,
        fixture_metrics={
            "specular_position_median": float(np.median(distances)),
            "reflection_tracked": float(100 * np.mean(tracked_flags)),
        },
    )


def _gps_by_prn(path, element_sets) -> dict[int, list[str]]:
    """The element sets of GPS satellites in a file, by their PRN (from their names)."""
    prns = {}
    with open(path, encoding="utf-8") as file:
        lines = [line.rstrip() for line in file if line.strip()]
    for i in range(len(lines) - 2):
        match = re.search(r"PRN (\d+)", lines[i])
        if match and lines[i + 1].startswith("1 "):
            prns[int(match.group(1))] = element_sets[int(lines[i + 1][2:7])]
    return prns


if __name__ == "__main__":
    np.seterr(invalid="ignore")
    main()
