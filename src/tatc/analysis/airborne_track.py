"""
Methods to collect the observed footprints of instruments on aircraft along
their trajectories.

@author: Naeun Kim <hkim439@asu.edu>
@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import datetime, timedelta

import geopandas as gpd
import pandas as pd

from ..schemas import Aircraft
from ._tracks import (
    FootprintRequest,
    Mask,
    assemble_results,
    collect_tracks,
    compute_step_footprints,
    get_step_half_spans,
)
from ._frames import dissolve_frame
from ._platforms import AIRCRAFT


def collect_airborne_ground_track(
    aircraft: Aircraft | list[Aircraft],
    times: list[datetime] | None = None,
    instrument_index: int | None = 0,
    elevation: float | None = None,
    mask: Mask | None = None,
    platform_altaz: bool = False,
    solar_altaz: bool = False,
    time_step: timedelta | None = None,
) -> gpd.GeoDataFrame:
    """
    Collect the observed footprints of instruments on aircraft at times
    along their trajectories, projected to an elevation by computing the
    exact ray/WGS 84 ellipsoid intersection, as for a satellite's ground
    track (see `collect_ground_track`). The views of a `PointedInstrument`
    are rotated by the aircraft's attitude, if its trajectory gives one (see
    `tatc.schemas.Aircraft`). The footprint of a swept instrument (see
    `PointedInstrument.is_swept`, as for a cross-track scanner or a pushbroom
    imager) is the strip its cross-track line (or the ground the scanned arc
    of a conical instrument, see `ConicalInstrument.is_swept`) sweeps over the
    time step centered on each time, trimmed (to within 0.1 seconds) to the times that
    the trajectory contains (see `tatc.schemas.Trajectory.contains`): it does
    not extend before the first or after the last state, or into a gap longer
    than `max_gap`.

    The footprint is the geometric overlap of an instrument's field of view
    with the elevation (for example, the ground or a layer of a storm):
    whether the instrument detects anything there (its sensitivity, or
    attenuation along the beam) is not modeled.

    Args:
        aircraft (Aircraft | list[Aircraft]): The observing aircraft.
        times (list[datetime.datetime] | None): The times to sample, of
            which those that the trajectory of an aircraft does not contain
            (before its first or after its last state, or within a gap
            longer than its `max_gap`, see `tatc.schemas.Trajectory.contains`)
            are omitted for it. Defaults to the times of each aircraft's
            trajectory.
        instrument_index (int | None): The index of the observing instrument
            on each aircraft, or `None` for every instrument of each aircraft.
        elevation (float | None): The elevation (meters) above the WGS 84
            ellipsoid (as the aircraft's altitudes) at which to compute
            footprints, or `None` for the ellipsoid (zero). The ellipsoid
            is neither sea level nor the ground: for footprints on the
            ground, give its elevation above the ellipsoid (for example,
            from a DEM with `tatc.preprocess.sample_dem_elevation` and
            `above_ellipsoid=True`), or, over the ocean, the geoid height
            (see `tatc.utils.compute_geoid_height`). The width of a
            footprint scales with the aircraft's height above it.
        mask (shapely.geometry.Polygon | shapely.geometry.MultiPolygon | geopandas.GeoDataFrame | geopandas.GeoSeries | None):
            An optional mask to constrain results, in WGS84 (lon/lat)
            coordinates (to which a data frame or series of another
            coordinate reference system is converted), with its edges as
            drawn: a mask across the antimeridian has longitudes
            beyond 180 degrees or is split at it.
        platform_altaz (bool): `True` to include the altitude/azimuth angles
            of the aircraft seen from the footprint center (`platform_alt`
            and `platform_az`), as for a satellite.
        solar_altaz (bool): `True` to include the solar altitude/azimuth
            angles (`solar_alt` and `solar_az`) and the glint angle
            (`glint_angle`, see `tatc.utils.compute_glint_angle`) at the
            footprint center. The angles are `NaN` for an empty footprint
            (as of a level at or above the aircraft).
        time_step (datetime.timedelta | None): The time step that each time
            represents, over which a swept instrument's footprint sweeps, or
            `None` to take half the smaller gap to the neighboring times on
            either side of each time (so that a gap between times, as between
            flight legs, does not stretch the footprints beside it).

    Returns:
        geopandas.GeoDataFrame: The data frame of collected airborne track
            results, with columns `time`, `aircraft`, `instrument`,
            `valid_obs`, and `geometry` (and the angles requested): for a
            single aircraft and instrument (an integer `instrument_index`),
            sorted by time; otherwise, those of each aircraft and
            instrument, concatenated and sorted by time.
    """
    return collect_tracks(
        aircraft,
        AIRCRAFT,
        FootprintRequest.create(
            times,
            instrument_index,
            elevation,
            mask,
            platform_altaz,
            solar_altaz,
            time_step,
        ),
        _collect_aircraft,
    )


def _collect_aircraft(
    aircraft: Aircraft, instrument_index: int, request: FootprintRequest
) -> gpd.GeoDataFrame | None:
    """
    Collect an aircraft instrument's footprints (see
    `collect_airborne_ground_track`) or, if the request is of pixels, its
    pixels, or `None` if there are none.

    Args:
        aircraft (Aircraft): The aircraft.
        instrument_index (int): The index of the instrument.
        request (FootprintRequest): The request.

    Returns:
        geopandas.GeoDataFrame | None: the footprints or pixels
    """
    trajectory = aircraft.trajectory
    if request.times is None:
        times = list(trajectory.time)
    else:
        times = [
            time
            for time, inside in zip(request.times, trajectory.contains(request.times))
            if inside
        ]
    if len(times) == 0:
        return None
    instrument = aircraft.get_instrument(instrument_index)
    track = aircraft.get_track(times)
    elevation = request.get_elevation(aircraft)
    # the instrument observes at each time (which the trajectory contains), so
    # each footprint's validity is evaluated at its own time unless it is
    # swept beyond the trajectory
    geometries, represent = (
        (None, None)
        if request.pixels
        else compute_step_footprints(
            aircraft,
            instrument,
            times,
            get_step_half_spans(times, request.time_step),
            elevation,
            track,
        )
    )
    return assemble_results(
        aircraft,
        instrument,
        pd.to_datetime(times, utc=True),
        track,
        elevation,
        request,
        geometries,
        represent,
    )


def compute_airborne_ground_track(
    aircraft: Aircraft | list[Aircraft],
    times: list[datetime] | None = None,
    instrument_index: int | None = 0,
    elevation: float | None = None,
    mask: Mask | None = None,
    time_step: timedelta | None = None,
) -> gpd.GeoDataFrame:
    """
    Compute the aggregated (dissolved) coverage of instruments on aircraft:
    unlike `collect_airborne_ground_track` (one footprint per time), this
    dissolves the footprints of valid observations into a single geometry
    (for example, the area observed over a flight).

    Args:
        aircraft (Aircraft | list[Aircraft]): The observing aircraft.
        times (list[datetime.datetime] | None): The times to sample (see
            `collect_airborne_ground_track`). Defaults to the times of each
            aircraft's trajectory.
        instrument_index (int | None): The index of the observing instrument
            on each aircraft, or `None` for every instrument of each aircraft.
        elevation (float | None): The elevation (meters) above the WGS 84
            ellipsoid at which to compute footprints, or `None` for the
            ellipsoid (see `collect_airborne_ground_track`).
        mask (shapely.geometry.Polygon | shapely.geometry.MultiPolygon | geopandas.GeoDataFrame | geopandas.GeoSeries | None):
            An optional mask to constrain results, in WGS84 (lon/lat)
            coordinates (to which a data frame or series of another
            coordinate reference system is converted), with its edges as
            drawn: a mask across the antimeridian has longitudes
            beyond 180 degrees or is split at it.
        time_step (datetime.timedelta | None): The time step that each time
            represents (see `collect_airborne_ground_track`).

    Returns:
        geopandas.GeoDataFrame: One row with the observed area, in the column
        `geometry`, or none if no observation is valid.
    """
    return dissolve_frame(
        collect_airborne_ground_track(
            aircraft, times, instrument_index, elevation, mask, time_step=time_step
        )
    )
