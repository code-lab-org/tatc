"""
Methods to collect satellite orbit tracks.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import datetime
from enum import Enum

import geopandas as gpd
import numpy as np
import shapely
from shapely.geometry import MultiPolygon, Polygon
from skyfield.api import wgs84
from skyfield.framelib import itrs
from skyfield.functions import angle_between
from skyfield.timelib import Time

from ..constants import de421
from ..schemas import (
    AllInstruments,
    ConicalInstrument,
    Satellite,
)
from ..utils.observation import field_of_regard_to_swath_width
from .._core.time import (
    check_times,
    index_orbit_track,
    to_time,
)
from ._frames import (
    BOOL,
    FLOAT,
    OBJECT,
    STRING,
    TIME,
    build_empty_frame,
    combine_results,
)
from ._inputs import check_satellites, get_instrument_indices, is_single, is_sounder
from ._tracks import Mask, _get_mask_geometry


def _swath_width(
    instrument: AllInstruments, altitude: np.ndarray, elevation: float
) -> np.ndarray:
    """
    Gets an instrument's swath widths: from its field of regard or, for a
    conical instrument, from its cone angle and scan sector (`NaN` for a
    sounder, which has none).

    Args:
        instrument (AllInstruments): The observing instrument.
        altitude (numpy.ndarray): The satellite altitudes (meters).
        elevation (float): The elevation (meters) at which to project the swath.

    Returns:
        numpy.ndarray: The swath widths (meters).
    """
    if is_sounder(instrument):
        return np.full(len(altitude), np.nan)
    if isinstance(instrument, ConicalInstrument):
        return np.array([instrument.get_swath_width(h - elevation) for h in altitude])
    return np.asarray(
        field_of_regard_to_swath_width(altitude, instrument.field_of_regard, elevation),
        dtype=float,
    ).reshape(-1)


def _get_empty_orbit_track() -> gpd.GeoDataFrame:
    """
    Gets an empty data frame for orbit track results.

    Returns:
        geopandas.GeoDataFrame: Empty data frame.
    """
    return build_empty_frame(
        {
            "time": TIME,
            "satellite": STRING,
            "instrument": STRING,
            "swath_width": FLOAT,
            "valid_obs": BOOL,
            "geometry": OBJECT,
        }
    )


class OrbitCoordinate(str, Enum):
    """
    The coordinate systems of an orbit track (see `collect_orbit_track`).
    """

    WGS84 = "wgs84"
    ECEF = "ecef"
    ECI = "eci"


class OrbitOutput(str, Enum):
    """
    Whether an orbit track gives only positions or also velocities (see
    `collect_orbit_track`).
    """

    POSITION = "position"
    POSITION_VELOCITY = "velocity"


def collect_orbit_track(
    satellites: Satellite | list[Satellite],
    times: list[datetime],
    instrument_index: int | None = 0,
    elevation: float = 0,
    mask: Mask | None = None,
    coordinates: OrbitCoordinate = OrbitCoordinate.WGS84,
    orbit_output: OrbitOutput = OrbitOutput.POSITION,
    sat_sunlit: bool = False,
    solar_altaz: bool = False,
    solar_beta: bool = False,
) -> gpd.GeoDataFrame:
    """
    Collect the satellites' own positions (and, optionally, velocities) at
    each requested time, in a specified coordinate frame. Note this reports
    the satellite's location, not the zero-elevation ground point beneath it;
    use `collect_ground_track` for footprint/ground-projected results.

    Args:
        satellites (Satellite | list[Satellite]): The observing satellite(s).
        times (typing.List[datetime.datetime]): The list of times to sample.
        instrument_index (int | None): The index of the observing instrument
                in each satellite, or `None` for every instrument of each
                satellite.
        elevation (float): The elevation (meters) above the WGS 84 datum for
                which to project the instrument's field of regard into a
                swath width (`swath_width` output column). Does not affect
                the reported position itself, which is always the satellite's
                true altitude.
        mask (shapely.geometry.Polygon | shapely.geometry.MultiPolygon | geopandas.GeoDataFrame | geopandas.GeoSeries | None):
                An optional mask, in WGS84 (lon/lat) coordinates (to which a
                data frame or series of another coordinate reference system
                is converted), to constrain results to points whose
                sub-satellite longitude/latitude falls within the mask, with
                its edges as drawn: a mask across the antimeridian has
                longitudes beyond 180 degrees or is split at it. This
                filter is applied consistently regardless of the requested
                output `coordinates`.
        coordinates (OrbitCoordinate): The coordinate system of orbit track
                points: `wgs84` (geodetic longitude/latitude/altitude, output
                CRS `EPSG:4326`), `ecef` (Earth-fixed Cartesian meters, output
                CRS `EPSG:4978`), or `eci` (inertial GCRS Cartesian meters,
                no fixed CRS since the frame is time-varying).
        orbit_output (OrbitOutput): `position` for position only, or
                `velocity` to also include a `velocity` column. Velocity is
                expressed in the same frame as `coordinates`, except `wgs84`
                velocity is given as local East/North/Up components (m/s)
                rather than a rate of change of longitude/latitude/altitude.
        sat_sunlit (bool): `True` to include whether the satellite is sunlit.
        solar_altaz (bool): `True` to include the solar altitude/azimuth
                angles as seen from the satellite's own position.
        solar_beta (bool): `True` to include solar beta angles.

    Returns:
        geopandas.GeoDataFrame: A row for each time (of each satellite and
        instrument), with columns:

        - `time`: the time of the position (UTC)
        - `satellite` and `instrument`: their names
        - `swath_width`: the width of the instrument's field of regard on the
          ground (meters)
        - `valid_obs`: whether the instrument can observe then, by its
          requirements
        - `geometry`: the satellite's position (a point), in `coordinates`
        - `velocity` (with `orbit_output` of `velocity`): its velocity (a
          point of its components, meters per second)
        - `sat_sunlit` (with `sat_sunlit`): whether the satellite is sunlit
        - `solar_alt` and `solar_az` (with `solar_altaz`): the elevation angle
          and azimuth (degrees) of the Sun seen from the satellite
        - `solar_beta` (with `solar_beta`): the angle (degrees) of the Sun
          from the orbit plane

        In the order of `times` for a single satellite and instrument (an
        integer `instrument_index`); otherwise, those of every satellite and
        instrument together, sorted by time.

    Example:
        The positions of a satellite each minute for ten minutes, and whether
        it is sunlit (see the example of `collect_observations` for the other
        inputs)::

            from tatc.analysis import collect_orbit_track

            times = [start + timedelta(minutes=i) for i in range(10)]
            track = collect_orbit_track(satellite, times, sat_sunlit=True)
    """
    single = is_single(satellites, instrument_index=instrument_index)
    satellites = check_satellites(satellites)
    check_times(times)
    if len(times) == 0:
        return _get_empty_orbit_track()
    # the times, shared by every satellite (with their Earth orientation)
    t = to_time(times)
    region = None if mask is None else _get_mask_geometry(mask)
    tracks = [
        _collect_orbit_track(
            satellite,
            t,
            index,
            elevation,
            region,
            coordinates,
            orbit_output,
            sat_sunlit,
            solar_altaz,
            solar_beta,
        )
        for satellite in satellites
        for index in get_instrument_indices(satellite, instrument_index, sounders=True)
    ]
    return combine_results(tracks, single, "time", _get_empty_orbit_track)


def _collect_orbit_track(
    satellite: Satellite,
    t: Time,
    instrument_index: int,
    elevation: float,
    mask: Polygon | MultiPolygon | None,
    coordinates: OrbitCoordinate,
    orbit_output: OrbitOutput,
    sat_sunlit: bool,
    solar_altaz: bool,
    solar_beta: bool,
) -> gpd.GeoDataFrame:
    """
    Collect a satellite's own position at Skyfield times (see
    `collect_orbit_track`).
    """
    # select the observing instrument
    instrument = satellite.get_instrument(instrument_index)
    # propagate orbit
    orbit_track = satellite.get_track(t)
    # geodetic (WGS84) position of the satellite itself (not the zero-elevation
    # subpoint below it -- elevation here is the satellite's own altitude)
    sat_pos = wgs84.geographic_position_of(orbit_track)
    if mask is not None:
        # trim orbit track to provided mask; the mask is in WGS84 (lon/lat)
        # coordinates regardless of the requested output
        # `coordinates`, so this filter applies consistently to all of them
        longitude = np.atleast_1d(sat_pos.longitude.degrees)
        latitude = np.atleast_1d(sat_pos.latitude.degrees)
        inside = np.flatnonzero(shapely.contains_xy(mask, longitude, latitude))
        if len(inside) == 0:
            return _get_empty_orbit_track()
        # keep the Earth orientation quantities cached on the times
        orbit_track = index_orbit_track(orbit_track, inside)
        # recompute sat_pos
        sat_pos = wgs84.geographic_position_of(orbit_track)
    altitude = np.atleast_1d(sat_pos.elevation.m)
    # create shapely points in proper coordinate system
    if coordinates == OrbitCoordinate.WGS84:
        points = shapely.points(
            np.column_stack(
                [
                    np.atleast_1d(sat_pos.longitude.degrees),
                    np.atleast_1d(sat_pos.latitude.degrees),
                    altitude,
                ]
            )
        )
    elif coordinates == OrbitCoordinate.ECEF:
        points = shapely.points(np.reshape(sat_pos.itrs_xyz.m, (3, -1)).T)
    else:
        points = shapely.points(np.reshape(orbit_track.xyz.m, (3, -1)).T)
    # determine observation validity (a sounder, which views no targets and
    # does not use the attitude, is always valid)
    valid_obs = (
        np.ones(len(altitude), dtype=bool)
        if is_sounder(instrument)
        else instrument.is_valid_observation(orbit_track)
    )
    columns = {
        "time": list(np.atleast_1d(orbit_track.t.utc_datetime())),  # type: ignore
        "satellite": satellite.name,
        "instrument": instrument.name,
        "swath_width": _swath_width(instrument, altitude, elevation),
        "valid_obs": valid_obs,
        "geometry": points,
    }
    # create velocity points if needed
    if orbit_output != OrbitOutput.POSITION:
        # compute satellite velocity
        if coordinates == OrbitCoordinate.ECI:
            velocity = np.reshape(orbit_track.velocity.m_per_s, (3, -1))
        elif coordinates == OrbitCoordinate.ECEF:
            velocity = np.reshape(
                orbit_track.frame_xyz_and_velocity(itrs)[1].m_per_s, (3, -1)
            )
        else:
            # rotate ECEF velocity into local East/North/Up components at the
            # satellite's geodetic longitude/latitude
            ecef_velocity = np.reshape(
                orbit_track.frame_xyz_and_velocity(itrs)[1].m_per_s, (3, -1)
            )
            lon = np.radians(np.atleast_1d(sat_pos.longitude.degrees))
            lat = np.radians(np.atleast_1d(sat_pos.latitude.degrees))
            east = -np.sin(lon) * ecef_velocity[0] + np.cos(lon) * ecef_velocity[1]
            north = (
                -np.sin(lat) * np.cos(lon) * ecef_velocity[0]
                - np.sin(lat) * np.sin(lon) * ecef_velocity[1]
                + np.cos(lat) * ecef_velocity[2]
            )
            up = (
                np.cos(lat) * np.cos(lon) * ecef_velocity[0]
                + np.cos(lat) * np.sin(lon) * ecef_velocity[1]
                + np.sin(lat) * ecef_velocity[2]
            )
            velocity = np.array([east, north, up])
        columns["velocity"] = shapely.points(velocity.T)

    # tag the CRS to match the requested output coordinates: WGS84 is
    # geographic degrees, ECEF is geocentric meters, and ECI (GCRS) is an
    # inertial, time-varying frame with no fixed EPSG code
    track_crs = (
        "EPSG:4326"
        if coordinates == OrbitCoordinate.WGS84
        else "EPSG:4978" if coordinates == OrbitCoordinate.ECEF else None
    )
    track = gpd.GeoDataFrame(columns, crs=track_crs)
    if sat_sunlit:
        # append sat_sunlit column
        track["sat_sunlit"] = orbit_track.is_sunlit(de421)
    if solar_altaz:
        # append solar altitude/azimuth columns
        solar_altaz_data = (
            (de421["earth"] + sat_pos)
            .at(orbit_track.t)
            .observe(de421["sun"])
            .apparent()
            .altaz()
        )
        track["solar_alt"] = solar_altaz_data[0].degrees
        track["solar_az"] = solar_altaz_data[1].degrees
    if solar_beta:
        # append solar beta column
        # based on https://github.com/skyfielders/python-skyfield/issues/1054
        plane_normal = np.cross(
            np.array(orbit_track.position.m),
            np.array(orbit_track.velocity.m_per_s),
            axis=0,
        )
        sun = de421["earth"].at(orbit_track.t).observe(de421["sun"]).position.m  # type: ignore
        beta = np.pi / 2 - angle_between(plane_normal, sun)
        track["solar_beta"] = np.degrees(beta)
    # note: no further mask-based clip is needed here -- points outside the
    # (WGS84-only) mask were already dropped above, before points were
    # projected into the requested `coordinates` frame
    return track
