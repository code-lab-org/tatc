"""
Throughput of broadband constellations: the satellites that points see, the
demand of each satellite from the population it serves (shared among the
satellites in view, by steerable or fixed beams), the rates of its links to
ground stations, the choice of stations that cover the satellites with
demand, the inter-satellite links of a Walker constellation, and the total
throughput that the links and the stations' antennas carry at each time (a
maximum flow over the network). A coarse model for concept studies, on a
spherical Earth of the mean radius and a grid of time. Its network
throughputs are relaxations (antennas share their capacity rather than
being assigned, and links have no outages beyond the attenuations given),
but its demand is shared equally among the satellites in view and capped
at each, without moving the excess to satellites with spare capacity.
Attenuations of the
atmosphere come from elsewhere (such as ITU-R P.618 by ITU-Rpy), tabulated
at stations by elevation angle and percentage of time exceeded
(`AttenuationTable`), at an availability or sampled as weather correlated in
time and among nearby stations (`sample_exceedances`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import warnings
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from datetime import datetime

import numpy as np
import numpy.typing as npt
from skyfield.framelib import itrs
from skyfield.timelib import Time

from ..constants import EARTH_MEAN_RADIUS
from ..schemas.communication import Receiver, Transmitter
from ..schemas.space import Satellite, WalkerConstellation
from ..utils.link_budget import compute_link_rate
from ..utils.observation import compute_earth_central_angle
from ..utils.time import _to_time


def compute_earth_fixed_positions(
    satellites: Sequence[Satellite],
    times: Sequence[datetime] | Time,
    velocities: bool = False,
) -> npt.NDArray | tuple[npt.NDArray, npt.NDArray]:
    """
    Computes the positions of satellites at times in the Earth-fixed frame
    (ITRS), as arrays for the other functions of this module.

    Args:
        satellites (Sequence[Satellite]): The satellites.
        times (Sequence[datetime] | skyfield.timelib.Time): The times.
        velocities (bool): Whether to also return the velocities.

    Returns:
        numpy.typing.NDArray | tuple[numpy.typing.NDArray, numpy.typing.NDArray]:
            The positions (meters), of shape (times, satellites, 3), and the
            velocities (meters per second, in the Earth-fixed frame), if asked.
    """
    t = _to_time(list(times) if not isinstance(times, Time) else times)
    positions, rates = [], []
    for satellite in satellites:
        track = satellite.orbit.to_gp_orbit().get_orbit_track_at_time(t)
        if velocities:
            position, velocity = track.frame_xyz_and_velocity(itrs)
            positions.append(np.asarray(position.m).reshape(3, -1).T)
            rates.append(np.asarray(velocity.m_per_s).reshape(3, -1).T)
        else:
            positions.append(np.asarray(track.frame_xyz(itrs).m).reshape(3, -1).T)
    shape = (np.size(t.tt), len(satellites), 3)
    stacked = np.stack(positions, 1) if positions else np.zeros(shape)
    if velocities:
        return stacked, np.stack(rates, 1) if rates else np.zeros(shape)
    return stacked


def _unit_vectors(
    latitudes: npt.ArrayLike, longitudes: npt.ArrayLike
) -> npt.NDArray[np.float64]:
    """Unit vectors (Earth-fixed) of geocentric latitudes and longitudes (degrees)."""
    lat = np.radians(np.asarray(latitudes, dtype=float))
    lon = np.radians(np.asarray(longitudes, dtype=float))
    return np.stack(
        [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], -1
    )


def _check_positions(positions: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """Positions of shape (times, satellites, 3)."""
    positions = np.asarray(positions, dtype=float)
    if positions.ndim != 3 or positions.shape[-1] != 3:
        raise ValueError("positions must have shape (times, satellites, 3)")
    return positions


def _coverage_angles(positions: npt.NDArray, min_elevation_angle: float) -> tuple:
    """Unit vectors and Earth central angles (radians) of the coverage of positions."""
    radius = np.linalg.norm(positions, axis=-1)
    angle = np.radians(
        compute_earth_central_angle(radius - EARTH_MEAN_RADIUS, min_elevation_angle)
    )
    return positions / radius[..., None], np.asarray(angle)


def count_satellites_in_view(
    positions: npt.ArrayLike,
    latitudes: npt.ArrayLike,
    longitudes: npt.ArrayLike,
    min_elevation_angle: float,
) -> npt.NDArray[np.int64]:
    """
    Counts the satellites that each point sees above a minimum elevation
    angle at each time: those within the Earth central angle of their
    coverage (see `compute_earth_central_angle`), on a spherical Earth.

    Args:
        positions (numpy.typing.ArrayLike): The Earth-fixed positions (meters)
            of the satellites, of shape (times, satellites, 3) (see
            `compute_earth_fixed_positions`).
        latitudes (numpy.typing.ArrayLike): The latitudes (degrees) of the
            points.
        longitudes (numpy.typing.ArrayLike): The longitudes (degrees) of the
            points.
        min_elevation_angle (float): The minimum elevation angle (degrees).

    Returns:
        numpy.typing.NDArray: The number of satellites in view, of shape
            (times, points).
    """
    from scipy.spatial import cKDTree  # pylint: disable=import-outside-toplevel

    positions = _check_positions(positions)
    points = _unit_vectors(latitudes, longitudes).reshape(-1, 3)
    units, angles = _coverage_angles(positions, min_elevation_angle)
    counts = np.zeros((positions.shape[0], len(points)), dtype=np.int64)
    if len(points) == 0 or positions.shape[1] == 0:
        return counts
    tree = cKDTree(points)
    for t in range(positions.shape[0]):
        # the points within each satellite's coverage, as chords of its angle
        hits = tree.query_ball_point(units[t], 2 * np.sin(angles[t] / 2))
        if any(len(hit) for hit in hits):
            counts[t] = np.bincount(
                np.concatenate([np.asarray(hit, dtype=np.int64) for hit in hits]),
                minlength=len(points),
            )
    return counts


def compute_station_geometry(
    positions: npt.ArrayLike, latitudes: npt.ArrayLike, longitudes: npt.ArrayLike
) -> tuple[npt.NDArray, npt.NDArray]:
    """
    Computes the elevation angles and distances of satellites from ground
    stations at each time, on a spherical Earth. The results are two arrays
    of every time, satellite, and station (computed one time at a time).

    Args:
        positions (numpy.typing.ArrayLike): The Earth-fixed positions (meters)
            of the satellites, of shape (times, satellites, 3).
        latitudes (numpy.typing.ArrayLike): The latitudes (degrees) of the
            stations.
        longitudes (numpy.typing.ArrayLike): The longitudes (degrees) of the
            stations.

    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray]: The elevation
            angles (degrees) and distances (meters), of shape (times,
            satellites, stations).
    """
    positions = _check_positions(positions)
    up = _unit_vectors(latitudes, longitudes).reshape(-1, 3)
    shape = positions.shape[:2] + (len(up),)
    elevation, distance = np.empty(shape), np.empty(shape)
    for t, position in enumerate(positions):  # the offsets of one time at a time
        offset = position[:, None, :] - EARTH_MEAN_RADIUS * up[None]
        distance[t] = np.linalg.norm(offset, axis=-1)
        sine = np.einsum("sgk,gk->sg", offset, up) / distance[t]
        elevation[t] = np.degrees(np.arcsin(np.clip(sine, -1, 1)))
    return elevation, distance


def compute_station_link_rates(
    positions: npt.ArrayLike,
    latitudes: npt.ArrayLike,
    longitudes: npt.ArrayLike,
    transmitter: Transmitter,
    receiver: Receiver,
    min_elevation_angle: float = 10,
    attenuation: (
        Callable[[npt.NDArray, npt.NDArray, int], npt.ArrayLike] | npt.ArrayLike | None
    ) = None,
) -> npt.NDArray[np.float64]:
    """
    Computes the rates of the links between ground stations and satellites
    at each time (see `compute_link_rate`): over the distance and with the
    atmospheric loss at the elevation angle (clear sky, or the attenuation
    given), 0 below the minimum elevation angle. The link is the same in
    either direction (such as a gateway's uplink from a station's
    transmitter to a satellite's receiver).

    Args:
        positions (numpy.typing.ArrayLike): The Earth-fixed positions (meters)
            of the satellites, of shape (times, satellites, 3).
        latitudes (numpy.typing.ArrayLike): The latitudes (degrees) of the
            stations.
        longitudes (numpy.typing.ArrayLike): The longitudes (degrees) of the
            stations.
        transmitter (Transmitter): The transmitter of each link.
        receiver (Receiver): The receiver of each link.
        min_elevation_angle (float): The minimum elevation angle (degrees) of
            the stations.
        attenuation (Callable | numpy.typing.ArrayLike | None): The
            attenuation (dB) of the atmosphere along each link, in place of
            the clear-sky loss: a function of the elevation angles (degrees)
            and the indices of the stations of the visible links, and the
            index of the time, that returns their attenuations (such as an
            `AttenuationTable` at an availability, or at percentages sampled
            by `sample_exceedances`, whose numbers of stations and times must
            match these), or attenuations: one for all links, one
            a station (of shape (stations,)), or of three dimensions that
            broadcast to (times, satellites, stations) (such as (times, 1,
            stations) for each time and station), or `None` for a clear sky.

    Returns:
        numpy.typing.NDArray: The rates (bits per second), of shape (times,
            satellites, stations).
    """
    # pylint: disable=too-many-arguments,too-many-positional-arguments,too-many-locals
    positions = _check_positions(positions)
    count = np.size(np.asarray(latitudes))
    rates = np.zeros(positions.shape[:2] + (count,))
    if isinstance(attenuation, AttenuationTable):
        # a table takes a percentage, not the time index
        raise ValueError(
            "give an AttenuationTable's attenuation at a percentage "
            "(table.at_percentage) or at sampled percentages (table.at_samples)"
        )
    if callable(attenuation):
        for name, size, given in [
            ("stations", count, getattr(attenuation, "stations", None)),
            ("times", positions.shape[0], getattr(attenuation, "times", None)),
        ]:
            if given is not None and given != size:
                raise ValueError(
                    f"the attenuation has {given} {name} but there are {size} "
                    + "(take a table's subset of the stations, and samples of "
                    + "the times)"
                )
    elif attenuation is not None:
        attenuation = np.asarray(attenuation, dtype=float)
        # two dimensions are ambiguous: (times, stations) would broadcast as
        # (satellites, stations)
        if attenuation.ndim not in (0, 1, 3):
            raise ValueError(
                "attenuation must be one value, one a station (stations,), or of "
                "three dimensions (times, satellites, stations), such as "
                "attenuation[:, None, :] for each time and station"
            )
        if attenuation.ndim == 1 and len(attenuation) not in (1, count):
            raise ValueError(f"give an attenuation for each of the {count} stations")
        attenuation = np.broadcast_to(attenuation, rates.shape)
    for t in range(positions.shape[0]):
        elevation, distance = compute_station_geometry(
            positions[t : t + 1], latitudes, longitudes
        )
        visible = elevation[0] >= min_elevation_angle
        if visible.any():
            if attenuation is None:
                loss = None
            elif callable(attenuation):
                loss = attenuation(elevation[0][visible], np.nonzero(visible)[1], t)
            else:
                loss = attenuation[t][visible]
            rates[t][visible] = compute_link_rate(
                transmitter,
                receiver,
                distance[0][visible],
                elevation[0][visible],
                attenuation=loss,
            )
    return rates


def compute_satellite_demand(
    positions: npt.ArrayLike,
    latitudes: npt.ArrayLike,
    longitudes: npt.ArrayLike,
    population: npt.ArrayLike,
    min_elevation_angle: float,
    rate: float,
    max_rate: float | None = None,
    beams: int = 1,
    velocities: npt.ArrayLike | None = None,
) -> npt.NDArray[np.float64]:
    """
    Computes the demand of each satellite at each time from the population
    of the cells in its field of regard (its coverage at the users' minimum
    elevation angle): each cell's population times a rate (such as a share of
    the market times a rate a user), shared equally among the satellites
    that see it, at most a satellite's maximum rate (eq. 1 of del Portillo,
    Cameron, and Crawley, 2019). A satellite of `beams` fixed beams (such as
    OneWeb's) serves its field of regard in strips side by side across its
    ground track, each at most its share of the maximum rate, so that a beam
    over a crowded region saturates while the satellite does not; one of
    steerable beams (`beams=1`) serves the whole field of regard.

    The strips divide the field of regard in equal angles at the center of
    the Earth across the ground track (not equal angles off nadir), and a
    cell counts entirely in the strip of its point: with fixed beams, the
    cells should be much narrower than a strip (such as 15 arc-minutes for
    OneWeb's 16 strips of about 0.77 deg), or the population of a cell lands
    in too few strips and saturates them early.

    Args:
        positions (numpy.typing.ArrayLike): The Earth-fixed positions (meters)
            of the satellites, of shape (times, satellites, 3).
        latitudes (numpy.typing.ArrayLike): The latitudes (degrees) of the
            cells.
        longitudes (numpy.typing.ArrayLike): The longitudes (degrees) of the
            cells.
        population (numpy.typing.ArrayLike): The population (or other
            weight) of each cell.
        min_elevation_angle (float): The users' minimum elevation angle
            (degrees).
        rate (float): The rate (bits per second) of each person.
        max_rate (float | None): The most rate (bits per second) of a
            satellite, or `None` if not limited.
        beams (int): The fixed beams across the ground track (1 for
            steerable beams).
        velocities (numpy.typing.ArrayLike | None): The Earth-fixed velocities
            of the satellites (see `compute_earth_fixed_positions`), which
            fixed beams require.

    Returns:
        numpy.typing.NDArray: The demand (bits per second), of shape (times,
            satellites).
    """
    # pylint: disable=too-many-arguments,too-many-positional-arguments,too-many-locals
    from scipy.spatial import cKDTree  # pylint: disable=import-outside-toplevel

    positions = _check_positions(positions)
    population = np.asarray(population, dtype=float).ravel()
    cells = _unit_vectors(latitudes, longitudes).reshape(-1, 3)
    if len(cells) != len(population):
        raise ValueError("give a population for each cell")
    if beams < 1:
        raise ValueError("beams must be at least 1")
    if beams > 1:
        if velocities is None:
            raise ValueError("fixed beams require the velocities")
        velocities = np.asarray(velocities, dtype=float)
        if velocities.shape != positions.shape:
            raise ValueError("velocities must have the shape of the positions")
    held = population > 0
    cells, population = cells[held], population[held]
    tree = cKDTree(cells)
    units, angles = _coverage_angles(positions, min_elevation_angle)
    times, count = positions.shape[:2]
    demand = np.zeros((times, count, beams))
    for t in range(times):
        hits = tree.query_ball_point(units[t], 2 * np.sin(angles[t] / 2))
        rows = np.repeat(np.arange(count), [len(hit) for hit in hits])
        if len(rows) == 0:
            continue
        columns = np.concatenate([np.asarray(hit, dtype=int) for hit in hits])
        viewers = np.bincount(columns, minlength=len(population))
        shared = population[columns] * rate / viewers[columns]
        if beams > 1:
            normal = np.cross(units[t], velocities[t])
            normal /= np.linalg.norm(normal, axis=1)[:, None]
            across = np.arcsin(
                np.clip(np.einsum("ij,ij->i", cells[columns], normal[rows]), -1, 1)
            )
            beam = np.clip(
                ((across / angles[t][rows] + 1) / 2 * beams).astype(int), 0, beams - 1
            )
        else:
            beam = np.zeros(len(rows), dtype=int)
        np.add.at(demand[t], (rows, beam), shared)
    if max_rate is not None:
        demand = np.minimum(demand, max_rate / beams)
    return demand.sum(-1)


def _interval(grid: npt.NDArray, values: npt.NDArray) -> tuple:
    """The lower indices and weights of values in an increasing grid (clipped)."""
    values = np.clip(values, grid[0], grid[-1])
    index = np.clip(np.searchsorted(grid, values, side="right") - 1, 0, len(grid) - 2)
    return index, (values - grid[index]) / (grid[index + 1] - grid[index])


def _is_grid(values: npt.NDArray, top: float) -> bool:
    """Whether values are at least two, increasing, in (0, top]."""
    return bool(
        values.ndim == 1
        and len(values) >= 2
        and np.all(np.diff(values) > 0)
        and values[0] > 0
        and values[-1] <= top
    )


@dataclass(frozen=True, eq=False)
class AttenuationTable:
    """
    Attenuations (dB) of the atmosphere on the paths from ground stations, by
    elevation angle and percentage of time exceeded (such as from ITU-R P.618,
    computed by a package such as ITU-Rpy). Calling the table interpolates
    it, linearly in the cosecant of the elevation angle (the length of the
    path through the atmosphere) and in the logarithm of the percentage,
    clipped to the table's ranges.

    Attributes:
        elevations (numpy.typing.NDArray): The elevation angles (degrees), in
            increasing order.
        percentages (numpy.typing.NDArray): The percentages of time exceeded,
            in increasing order.
        attenuations (numpy.typing.NDArray): The attenuations (dB), of shape
            (stations, elevations, percentages).
    """

    elevations: npt.NDArray[np.float64]
    percentages: npt.NDArray[np.float64]
    attenuations: npt.NDArray[np.float64]

    def __post_init__(self):
        elevations = np.asarray(self.elevations, dtype=float)
        percentages = np.asarray(self.percentages, dtype=float)
        attenuations = np.asarray(self.attenuations, dtype=float)
        if not (_is_grid(elevations, 90) and _is_grid(percentages, 100)):
            raise ValueError(
                "The elevations (in (0, 90]) and percentages (in (0, 100]) must "
                + "each be at least two increasing values."
            )
        if attenuations.ndim != 3 or attenuations.shape[1:] != (
            len(elevations),
            len(percentages),
        ):
            raise ValueError(
                "The attenuations must have the shape (stations, elevations, "
                + "percentages)."
            )
        object.__setattr__(self, "elevations", elevations)
        object.__setattr__(self, "percentages", percentages)
        object.__setattr__(self, "attenuations", attenuations)

    @classmethod
    def from_function(
        cls,
        function: Callable[
            [npt.NDArray, npt.NDArray, npt.NDArray, float], npt.ArrayLike
        ],
        latitudes: npt.ArrayLike,
        longitudes: npt.ArrayLike,
        elevations: npt.ArrayLike,
        percentages: npt.ArrayLike,
    ) -> AttenuationTable:
        """
        Tabulates a function of the attenuation at stations, called once for
        each percentage with flat arrays of every combination of station and
        elevation angle (as ITU-Rpy takes a percentage).

        Args:
            function (Callable): The attenuation (dB) as a function of the
                latitudes (degrees), longitudes (degrees), elevation angles
                (degrees), and a percentage of time exceeded (such as
                `itur.atmospheric_attenuation_slant_path` at a frequency and
                antenna diameter).
            latitudes (numpy.typing.ArrayLike): The latitudes (degrees) of the
                stations.
            longitudes (numpy.typing.ArrayLike): The longitudes (degrees) of
                the stations.
            elevations (numpy.typing.ArrayLike): The elevation angles
                (degrees), in increasing order.
            percentages (numpy.typing.ArrayLike): The percentages of time
                exceeded, in increasing order.

        Returns:
            AttenuationTable: The table.
        """
        # pylint: disable=too-many-arguments,too-many-positional-arguments
        latitudes = np.ravel(np.asarray(latitudes, dtype=float))
        longitudes = np.ravel(np.asarray(longitudes, dtype=float))
        elevations = np.asarray(elevations, dtype=float)
        percentages = np.asarray(percentages, dtype=float)
        if latitudes.shape != longitudes.shape:
            raise ValueError("The latitudes and longitudes must match.")
        station, elevation = np.meshgrid(
            np.arange(len(latitudes)), elevations, indexing="ij"
        )
        values = []
        for percentage in percentages:
            value = function(
                latitudes[station.ravel()],
                longitudes[station.ravel()],
                elevation.ravel(),
                float(percentage),
            )
            values.append(np.asarray(getattr(value, "value", value), dtype=float))
        return cls(
            elevations, percentages, np.stack(values, -1).reshape(station.shape + (-1,))
        )

    def __len__(self) -> int:
        return self.attenuations.shape[0]

    def subset(self, stations: npt.ArrayLike) -> AttenuationTable:
        """
        Gets the table of some of the stations.

        Args:
            stations (numpy.typing.ArrayLike): The indices of the stations.

        Returns:
            AttenuationTable: The table of the stations, in their order.
        """
        return AttenuationTable(
            self.elevations,
            self.percentages,
            self.attenuations[np.asarray(stations, dtype=int)],
        )

    def __call__(
        self,
        elevation: npt.ArrayLike,
        station: npt.ArrayLike,
        percentage: npt.ArrayLike,
    ) -> npt.NDArray[np.float64]:
        """
        Interpolates the attenuation (broadcasting the arguments).

        Args:
            elevation (numpy.typing.ArrayLike): The elevation angles (degrees).
            station (numpy.typing.ArrayLike): The indices of the stations.
            percentage (numpy.typing.ArrayLike): The percentages of time
                exceeded.

        Returns:
            numpy.typing.NDArray: The attenuations (dB).
        """
        elevation, station, percentage = np.broadcast_arrays(
            np.asarray(elevation, dtype=float),
            np.asarray(station, dtype=int),
            np.asarray(percentage, dtype=float),
        )
        cosecant = 1 / np.sin(np.radians(self.elevations[::-1]))
        i, u = _interval(
            cosecant,
            1 / np.sin(np.radians(np.clip(elevation, self.elevations[0], 90))),
        )
        i = len(self.elevations) - 1 - i  # the grid of cosecants is reversed
        j, v = _interval(
            np.log(self.percentages), np.log(np.maximum(percentage, 1e-300))
        )
        table = self.attenuations
        return (
            (1 - u) * (1 - v) * table[station, i, j]
            + (1 - u) * v * table[station, i, j + 1]
            + u * (1 - v) * table[station, i - 1, j]
            + u * v * table[station, i - 1, j + 1]
        )

    def at_percentage(
        self, percentage: float
    ) -> Callable[[npt.NDArray, npt.NDArray, int], npt.NDArray]:
        """
        Gets the attenuations exceeded a percentage of the time at every
        station, as a function of the elevation angles, stations, and time
        index of links (the `attenuation` of `compute_station_link_rates`).

        Args:
            percentage (float): The percentage of time exceeded (100 less the
                availability).

        Returns:
            Callable: The function, whose `stations` is the table's number of
                stations.
        """

        def attenuation(elevation, station, _time=None):
            return self(elevation, station, percentage)

        attenuation.stations = len(self)
        return attenuation

    def at_samples(
        self, percentages: npt.ArrayLike
    ) -> Callable[[npt.NDArray, npt.NDArray, int], npt.NDArray]:
        """
        Gets the attenuations at sampled percentages of time exceeded (such as
        from `sample_exceedances`), as a function of the elevation angles,
        stations, and time index of links (the `attenuation` of
        `compute_station_link_rates`). It warns if more than 5% of the
        samples are outside the table's percentages, where its attenuations
        are clipped (a table for samples of every weather should span from
        about 0.001% to 99%).

        Args:
            percentages (numpy.typing.ArrayLike): The percentages of time
                exceeded, of shape (times, stations).

        Returns:
            Callable: The function, whose `stations` and `times` are the
                numbers of stations and times of the percentages.
        """
        percentages = np.asarray(percentages, dtype=float)
        if percentages.ndim != 2 or percentages.shape[1] != len(self):
            raise ValueError("The percentages must have the shape (times, stations).")
        outside = np.mean(
            (percentages < self.percentages[0]) | (percentages > self.percentages[-1])
        )
        if outside > 0.05:
            warnings.warn(
                f"{100 * outside:.1f}% of the samples are outside the table's "
                + f"percentages ({self.percentages[0]:g} to "
                + f"{self.percentages[-1]:g}), whose attenuations are clipped "
                + "to the table's: extend its percentages to cover the samples "
                + "(such as from 0.001 to 99)",
                stacklevel=2,
            )

        def attenuation(elevation, station, time):
            return self(elevation, station, percentages[time, station])

        attenuation.stations = len(self)
        attenuation.times = len(percentages)
        return attenuation


def correlate_rain(distance: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """
    Computes the spatial correlation of rain attenuation between two sites a
    distance apart, of ITU-R P.1853 (for multiple sites):
    `0.94 exp(-d / 30) + 0.06 exp(-(d / 500)^2)`, with `d` in kilometers.

    Args:
        distance (numpy.typing.ArrayLike): The distances (meters).

    Returns:
        numpy.typing.NDArray: The correlations.
    """
    d = np.asarray(distance, dtype=float) / 1e3
    return 0.94 * np.exp(-d / 30) + 0.06 * np.exp(-((d / 500) ** 2))


def sample_exceedances(
    times: Sequence[datetime] | Time,
    latitudes: npt.ArrayLike,
    longitudes: npt.ArrayLike,
    rate: float = 2e-4,
    correlation: Callable[[npt.NDArray], npt.ArrayLike] | None = correlate_rain,
    seed: int | np.random.Generator | None = None,
) -> npt.NDArray[np.float64]:
    """
    Samples weather at ground stations over time as the percentage of time
    exceeded by each station's attenuation at each time, so that a station's
    attenuation is its table's at that percentage (see
    `AttenuationTable.at_samples`) and follows its distribution. As in the
    synthesis of rain attenuation of ITU-R P.1853, the percentage is that of
    a stationary Gaussian process, whose correlation in time is
    `exp(-rate * dt)` (2e-4 per second for rain), and whose correlation
    between stations is a function of their distance (`correlate_rain`, or
    `None` for independent stations). All the components of the attenuation
    (gases, clouds, rain, and scintillation) share the one process.

    Args:
        times (Sequence[datetime] | skyfield.timelib.Time): The times, in
            increasing order.
        latitudes (numpy.typing.ArrayLike): The latitudes (degrees) of the
            stations.
        longitudes (numpy.typing.ArrayLike): The longitudes (degrees) of the
            stations.
        rate (float): The rate (per second) of the decay of the correlation in
            time.
        correlation (Callable | None): The correlation as a function of the
            distances (meters) between stations, or `None` for independent
            stations.
        seed (int | numpy.random.Generator | None): The seed or generator of
            the random numbers.

    Returns:
        numpy.typing.NDArray: The percentages of time exceeded, of shape
            (times, stations).
    """
    # pylint: disable=too-many-arguments,too-many-positional-arguments,too-many-locals
    # pylint: disable-next=import-outside-toplevel,no-name-in-module
    from scipy.special import ndtr

    seconds = np.atleast_1d(_to_time(times).tt) * 86400
    if np.any(np.diff(seconds) < 0):
        raise ValueError("The times must be in increasing order.")
    if rate <= 0:
        raise ValueError("The rate must be positive.")
    units = _unit_vectors(np.ravel(latitudes), np.ravel(longitudes))
    if correlation is None:
        root = np.eye(len(units))
    else:
        angle = np.arccos(np.clip(units @ units.T, -1, 1))
        matrix = np.asarray(correlation(EARTH_MEAN_RADIUS * angle), dtype=float)
        np.fill_diagonal(matrix, 1)
        values, vectors = np.linalg.eigh(matrix)
        root = vectors * np.sqrt(np.maximum(values, 0))
    generator = np.random.default_rng(seed)
    noise = generator.standard_normal((len(seconds), len(units))) @ root.T
    latent = np.empty_like(noise)
    latent[0] = noise[0]
    decay = np.exp(-rate * np.diff(seconds))
    for t in range(1, len(seconds)):
        latent[t] = (
            decay[t - 1] * latent[t - 1] + np.sqrt(1 - decay[t - 1] ** 2) * noise[t]
        )
    return 100 * ndtr(-latent)


@dataclass(frozen=True, eq=False)
class CoverageSelection:
    """
    The sites (such as of ground stations) chosen to cover positions (see
    `select_covering_sites`).
    """

    order: npt.NDArray[np.int64]
    """numpy.typing.NDArray: The candidates chosen, in order: the first `n`
    are the choice of `n` sites."""
    coverage: npt.NDArray[np.float64]
    """numpy.typing.NDArray: The share of the positions' weight covered by
    the first `n` sites, for each `n`."""


def select_covering_sites(
    in_view: npt.ArrayLike,
    count: int,
    weights: npt.ArrayLike | None = None,
) -> CoverageSelection:
    """
    Chooses sites (such as of ground stations) among candidates, one at a
    time, each the one that covers the most weight of positions not yet
    covered (a greedy maximum coverage, within `1 - 1/e` of the optimum for
    every number of sites, whose choices are nested), such as of satellites
    with demand at times in view of a station above its minimum elevation
    angle.

    Args:
        in_view (numpy.typing.ArrayLike): Whether each position (such as a
            satellite at a time) is in view of each candidate, of shape
            (..., candidates).
        count (int): The number of stations to choose.
        weights (numpy.typing.ArrayLike | None): The weight of each position
            (of the shape of `in_view` without its last axis), such as 1 for
            positions with demand and 0 for others, or `None` for equal
            weights.

    Returns:
        CoverageSelection: The sites chosen, in order, and their coverage.
    """
    in_view = np.asarray(in_view, dtype=bool)
    candidates = in_view.shape[-1]
    if not 1 <= count <= candidates:
        raise ValueError("count must be from 1 to the number of candidates")
    in_view = in_view.reshape(-1, candidates)
    if weights is None:
        weights = np.ones(len(in_view))
    else:
        weights = np.asarray(weights, dtype=float).reshape(-1)
        if len(weights) != len(in_view):
            raise ValueError("give a weight for each position")
    total = weights.sum()
    remaining = weights.copy()
    order, coverage = [], []
    covered = 0.0
    for _ in range(count):
        gain = remaining @ in_view
        gain[order] = -1
        best = int(np.argmax(gain))
        order.append(best)
        covered += gain[best]
        remaining = np.where(in_view[:, best], 0.0, remaining)
        coverage.append(covered / total if total > 0 else 0.0)
    return CoverageSelection(order=np.array(order), coverage=np.array(coverage))


def get_grid_links(
    constellation: WalkerConstellation, cross_plane: bool = True
) -> npt.NDArray[np.int64]:
    """
    Gets the inter-satellite links of a Walker constellation's grid (the
    "+Grid" of four links a satellite): each satellite to the next in its
    plane, and to the satellite of the same index in the next plane (if
    `cross_plane`). In a delta configuration, the last plane links to the
    first, whose satellites are shifted by the relative spacing; a star
    configuration's planes do not link across its seam, where they move in
    opposite directions.

    Args:
        constellation (WalkerConstellation): The constellation, whose members
            (see `generate_members`) the indices refer to.
        cross_plane (bool): Whether satellites link across planes.

    Returns:
        numpy.typing.NDArray: The links, as pairs of indices, of shape
            (links, 2).
    """
    planes = constellation.number_planes
    per_plane = constellation.get_satellites_per_plane()
    if planes * per_plane != constellation.number_satellites:
        raise ValueError("the grid requires the same number of satellites a plane")
    links = set()
    for plane in range(planes):
        for k in range(per_plane):
            first = plane * per_plane + k
            if per_plane > 1:
                links.add(
                    tuple(sorted((first, plane * per_plane + (k + 1) % per_plane)))
                )
            if not cross_plane or planes == 1:
                continue
            if plane + 1 < planes:
                links.add(tuple(sorted((first, (plane + 1) * per_plane + k))))
            elif constellation.configuration == "delta":
                shift = (k + constellation.relative_spacing) % per_plane
                links.add(tuple(sorted((first, shift))))
    return np.array(sorted(links), dtype=np.int64).reshape(-1, 2)


def _check_links(links: npt.ArrayLike | None, count: int) -> npt.NDArray[np.int64]:
    """Links as distinct pairs of distinct satellites' indices, of shape (links, 2)."""
    if links is None:
        return np.zeros((0, 2), dtype=np.int64)
    links = np.asarray(links)
    if links.size == 0:
        return np.zeros((0, 2), dtype=np.int64)
    if links.ndim != 2 or links.shape[1] != 2:
        raise ValueError("links must have the shape (links, 2)")
    if not np.issubdtype(links.dtype, np.integer):
        raise ValueError("links must be indices of satellites")
    if links.min() < 0 or links.max() >= count:
        raise ValueError(f"links must be indices of the {count} satellites")
    if np.any(links[:, 0] == links[:, 1]):
        raise ValueError("a link must join two different satellites")
    if len(np.unique(np.sort(links, axis=1), axis=0)) < len(links):
        raise ValueError("each link must be given once (in either order)")
    return links.astype(np.int64)


def _top_sum(values: npt.NDArray, count: int | None, axis: int) -> npt.NDArray:
    """The sum of the largest `count` values along an axis (all if `None`)."""
    if count is None or count >= values.shape[axis]:
        return values.sum(axis=axis)
    return -np.sort(-values, axis=axis).take(range(count), axis=axis).sum(axis=axis)


def compute_network_throughput(
    demand: npt.ArrayLike,
    station_rates: npt.ArrayLike,
    links: npt.ArrayLike | None = None,
    link_rate: float | None = None,
    satellite_antennas: int | None = 1,
    station_antennas: int | None = None,
    resolution: float = 1e6,
) -> npt.NDArray[np.float64]:
    """
    Computes the total throughput of a constellation at each time: the
    maximum flow of its traffic from the users of each satellite (at most
    its demand), over its inter-satellite links (at most their rate each
    way), through its gateway antennas to ground stations (at most each
    link's rate), as del Portillo, Cameron, and Crawley (2019) compute it.
    Antennas share their capacity rather than being assigned: a satellite
    sends at most the rates of its best `satellite_antennas` links, and a
    station receives at most the rates of the best `station_antennas` links
    of the satellites in its view, but may divide them among more satellites.
    The throughput is therefore an upper bound of one with antennas assigned
    to satellites (see `scipy.sparse.csgraph.maximum_flow`).

    Args:
        demand (numpy.typing.ArrayLike): The demand (bits per second) of each
            satellite, of shape (times, satellites) (see
            `compute_satellite_demand`).
        station_rates (numpy.typing.ArrayLike): The rates (bits per second)
            of the links of each satellite with each station, 0 for none, of
            shape (times, satellites, stations) (see
            `compute_station_link_rates`).
        links (numpy.typing.ArrayLike | None): The inter-satellite links, as
            distinct pairs of indices of distinct satellites, each once in
            either order (see `get_grid_links`), or `None`.
        link_rate (float | None): The rate (bits per second) of each
            inter-satellite link each way.
        satellite_antennas (int | None): The gateway antennas of a satellite,
            or `None` if not limited.
        station_antennas (int | None): The antennas of a station, or `None`
            if not limited.
        resolution (float): The unit (bits per second) in which the
            capacities are rounded for the flow.

    Returns:
        numpy.typing.NDArray: The throughput (bits per second) at each time.
    """
    # pylint: disable=too-many-arguments,too-many-positional-arguments,too-many-locals
    # pylint: disable=import-outside-toplevel
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_flow

    demand = np.asarray(demand, dtype=float)
    station_rates = np.asarray(station_rates, dtype=float)
    if demand.ndim != 2 or station_rates.ndim != 3:
        raise ValueError("demand and station_rates must have 2 and 3 dimensions")
    if station_rates.shape[:2] != demand.shape:
        raise ValueError("station_rates must have the times and satellites of demand")
    if not (np.isfinite(demand).all() and np.isfinite(station_rates).all()):
        raise ValueError("demand and station_rates must be finite")
    times, count = demand.shape
    links = _check_links(links, count)
    if len(links) and (link_rate is None or not np.isfinite(link_rate)):
        raise ValueError("inter-satellite links require a finite link_rate")
    stations = station_rates.shape[2]
    source, sink = 0, 2 * count + stations + 1
    satellite = np.arange(count) + 1
    gateway = satellite + count
    station = np.arange(stations) + 2 * count + 1
    rows = [np.zeros(count, int), satellite, station]
    columns = [satellite, gateway, np.full(stations, sink)]
    if len(links):
        rows += [links[:, 0] + 1, links[:, 1] + 1]
        columns += [links[:, 1] + 1, links[:, 0] + 1]
    rows = np.concatenate(rows)
    columns = np.concatenate(columns)
    limit = np.iinfo(np.int32).max
    throughput = np.zeros(times)
    for t in range(times):
        rates = station_rates[t]
        capacities = [
            demand[t],
            _top_sum(rates, satellite_antennas, axis=1),
            _top_sum(rates, station_antennas, axis=0),
        ]
        if len(links):
            capacities += [np.full(len(links), link_rate)] * 2
        linked_satellite, linked_station = np.nonzero(rates > 0)
        capacity = np.round(
            np.concatenate(capacities + [rates[linked_satellite, linked_station]])
            / resolution
        )
        if capacity.max(initial=0) > limit:
            raise ValueError(
                "a capacity exceeds the flow's range: raise the resolution"
            )
        graph = csr_matrix(
            (
                capacity.astype(np.int32),
                (
                    np.concatenate([rows, gateway[linked_satellite]]),
                    np.concatenate([columns, station[linked_station]]),
                ),
            ),
            shape=(sink + 1, sink + 1),
        )
        throughput[t] = maximum_flow(graph, source, sink).flow_value * resolution
    return throughput
