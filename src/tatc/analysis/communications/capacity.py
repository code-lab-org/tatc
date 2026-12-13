"""
Capacity of communications satellites: the throughput of a satellite's
multibeam user payload (see `tatc.schemas.MultibeamPayload`) at the edge of
its coverage, from the cells of its footprint, the frequency reuse and
carriers of its beams, and a link budget to a user terminal, and the
subscribers it serves at a rate per subscriber, oversubscription, and
utilization (such as of the routing of inter-satellite links), for
constellations sized by capacity rather than coverage.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from ...schemas.communication import MultibeamPayload, Receiver, Transmitter
from ...utils.link_budget import compute_antenna_gain, compute_link_rate, get_band
from ...utils.observation import compute_nadir_angle, compute_slant_range

SQUARE_DEGREES = (180 / math.pi) ** 2
"""Square degrees in a steradian (41,253 square degrees in a sphere)."""


@dataclass(frozen=True)
class SatelliteCapacity:
    """
    The capacity of a satellite's multibeam payload (see
    `compute_satellite_capacity`).
    """

    beam_gain: float
    """float: The gain (dBi) of each beam."""
    cells: float
    """float: The cells of the footprint (the solid angle of the field of
    regard over that of a beam)."""
    beams: int
    """int: The beams formed at once: at most those of the payload, and the
    cells of the footprint."""
    carriers_per_beam: int
    """int: The carriers of each beam."""
    carrier_power: float
    """float: The power (watts) of each carrier."""
    slant_range: float
    """float: The distance (meters) to a terminal at the edge of coverage."""
    carrier_rate: float
    """float: The rate (bits per second) of a carrier to a terminal at the
    edge of coverage, 0 if no mode closes."""
    framing_efficiency: float
    """float: The share of a carrier's rate that carries users' data."""

    @property
    def carriers(self) -> int:
        """int: The carriers of the satellite."""
        return self.beams * self.carriers_per_beam

    @property
    def throughput(self) -> float:
        """float: The throughput (bits per second) of users' data."""
        return self.carriers * self.carrier_rate * self.framing_efficiency

    def subscribers(
        self,
        user_rate: float,
        oversubscription: float = 1.0,
        utilization: float = 1.0,
    ) -> float:
        """
        Gets the subscribers that the satellite serves: its throughput, times
        the share used (`utilization`, such as by the routing of
        inter-satellite links, or the share of its time over populated
        areas), over the rate of each subscriber, times the oversubscription
        (subscribers who share each unit of the rate, as not all are active
        at once).

        Args:
            user_rate (float): The rate (bits per second) of a subscriber.
            oversubscription (float): The oversubscription ratio.
            utilization (float): The share of the throughput used.

        Returns:
            float: The number of subscribers.
        """
        if not user_rate > 0 or not oversubscription > 0:
            raise ValueError("the user rate and oversubscription must be positive")
        if not 0 <= utilization <= 1:
            raise ValueError("the utilization must be in [0, 1]")
        return self.throughput * utilization * oversubscription / user_rate


def compute_beam_gain(solid_angle: float, efficiency: float = 1.0) -> float:
    """
    Computes the gain (dBi) of a beam that fills a solid angle, `10
    log10(efficiency 41,253 / solid_angle)` (square degrees).

    Args:
        solid_angle (float): The solid angle (square degrees).
        efficiency (float): The aperture efficiency.

    Returns:
        float: The gain (dBi).
    """
    if not solid_angle > 0:
        raise ValueError("the solid angle must be positive")
    return 10 * math.log10(efficiency * 4 * math.pi * SQUARE_DEGREES / solid_angle)


def compute_coverage_solid_angle(altitude: float, min_elevation_angle: float) -> float:
    """
    Computes the solid angle (square degrees) of the field of regard of a
    satellite at a minimum elevation angle: the cone of its nadir angle
    (see `compute_nadir_angle`), `2 pi (1 - cos eta)`.

    Args:
        altitude (float): The altitude (meters).
        min_elevation_angle (float): The minimum elevation angle (degrees).

    Returns:
        float: The solid angle (square degrees).
    """
    eta = math.radians(compute_nadir_angle(altitude, min_elevation_angle))
    return 2 * math.pi * (1 - math.cos(eta)) * SQUARE_DEGREES


def compute_satellite_capacity(
    payload: MultibeamPayload,
    terminal: Receiver,
    altitude: float,
    min_elevation_angle: float,
) -> SatelliteCapacity:
    """
    Computes the capacity of a satellite's multibeam payload to user
    terminals at a minimum elevation angle:

    * the gain of each beam: given, of its antenna, or of its part of a share
      of the field of regard (see `compute_beam_gain` and
      `compute_coverage_solid_angle`);
    * the cells of the footprint: the solid angle of the field of regard over
      that of a beam of this gain (at the payload's aperture efficiency), of
      which the payload serves at most its beams at once;
    * the carriers of each beam (see `MultibeamPayload.carriers_per_beam`),
      which share the payload's power equally;
    * the rate of a carrier to a terminal at the edge of coverage (the slant
      range at the minimum elevation angle, see `compute_slant_range`), with
      the atmospheric loss there and the payload's interference, if any (see
      `compute_link_rate`): the fastest mode that closes with the payload's
      margin, or its modem's rate.

    The throughput is the rate of every carrier times the framing efficiency
    (see `SatelliteCapacity.throughput`), as if every terminal were at the
    edge of coverage (a conservative capacity, as the paper of Anderson,
    Cardin, and Grogan (2022) assumes for its multiple access).

    Args:
        payload (MultibeamPayload): The payload.
        terminal (Receiver): The user terminal.
        altitude (float): The altitude (meters) of the satellite.
        min_elevation_angle (float): The minimum elevation angle (degrees) of
            the terminals.

    Returns:
        SatelliteCapacity: the capacity
    """
    frequency = payload.frequency
    if frequency is None:
        frequency = get_band(payload.band).frequency
    coverage = compute_coverage_solid_angle(altitude, min_elevation_angle)
    if payload.beam_gain is not None:
        gain = payload.beam_gain
    elif payload.antenna_diameter is not None:
        gain = compute_antenna_gain(
            payload.antenna_diameter, frequency, payload.antenna_efficiency
        )
    else:
        gain = compute_beam_gain(
            payload.coverage_share * coverage / payload.beams,
            payload.antenna_efficiency,
        )
    beam = payload.antenna_efficiency * 4 * math.pi * SQUARE_DEGREES / 10 ** (gain / 10)
    cells = coverage / beam
    beams = max(1, min(payload.beams, int(math.floor(cells + 1e-9))))
    carriers = payload.carriers_per_beam()
    power = payload.power / (beams * carriers)
    distance = compute_slant_range(altitude, min_elevation_angle)
    carrier = Transmitter(
        band=payload.band,
        frequency=frequency,
        power=power,
        antenna_gain=gain,
        losses=payload.losses,
        margin=payload.margin,
        carrier_to_interference=payload.carrier_to_interference,
        interference_bandwidth=payload.carrier_bandwidth,
        modes=payload.modes,
        modem=payload.modem,
    )
    rate = compute_link_rate(carrier, terminal, distance, elevation=min_elevation_angle)
    return SatelliteCapacity(
        beam_gain=float(gain),
        cells=float(cells),
        beams=beams,
        carriers_per_beam=carriers,
        carrier_power=float(power),
        slant_range=float(distance),
        carrier_rate=float(rate),
        framing_efficiency=payload.framing_efficiency,
    )
