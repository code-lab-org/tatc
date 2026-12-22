"""
Unit tests for the capacity of communications satellites.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest

from pydantic import ValidationError

from tatc.analysis import (
    compute_beam_gain,
    compute_coverage_solid_angle,
    compute_satellite_capacity,
)
from tatc.constants import EARTH_MEAN_RADIUS
from tatc.schemas import MultibeamPayload, Receiver, get_link_modes
from tatc.utils import (
    compute_antenna_gain,
    compute_atmospheric_loss,
    compute_free_space_path_loss,
)
from tatc.utils.link_budget import get_band

SPHERE = 4 * math.pi * (180 / math.pi) ** 2  # square degrees in a sphere
FREQUENCY = 11.7e9
MODES = get_link_modes("dvb-s2", 250e6 / 1.25, names=["8PSK 2/3"])
# SATCOM design 1 of Stern and Grogan (2022): 32 channels of 1 W in 10% of the
# field of regard, and a 0.7 m user dish
DESIGN_1 = MultibeamPayload(
    band="Ku",
    frequency=FREQUENCY,
    power=32.0,
    beams=32,
    bandwidth=250e6,
    carrier_bandwidth=250e6,
    coverage_share=0.10,
    antenna_efficiency=0.7,
    losses=4.5,
    margin=1.0,
    modes=MODES,
)
TERMINAL = Receiver(
    band="Ku",
    g_over_t=compute_antenna_gain(0.7, FREQUENCY, 0.55) - 25.6,
    losses=2.0,
    zenith_attenuation=3.5 * math.sin(math.radians(40)),
)


def _slant_range(altitude, elevation):
    """The range (meters) to a satellite at an elevation angle, by the law of cosines."""
    r, e = EARTH_MEAN_RADIUS, math.radians(elevation)
    return math.sqrt((r + altitude) ** 2 - (r * math.cos(e)) ** 2) - r * math.sin(e)


class TestCapacity(unittest.TestCase):
    """
    Unit tests for the capacity of multibeam payloads.
    """

    def test_design_1(self):
        """SATCOM design 1 closes 8PSK 2/3 at the edge of coverage: 32 channels of
        396 Mb/s, 12.7 Gb/s a satellite (12.8 published)."""
        capacity = compute_satellite_capacity(DESIGN_1, TERMINAL, 400e3, 40)
        self.assertEqual(capacity.beams, 32)
        self.assertEqual(capacity.carriers, 32)
        self.assertAlmostEqual(capacity.carrier_power, 1.0)
        self.assertAlmostEqual(capacity.carrier_rate, MODES[0].data_rate)
        self.assertAlmostEqual(capacity.throughput / 1e9, 12.68, places=2)
        self.assertAlmostEqual(capacity.slant_range, _slant_range(400e3, 40))
        # beams of a tenth of the field of regard: 320 cells of a beam
        self.assertAlmostEqual(capacity.cells, 320)

    def test_interference(self):
        """Interference lowers a carrier's rate: 8PSK 2/3 needs 6.62 dB of Es/N0, so a
        carrier to interference ratio of 6 dB in its bandwidth cannot close it."""
        clean = compute_satellite_capacity(DESIGN_1, TERMINAL, 400e3, 40)
        loud = DESIGN_1.model_copy(update={"carrier_to_interference": 30.0})
        self.assertEqual(
            compute_satellite_capacity(loud, TERMINAL, 400e3, 40).carrier_rate,
            clean.carrier_rate,
        )
        jammed = DESIGN_1.model_copy(update={"carrier_to_interference": 6.0})
        self.assertEqual(
            compute_satellite_capacity(jammed, TERMINAL, 400e3, 40).carrier_rate, 0.0
        )

    def test_link_budget(self):
        """A carrier's rate is that of the link budget at the edge of coverage,
        computed by hand: EIRP - path loss - losses + G/T - k."""
        payload = DESIGN_1.model_copy(update={"power": 8.0})  # a quarter watt a channel
        capacity = compute_satellite_capacity(payload, TERMINAL, 400e3, 40)
        eta = math.asin(
            EARTH_MEAN_RADIUS / (EARTH_MEAN_RADIUS + 400e3) * math.cos(math.radians(40))
        )
        solid = 2 * math.pi * (1 - math.cos(eta)) * (180 / math.pi) ** 2
        gain = 10 * math.log10(0.7 * SPHERE / (0.1 * solid / 32))
        self.assertAlmostEqual(capacity.beam_gain, gain, places=3)
        cn0 = (
            10 * math.log10(0.25)
            + gain
            - compute_free_space_path_loss(_slant_range(400e3, 40), FREQUENCY)
            - 4.5
            - 2.0
            - compute_atmospheric_loss(40, 3.5 * math.sin(math.radians(40)))
            + TERMINAL.g_over_t
            + 228.6
        )
        closes = (
            cn0 - 10 * math.log10(MODES[0].data_rate) >= MODES[0].required_ebn0 + 1.0
        )
        self.assertEqual(capacity.carrier_rate, MODES[0].data_rate if closes else 0.0)
        self.assertFalse(closes)  # a quarter watt does not close 8PSK 2/3 (6 dB less)

    def test_cells_limit_beams(self):
        """Wide beams of a dish serve the cells of the footprint, at most the
        payload's beams; carriers share the bandwidth of a beam's color and the
        power of the payload."""
        payload = MultibeamPayload(
            band="Ka",
            frequency=20e9,
            power=200.0,
            beams=16,
            bandwidth=2e9,
            reuse=4,
            carrier_bandwidth=225e6,
            guard_bandwidth=25e6,
            antenna_diameter=0.1,
            modes=get_link_modes("dvb-s2", 225e6 / 1.2),
            framing_efficiency=0.9,
        )
        self.assertEqual(payload.carriers_per_beam(), 2)  # 500 MHz of 250 MHz carriers
        terminal = Receiver(
            band="Ka", antenna_diameter=0.6, system_noise_temperature=300
        )
        capacity = compute_satellite_capacity(payload, terminal, 550e3, 25)
        gain = compute_antenna_gain(0.1, 20e9, 0.55)
        beam = 0.55 * SPHERE / 10 ** (gain / 10)
        self.assertAlmostEqual(
            capacity.cells, compute_coverage_solid_angle(550e3, 25) / beam, places=6
        )
        self.assertEqual(capacity.beams, min(16, math.floor(capacity.cells)))
        self.assertAlmostEqual(capacity.carrier_power, 200 / (capacity.beams * 2))
        self.assertAlmostEqual(
            capacity.throughput, capacity.beams * 2 * capacity.carrier_rate * 0.9
        )
        self.assertAlmostEqual(
            capacity.subscribers(25e6, oversubscription=20, utilization=0.5),
            capacity.throughput * 0.5 * 20 / 25e6,
        )

    def test_gain_of_solid_angle(self):
        """A beam that fills a hemisphere has a gain of 2 (3 dB), and the field
        of regard of a geostationary satellite at 0 deg is the Earth's disk."""
        self.assertAlmostEqual(
            compute_beam_gain(SPHERE / 2), 10 * math.log10(2), places=4
        )
        rho = math.asin(EARTH_MEAN_RADIUS / (EARTH_MEAN_RADIUS + 35786e3))
        disk = 2 * math.pi * (1 - math.cos(rho)) * (180 / math.pi) ** 2
        self.assertAlmostEqual(compute_coverage_solid_angle(35786e3, 0), disk)

    def test_validation(self):
        """A payload gives one way to the gain of its beams, and a carrier fits
        in each beam's share of the spectrum."""
        base = DESIGN_1.model_dump()
        for update in ({"beam_gain": 30.0}, {"coverage_share": None}, {"reuse": 2}):
            with self.subTest(update=update), self.assertRaises(ValidationError):
                MultibeamPayload(**{**base, **update})
        with self.assertRaises(ValueError):
            compute_satellite_capacity(DESIGN_1, TERMINAL, 400e3, 40).subscribers(0)

    def test_given_gain_and_default_frequency(self):
        """
        Test that a given beam gain sets the solid angle of a beam, and that the
        frequency is that of the band by default.
        """
        payload = MultibeamPayload(
            band="Ku",
            power=10.0,
            beams=4,
            bandwidth=250e6,
            carrier_bandwidth=250e6,
            beam_gain=30.0,
            antenna_efficiency=0.5,
            modes=MODES,
        )
        capacity = compute_satellite_capacity(payload, TERMINAL, 400e3, 40)
        self.assertEqual(capacity.beams, 4)
        self.assertAlmostEqual(
            capacity.cells,
            compute_coverage_solid_angle(400e3, 40) / (0.5 * SPHERE / 1e3),
        )
        given = payload.model_copy(update={"frequency": get_band("Ku").frequency})
        self.assertEqual(
            capacity, compute_satellite_capacity(given, TERMINAL, 400e3, 40)
        )


if __name__ == "__main__":
    unittest.main()
