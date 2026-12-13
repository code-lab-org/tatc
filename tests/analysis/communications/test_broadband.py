"""
Unit tests for the throughput of broadband constellations.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest
from datetime import datetime, timedelta, timezone

import numpy as np
from scipy.special import ndtri  # pylint: disable=no-name-in-module

from tatc.analysis import (
    AttenuationTable,
    compute_earth_fixed_positions,
    compute_network_throughput,
    compute_satellite_demand,
    compute_station_geometry,
    compute_station_link_rates,
    correlate_rain,
    count_satellites_in_view,
    get_grid_links,
    sample_exceedances,
    select_covering_sites,
)
from tatc.constants import EARTH_MEAN_RADIUS
from tatc.schemas import (
    CircularOrbit,
    Receiver,
    Transmitter,
    WalkerConstellation,
    get_link_modes,
)
from tatc.utils import (
    compute_earth_central_angle,
    compute_link_rate,
    compute_slant_range,
)

R = EARTH_MEAN_RADIUS
START = datetime(2020, 1, 1, tzinfo=timezone.utc)


def _over(latitude, longitude, altitude):
    """The Earth-fixed position (meters) over a geocentric latitude and longitude."""
    lat, lon = math.radians(latitude), math.radians(longitude)
    return (R + altitude) * np.array(
        [math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat)]
    )


class TestPositions(unittest.TestCase):
    """Positions of satellites in the Earth-fixed frame."""

    def test_shape_and_radius(self):
        walker = WalkerConstellation(
            name="w",
            orbit=CircularOrbit(altitude=1000e3, inclination=53, epoch=START),
            number_satellites=4,
            number_planes=2,
        )
        times = [START + timedelta(minutes=10 * i) for i in range(5)]
        positions, velocities = compute_earth_fixed_positions(
            walker.generate_members(), times, velocities=True
        )
        self.assertEqual(positions.shape, (5, 4, 3))
        self.assertEqual(velocities.shape, (5, 4, 3))
        radius = np.linalg.norm(positions, axis=-1)
        self.assertTrue(np.all(np.abs(radius - R - 1000e3) < 30e3))
        speed = np.linalg.norm(velocities, axis=-1)
        self.assertTrue(np.all((speed > 6.5e3) & (speed < 7.8e3)))
        # the velocity is the rate of the position
        step = compute_earth_fixed_positions(
            walker.generate_members()[:1], [START, START + timedelta(seconds=1)]
        )
        np.testing.assert_allclose(step[1, 0] - step[0, 0], velocities[0, 0], atol=10)
        self.assertEqual(
            compute_earth_fixed_positions(walker.generate_members(), times).shape,
            (5, 4, 3),
        )


class TestInView(unittest.TestCase):
    """Satellites in view and the geometry of stations."""

    def test_count(self):
        altitude, elevation = 1000e3, 30.0
        angle = compute_earth_central_angle(altitude, elevation)
        positions = np.array([[_over(0, 0, altitude), _over(0, 10, altitude)]])
        counts = count_satellites_in_view(
            positions,
            [0, 0, 0, 0],
            [0, 10 + angle - 0.01, 10 + angle + 0.01, 180],
            elevation,
        )
        np.testing.assert_array_equal(counts, [[2 if angle > 10 else 1, 1, 0, 0]])

    def test_geometry(self):
        altitude, elevation = 1200e3, 25.0
        angle = compute_earth_central_angle(altitude, elevation)
        positions = np.array(
            [[_over(10, 20, altitude), _over(10 + angle, 20, altitude)]]
        )
        el, distance = compute_station_geometry(positions, [10], [20])
        self.assertEqual(el.shape, (1, 2, 1))
        self.assertAlmostEqual(el[0, 0, 0], 90, places=6)
        self.assertAlmostEqual(distance[0, 0, 0], altitude, delta=1e-3)
        self.assertAlmostEqual(el[0, 1, 0], elevation, places=6)
        self.assertAlmostEqual(
            distance[0, 1, 0], compute_slant_range(altitude, elevation), delta=1e-3
        )
        # below the horizon, and the same as the offsets of each pair
        rng = np.random.default_rng(0)
        lat, lon = rng.uniform(-80, 80, 6), rng.uniform(-180, 180, 6)
        many = np.stack([[_over(a, b, altitude) for a, b in zip(lat[::-1], lon)]] * 2)
        el, distance = compute_station_geometry(many, lat, lon)
        up = np.stack([_over(a, b, 0) / R for a, b in zip(lat, lon)])
        offset = many[:, :, None, :] - R * up[None, None]
        expected = np.linalg.norm(offset, axis=-1)
        np.testing.assert_allclose(distance, expected, rtol=1e-9)
        np.testing.assert_allclose(
            el,
            np.degrees(np.arcsin(np.einsum("tsgk,gk->tsg", offset, up) / expected)),
            atol=1e-6,
        )
        self.assertTrue(np.any(el < 0))

    def test_link_rates(self):
        altitude = 1150e3
        transmitter = Transmitter(
            band="Ka",
            frequency=28.5e9,
            eirp=68.4,
            margin=0,
            modes=get_link_modes("dvb-s2x", 500e6 / 1.1),
        )
        receiver = Receiver(band="Ka", g_over_t=13.6)
        positions = np.array(
            [
                [
                    _over(0, 0, altitude),
                    _over(0, compute_earth_central_angle(altitude, 5), altitude),
                ]
            ]
        )
        rates = compute_station_link_rates(
            positions, [0], [0], transmitter, receiver, min_elevation_angle=10
        )
        self.assertEqual(rates.shape, (1, 2, 1))
        self.assertEqual(rates[0, 1, 0], 0)
        self.assertAlmostEqual(
            rates[0, 0, 0], compute_link_rate(transmitter, receiver, altitude, 90)
        )
        # attenuations of the visible links, by a function or an array
        faded = compute_link_rate(transmitter, receiver, altitude, 90, attenuation=26)
        self.assertLess(faded, rates[0, 0, 0])

        def fade(elevation, station, time):
            np.testing.assert_allclose(elevation, [90])
            np.testing.assert_array_equal(station, [0])
            self.assertEqual(time, 0)
            return np.full(len(elevation), 26.0)

        for attenuation in [fade, 26.0, [26.0], np.full((1, 2, 1), 26.0)]:
            np.testing.assert_allclose(
                compute_station_link_rates(
                    positions, [0], [0], transmitter, receiver, 10, attenuation
                ),
                [[[faded], [0]]],
            )
        # two dimensions are ambiguous, and a station's array must fit them
        for attenuation in [np.full((1, 1), 26.0), [26.0, 26.0]]:
            with self.assertRaises(ValueError):
                compute_station_link_rates(
                    positions, [0], [0], transmitter, receiver, 10, attenuation
                )
        # a table's functions must fit the stations and times, and a table
        # itself (taking a percentage, not a time) is refused
        table = AttenuationTable([10, 90], [0.1, 10], np.full((2, 2, 2), 26.0))
        np.testing.assert_allclose(
            compute_station_link_rates(
                positions,
                [0],
                [0],
                transmitter,
                receiver,
                10,
                table.subset([0]).at_samples([[1.0]]),
            ),
            [[[faded], [0]]],
        )
        for attenuation in [
            table,
            table.at_percentage(1),
            table.subset([0]).at_samples([[1.0], [1.0]]),
        ]:
            with self.assertRaises(ValueError):
                compute_station_link_rates(
                    positions, [0], [0], transmitter, receiver, 10, attenuation
                )


def _linear(latitude, longitude, elevation, percentage):
    """An attenuation linear in the cosecant of elevation and the log of percentage."""
    return (
        (1 + np.abs(latitude) / 10 + 0 * np.asarray(longitude))
        / np.sin(np.radians(elevation))
        * (3 - np.log10(percentage))
    )


class TestAttenuation(unittest.TestCase):
    """Tables of attenuation and samples of weather."""

    def test_table(self):
        table = AttenuationTable.from_function(
            _linear, [0, 20, -40], [0, 10, 20], [10, 30, 90], [0.01, 1, 100]
        )
        self.assertEqual(table.attenuations.shape, (3, 3, 3))
        self.assertEqual(len(table), 3)
        elevation, station, percentage = [15, 45, 70], [0, 1, 2], [0.1, 5, 0.5]
        expected = _linear(np.array([0, 20, -40]), 0, elevation, percentage)
        np.testing.assert_allclose(table(elevation, station, percentage), expected)
        # clipped to the table's ranges
        np.testing.assert_allclose(
            table(5, 1, [1e-5, 100]), _linear(20, 0, 10, np.array([0.01, 100]))
        )
        np.testing.assert_allclose(
            table.subset([2, 0])([30, 30], [0, 1], 1),
            _linear(np.array([-40, 0]), 0, 30, 1),
        )
        at = table.at_percentage(1)
        np.testing.assert_allclose(at(np.array([30]), np.array([1]), 0), [3 * 2 * 3])
        samples = table.at_samples([[1, 100, 0.01], [100, 1, 1]])
        np.testing.assert_allclose(
            samples(np.array([90, 90]), np.array([0, 1]), 1), [1, 3 * 3]
        )
        # tables of arrays compare and hash by identity
        self.assertEqual(table, table)
        self.assertNotEqual(table, table.subset(range(len(table))))
        self.assertEqual(len({table, table}), 1)
        with self.assertRaises(ValueError):
            table.at_samples([[1, 1]])
        with self.assertWarns(UserWarning):
            table.subset([0]).at_samples([[0.001], [1]])
        with self.assertRaises(ValueError):
            AttenuationTable([30, 10], [1, 2], np.zeros((1, 2, 2)))
        with self.assertRaises(ValueError):
            AttenuationTable([10, 30], [1, 200], np.zeros((1, 2, 2)))
        with self.assertRaises(ValueError):
            AttenuationTable([10, 30], [1, 2], np.zeros((1, 3, 2)))
        with self.assertRaises(ValueError):
            AttenuationTable.from_function(_linear, [0, 1], [0], [10, 30], [1, 2])

    def test_samples(self):
        # independent times (days apart) and stations: uniform percentages
        days = [START + timedelta(days=i) for i in range(400)]
        far = sample_exceedances(
            days, np.arange(-60, 61, 10), np.arange(13) * 25, seed=1
        )
        self.assertEqual(far.shape, (400, 13))
        self.assertTrue(np.all((far > 0) & (far < 100)))
        self.assertAlmostEqual(np.mean(far < 5), 0.05, delta=0.01)
        self.assertAlmostEqual(np.mean(far < 50), 0.5, delta=0.03)
        np.testing.assert_array_equal(
            far,
            sample_exceedances(
                days, np.arange(-60, 61, 10), np.arange(13) * 25, seed=1
            ),
        )
        # correlated in time (seconds apart) and among nearby stations
        seconds = [START + timedelta(seconds=10 * i) for i in range(2000)]
        near = sample_exceedances(seconds, [0, 0.01, 30], [0, 0, 0], seed=2)
        z = ndtri(1 - near / 100)
        self.assertGreater(np.corrcoef(z[:-1, 0], z[1:, 0])[0, 1], 0.99)
        self.assertGreater(np.corrcoef(z[:, 0], z[:, 1])[0, 1], 0.9)
        self.assertAlmostEqual(correlate_rain(0), 1)
        self.assertLess(correlate_rain(3300e3), 1e-6)
        alone = sample_exceedances(
            seconds[:5], [0, 0], [0, 0], correlation=None, seed=3
        )
        self.assertFalse(np.allclose(alone[:, 0], alone[:, 1]))
        with self.assertRaises(ValueError):
            sample_exceedances(seconds[::-1], [0], [0])
        with self.assertRaises(ValueError):
            sample_exceedances(seconds, [0], [0], rate=0)


class TestDemand(unittest.TestCase):
    """Demand of satellites from population."""

    def test_shared_and_capped(self):
        altitude, elevation = 1200e3, 40.0
        positions = np.array([[_over(0, 0, altitude), _over(0, 4, altitude)]])
        # a cell seen by both, one seen by the first only
        demand = compute_satellite_demand(
            positions, [0, 0], [2, -7], [1000, 500], elevation, rate=1e3
        )
        np.testing.assert_allclose(demand, [[500e3 + 500e3, 500e3]])
        capped = compute_satellite_demand(
            positions, [0, 0], [2, -7], [1000, 500], elevation, rate=1e3, max_rate=600e3
        )
        np.testing.assert_allclose(capped, [[600e3, 500e3]])
        self.assertEqual(
            compute_satellite_demand(
                positions, [60], [0], [1000], elevation, rate=1e3
            ).sum(),
            0,
        )

    def test_fixed_beams(self):
        altitude, elevation = 1200e3, 55.0
        angle = compute_earth_central_angle(altitude, elevation)
        positions = np.array([[_over(0, 0, altitude)]])
        velocities = np.array(
            [[[0.0, 0.0, 7e3]]]
        )  # northward: across track is east-west
        lon = [-0.9 * angle, -0.85 * angle, 0.9 * angle]
        steerable = compute_satellite_demand(
            positions,
            [0, 0, 0],
            lon,
            [1000, 1000, 1000],
            elevation,
            rate=1e3,
            max_rate=1.6e6,
        )
        self.assertAlmostEqual(steerable[0, 0], 1.6e6)
        fixed = compute_satellite_demand(
            positions,
            [0, 0, 0],
            lon,
            [1000, 1000, 1000],
            elevation,
            rate=1e3,
            max_rate=1.6e6,
            beams=4,
            velocities=velocities,
        )
        # the western beam holds two cells, capped at 0.4e6; the eastern one 1e6, capped too
        self.assertAlmostEqual(fixed[0, 0], 0.8e6)
        with self.assertRaises(ValueError):
            compute_satellite_demand(
                positions, [0], [0], [1], elevation, rate=1, beams=2
            )
        with self.assertRaises(ValueError):
            compute_satellite_demand(positions, [0], [0], [1, 2], elevation, rate=1)


class TestSiting(unittest.TestCase):
    """Greedy choice of covering sites."""

    def test_greedy(self):
        in_view = np.array(
            [[1, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1]], dtype=bool
        )
        selection = select_covering_sites(in_view, 3)
        np.testing.assert_array_equal(selection.order, [0, 1, 2])
        np.testing.assert_allclose(selection.coverage, [0.6, 0.8, 1.0])
        self.assertNotEqual(selection, select_covering_sites(in_view, 3))
        self.assertEqual(len({selection}), 1)
        weighted = select_covering_sites(in_view, 2, weights=[0, 0, 0, 1, 5])
        np.testing.assert_array_equal(weighted.order, [2, 1])
        np.testing.assert_allclose(weighted.coverage, [5 / 6, 1.0])
        # positions of several axes
        self.assertEqual(
            len(select_covering_sites(in_view.reshape(5, 1, 3), 1).order), 1
        )
        with self.assertRaises(ValueError):
            select_covering_sites(in_view, 4)


class TestGrid(unittest.TestCase):
    """Inter-satellite links of Walker constellations."""

    def _walker(self, configuration, planes=3, per_plane=4, spacing=0):
        return WalkerConstellation(
            name="w",
            configuration=configuration,
            orbit=CircularOrbit(altitude=1000e3, inclination=60, epoch=START),
            number_satellites=planes * per_plane,
            number_planes=planes,
            relative_spacing=spacing,
        )

    def test_delta(self):
        links = get_grid_links(self._walker("delta", spacing=1))
        self.assertEqual(len(links), 24)
        pairs = {tuple(link) for link in links}
        self.assertIn((0, 1), pairs)
        self.assertIn((0, 3), pairs)  # the ring of a plane closes
        self.assertIn((0, 4), pairs)
        self.assertIn(
            (1, 8), pairs
        )  # the last plane's satellite 0 to the first's satellite 1
        self.assertNotIn((0, 8), pairs)

    def test_star(self):
        links = get_grid_links(self._walker("star"))
        self.assertEqual(len(links), 12 + 8)
        self.assertEqual(
            len(get_grid_links(self._walker("star"), cross_plane=False)), 12
        )
        self.assertEqual(
            len(get_grid_links(self._walker("star", planes=1, per_plane=2))), 1
        )

    def test_uneven(self):
        walker = WalkerConstellation(
            name="w",
            orbit=CircularOrbit(altitude=1000e3, inclination=60, epoch=START),
            number_satellites=7,
            number_planes=2,
        )
        with self.assertRaises(ValueError):
            get_grid_links(walker)


class TestThroughput(unittest.TestCase):
    """Maximum flows over networks of satellites and stations."""

    def test_links(self):
        demand = np.array([[10e6, 5e6, 0.0]])
        rates = np.array([[[0.0], [0.0], [8e6]]])
        line = [[0, 1], [1, 2]]
        self.assertEqual(compute_network_throughput(demand, rates)[0], 0)
        self.assertAlmostEqual(
            compute_network_throughput(demand, rates, line, 4e6)[0], 4e6
        )
        self.assertAlmostEqual(
            compute_network_throughput(demand, rates, line, 100e6)[0], 8e6
        )
        with self.assertRaises(ValueError):
            compute_network_throughput(demand, rates, line)
        # links checked: in range, distinct, once in either order
        for bad in [[[0, 3]], [[-1, 0]], [[1, 1]], [[0, 1], [1, 0]], [[0, 1, 2]]]:
            with self.assertRaises(ValueError):
                compute_network_throughput(demand, rates, bad, 4e6)
        with self.assertRaises(ValueError):
            compute_network_throughput(demand, rates, [[0.0, 1.0]], 4e6)
        self.assertEqual(
            compute_network_throughput(demand, rates, np.zeros((0, 2), int), 4e6)[0], 0
        )

    def test_antennas(self):
        # two satellites in view of one station
        demand = np.array([[10e6, 10e6]])
        rates = np.array([[[6e6], [6e6]]])
        self.assertAlmostEqual(compute_network_throughput(demand, rates)[0], 12e6)
        self.assertAlmostEqual(
            compute_network_throughput(demand, rates, station_antennas=1)[0], 6e6
        )
        # one satellite in view of two stations
        demand = np.array([[20e6]])
        rates = np.array([[[6e6, 5e6]]])
        self.assertAlmostEqual(compute_network_throughput(demand, rates)[0], 6e6)
        self.assertAlmostEqual(
            compute_network_throughput(demand, rates, satellite_antennas=2)[0], 11e6
        )
        self.assertAlmostEqual(
            compute_network_throughput(demand, rates, satellite_antennas=None)[0], 11e6
        )

    def test_checks(self):
        with self.assertRaises(ValueError):
            compute_network_throughput(np.zeros((2, 3)), np.zeros((2, 2, 1)))
        with self.assertRaises(ValueError):
            compute_network_throughput(
                np.array([[1e18]]), np.array([[[1e18]]]), resolution=1
            )
        for demand, rates in [([[np.nan]], [[[1.0]]]), ([[1.0]], [[[np.inf]]])]:
            with self.assertRaises(ValueError):
                compute_network_throughput(demand, rates)
        with self.assertRaises(ValueError):
            compute_network_throughput(
                np.ones((1, 2)), np.ones((1, 2, 1)), [[0, 1]], np.nan
            )


if __name__ == "__main__":
    unittest.main()
