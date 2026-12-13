import unittest

import numpy as np

from tatc.schemas import LinkMode, Receiver, ShannonModem, Transmitter, get_link_modes
from tatc.utils import (
    combine_carrier_ratios,
    compute_antenna_gain,
    compute_atmospheric_loss,
    compute_carrier_to_noise_and_interference_density,
    compute_carrier_to_noise_density,
    compute_free_space_path_loss,
    compute_link_rate,
    compute_mode_rate,
    compute_shannon_rate,
    compute_sky_noise_temperature,
    get_band,
    get_eirp,
    get_frequency,
    get_g_over_t,
)
from tatc.utils.link_budget import _load_table


class TestLinkBudget(unittest.TestCase):
    def test_path_loss(self):
        """
        Tests free-space path loss against 92.45 + 20 log10(km) + 20 log10(GHz).
        """
        self.assertAlmostEqual(
            compute_free_space_path_loss(2574e3, 8.16e9),
            92.45 + 20 * np.log10(2574) + 20 * np.log10(8.16),
            delta=0.01,
        )
        losses = compute_free_space_path_loss([1e6, 2e6], 8e9)
        self.assertAlmostEqual(losses[1] - losses[0], 20 * np.log10(2), places=9)

    def test_antenna_gain(self):
        """
        Tests the gain of a parabolic antenna.
        """
        # efficiency 1: (pi D / lambda) ** 2
        wavelength = 299792458.0 / 8e9
        self.assertAlmostEqual(
            compute_antenna_gain(1, 8e9, 1),
            20 * np.log10(np.pi / wavelength),
            places=9,
        )
        self.assertAlmostEqual(
            compute_antenna_gain(1, 8e9, 0.5) - compute_antenna_gain(1, 8e9, 1),
            10 * np.log10(0.5),
            places=9,
        )

    def test_atmospheric_loss(self):
        """
        Tests the scaling of atmospheric loss by elevation.
        """
        self.assertAlmostEqual(compute_atmospheric_loss(90, 0.1), 0.1)
        self.assertAlmostEqual(compute_atmospheric_loss(30, 0.1), 0.2)
        # held at the minimum elevation
        np.testing.assert_allclose(
            compute_atmospheric_loss([0, 5], 0.1),
            0.1 / np.sin(np.radians(5)),
        )

    def test_aqua_direct_broadcast(self):
        """
        Tests a published link budget: the 15 Mbps X-band direct broadcast of
        EOS Aqua (GSFC 422-11-19-11, Appendix A, Table A-2), whose received
        Eb/N0 is 15.8 dB at 5 degrees elevation (2574 km) and 18.9 dB at 90
        degrees (705 km), with a nominal margin of 5.7 and 8.8 dB.
        """
        cases = [
            # EIRP, range, atmospheric and polarization losses, G/T, Eb/N0, margin
            (17.8, 2574e3, 0.5, 0.4, 21.0, 15.8, 5.7),
            (6.9, 705e3, 0.05, 0.6, 23.4, 18.9, 8.8),
        ]
        for eirp, distance, atmosphere, polarization, g_over_t, ebn0, margin in cases:
            cn0 = compute_carrier_to_noise_density(
                eirp,
                compute_free_space_path_loss(distance, 8.16e9),
                g_over_t,
                atmosphere + polarization,
            )
            self.assertAlmostEqual(cn0 - 10 * np.log10(15e6), ebn0, delta=0.1)
            # required 6.8 dB (BER 1e-3, uncoded) with 3.3 dB implementation loss
            mode = LinkMode(data_rate=15e6, required_ebn0=6.8 + 3.3)
            self.assertEqual(compute_mode_rate(cn0, [mode], margin - 0.15), 15e6)
            self.assertEqual(compute_mode_rate(cn0, [mode], margin + 0.15), 0)

    def test_aqua_link_rate(self):
        """
        Tests the rate of the Aqua link at 5 degrees elevation with schemas,
        with the atmospheric loss scaled from zenith, within 0.5 dB of the
        published margin.
        """
        receiver = Receiver(band="X", g_over_t=21.0, zenith_attenuation=0.05)
        for margin, rate in [(5.2, 15e6), (6.2, 0)]:
            transmitter = Transmitter(
                band="X",
                frequency=8.16e9,
                power=10**1.4,
                antenna_gain=6.8 - 3.0,
                losses=0.4,
                margin=margin,
                modes=[LinkMode(data_rate=15e6, required_ebn0=6.8 + 3.3)],
            )
            self.assertAlmostEqual(get_eirp(transmitter), 17.8, places=6)
            self.assertEqual(compute_link_rate(transmitter, receiver, 2574e3, 5), rate)

    def test_mode_rate(self):
        """
        Tests that the fastest mode that closes is used.
        """
        modes = [
            LinkMode(data_rate=10e6, required_ebn0=2),
            LinkMode(data_rate=100e6, required_ebn0=6),
        ]
        # 100 Mbps needs 80 + 6 = 86 dB-Hz; 10 Mbps needs 72
        np.testing.assert_array_equal(
            compute_mode_rate([70, 75, 86, 90], modes), [0, 10e6, 100e6, 100e6]
        )
        self.assertEqual(compute_mode_rate(86, modes, margin=1), 10e6)

    def test_shannon_rate(self):
        """
        Tests a modem following the capacity of its channel less a gap.
        """
        modem = ShannonModem(bandwidth=1e6, gap=0)
        # S/N = 1 (0 dB): 1 bit/s/Hz
        self.assertAlmostEqual(compute_shannon_rate(60, modem), 1e6)
        capped = ShannonModem(bandwidth=1e6, gap=0, max_spectral_efficiency=0.5)
        self.assertAlmostEqual(compute_shannon_rate(60, capped), 0.5e6)
        self.assertLess(compute_shannon_rate(60, modem, margin=3), 1e6)

    def test_link_rate(self):
        """
        Tests link rates with and without what a budget needs.
        """
        transmitter = Transmitter(
            band="X",
            eirp=10,
            modes=get_link_modes("dvb-s2", 50e6),
            max_data_rate=150e6,
        )
        receiver = Receiver(band="X", g_over_t=30)
        rates = compute_link_rate(transmitter, receiver, [800e3, 2500e3], [80, 5])
        # decreasing with range, capped by the transmitter
        self.assertGreater(rates[0], rates[1])
        self.assertLessEqual(rates[0], 150e6)
        self.assertGreater(rates[1], 0)
        # without a receiver: the transmitter's highest rate
        self.assertEqual(compute_link_rate(transmitter, None, 1e9), 150e6)
        # capped by the receiver
        capped = Receiver(band="X", g_over_t=30, max_data_rate=20e6)
        self.assertEqual(compute_link_rate(transmitter, capped, 800e3, 80), 20e6)
        # between satellites, without an atmosphere
        self.assertGreaterEqual(
            compute_link_rate(transmitter, receiver, 2500e3),
            compute_link_rate(transmitter, receiver, 2500e3, 5),
        )

    def test_power_and_antenna(self):
        """
        Tests the EIRP of a power into a parabolic antenna and the G/T of an
        antenna and noise temperature.
        """
        transmitter = Transmitter(
            band="Ka", power=10, antenna_diameter=0.5, max_data_rate=1e6
        )
        frequency = get_frequency(transmitter)
        self.assertEqual(frequency, get_band("Ka").frequency)
        self.assertAlmostEqual(
            get_eirp(transmitter), 10 + compute_antenna_gain(0.5, frequency)
        )
        receiver = Receiver(
            band="X", antenna_diameter=11.3, system_noise_temperature=200
        )
        self.assertAlmostEqual(
            get_g_over_t(receiver, 8.2e9),
            compute_antenna_gain(11.3, 8.2e9) - 10 * np.log10(200),
        )


class TestTables(unittest.TestCase):
    def test_bands(self):
        """
        Tests the nominal values of bands and their sources.
        """
        for band in ["S", "X", "Ku", "Ka"]:
            defaults = get_band(band)
            self.assertGreater(defaults.frequency, 1e9)
            self.assertGreater(defaults.zenith_attenuation, 0)
            for source in defaults.sources.values():
                self.assertIn("(https://", source)
        self.assertLess(
            get_band("X").zenith_attenuation, get_band("Ka").zenith_attenuation
        )
        with self.assertRaises(ValueError):
            get_band("L")

    def test_modes(self):
        """
        Tests the modes of standards.
        """
        modes = get_link_modes("dvb-s2", 100e6)
        self.assertEqual(len(modes), 28)
        rates = [mode.data_rate for mode in modes]
        self.assertEqual(rates, sorted(rates))
        # QPSK 1/2: Es/N0 1.00 dB at 0.988858 bits per symbol
        (half,) = get_link_modes("dvb-s2", 100e6, ["QPSK 1/2"])
        self.assertAlmostEqual(half.data_rate, 98.8858e6)
        self.assertAlmostEqual(half.required_ebn0, 1.0 - 10 * np.log10(0.988858))
        (loss,) = get_link_modes("ccsds", 1e6, ["LDPC 7/8 QPSK"], 1.5)
        self.assertAlmostEqual(loss.required_ebn0, 5.5)
        for standard in _load_table("modcods.yml")["standards"].values():
            self.assertIn("(https://", standard["source"])
        with self.assertRaises(ValueError):
            get_link_modes("dvb-s3", 1e6)
        with self.assertRaises(ValueError):
            get_link_modes("dvb-s2", 1e6, ["QPSK 7/8"])

    def test_link_modes_moved(self):
        """
        Test that get_link_modes, moved to tatc.schemas, still imports from
        tatc.utils (deprecated).
        """
        import tatc.utils  # pylint: disable=import-outside-toplevel
        from tatc.utils import link_budget  # pylint: disable=import-outside-toplevel

        for module in (tatc.utils, link_budget):
            with self.subTest(module=module.__name__):
                with self.assertWarnsRegex(DeprecationWarning, "tatc.schemas"):
                    self.assertIs(module.get_link_modes, get_link_modes)

    def test_dvb_s2x(self):
        """
        Tests DVB-S2X's modes, which include DVB-S2's.
        """
        modes = get_link_modes("dvb-s2x", 500e6 / 1.1)
        self.assertEqual(len(modes), 28 + 39)
        names = [mode.name for mode in modes]
        self.assertIn("QPSK 1/2", names)  # of DVB-S2
        self.assertEqual(names[-1], "256APSK 3/4")
        # 256APSK 3/4: Es/N0 19.57 dB at 5.900855 bits per symbol, the 2,682.1 Mbps of
        # SpaceX's gateway uplink of del Portillo, Cameron, and Crawley (2019)
        (fastest,) = get_link_modes("dvb-s2x", 500e6 / 1.1, ["256APSK 3/4"])
        self.assertAlmostEqual(fastest.data_rate / 1e6, 2682.2, places=1)
        self.assertAlmostEqual(fastest.required_ebn0, 19.57 - 10 * np.log10(5.900855))
        # without the modes designed for linear channels
        nonlinear = get_link_modes("dvb-s2x", 500e6 / 1.1, linear=False)
        self.assertEqual(len(nonlinear), 28 + 39 - 13)
        self.assertFalse(any(mode.name.endswith("-L") for mode in nonlinear))
        self.assertEqual(
            len(get_link_modes("dvb-s2x", 1e6, ["16APSK 2/3-L"], linear=False)), 1
        )

    def test_interference(self):
        """
        Tests carrier to noise plus interference.
        """
        # SpaceX's gateway uplink of del Portillo, Cameron, and Crawley (2019): C/N
        # 32.4 dB with C/ACI 27, C/ASI 27, C/XPI 25, and C/3IM 30 dB
        self.assertAlmostEqual(
            combine_carrier_ratios(32.4, 27, 27, 25, 30), 20.59, places=2
        )
        self.assertAlmostEqual(combine_carrier_ratios(10, 10), 10 - 10 * np.log10(2))
        np.testing.assert_allclose(
            combine_carrier_ratios([10, 20], 30), [9.957, 19.586], atol=1e-3
        )
        with self.assertRaises(ValueError):
            combine_carrier_ratios()
        bandwidth = 500e6
        cn0 = 32.4 + 10 * np.log10(bandwidth)
        self.assertAlmostEqual(
            compute_carrier_to_noise_and_interference_density(cn0, 20.89, bandwidth),
            combine_carrier_ratios(32.4, 20.89) + 10 * np.log10(bandwidth),
        )
        with self.assertRaises(ValueError):
            compute_carrier_to_noise_and_interference_density(cn0, 20, 0)

    def test_link_rate_with_interference(self):
        """
        Tests that interference lowers a link's rate, and reproduces a published one.
        """
        modes = get_link_modes("dvb-s2x", 500e6 / 1.1)
        receiver = Receiver(band="Ka", g_over_t=13.6, zenith_attenuation=0)
        clear = Transmitter(
            band="Ka", frequency=28.5e9, eirp=68.4, losses=2.9, margin=0, modes=modes
        )
        interfered = clear.model_copy(
            update={
                "carrier_to_interference": combine_carrier_ratios(27, 27, 25, 30),
                "interference_bandwidth": 500e6,
            }
        )
        self.assertAlmostEqual(
            compute_link_rate(interfered, receiver, 1684e3) / 1e6, 2682.2, places=1
        )
        # a copy bypassing the validator without the bandwidth is refused
        with self.assertRaises(ValueError):
            compute_link_rate(
                clear.model_copy(update={"carrier_to_interference": 20}),
                receiver,
                1684e3,
            )
        # farther, interference and noise together drop the mode before noise alone does
        far = 6000e3
        self.assertLess(
            compute_link_rate(interfered, receiver, far),
            compute_link_rate(clear, receiver, far),
        )
        # a modem's bandwidth serves the interference
        modem = Transmitter(
            band="Ka",
            eirp=60,
            modem=ShannonModem(bandwidth=100e6),
            carrier_to_interference=10,
        )
        self.assertEqual(modem.get_interference_bandwidth(), 100e6)
        self.assertLessEqual(
            compute_link_rate(modem, receiver, 1000e3), 100e6 * np.log2(1 + 10)
        )
        with self.assertRaises(ValueError):
            Transmitter(band="Ka", eirp=60, modes=modes, carrier_to_interference=20)

    def test_link_rate_with_attenuation(self):
        """
        Tests that an attenuation given replaces the clear-sky loss.
        """
        modes = get_link_modes("dvb-s2x", 500e6 / 1.1)
        transmitter = Transmitter(
            band="Ka", frequency=28.5e9, eirp=68.4, margin=0, modes=modes
        )
        receiver = Receiver(band="Ka", g_over_t=13.6)
        # the published 2.9 dB at 40 degrees, as losses or as an attenuation
        lossy = transmitter.model_copy(update={"losses": 2.9})
        clear = Receiver(band="Ka", g_over_t=13.6, zenith_attenuation=0)
        self.assertEqual(
            compute_link_rate(transmitter, receiver, 1684e3, 40, attenuation=2.9),
            compute_link_rate(lossy, clear, 1684e3, 40),
        )
        rates = compute_link_rate(
            transmitter, receiver, [1684e3] * 3, [40] * 3, attenuation=[0, 20, 30]
        )
        self.assertEqual(rates[0], compute_link_rate(transmitter, clear, 1684e3))
        self.assertGreater(rates[0], rates[1])
        self.assertGreater(rates[1], rates[2])

    def test_link_rate_with_external_interference(self):
        """
        Tests that interference outside the carrier's path falls with its fade.
        """
        modes = get_link_modes("dvb-s2x", 500e6 / 1.1)
        receiver = Receiver(band="Ka", g_over_t=13.6)
        fixed = Transmitter(
            band="Ka",
            frequency=28.5e9,
            eirp=68.4,
            margin=0,
            modes=modes,
            interference_bandwidth=500e6,
            carrier_to_interference=combine_carrier_ratios(27, 27, 25, 30),
        )
        external = fixed.model_copy(
            update={
                "carrier_to_interference": combine_carrier_ratios(27, 25, 30),
                "carrier_to_external_interference": 27,
            }
        )
        # the same under a clear sky, at an attenuation equal to it, or between
        # satellites
        clear = compute_atmospheric_loss(40, get_band("Ka").zenith_attenuation)
        for kwargs in [{}, {"attenuation": clear}]:
            self.assertAlmostEqual(
                compute_link_rate(external, receiver, 1684e3, 40, **kwargs),
                compute_link_rate(fixed, receiver, 1684e3, 40, **kwargs),
            )
        self.assertEqual(
            compute_link_rate(external, receiver, 1684e3),
            compute_link_rate(fixed, receiver, 1684e3),
        )
        # a fade lowers the external ratio too: the mode drops sooner
        n = 24
        fades = np.arange(n) / 2 + clear
        held = compute_link_rate(fixed, receiver, [1684e3] * n, [40] * n, fades)
        fading = compute_link_rate(external, receiver, [1684e3] * n, [40] * n, fades)
        self.assertTrue(np.all(fading <= held))
        self.assertTrue(np.any(fading < held))
        with self.assertRaises(ValueError):
            Transmitter(
                band="Ka", eirp=60, modes=modes, carrier_to_external_interference=20
            )

    def test_sky_noise(self):
        """
        Tests the noise an attenuation adds to a ground station's receiver.
        """
        self.assertEqual(compute_sky_noise_temperature(0), 0)
        self.assertAlmostEqual(compute_sky_noise_temperature(10 * np.log10(2)), 275 / 2)
        np.testing.assert_allclose(
            compute_sky_noise_temperature([10, 100], 290), [261, 290], atol=1e-6
        )
        modes = get_link_modes("dvb-s2", 250e6 / 1.1)
        transmitter = Transmitter(
            band="Ku", frequency=13.5e9, eirp=36.7, margin=0, modes=modes
        )
        quiet = Receiver(
            band="Ku",
            antenna_diameter=0.7,
            antenna_efficiency=0.6,
            system_noise_temperature=362.9,
        )
        noisy = quiet.model_copy(update={"medium_temperature": 275})
        # the same under a clear sky; lower in rain
        self.assertEqual(
            compute_link_rate(transmitter, noisy, 1684e3, 40),
            compute_link_rate(transmitter, quiet, 1684e3, 40),
        )
        n = 61
        clear = compute_atmospheric_loss(40, get_band("Ku").zenith_attenuation)
        fades = clear + np.linspace(0, 6, n)
        q = compute_link_rate(transmitter, quiet, [1684e3] * n, [40] * n, fades)
        r = compute_link_rate(transmitter, noisy, [1684e3] * n, [40] * n, fades)
        self.assertTrue(np.all(r <= q))
        self.assertTrue(np.any(r < q))
        # with g_over_t, the temperature serves only the sky noise
        merit = get_g_over_t(quiet, 13.5e9)
        given = Receiver(
            band="Ku",
            g_over_t=merit,
            system_noise_temperature=362.9,
            medium_temperature=275,
        )
        np.testing.assert_allclose(
            compute_link_rate(transmitter, given, [1684e3] * n, [40] * n, fades), r
        )
        # less attenuation than the clear sky's adds no noise, and removes none:
        # a cold receiver keeps its link (rather than a negative temperature)
        cold = Receiver(
            band="Ka", g_over_t=20, system_noise_temperature=80, medium_temperature=275
        )
        uplink = Transmitter(
            band="Ka", frequency=28.5e9, eirp=60, margin=0, modes=modes
        )
        dry = compute_link_rate(uplink, cold, [2000e3] * 3, [15] * 3, [0.0, 0.2, 3.0])
        self.assertTrue(np.all(dry > 0))
        bare = cold.model_copy(update={"medium_temperature": None})
        np.testing.assert_array_equal(
            dry[:2], compute_link_rate(uplink, bare, [2000e3] * 2, [15] * 2, [0.0, 0.2])
        )
        with self.assertRaises(ValueError):
            Receiver(band="Ku", g_over_t=merit, system_noise_temperature=362.9)
        with self.assertRaises(ValueError):
            Receiver(band="Ku", g_over_t=merit, medium_temperature=275)
