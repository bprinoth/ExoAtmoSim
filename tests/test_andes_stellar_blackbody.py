"""ANDES stellar blackbody continuum regression tests."""
import unittest
import numpy as np
from exoatmosim.stellar_spectra import blackbody_stellar_spectrum


class BlackbodyStellarTests(unittest.TestCase):
    def test_wien_peak_and_units(self):
        wave = np.linspace(300., 1800., 10001)
        result = blackbody_stellar_spectrum(5772., wave)
        self.assertEqual(result.wavelength_medium, 'air')
        self.assertEqual(result.source, 'blackbody')
        self.assertTrue(np.all(result.flux_erg_s_cm2_nm > 0))
        # For a solar-temperature blackbody the B_lambda peak is ~502 nm.
        peak = result.wavelength_nm[np.argmax(result.flux_erg_s_cm2_nm)]
        self.assertAlmostEqual(peak, 502., delta=5.)
        # Integral of the Planck continuum should approach sigma*T^4.
        from scipy.constants import Stefan_Boltzmann
        bolometric = Stefan_Boltzmann * 5772.**4 * 1e3
        integrated = np.trapz(result.flux_erg_s_cm2_nm, wave)
        self.assertGreater(integrated / bolometric, .65)
        self.assertLess(integrated / bolometric, 1.)

    def test_bad_temperature_and_nonmonotonic_wavelength(self):
        wave = np.linspace(400, 900, 100)
        for temperature in (0., -5., float('nan')):
            with self.assertRaises(ValueError):
                blackbody_stellar_spectrum(temperature, wave)
        with self.assertRaises(ValueError):
            blackbody_stellar_spectrum(5000, wave[::-1])
