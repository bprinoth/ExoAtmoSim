"""Regression tests for the consolidated NASA config generator."""
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from exoatmosim.config import Config
from exoatmosim.nasa import format_science_config, load_site_config, parameters_from_row


class GeneratorTests(unittest.TestCase):
    def test_generates_workflow_without_deprecated_mock(self):
        cfg = Config.from_text(format_science_config({'P': 2.7, 'ecc': 0, 'omega': 90}))
        self.assertEqual(cfg['tp_profile'], 'isothermal')
        self.assertEqual(cfg['chemistry'], 'fastchem')
        self.assertEqual(cfg['fastchem_condensation'], 'False')
        self.assertEqual(cfg['rv_plot_extent'], '200')
        self.assertEqual(cfg['tellurics'], 'False')
        self.assertEqual(cfg['pwv'], '2.0')
        self.assertEqual(cfg['pwv_sigma'], '0.1')
        self.assertFalse(any(k.startswith('telfit_') for k in cfg))
        self.assertIn('Observing atmosphere and tellurics',
                      format_science_config({'P': 2.7}))
        self.assertLess(format_science_config({'P': 2.7}).index('# --- Orbital velocities'),
                        format_science_config({'P': 2.7}).index('# --- Observing atmosphere'))
        self.assertEqual(cfg['P'], '2.7')
        self.assertNotIn('mock_snr', cfg)
        self.assertNotIn('mock_n_exposures', cfg)
        self.assertNotIn('rvtrace_path', cfg)
        self.assertNotIn('poseidon_path', cfg)

    def test_missing_orbit_defaults(self):
        for row in ({}, {'pl_orbeccen': float('nan'), 'pl_projobliq': float('nan')}):
            with self.subTest(row=row):
                params = parameters_from_row(row)
                self.assertEqual(params['ecc'], 0.0)
                self.assertEqual(params['omega'], 90.0)
                self.assertEqual(params['lampoo'], 0.0)

    def test_circular_orbit_overrides_catalogue_omega(self):
        params = parameters_from_row({'pl_orbeccen': 0.0, 'pl_orblper': 210.0,
                                      'pl_projobliq': -15.0})
        self.assertEqual(params['omega'], 90.0)
        self.assertEqual(params['lampoo'], -15.0)

    def test_eccentric_orbit_preserves_catalogue_omega(self):
        params = parameters_from_row({'pl_orbeccen': 0.3, 'pl_orblper': 210.0})
        self.assertEqual(params['ecc'], 0.3)
        self.assertEqual(params['omega'], 210.0)

    def test_missing_derived_parameters(self):
        row = {'pl_radj': 1.0, 'pl_bmassj': 1.0, 'st_rad': 1.0,
               'st_mass': 1.0, 'pl_orbper': 365.25, 'pl_orbsmax': 1.0,
               'pl_orbincl': 90.0, 'pl_orbeccen': 0.0}
        for missing in ({}, dict.fromkeys(('pl_ratror', 'pl_ratdor', 'pl_rvamp', 'st_vsin'), float('nan'))):
            with self.subTest(missing=missing):
                params = parameters_from_row({**row, **missing})
                self.assertAlmostEqual(params['RpRstar'], 0.10276, places=4)
                self.assertAlmostEqual(params['aRstar'], 215.032, places=2)
                self.assertAlmostEqual(params['K'], 0.0284148, places=6)
                self.assertEqual(params['vsini'], 1.0)

    def test_preserve_measured_derived_parameters(self):
        params = parameters_from_row({'pl_ratror': 0.05, 'pl_ratdor': 12.0,
                                      'pl_rvamp': 0.012, 'st_vsin': 0.0})
        self.assertEqual(params['RpRstar'], 0.05)
        self.assertEqual(params['aRstar'], 12.0)
        self.assertEqual(params['K'], 0.012)
        self.assertEqual(params['vsini'], 0.0)

    def test_insufficient_inputs_remain_undefined(self):
        import math
        params = parameters_from_row({'st_rad': 0.0, 'pl_orbper': 0.0})
        for key in ('RpRstar', 'aRstar', 'K'):
            self.assertTrue(math.isnan(params[key]))

    def test_textual_missing_catalogue_values(self):
        for missing in ('nan', ' NaN ', b'nan', '', '--', 'None', 'null'):
            with self.subTest(missing=missing):
                params = parameters_from_row({'pl_projobliq': missing,
                                              'pl_orbeccen': missing,
                                              'st_vsin': missing})
                self.assertEqual(params['lampoo'], 0.0)
                self.assertEqual(params['ecc'], 0.0)
                self.assertEqual(params['omega'], 90.0)
                self.assertEqual(params['vsini'], 1.0)

    def test_numeric_catalogue_strings(self):
        params = parameters_from_row({'pl_projobliq': '-15.0',
                                      'pl_orbeccen': '0.3',
                                      'pl_orblper': '210',
                                      'st_spectype': 'M3V'})
        self.assertEqual(params['lampoo'], -15.0)
        self.assertEqual(params['ecc'], 0.3)
        self.assertEqual(params['omega'], 210.0)
        self.assertEqual(params['stellar_type'], 'M3V')

    def test_astropy_masked_catalogue_quantities(self):
        import astropy.units as u
        from astropy.utils.masked import Masked
        import numpy as np
        from exoatmosim.nasa import _value

        for missing in (Masked(float('nan') * u.deg, mask=True),
                        Masked(42.0 * u.deg, mask=True),
                        Masked(float('nan') * u.deg, mask=False)):
            with self.subTest(missing=repr(missing)):
                params = parameters_from_row({'pl_projobliq': missing})
                self.assertEqual(params['lampoo'], 0.0)

        row = {'pl_projobliq': Masked(-15.0 * u.deg, mask=False),
               'pl_rvamp': Masked(30.0 * u.m / u.s, mask=False),
               'st_vsin': Masked(42.0 * u.km / u.s, mask=True),
               'pl_orbeccen': Masked(float('nan') * u.dimensionless_unscaled, mask=True)}
        params = parameters_from_row(row)
        self.assertEqual(params['lampoo'], -15.0)
        self.assertAlmostEqual(params['K'], 0.03)
        self.assertEqual(params['vsini'], 1.0)
        self.assertEqual(params['ecc'], 0.0)
        self.assertEqual(params['omega'], 90.0)
        self.assertEqual(_value({'x': np.array(float('nan'))}, 'x', default=7), 7)

    def test_default_observation_cadence(self):
        params = parameters_from_row({})
        self.assertEqual(params['readout'], 5)
        self.assertEqual(params['exposure_time'], 100)

    def test_site_keys(self):
        with TemporaryDirectory() as d:
            path = Path(d) / 'site.conf'
            path.write_text('poseidon_input_data /data/POSEIDON_inputs/inputs\n'
                            'pysyn_cdbs /data/POSEIDON_inputs/inputs/stellar_grids\n')
            cfg = Config.from_text(format_science_config({'P': 1}, site_values=load_site_config(path)))
            self.assertEqual(cfg['poseidon_input_data'], '/data/POSEIDON_inputs/inputs')
            path.write_text('mock_snr 10\n')
            with self.assertRaises(ValueError):
                load_site_config(path)

    def test_instrument_override_preserves_all_science(self):
        cfg = Config.from_text(format_science_config({'P': 3, 'ecc': 0.3, 'omega': 210}))
        cfg.set('instrument', 'CRIRES_K')
        self.assertEqual(cfg['ecc'], '0.3')
        self.assertEqual(cfg['omega'], '210')
        self.assertEqual(cfg['instrument'], 'CRIRES_K')

if __name__ == '__main__':
    unittest.main()
