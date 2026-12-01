import unittest
import numpy as np
from exoatmosim.profiles import AbundanceProfile
from exoatmosim.poseidon import redistribute_unsupported_file_species


class UnsupportedFileSpeciesTests(unittest.TestCase):
    def test_conservation_and_source_preservation(self):
        for bulk in ('O2', 'CO2', 'He'):
            with self.subTest(bulk=bulk):
                original = AbundanceProfile([1e-5, 1.0], {
                    bulk: [0.8, 0.7], 'H2O': [0.1, 0.1],
                    'H2SO4': [0.03, 0.15], 'S2': [0.07, 0.05],
                }, (bulk,))
                with self.assertWarnsRegex(UserWarning, 'maximum transferred VMR'):
                    result = redistribute_unsupported_file_species(original)
                self.assertEqual(set(result.mixing_ratios), {bulk, 'H2O'})
                np.testing.assert_allclose(result.mixing_ratios[bulk], [0.9, 0.9])
                np.testing.assert_array_equal(result.mixing_ratios['H2O'], original.mixing_ratios['H2O'])
                np.testing.assert_allclose(sum(result.mixing_ratios.values()),
                                           sum(original.mixing_ratios.values()))
                np.testing.assert_array_equal(original.mixing_ratios[bulk], [0.8, 0.7])
                self.assertIn('S2', original.mixing_ratios)

    def test_other_species_are_not_silently_removed(self):
        profile = AbundanceProfile([1e-5, 1.0], {
            'O2': [0.9, 0.9], 'unknown': [0.1, 0.1]}, ('O2',))
        self.assertIs(redistribute_unsupported_file_species(profile), profile)

    def test_ambiguous_bulk_rejected(self):
        profile = AbundanceProfile([1e-5, 1.0], {
            'H2': [0.7, 0.7], 'He': [0.2, 0.2], 'S2': [0.1, 0.1]}, ('H2', 'He'))
        with self.assertRaisesRegex(ValueError, 'exactly one bulk species'):
            redistribute_unsupported_file_species(profile)
