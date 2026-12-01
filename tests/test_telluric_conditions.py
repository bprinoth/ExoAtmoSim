import unittest
from exoatmosim.telluric_correction.conditions import exposure_conditions, night_value

class ConditionsTests(unittest.TestCase):
    def test_measured_start_end(self):
        row=exposure_conditions({'ESO TEL AMBI IWV START':1.2,
            'ESO TEL AMBI IWV END':1.8,'ESO TEL AMBI PRES START':740.,
            'ESO TEL AMBI PRES END':742.,'ESO TEL AIRM START':1.2,
            'ESO TEL AIRM END':1.4,'ESO TEL GEOELEV':2635.})
        self.assertAlmostEqual(row['pwv_mm'],1.5)
        self.assertAlmostEqual(row['pressure_hpa'],741.)
        self.assertAlmostEqual(row['airmass'],1.3)
        self.assertEqual(row['altitude_m'],2635.)
        self.assertEqual(len(row['pwv_mm_header_keys']),2)

    def test_missing_and_invalid_measurements(self):
        row=exposure_conditions({'ESO TEL AMBI IWV START':-1.})
        self.assertIsNone(row['pwv_mm'])
        with self.assertRaises(ValueError):
            night_value([row],'pwv_mm')
        self.assertEqual(night_value([row],'pwv_mm',2.),2.)
        with self.assertRaises(ValueError):
            night_value([row],'pwv_mm',float('nan'))

    def test_nightly_median(self):
        self.assertEqual(night_value([{'pwv_mm':v} for v in (1.,5.,2.)],'pwv_mm'),2.)
