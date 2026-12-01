import unittest
import numpy as np
from exoatmosim.telluric_correction.masking import quality_mask, INVALID, LOW_TRANSMISSION, TELLURIC_RESIDUAL

class MaskingTests(unittest.TestCase):
    def test_quality_flags(self):
        w=2160*np.exp(np.arange(20)/299792.458)
        valid=np.ones(20,bool); valid[0]=False
        t=np.ones(20); t[5]=.2; t[10]=.9
        r=np.zeros(20); r[10]=6; r[18]=10
        protected=np.zeros(20,bool); protected[11]=True
        flags=quality_mask(w,valid,t,r,protected=protected,grow_kms=1.5)
        self.assertTrue(flags[0]&INVALID)
        self.assertTrue(flags[5]&LOW_TRANSMISSION)
        self.assertTrue(flags[10]&TELLURIC_RESIDUAL)
        self.assertTrue(flags[9]&TELLURIC_RESIDUAL)
        self.assertEqual(flags[11],0)
        self.assertEqual(flags[18],0)
