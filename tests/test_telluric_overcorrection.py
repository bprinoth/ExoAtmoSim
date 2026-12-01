import unittest
import numpy as np
from exoatmosim.telluric_correction.masking import overcorrection_mask

class OvercorrectionTests(unittest.TestCase):
    def test_positive_only(self):
        w=2160*np.exp(np.arange(12)/299792.458)
        t=np.ones(12); t[3:7]=.7
        r=np.array([0,0,6,6,-6,2,6,6,0,0,8,0.])
        c=np.ones(12); f=np.array([1,1,1.1,1.1,.9,1.1,1.01,1.1,1,1,1.2,1.])
        keep=np.ones(12,bool); keep[2]=False
        protected=np.zeros(12,bool); protected[7]=True
        mask=overcorrection_mask(w,keep,t,r,f,c,protected=protected)
        np.testing.assert_array_equal(np.flatnonzero(mask),[3])
