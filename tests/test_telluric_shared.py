import unittest
import numpy as np
from exoatmosim.telluric_correction.io import Order
from exoatmosim.telluric_correction.fitting import fit_order

class SharedAtmosphereTests(unittest.TestCase):
    def test_fixed_columns_and_adaptive_anchors(self):
        wave=np.exp(np.linspace(np.log(2159.5),np.log(2164.5),8000))
        w=np.linspace(2160,2164,600)
        tau=np.array([.08+.15*np.exp(-.5*((wave-2162)/.025)**2)])
        flux=np.exp(-1.5*1.2*np.interp(w,wave,tau[0]))
        order=Order(2,'05_01',w,flux,np.full_like(w,.005))
        result=fit_order(order,wave,tau,airmass=1.5,stage=2,
                         fixed_columns=[1.2],adaptive_anchors=True,
                         robust=True,spline_spacing_nm=1.,
                         resolution_bounds=(80000.,130000.))
        self.assertTrue(result['success'])
        self.assertAlmostEqual(result['parameters'][0],1.2,places=12)
        self.assertLess(result['anchor_threshold'],.99)
        self.assertGreaterEqual(result['anchor_threshold'],.2)
        self.assertGreater(np.nansum(result['continuum_anchor_mask']),0)
