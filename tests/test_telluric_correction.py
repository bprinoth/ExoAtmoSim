import tempfile
from pathlib import Path
import unittest
import numpy as np
from scipy.ndimage import gaussian_filter1d
from exoatmosim.telluric_correction.io import Order
from exoatmosim.telluric_correction.optical_depth import write_library, read_library
from exoatmosim.telluric_correction.fitting import fit_order

class TelluricTests(unittest.TestCase):
    def test_synthetic_recovery(self):
        x = np.linspace(np.log(2158), np.log(2174), 24001)
        w = np.exp(x)
        tau = np.array([sum(np.exp(-.5*((x-np.log(center))/0.000004)**2)
                            for center in centers)
                        for centers in ([2161,2163,2165,2167,2171], [2162,2164,2166,2168,2170])])
        pixels = x[2000:-2000:20]
        edges = np.r_[pixels[0]-(pixels[1]-pixels[0])/2,
                      (pixels[1:]+pixels[:-1])/2,
                      pixels[-1]+(pixels[-1]-pixels[-2])/2]
        t = np.exp(-2*(.7*tau[0]+1.3*tau[1]))
        blurred = gaussian_filter1d(t, 1/(2.35482*100000*np.diff(x).mean()), truncate=5.)
        integral = np.r_[0.,np.cumsum((blurred[1:]+blurred[:-1])*np.diff(x)/2)]
        model = np.diff(np.interp(edges,x,integral))/np.diff(edges)
        rng = np.random.default_rng(42)
        sigma = np.full_like(model,.003)
        order = Order(2,'05_01',np.exp(pixels),model+rng.normal(0,sigma),sigma)
        hold = (np.exp(pixels)>2166.7)&(np.exp(pixels)<2167.3)
        result = fit_order(order,w,tau,airmass=2,stage=0,fit_mask=~hold,validation_mask=hold)
        self.assertTrue(result['success'])
        np.testing.assert_allclose(result['parameters'][:2],[.7,1.3],atol=.03)
        self.assertLess(result['validation_rms'],1.3)
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)/'library.h5'
            write_library(p,w,['H2O','CO2'],tau,{'medium':'vacuum','frame':'topocentric'})
            ww, names, tt, metadata = read_library(p,2159,2173)
            self.assertEqual(names,['H2O','CO2'])
            np.testing.assert_array_equal(tt,tau[:,np.searchsorted(w,ww)])
