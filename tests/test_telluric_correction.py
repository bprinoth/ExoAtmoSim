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

    def test_wavelength_stretch_and_lsf(self):
        x = np.linspace(np.log(2158), np.log(2174), 24001)
        wave = np.exp(x)
        tau = np.array([sum(np.exp(-.5*((x-np.log(center))/0.000002)**2)
                            for center in (2160,2161,2163,2165,2167,2169,2171,2172))])
        pixels = x[1000:-1000:10]
        edges = np.r_[pixels[0]-(pixels[1]-pixels[0])/2,
                      (pixels[1:]+pixels[:-1])/2,
                      pixels[-1]+(pixels[-1]-pixels[-2])/2]
        t = np.exp(-2*tau[0])
        dx = np.diff(x).mean()
        sig = 1/(2.35482*100000)
        core = gaussian_filter1d(t,sig/dx,truncate=5.)
        wing = gaussian_filter1d(t,1.8*sig/dx,truncate=5.)
        fraction, asymmetry = .25, 1.0
        offset = asymmetry*sig
        blurred = ((1-fraction)*np.interp(x+fraction*offset,x,core)
                   + fraction*np.interp(x-(1-fraction)*offset,x,wing))
        integral = np.r_[0.,np.cumsum((blurred[1:]+blurred[:-1])*dx/2)]
        mapped = edges-(.2+1.5*(edges-pixels.mean())/np.ptp(pixels))/299792.458
        flux = np.diff(np.interp(mapped,x,integral))/np.diff(mapped)
        sigma = np.full_like(flux,.0005)
        order = Order(2,'05_01',np.exp(pixels),flux,sigma)
        hold = (order.wavelength_nm>2168.8)&(order.wavelength_nm<2169.2)
        results = [fit_order(order,wave,tau,airmass=2,stage=s,
                             fit_mask=~hold,validation_mask=hold)
                   for s in (2,3,4)]
        self.assertTrue(results[-1]['success'])
        self.assertLess(results[1]['train_rms'],results[0]['train_rms'])
        self.assertLess(results[2]['validation_rms'],results[1]['validation_rms'])
        self.assertAlmostEqual(results[2]['stretch_kms'],1.5,delta=.1)
        self.assertAlmostEqual(results[2]['lsf_wing_fraction'],fraction,delta=.05)
        self.assertAlmostEqual(results[2]['lsf_asymmetry_sigma'],asymmetry,delta=.15)
        self.assertLess(results[2]['train_rms'],.1)

    def test_spline_continuum_and_holdout(self):
        x = np.linspace(np.log(2158),np.log(2174),24001)
        wave = np.exp(x)
        tau = np.array([sum(np.exp(-.5*((x-np.log(center))/0.000004)**2)
                            for center in (2161,2163,2165,2167,2169,2171))])
        pixels = x[2000:-2000:20]
        edges = np.r_[pixels[0]-(pixels[1]-pixels[0])/2,
                      (pixels[1:]+pixels[:-1])/2,
                      pixels[-1]+(pixels[-1]-pixels[-2])/2]
        continuum = 1+.02*np.sin((wave-2158)*np.pi/2)
        high = continuum*np.exp(-2*1.1*tau[0])
        blurred = gaussian_filter1d(high,1/(2.35482*100000*np.diff(x).mean()),truncate=5.)
        integral = np.r_[0.,np.cumsum((blurred[1:]+blurred[:-1])*np.diff(x)/2)]
        model = np.diff(np.interp(edges,x,integral))/np.diff(edges)
        sigma = np.full_like(model,.003)
        w = np.exp(pixels)
        hold = (w>2166.8)&(w<2167.2)
        order = Order(2,'05_01',w,model,sigma)
        kw = dict(airmass=2,stage=0,fit_mask=~hold,validation_mask=hold)
        base = fit_order(order,wave,tau,**kw)
        result = fit_order(order,wave,tau,spline_spacing_nm=1.,**kw)
        self.assertTrue(result['success'])
        self.assertLess(result['train_rms'],base['train_rms'])
        self.assertLess(result['validation_rms'],base['validation_rms'])
        self.assertAlmostEqual(result['parameters'][0],1.1,delta=.03)
        self.assertFalse(np.any(result['continuum_anchor_mask'][hold]))
        np.testing.assert_allclose(result['species_transmission'][0],result['transmission'])
