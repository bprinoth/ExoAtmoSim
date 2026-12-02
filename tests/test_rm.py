"""Synthetic tests for the RM forward model."""
import unittest
import numpy as np
from exoatmosim.rm.rv import C, broaden, fit_rv, log_doppler


class RVTests(unittest.TestCase):
    def test_injected_velocities(self):
        x=np.linspace(np.log(2150),np.log(2152),12000)
        y=np.ones_like(x)
        for center in np.linspace(x[1000],x[-1000],9):
            y-=.25*np.exp(-.5*((x-center)*C/2)**2)
        template=broaden(np.exp(x),y,6.509,110000)
        w=np.linspace(2150.15,2151.85,2048)
        sigma=np.full(w.shape,.002)
        mask=np.arange(w.size)%7!=0
        for amplitude in (0.,.01,.02,.04,-.04):
            v=3.707751+amplitude
            f=np.interp(np.log(w)-log_doppler(v)-log_doppler(.25)+log_doppler(-8.),*template)
            f*=1+.1*np.linspace(-1,1,w.size)
            result=fit_rv(w,f,sigma,mask,template,berv=-8.,drift=.25,guess=3.7)
            self.assertAlmostEqual(result["rv_ms"],v*1000,delta=.5)
            self.assertGreater(result["error_ms"],0)

    def test_invalid_rotation(self):
        with self.assertRaises(ValueError):
            broaden(np.arange(1.,10.),np.ones(9),np.nan,100000)

    def test_insufficient_pixels(self):
        w=np.linspace(2150,2152,20)
        with self.assertRaises(ValueError):
            fit_rv(w,np.ones(20),np.ones(20),np.ones(20,bool),
                   (np.log(w),np.ones(20)),berv=0,drift=0,guess=0)


if __name__=="__main__":
    unittest.main()
