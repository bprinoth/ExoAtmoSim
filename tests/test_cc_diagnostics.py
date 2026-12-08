import numpy as np
from exoatmosim.cc_diagnostics import rv_tracks, phase_ab, zmap

def test_rv_tracks():
    p,s=rv_tracks(np.array([0.,np.pi/2]),np.array([10.,20.]),.2,np.pi/2,100.,5.)
    np.testing.assert_allclose(p,[-5.,85.],atol=1e-10)
    np.testing.assert_allclose(s,[-5.,-15.])

def test_stationary_ccf():
    wave=np.linspace(2.29,2.31,3001)
    depth=np.exp(-.5*((wave-2.3)/.000025)**2)
    wl=np.linspace(2.295,2.305,501)
    rv=np.arange(-30.,31.)
    residual=-np.interp(wl,wave,depth)[None,:]+0.5
    sigma=np.ones_like(residual)*.01
    A,B=phase_ab(wave,depth,wl,residual,sigma,rv)
    assert rv[np.nanargmax(zmap(A,B))]==0
    np.testing.assert_allclose(A[0,30],B[0,30],rtol=1e-9)
