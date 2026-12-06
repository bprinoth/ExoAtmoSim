import numpy as np
from exoatmosim.tms import C_KMS, recover_order, interpolate


def test_recover_shifted_planet_line():
    wave = np.linspace(759.8, 760.2, 4001)
    star_rv = np.array([3., 3., 3., 3., 3.])
    planet_rv = np.array([-20., -10., 0., 10., 20.])
    weight = np.array([0., .5, 1., .5, 0.])
    flux = []
    for s, p, w in zip(star_rv, planet_rv, weight):
        star = 1. - .3*np.exp(-((wave/(1+s/C_KMS)-760.04)/.005)**2)
        depth = .002*np.exp(-((wave/(1+p/C_KMS)-760.)/.004)**2)
        flux.append(1e6*star*(1-w*depth))
    flux = np.array(flux)
    target = wave[(wave>759.95)&(wave<760.05)]
    n,p = recover_order(wave,flux,np.full_like(flux,10.),star_rv,planet_rv,weight,target)
    d = n/p
    assert abs(target[np.argmax(d)]-760.) < .0003
    np.testing.assert_allclose(d.max(),.002,rtol=.02)


def test_interpolation_no_extrapolation():
    f,v = interpolate(np.array([1.,2.]),np.array([2.,4.]),np.ones(2),np.array([.5,1.5,2.5]))
    np.testing.assert_allclose(f,[np.nan,3.,np.nan],equal_nan=True)
    np.testing.assert_allclose(v,[np.nan,.5,np.nan],equal_nan=True)
