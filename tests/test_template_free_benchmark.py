import numpy as np
from exoatmosim.template_free_benchmark import C,make_lines,evaluate,measure_width
from exoatmosim.observing.spectral_processing import broaden_spectrum


def test_instrument_fwhm():
    x=np.arange(-30.,30.,.05)
    wave=2450*np.exp(x/C)
    intrinsic=.3
    flux=np.exp(-.5*(x/(intrinsic/2.354820045))**2)
    w,f=broaden_spectrum(wave,flux,resolution=100000)
    got=measure_width(C*np.log(w),f,C*np.log(2450),3.)
    np.testing.assert_allclose(got["fwhm_kms"],np.hypot(intrinsic,C/100000),rtol=.005)


def test_analytic_isolated_width():
    lines=make_lines((2422.,2471.),100000,"isolated",4817)
    c=lines["centers_kms"][0]
    x=c+np.arange(-30.,30.,.025)
    wave=np.exp(x/C)
    y=evaluate(wave,lines)
    got=measure_width(x,y,c,3.)
    np.testing.assert_allclose(got["fwhm_kms"],lines["observed_fwhm_kms"][0],rtol=1e-5)
    integrate=getattr(np,"trapezoid",None)
    if integrate is None: integrate=np.trapz
    np.testing.assert_allclose(integrate(y,x),integrate(evaluate(wave,lines,True),x),rtol=1e-5)


def test_random_forest_reproducibility():
    a=make_lines((2422.,2471.),100000,"forest",123)
    b=make_lines((2422.,2471.),100000,"forest",123)
    c=make_lines((2422.,2471.),100000,"forest",124)
    np.testing.assert_array_equal(a["centers_kms"],b["centers_kms"])
    assert not np.array_equal(a["centers_kms"],c["centers_kms"])
    assert np.any(a["peak_ppm"]<0)
