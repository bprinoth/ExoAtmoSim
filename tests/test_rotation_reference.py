import numpy as np
from exoatmosim.observing.rotation_reference import rotational_quadrature,rotated_spectrum
from exoatmosim.observing.native_pixel_forward import C


def test_gray_kernel():
    for eps in (0.,.4,1.):
        v,w=rotational_quadrature(3.,eps,64)
        np.testing.assert_allclose(w.sum(),1.,atol=1e-14)
        np.testing.assert_allclose(w@v,0.,atol=1e-14)
        # Uniform disk second moment = vsini^2/4; linear LD modifies it.
        np.testing.assert_allclose(w@(v*v),9*(15-7*eps)/(60*(1-eps/3)),rtol=1e-12)


def test_rotation_preserves_flat_and_line_area():
    x=np.log(2450.)+np.linspace(-30,30,12001)/C
    f=lambda x:1-.4*np.exp(-.5*((x-np.log(2450.))*C/.7)**2)
    flat=rotated_spectrum(lambda x:np.ones_like(x),3.)(x)
    np.testing.assert_allclose(flat,1.,atol=1e-14)
    y=rotated_spectrum(f,3.,n=64)(x)
    integrate=getattr(np,"trapezoid",None)
    if integrate is None: integrate=np.trapz
    np.testing.assert_allclose(integrate(1-y,x),integrate(1-f(x),x),rtol=1e-9)
    assert y.min()>f(x).min()


def test_zero_rotation():
    x=np.linspace(7.,8.,30)
    np.testing.assert_array_equal(rotated_spectrum(np.sin,0.)(x),np.sin(x))
