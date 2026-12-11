import numpy as np
from scipy.integrate import quad
from exoatmosim.observing.native_pixel_forward import C,forward,pixel_edges,add_noise,interpolator

X0=np.log(2450.)
F=2*np.sqrt(2*np.log(2))


def edges():
    return np.exp(X0+np.arange(-20.,20.1,.8)/C)


def gaussian(x,center,width):
    return np.exp(-.5*((C*(x-X0)-center)/(width/F))**2)


def test_flat_and_noise():
    e=edges()
    y=forward(e,lambda x:np.ones_like(x))
    np.testing.assert_allclose(y,1.,atol=1e-10)
    a,s=add_noise(y,100,42)
    b,t=add_noise(y,100,42)
    np.testing.assert_array_equal(a,b)
    np.testing.assert_allclose(s,.01,atol=1e-12)


def test_gaussian_shift_and_pixel_average():
    e=edges(); R=100000.; rv=4.2
    shift=C*np.log1p(rv/C)
    width=1.5; observed=np.hypot(width,C/R)
    y=forward(e,lambda x:1-.4*gaussian(x,0,width),rv_star=rv,resolution=R,oversampling=40)
    expected=[]
    for a,b in zip(e[:-1],e[1:]):
        expected.append(quad(lambda w:1-.4*width/observed*gaussian(np.log(w),shift,observed),a,b,epsabs=1e-12)[0]/(b-a))
    np.testing.assert_allclose(y,expected,rtol=0,atol=1e-7)


def test_product_before_convolution():
    e=edges(); R=100000.; width=2.
    s=lambda x:1-.5*gaussian(x,0,width)
    t=lambda x:-np.log(1-.4*gaussian(x,0,width))
    y=forward(e,s,t,resolution=R,oversampling=40)
    def term(w,wi):
        wo=np.hypot(wi,C/R)
        return wi/wo*gaussian(np.log(w),0,wo)
    expected=[quad(lambda w:1-.9*term(w,width)+.2*term(w,width/np.sqrt(2)),a,b,epsabs=1e-12)[0]/(b-a) for a,b in zip(e[:-1],e[1:])]
    np.testing.assert_allclose(y,expected,rtol=0,atol=1e-7)
    separate=forward(e,s)*forward(e,lambda x:np.exp(-t(x)))
    assert np.max(np.abs(y-separate))>.001


def test_interpolator_coverage():
    import pytest
    w=np.exp(X0+np.linspace(-30,30,101)/C)
    s=interpolator(w,np.ones_like(w))
    with pytest.raises(ValueError,match="cover"): s(np.array([X0+1]))
    np.testing.assert_allclose(s(np.log(w)),1.)
    assert len(pixel_edges(w))==len(w)+1
