import numpy as np
from exoatmosim.observing.native_orders import synthesize
from exoatmosim.observing.native_pixel_forward import C,forward,pixel_edges,interpolator
from exoatmosim.observing.rotation_reference import rotated_spectrum

X0=np.log(2450.)
def fixture():
    x=X0+np.linspace(-100,100,4001)/C
    w=np.exp(x)
    s=1-.4*np.exp(-.5*((x-X0)*C/1.2)**2)
    p=1-.001*np.exp(-.5*((x-X0)*C/.8)**2)
    return w,s,p

def test_production_cached_against_direct():
    w,s,p=fixture()
    vs=np.array([-5.,4.]); vp=np.array([3.,-6.]); weight=np.array([0.,1.])
    for R,spacing in ((50000,2.),(100000,1.),(150000,.6)):
        native=np.exp(X0+np.arange(-20,20,spacing)/C)
        def tau(x): return .7*np.exp(-.5*((x-X0)*C/.5)**2)
        got=list(synthesize([native],w,s,w,p,vs,vp,weight,resolution=R,vsini=2.,
            detector_medium="vacuum",stellar_medium="vacuum",planet_medium="vacuum",
            telluric_factory=lambda k,e:lambda i:tau,oversampling=40,add_noise=False))[0]
        wave,draw,sigma,truth=got
        np.testing.assert_array_equal(wave[0],native)
        np.testing.assert_array_equal(draw,truth)
        np.testing.assert_allclose(sigma,truth/100)
        star=rotated_spectrum(interpolator(w,s),2.,n=128)
        for i in range(2):
            expected=forward(pixel_edges(native),star,tau,interpolator(w,p),rv_star=vs[i],rv_planet=vp[i],weight=weight[i],resolution=R,oversampling=40)
            np.testing.assert_allclose(truth[i],expected,atol=1e-6,rtol=0)

def test_etc_invalid_pixel_preserved_and_noise_reproducible():
    w,s,p=fixture(); native=np.exp(X0+np.arange(-20,20,1.)/C)
    def snr(k,w):
        v=np.full((2,len(w)),100.); v[:,4]=0.; return v
    def run():
        return list(synthesize([native],w,s,w,p,[0,1],[0,2],[0,1],resolution=100000,
            detector_medium="vacuum",stellar_medium="vacuum",planet_medium="vacuum",
            oversampling=20,snr=snr,seed=8))[0]
    a=run(); b=run()
    for x,y in zip(a,b): np.testing.assert_array_equal(x,y)
    assert np.isinf(a[2][:,4]).all()
    np.testing.assert_array_equal(a[1][:,4],a[3][:,4])
    assert a[0].shape==(2,len(native))
