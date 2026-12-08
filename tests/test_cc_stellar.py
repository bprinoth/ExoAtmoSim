import numpy as np
from exoatmosim.cc_stellar import interp_valid,build_master,evaluate,rv_diagnostic,normalize_reference,C

def test_masked_interpolation():
    x=np.arange(1.,6.)
    y=x.copy()
    keep=np.array([True,True,False,True,True])
    z=interp_valid(x,y,keep,np.array([1.,1.5,2.5,3.,3.5,5.,6.]))
    np.testing.assert_allclose(z,[1.,1.5,np.nan,np.nan,np.nan,5.,np.nan],equal_nan=True)

def test_stellar_alignment():
    wl=np.linspace(2.3,2.305,4001)
    rv=np.array([-5.,0.,5.,8.])
    def spectrum(w):
        return 1-.2*np.exp(-((w-2.302)/.000035)**2)-.1*np.exp(-((w-2.303)/.000025)**2)
    flux=np.array([spectrum(wl/(1+v/C)) for v in rv])
    oot=np.array([True,True,True,False])
    trans=np.ones_like(flux)
    master,_,_=build_master([(wl,flux,trans,rv,oot,.95)],wl)
    ref=evaluate(wl,master,wl,rv)
    keep=np.isfinite(ref).all(axis=0)
    res,sig=normalize_reference(flux,np.full_like(flux,.01),ref,keep,oot)
    assert np.sqrt(np.mean(res**2))<.001
    delta,corr,count=rv_diagnostic(wl,master,wl,flux[-1],trans[-1],rv[-1]-2,.95,np.arange(-4.,4.1,.25))
    assert abs(delta-2)<=.25
    assert corr>.99
    assert count>30
