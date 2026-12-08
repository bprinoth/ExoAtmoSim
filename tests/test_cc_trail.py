import numpy as np
from exoatmosim.cc_trail import normalize_oot,pixel_keep,shift_ab,weighted_stack,exact_scan

def test_normalization():
    f=np.array([[2.,4.],[1.8,3.6],[2.,4.]])
    r,s=normalize_oot(f,np.ones_like(f),np.array([False,True,False]))
    np.testing.assert_allclose(r[1],[-.1,-.1])
    np.testing.assert_allclose(s[0],[.5,.25])

def test_shift():
    rv=np.arange(-20.,21.)
    track=np.array([-5.,0.,7.])
    A=np.exp(-((rv[None,:]-track[:,None])/2)**2)
    a,b=shift_ab(A,np.ones_like(A),rv,track,np.arange(-10.,11.))
    assert np.all(np.argmax(a,axis=1)==10)
    x,y=weighted_stack(a,b,np.array([0.,1.,.5]))
    np.testing.assert_allclose(x[10],1.5)
    np.testing.assert_allclose(y[10],1.25)

def test_exact_injection():
    wave=np.linspace(2.29,2.31,10001)
    depth=np.exp(-((wave-2.3)/.000025)**2)
    wl=np.linspace(2.298,2.302,301)
    track=np.array([-30.,-25.,-20.])
    weight=np.array([0.,1.,.5])
    model=-(np.interp(wl[None,:]/(1+track[:,None]/299792.458),wave,depth)-np.median(np.interp(wl,wave,depth)))*weight[:,None]
    A,B=exact_scan(wave,depth,wl,2*model,np.ones_like(model),None,track,weight,np.arange(-3.,4.))
    assert np.argmax(A/np.sqrt(B))==3
    np.testing.assert_allclose(A[3]/B[3],2.)

def test_mask():
    np.testing.assert_array_equal(pixel_keep(np.array([2.,2.1,2.2]),[[2.05,2.15]]),[True,False,True])

def test_exact_continuum_invariance():
    wave=np.linspace(2.29,2.31,10001)
    depth=np.exp(-((wave-2.3)/.000025)**2)
    wl=np.linspace(2.298,2.302,301)
    track=np.array([-30.,-25.,-20.])
    weight=np.array([0.,1.,.5])
    model=-(np.interp(wl[None,:]/(1+track[:,None]/299792.458),wave,depth)-np.median(np.interp(wl,wave,depth)))*weight[:,None]
    sigma=np.broadcast_to(np.linspace(.5,2.,len(wl)),model.shape).copy()
    offsets=np.arange(-3.,4.)
    a,b=exact_scan(wave,depth,wl,2*model,sigma,None,track,weight,offsets)
    aa,bb=exact_scan(wave,depth,wl,2*model+np.array([100.,-200.,300.])[:,None],sigma,None,track,weight,offsets)
    np.testing.assert_allclose(aa,a,atol=1e-10)
    np.testing.assert_allclose(bb,b)
    np.testing.assert_allclose(aa[3]/bb[3],2.,atol=1e-10)
