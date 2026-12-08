import numpy as np
from exoatmosim.joint_spectral_fit import pixel_model,fit_pixels

def test_pixel_constant():
    x=np.linspace(np.log(2300),np.log(2302),10001)
    edges=x[1000:-1000:50]
    np.testing.assert_allclose(pixel_model(x,np.ones_like(x),edges,100000,1.),1.,atol=1e-10)

def test_joint_recovery():
    x=np.linspace(np.log(2300),np.log(2302),10001)
    wave=np.exp(x)
    edges=x[1000:-1000:50]
    tau=np.array([.4*np.exp(-((wave-2301)/.008)**2)])
    star=1-.3*np.exp(-((wave-2301.02)/.012)**2)
    y=pixel_model(x,star*np.exp(-1.3*tau[0]),edges,100000,0.)
    sigma=np.full_like(y,.005)
    train=np.ones_like(y,dtype=bool)
    pred,info=fit_pixels(wave,tau,star,edges,y,sigma,train,1.,np.ones(1),np.array([0]),100000,0.)
    assert info["success"]
    np.testing.assert_allclose(info["columns"],[1.3],atol=.01)
    assert np.sqrt(np.mean(((pred-y)/sigma)**2))<.01
