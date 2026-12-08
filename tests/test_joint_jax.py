import numpy as np
import pytest
jax=pytest.importorskip("jax")
from exoatmosim.joint_jax import forward,kernel_radius
import jax.numpy as jnp
from exoatmosim.joint_spectral_fit import pixel_model

def test_forward_and_derivatives():
    x=np.linspace(np.log(2300),np.log(2302),10001)
    wave=np.exp(x)
    sw=np.linspace(2299.5,2302.5,15001)
    sf=1-.3*np.exp(-((sw-2301.02)/.012)**2)
    tau=np.array([.4*np.exp(-((wave-2301)/.008)**2)])
    edges=x[1000:-1000:50]
    design=np.ones((len(edges)-1,1))
    radius=kernel_radius(np.diff(x).mean())
    def evaluate(p):
        return forward(jnp.asarray(x),jnp.asarray(tau),jnp.asarray(sw),jnp.asarray(sf),
                       jnp.asarray(edges),1.2,p[:1],p[1],p[2]*1e5,p[3],
                       jnp.asarray(design),p[4:],1.,radius=radius)
    p=np.array([1.3,1.123,1.05,.35,.01])
    actual=np.asarray(evaluate(p))
    star=np.interp(wave/(1+p[1]/299792.458),sw,sf)
    expected=pixel_model(x,star*np.exp(-1.2*p[0]*tau[0]),edges,p[2]*1e5,p[3])*np.exp(p[4])
    np.testing.assert_allclose(actual,expected,rtol=0,atol=2e-6)
    jac=np.asarray(jax.jacfwd(evaluate)(jnp.asarray(p)))
    assert np.isfinite(jac).all()
    for i in range(len(p)):
        step=np.zeros_like(p); step[i]=1e-5
        fd=(np.asarray(evaluate(p+step))-np.asarray(evaluate(p-step)))/(2e-5)
        np.testing.assert_allclose(jac[:,i],fd,rtol=.02,atol=5e-5)
