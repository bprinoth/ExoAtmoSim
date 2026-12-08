"""Optional JAX numerical kernel; no inference or production pipeline changes.

Numerical backend: JAX (https://github.com/jax-ml/jax). The kernel
re-expresses the local joint_spectral_fit.py forward model; its Gaussian
convolution, interpolation and pixel integration use standard numerical methods.
"""
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
import numpy as np
from functools import partial

C=299792.458

def kernel_radius(dx, minimum_resolution=50000.):
    """Fixed support over the allowed resolution range, suitable for JIT."""
    if dx<=0 or minimum_resolution<=0:
        raise ValueError("Invalid sampling or resolution")
    return int(np.ceil(5/(2.35482*minimum_resolution*dx)))

@partial(jax.jit, static_argnames=("radius",))
def pixel_model(x, high, edges, resolution, shift, *, radius):
    dx=(x[-1]-x[0])/(x.size-1)
    width=1/(2.35482*resolution*dx)
    k=jnp.arange(-radius,radius+1,dtype=x.dtype)
    # Fixed support avoids a discontinuous, parameter-dependent kernel size.
    # This intentionally differs slightly from SciPy's 5-sigma truncation.
    weights=jnp.exp(-.5*(k/width)**2)
    weights=weights/jnp.sum(weights)
    blurred=jnp.convolve(jnp.pad(high,(radius,radius),mode="edge"),weights,mode="valid")
    integral=jnp.concatenate((jnp.zeros(1,dtype=x.dtype),jnp.cumsum((blurred[1:]+blurred[:-1])*dx/2)))
    mapped=edges-shift/C
    values=jnp.diff(jnp.interp(mapped,x,integral))/jnp.diff(mapped)
    return jnp.where((mapped[:-1]>=x[0])&(mapped[1:]<=x[-1]),values,jnp.nan)

@partial(jax.jit, static_argnames=("radius",))
def forward(x,tau,stellar_wave,stellar_flux,edges,airmass,columns,
            stellar_rv,resolution,shift,continuum_design,continuum_coefficients,scale,*,radius):
    """Vacuum nm stellar input; log-nm optical-depth grid; RV in km/s."""
    rest=jnp.exp(x)/(1+stellar_rv/C)
    star=jnp.interp(rest,stellar_wave,stellar_flux,left=jnp.nan,right=jnp.nan)
    transmission=jnp.exp(-airmass*(columns@tau))
    pixels=pixel_model(x,star*transmission,edges,resolution,shift,radius=radius)
    return pixels*jnp.exp(continuum_design@continuum_coefficients)*scale
