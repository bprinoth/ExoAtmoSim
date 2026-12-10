"""Uniform stellar disk Gray rotation kernel in velocity coordinates.

Use v=vsini*sin(theta) to remove the square-root endpoint singularity.
Linear limb darkening is explicit; default zero matches legacy rotation.
The spectrum callable accepts log wavelength. No instrumental LSF here.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from .native_pixel_forward import C


def rotational_quadrature(vsini,limb_darkening=0.,n=64):
    if not np.isfinite(vsini) or vsini<0 or not 0<=limb_darkening<=1 or n<4:
        raise ValueError("Invalid rotation settings")
    if vsini==0: return np.zeros(1),np.ones(1)
    z,w=leggauss(n)
    theta=z*np.pi/2
    mu=np.cos(theta)
    weights=w*np.pi/2*(2*(1-limb_darkening)*mu**2+
                          np.pi*limb_darkening/2*mu**3)/(np.pi*(1-limb_darkening/3))
    weights/=weights.sum()
    return vsini*np.sin(theta),weights


def rotated_spectrum(star,vsini,limb_darkening=0.,n=64):
    velocities,weights=rotational_quadrature(vsini,limb_darkening,n)
    shifts=np.log1p(velocities/C)
    def evaluate(x):
        x=np.asarray(x,float)
        out=np.zeros_like(x)
        for shift,w in zip(shifts,weights): out+=w*star(x-shift)
        return out
    return evaluate
