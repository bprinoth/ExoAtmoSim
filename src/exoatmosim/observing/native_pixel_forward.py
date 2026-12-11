"""Native pixel reference simulator. All wavelengths use one common medium.

Inputs are intrinsic spectra (stellar rotation may already be applied), NOT
instrument-broadened spectra. Gaussian LSF has FWHM c/R in log wavelength.
Pixel averages are in linear wavelength, assuming uniform pixel response.
No exposure smearing, RM/CLV, or wavelength-dependent LSF yet.
"""
import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.ndimage import gaussian_filter1d

C=299792.458


def pixel_edges(centers):
    w=np.asarray(centers,float)
    if w.ndim!=1 or len(w)<2 or not np.isfinite(w).all() or np.any(w<=0) or np.any(np.diff(w)<=0):
        raise ValueError("Invalid native centers")
    # Legacy wavelength definitions lack explicit pixel edges.
    x=np.log(w)
    return np.exp(np.r_[x[0]-(x[1]-x[0])/2,(x[1:]+x[:-1])/2,x[-1]+(x[-1]-x[-2])/2])


def interpolator(wave,flux,method="cubic"):
    w=np.asarray(wave,float); f=np.asarray(flux,float)
    if w.ndim!=1 or f.shape!=w.shape or len(w)<4 or not np.isfinite(w).all() or not np.isfinite(f).all() or np.any(w<=0) or np.any(np.diff(w)<=0):
        raise ValueError("Invalid spectrum")
    if method=="cubic": spline=CubicSpline(np.log(w),f,extrapolate=False)
    elif method=="pchip": spline=PchipInterpolator(np.log(w),f,extrapolate=False)
    else: raise ValueError("Use cubic or pchip")
    def evaluate(x):
        y=spline(x)
        if not np.isfinite(y).all(): raise ValueError("Spectrum does not cover padded Doppler grid")
        return y
    return evaluate


def integrate_pixels(x,flux,edges):
    # Piecewise cubic representation in linear wavelength, integrated exactly.
    w=np.exp(x)
    anti=CubicSpline(w,flux,extrapolate=False).antiderivative()
    y=np.diff(anti(edges))/np.diff(edges)
    if not np.isfinite(y).all(): raise ValueError("Pixel coverage")
    return y


def forward(edges,star,telluric=None,planet=None,*,rv_star=0.,rv_planet=0.,
            weight=0.,resolution=100000.,oversampling=20):
    """Callables evaluate flux at log wavelength in their own rest frames.

    Telluric callable returns optical depth (already including airmass).
    Planet callable returns dimensionless transmission factor. No planet
    callable is required for a null. Output is noiseless native pixel flux.
    """
    e=np.asarray(edges,float)
    if e.ndim!=1 or len(e)<2 or not np.isfinite(e).all() or np.any(e<=0) or np.any(np.diff(e)<=0):
        raise ValueError("Invalid pixel edges")
    if not np.isfinite([rv_star,rv_planet,weight,resolution,oversampling]).all() or resolution<=0 or oversampling<2 or not 0<=weight<=1 or min(rv_star,rv_planet)<=-C:
        raise ValueError("Invalid forward settings")
    if weight and planet is None: raise ValueError("Positive transit weight needs planet")
    sigma=1/(resolution*np.sqrt(8*np.log(2)))
    lo=np.log(e[0])-9*sigma; hi=np.log(e[-1])+9*sigma
    n=int(np.ceil((hi-lo)*resolution*oversampling))+1
    if n>2_000_000: raise ValueError("Crop order for reference operator")
    x=np.linspace(lo,hi,n)
    s=np.asarray(star(x-np.log1p(rv_star/C)),float)
    if s.shape!=x.shape or not np.isfinite(s).all() or np.any(s<0): raise ValueError("Invalid stellar interpolation")
    f=s.copy()
    if telluric is not None:
        tau=np.asarray(telluric(x),float)
        if tau.shape!=x.shape or not np.isfinite(tau).all() or np.any(tau<0): raise ValueError("Invalid optical depth; use nonnegative interpolator")
        f*=np.exp(-tau)
    if weight:
        p=np.asarray(planet(x-np.log1p(rv_planet/C)),float)
        if p.shape!=x.shape or not np.isfinite(p).all() or np.any(p<0): raise ValueError("Invalid planet interpolation")
        f*=1+weight*(p-1)
    convolved=gaussian_filter1d(f,sigma/(x[1]-x[0]),mode="nearest",truncate=8.)
    return integrate_pixels(x,convolved,e)


def add_noise(noiseless,snr,seed):
    """Explicit legacy constant fractional noise; not a photon noise model."""
    f=np.asarray(noiseless,float)
    if not np.isfinite(f).all() or np.any(f<=0) or not np.isfinite(snr) or snr<=0: raise ValueError("Invalid noise inputs")
    sigma=f/snr
    return f+np.random.default_rng(seed).normal(size=f.shape)*sigma,sigma
