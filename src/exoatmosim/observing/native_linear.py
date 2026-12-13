"""Sparse approximation of the native Gaussian LSF and linear-wavelength pixels.

The input stellar representation includes physical rotation but no instrumental
broadening. All coordinates are vacuum log wavelengths. This is the linear
stellar block of the same multiply-convolve-integrate physical model.
"""
import numpy as np
from scipy import sparse
from scipy.special import ndtr
from scipy.interpolate import BSpline
from .native_pixel_forward import C


def detector_response(edges,resolution,oversampling=80, *, model_grid=None):
    e=np.asarray(edges,float)
    if e.ndim!=1 or len(e)<2 or not np.isfinite(e).all() or np.any(e<=0) or np.any(np.diff(e)<=0):
        raise ValueError("Invalid edges")
    if not np.isfinite([resolution,oversampling]).all() or resolution<=0 or oversampling<2:
        raise ValueError("Invalid resolution or sampling")
    sig=1/(resolution*np.sqrt(8*np.log(2)))
    le=np.log(e)
    lo=le[0]-9*sig; hi=le[-1]+9*sig
    n=int(np.ceil((hi-lo)*resolution*oversampling))+1
    if n>2_000_000: raise ValueError("Split detector segment")
    x=np.linspace(lo,hi,n) if model_grid is None else np.asarray(model_grid,float)
    if x.ndim!=1 or len(x)<2 or x[0]>lo+1e-14 or x[-1]<hi-1e-14: raise ValueError('Model grid does not cover detector')
    # The column dimension belongs to the actual model grid, not the
    # detector-local grid length calculated above.
    n=len(x)
    if n>2_000_000: raise ValueError("Split detector segment")
    dx=x[1]-x[0]
    # Integrate the Gaussian in log lambda with the linear-lambda Jacobian.
    # exp(x+sig^2/2) is the exponential tilting factor of the normal.
    rows=[]; cols=[]; vals=[]
    for i,(a,b) in enumerate(zip(le[:-1],le[1:])):
        j=np.arange(np.searchsorted(x,a-8*sig),np.searchsorted(x,b+8*sig,side="right"))
        u=x[j]
        lower=(a-u-sig**2)/sig; upper=(b-u-sig**2)/sig
        # Avoid catastrophic cancellation in positive-tail CDF differences.
        prob=np.where(lower>0,ndtr(-lower)-ndtr(-upper),ndtr(upper)-ndtr(lower))
        w=dx*np.exp(u-a+sig**2/2)*prob/np.expm1(b-a)
        w/=w.sum()
        rows.append(np.full(len(j),i)); cols.append(j); vals.append(w)
    K=sparse.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(len(e)-1,n))
    return x,K


def stellar_knots(x,rv,spacing_kms):
    rv=np.asarray(rv,float)
    if rv.ndim!=1 or not len(rv) or not np.isfinite(rv).all() or np.any(rv<=-C) or not np.isfinite(spacing_kms) or spacing_kms<=0:
        raise ValueError("Invalid stellar grid settings")
    shift=np.log1p(rv/C)
    step=spacing_kms/C
    lo=x[0]-shift.max()-2*step; hi=x[-1]-shift.min()+2*step
    grid=np.linspace(lo,hi,int(np.ceil((hi-lo)/step))+1)
    return np.r_[np.repeat(grid[0],3),grid,np.repeat(grid[-1],3)]


def stellar_design(x,K,knots,rv,tau=None):
    if not np.isfinite(rv) or rv<=-C: raise ValueError("Invalid RV")
    B=sparse.csr_matrix(BSpline.design_matrix(x-np.log1p(rv/C),knots,3,extrapolate=False))
    if tau is not None:
        t=np.asarray(tau,float)
        if t.shape!=x.shape or not np.isfinite(t).all() or np.any(t<0): raise ValueError("Invalid optical depth")
        B=B.multiply(np.exp(-t)[:,None]).tocsr()
    return (K@B).tocsr()
