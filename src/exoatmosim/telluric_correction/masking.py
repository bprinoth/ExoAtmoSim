"""Candidate quality masks, not a stellar/planet classifier."""
import numpy as np


INVALID=1
LOW_TRANSMISSION=2
TELLURIC_RESIDUAL=4
FIT_FAILED=8

def quality_mask(wavelength, valid, transmission, residual, *,
                 min_transmission=.3, telluric_threshold=.98,
                 residual_sigma=4., grow_kms=3., protected=None):
    """Flag strong residuals only near predicted absorption.

    protected marks known astrophysical regions, excluded from residual
    flagging (but not from invalid/low-transmission flags).
    Residuals are in units of original observational uncertainty.
    """
    w,t,r=map(lambda a:np.asarray(a,float),(wavelength,transmission,residual))
    valid=np.asarray(valid,bool)
    if not (w.shape==t.shape==r.shape==valid.shape) or w.ndim!=1:
        raise ValueError('Expected matching one-dimensional arrays')
    if not .1<=min_transmission<telluric_threshold<=1 or residual_sigma<=0 or grow_kms<0:
        raise ValueError('Invalid mask settings')
    protected=np.zeros_like(valid) if protected is None else np.asarray(protected,bool)
    if protected.shape!=valid.shape:
        raise ValueError('Invalid protection mask')
    flags=np.zeros(w.shape,np.uint8)
    good=valid&np.isfinite(t)&np.isfinite(r)&np.isfinite(w)&(w>0)
    flags[~good]|=INVALID
    flags[good&(t<min_transmission)]|=LOW_TRANSMISSION
    # Require proximity to predicted telluric absorption, even for wing residuals.
    def grow(seed):
        out=seed.copy()
        if not seed.any():
            return out
        centers=np.sort(np.log(w[seed]))
        x=np.log(w[good])
        k=np.searchsorted(centers,x)
        left=centers[np.maximum(k-1,0)]
        right=centers[np.minimum(k,len(centers)-1)]
        out[good]=np.minimum(np.abs(x-left),np.abs(x-right))*299792.458<=grow_kms+1e-8
        return out
    near=grow(good&(t<telluric_threshold))
    seed=near&good&~protected&(np.abs(r)>=residual_sigma)
    flags[grow(seed)&~protected]|=TELLURIC_RESIDUAL
    return flags
