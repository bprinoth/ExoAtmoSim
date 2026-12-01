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


def overcorrection_mask(wavelength, keep, transmission, residual, corrected_flux,
                        continuum, *, sigma=4., excess=.02, telluric_threshold=.98,
                        proximity_kms=3., protected=None):
    """Post-fit candidate overcorrections; True means reject.

    Require positive residual, fractional excess above the fitted continuum,
    and proximity to modelled absorption. Never dilate the rejection itself
    into neighbouring negative residuals. Continuum errors or astrophysical
    emission can also trigger this diagnostic; preserve the unmasked arrays.
    """
    w,t,r,f,c=map(lambda a:np.asarray(a,float),
                  (wavelength,transmission,residual,corrected_flux,continuum))
    keep=np.asarray(keep,bool)
    if w.ndim!=1 or any(a.shape!=w.shape for a in (t,r,f,c,keep)):
        raise ValueError('Expected matching one-dimensional arrays')
    if not (np.isfinite(sigma) and sigma>0 and np.isfinite(excess) and excess>=0
            and 0<telluric_threshold<=1 and np.isfinite(proximity_kms) and proximity_kms>=0):
        raise ValueError('Invalid overcorrection settings')
    protected=np.zeros_like(keep) if protected is None else np.asarray(protected,bool)
    if protected.shape!=keep.shape:
        raise ValueError('Invalid protection mask')
    good=np.isfinite(w)&(w>0)&np.isfinite(t)
    centers=np.sort(np.log(w[good&(t<telluric_threshold)]))
    near=np.zeros_like(keep)
    if len(centers):
        x=np.log(w[good])
        k=np.searchsorted(centers,x)
        near[good]=np.minimum(np.abs(x-centers[np.maximum(k-1,0)]),
                             np.abs(x-centers[np.minimum(k,len(centers)-1)]))*299792.458<=proximity_kms+1e-8
    return (keep&good&near&~protected&np.isfinite(r)&np.isfinite(f)&np.isfinite(c)
            &(c>0)&(r>=sigma)&(f>c*(1+excess)))
