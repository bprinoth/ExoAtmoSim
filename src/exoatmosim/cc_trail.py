"""Observed-frame and planet-frame CCFs for real and injected spectra.

For the optional legacy projection path see cc_joint.py for SYSREM
(Tamuz et al. 2005) and model-filtering references. The no-SYSREM path
uses a local weighted matched filter, not an external detrending package.
"""
import argparse
import json
import re
from pathlib import Path
import numpy as np

C=299792.458

def normalize_oot(flux,sigma,inside):
    if not np.any(~inside):
        raise ValueError("No fully out-of-transit exposures")
    median=np.median(flux[~inside],axis=0)
    if np.any(median<=0) or not np.isfinite(median).all():
        raise ValueError("Invalid OOT reference")
    return flux/median-1,sigma/median

def pixel_keep(wl, intervals):
    keep=np.ones(len(wl),dtype=bool)
    for lo,hi in intervals:
        if not np.isfinite([lo,hi]).all() or lo>=hi:
            raise ValueError("Invalid vacuum-micron mask interval")
        keep &= (wl<lo)|(wl>hi)
    return keep

def shift_ab(A,B,rv,track,offsets):
    """Shift sufficient statistics, not normalized Z, without extrapolation."""
    a=np.stack([np.interp(offsets+v,rv,row,left=np.nan,right=np.nan) for v,row in zip(track,A)])
    b=np.stack([np.interp(offsets+v,rv,row,left=np.nan,right=np.nan) for v,row in zip(track,B)])
    return a,b

def weighted_stack(A,B,weight):
    active=weight>0
    return np.sum(A[active]*weight[active,None],axis=0),np.sum(B[active]*weight[active,None]**2,axis=0)

def zstat(A,B):
    return np.divide(A,np.sqrt(B),out=np.full_like(A,np.nan),where=B>0)

def exact_scan(wave,depth,wl,res,sig,basis,track,weight,offsets):
    """Exact fixed-orbit scan with per-exposure weighted constant nuisance in none mode.

    For SYSREM modes retain the legacy temporal projection; the two nuisance
    spaces generally do not commute and are not jointly fitted here.
    """
    from .cc_joint import project_setup,remove_basis
    Q=None if basis is None else project_setup(sig,basis)
    data=(res/sig).T
    inv=1/sig.T
    def center(x):
        return x-inv*(np.sum(x*inv,axis=0)/np.sum(inv*inv,axis=0))[None,:]
    if Q is not None:
        data=remove_basis(data,Q)
    else:
        data=center(data)
    base=np.median(np.interp(wl,wave,depth))
    A=[]; B=[]
    for offset in offsets:
        rest=wl[None,:]/(1+(track[:,None]+offset)/C)
        if rest.min()<wave[0] or rest.max()>wave[-1]:
            raise ValueError("Insufficient Doppler template coverage")
        model=(-(np.interp(rest,wave,depth)-base)*weight[:,None]/sig).T
        if Q is not None:
            model=remove_basis(model,Q)
        else:
            model=center(model)
        A.append(np.sum(model*data)); B.append(np.sum(model*model))
    return np.array(A),np.array(B)

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("config",type=Path)
    p.add_argument("--night",nargs="+",required=True)
    p.add_argument("--seed",type=int,default=0)
    p.add_argument("--species",default="H2O")
    p.add_argument("--sysrem",nargs="+",default=["none"],help="none or nonnegative iteration counts")
    p.add_argument("--injection",help="Existing injection label")
    p.add_argument("--vsys-offset",type=float,help="Planet-only offset from configured systemic RV")
    p.add_argument("--order-mask",type=Path)
    p.add_argument("--pixel-mask",type=Path,help="JSON list of static [lo,hi] vacuum micron intervals")
    p.add_argument("--oot-mask-threshold",type=float,help="Optional robust OOT variability threshold relative to measured sigma; derive mask only from original data")
    p.add_argument("--telluric-audit",type=Path,help="Directory from cc_telluric_audit")
    p.add_argument("--min-transmission",type=float,help="Minimum transmission across all exposures")
    p.add_argument("--stellar-reference",type=Path,help="Directory from cc_stellar")
    p.add_argument("--stellar-support-only",action="store_true",help="Keep identical stellar support but use topocentric OOT normalization")
    p.add_argument("--rv-limit",type=float,default=100.)
    p.add_argument("--rest-limit",type=float,default=30.)
    p.add_argument("--step",type=float,default=.5)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--compare-original",action="store_true",help="Also analyze uninjected data in the same trial planet frame")
    a=p.parse_args(argv)
    if len(set(a.night))!=len(a.night) or len(set(a.sysrem))!=len(a.sysrem):
        p.error("Duplicate night or preparation")
    if not np.isfinite([a.rv_limit,a.rest_limit,a.step]).all() or min(a.rv_limit,a.rest_limit,a.step)<=0:
        p.error("Invalid velocity grid")
    if max(a.rv_limit,a.rest_limit)/a.step>2000:
        p.error("Velocity grid too large")
    if any(n!="none" and not re.fullmatch(r"0|[1-9][0-9]*",n) for n in a.sysrem):
        p.error("Use none or nonnegative SYSREM counts")
    if not re.fullmatch(r"[A-Za-z0-9_+-]+",a.species):
        p.error("Invalid species")
    if a.compare_original and not a.injection:
        p.error("--compare-original requires --injection")
    if a.oot_mask_threshold is not None and (not np.isfinite(a.oot_mask_threshold) or a.oot_mask_threshold<=0):
        p.error('Invalid OOT mask threshold')
    if (a.telluric_audit is None)!=(a.min_transmission is None):
        p.error("Supply --telluric-audit and --min-transmission together")
    if a.min_transmission is not None and (not np.isfinite(a.min_transmission) or not 0<a.min_transmission<=1):
        p.error("Invalid minimum transmission")
    if a.stellar_support_only and a.stellar_reference is None:
        p.error("--stellar-support-only requires --stellar-reference")
    if a.stellar_reference is not None and a.sysrem!=["none"]:
        p.error("Stellar reference currently requires --sysrem none")
    from .cc_trail_run import run
    return run(a)

if __name__=="__main__":
    raise SystemExit(main())
