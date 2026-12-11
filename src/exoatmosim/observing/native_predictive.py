"""Predictive stellar regularization, without reading any generating truth.

Training uses only OOT exposures. On held-out OOT exposures, atmospheric
columns are estimated from calibration pixels and scored on disjoint pixels.
The final all-exposure fit is separate from predictive scoring.
"""
import numpy as np
import json
from pathlib import Path
from .native_profile import optimize_profile, local


def partitions(seed,exposure,weight,npix):
    seed=np.asarray(seed); exposure=np.asarray(exposure); weight=np.asarray(weight)
    if not (seed.shape==exposure.shape==weight.shape) or seed.ndim!=1:
        raise ValueError("Invalid exposure metadata")
    train=[]; val=[]; test=[]
    for s in np.unique(seed):
        ids=np.flatnonzero((seed==s)&(weight==0))
        ids=ids[np.argsort(exposure[ids])]
        if len(ids)<10: raise ValueError("Need at least ten OOT exposures per epoch")
        role=np.arange(len(ids))%5
        train.extend(ids[(role!=0)&(role!=2)])
        val.extend(ids[role==2]); test.extend(ids[role==0])
    # Interleaved groups of three adjacent pixels; change phase per exposure.
    # Noise in the current synthetic data is independent across pixels.
    # For real correlated detector noise, use wider blocks and guard pixels.
    score=(np.arange(npix)[None,:]//3+exposure[:,None])%4==0
    return np.array(train,int),np.array(val,int),np.array(test,int),score


def heldout(J,ids,c,q,score):
    original_g=J.g.copy(); original_w=J.w.copy()
    chi=0.; sq=0.; count=0; qs=[]
    try:
        for i in ids:
            g=original_g[i]&score[i]
            cal=original_g[i]&~score[i]
            if g.sum()<10 or cal.sum()<10:
                raise ValueError("Insufficient calibration or scoring pixels")
            J.g[i]=cal
            J.w[i]=np.where(cal,original_w[i],0.)
            qi,_,_,_=local(J,i,np.log(c),q[i],True)
            J.g[i]=original_g[i]; J.w[i]=original_w[i]
            r=(J.predict(i,c,qi)-J.y[i])[g]
            chi+=float(np.sum((r*original_w[i,g])**2))
            sq+=float(r@r); count+=len(r); qs.append(qi)
    finally:
        J.g[:]=original_g; J.w[:]=original_w
    return dict(chi2_per_valid=chi/count,rms_ppm=float(np.sqrt(sq/count)*1e6),
                valid=count),np.array(qs)


def select_penalty(J,seed,exposure,weight,penalties,iterations,warm_iterations,initial_floor,diagnostics_path=None):
    train,val,test,score=partitions(seed,exposure,weight,J.y.shape[1])
    q=np.zeros((len(seed),2)); c=np.ones(J.n)
    orig_sig=J.sig.copy(); orig_w=J.w.copy()
    history=[]
    trials=[]; best=None
    # Each candidate starts flat and retains its own regularization throughout
    # the weighting continuation. Never inherit a weak-prior warm solution.
    for lam in penalties:
        ci=c.copy(); qi=q.copy(); h=[]
        try:
            for floor in (initial_floor,initial_floor*.1):
                J.sig=np.maximum(orig_sig,floor)
                J.w[J.g]=1/J.sig[J.g]
                ci,qi,stage=optimize_profile(J,train,ci,qi,lam,warm_iterations,"selection_warm")
                h+=stage
        finally:
            J.sig=orig_sig; J.w=orig_w
        ci,qi,stage=optimize_profile(J,train,ci,qi,lam,iterations,"candidate")
        h+=stage
        v,_=heldout(J,val,ci,qi,score)
        rec=dict(penalty=float(lam),validation=v,status=h[-1]["status"],history=h,
                 minimum_coefficient=float(ci.min()),maximum_coefficient=float(ci.max()))
        trials.append(rec)
        if diagnostics_path is not None:
            Path(diagnostics_path).write_text(json.dumps(dict(candidates=trials,warm_history=history,train_ids=train.tolist(),validation_ids=val.tolist(),test_ids=test.tolist()),indent=2))
        print("candidate",lam,v,rec["status"],flush=True)
        if rec["status"]!="stationarity_verified" or ci.min()<=1.01e-4 or ci.max()>=19.99:
            continue
        if best is None or v["chi2_per_valid"]<best[0]:
            best=(v["chi2_per_valid"],float(lam),ci,qi)
    if best is None: raise RuntimeError("No candidate achieved verified stationarity; inspect candidate diagnostics and terminal stationarity certificates")
    _,lam,c,q=best
    test_result,_=heldout(J,test,c,q,score)
    report=dict(selected_penalty=lam,candidates=trials,heldout_test=test_result,
        train_ids=train.tolist(),validation_ids=val.tolist(),test_ids=test.tolist(),
        warm_history=history,limitations="Interleaved OOT exposure holdouts within the same epochs. Atmospheric columns fit on calibration pixels only in held-out exposures; score pixels disjoint. No planet or truth used. Effective uncertainty floor retained.")
    return lam,c,q,report
