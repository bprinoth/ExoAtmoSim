"""HD07 post-fit covariance diagnostics, posterior reweighting and physical library.

Run diagnose/reweight in native environment, library in POSEIDON environment.
All reference products are read-only. No detector selection or likelihood
cutoff is changed in the primary retrieval.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from scipy.interpolate import BSpline
from .native_retrieval_sample import Measurement, Forward
from .observing.native_orders import vacuum
from .native_extraction import load_segment
from .retrieval_information import sym

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def context(a):
    s=json.loads((a.retrieval/"sampling_settings.json").read_text())
    rows={r["segment"]:r for r in s["segments"]}
    if sorted(rows)!=list(range(21)) or any(r["status"]!="certified" for r in rows.values()):
        raise ValueError("Require complete certified campaign")
    if s["offset_mode"]!="independent": raise ValueError("Independent offsets required")
    with np.load(a.retrieval/"posterior_predictive_intrinsic.npz",allow_pickle=False) as f:
        w=f["wavelength_nm"]; best=1-f["best_depth_ppm"]/1e6
        ref=1-f["reference_depth_ppm"]/1e6
    return s,rows,w,best,ref

def measurement(a,k,s,rows,w):
    root=a.measurements/f"segment_{k:02d}"
    path=root/"measurement.npz"
    if digest(path)!=rows[k]["measurement_sha256"]: raise ValueError("Measurement hash mismatch")
    with np.load(path,allow_pickle=False) as f: lo,hi=np.exp(f["planet_knots"][[3,-4]])
    ix=np.flatnonzero((w>=lo-1)&(w<=hi+1))
    if len(ix)<8 or w[ix[0]]>=lo or w[ix[-1]]<=hi: raise ValueError("Insufficient model coverage")
    return root,path,ix,Measurement(path,w[ix],s["offset_sigma_ppm"])

def diagnose(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    s,rows,w,best,ref=context(a)
    results=[]
    for k in a.segments:
        root,path,ix,M=measurement(a,k,s,rows,w)
        with np.load(path,allow_pickle=False) as f:
            E=f["information"]; G=f["score_covariance"]; P=f["planet_precision"]; score=f["score"]
        with np.load(root/"planet_blind.npz",allow_pickle=False) as f:
            u=np.log(f["stellar_coefficients"])
            leak=(E+P)@(f["stellar_leakage"]@u)
            valid=f["valid"]; residual=f["residual_ppm"]/1e6
            weight=f["transit_weight"]; seeds=f["exposure_seed"]; exposures=f["source_exposure"]
        c=M.project(best[ix]); cref=M.project(ref[ix])
        ev,U=eigh(sym(G))
        records=[]; arrays={}
        for cut in (1e-10,1e-9,1e-8,1e-7,1e-6):
            keep=ev>cut*ev[-1]; W=U[:,keep].T/np.sqrt(ev[keep])[:,None]
            A=W@E; z=W@score; v=A@np.ones(len(score))
            def resid(c,z):
                r=z-A@c
                return r-v*(v@r)/(v@v+1/M.sig**2)
            r=resid(c,z); rr=resid(cref,z); l=W@leak
            lc=l-v*(v@l)/(v@v+1/M.sig**2)
            # Diagnostic first-order leakage estimate evaluated at fitted star;
            # not a validated bias correction.
            corrected=resid(c,z-l)
            power=np.sort(r*r)[::-1]
            records.append(dict(cutoff=cut,rank=int(keep.sum()),best_power=float(r@r),
                reference_power=float(rr@rr),top10_fraction=float(power[:10].sum()/max(power.sum(),1e-300)),
                leakage_power=float(lc@lc),diagnostic_subtracted_power=float(corrected@corrected),
                reference_to_best_delta=float(rr@rr-r@r)))
            if cut==1e-8: arrays=dict(eigenvalue=ev[keep]/ev[-1],residual=r,reference=rr,leakage=lc)
        fset=json.loads((root/"fit_settings.json").read_text())
        detector=[]
        for seed in sorted(fset["seeds"]):
            sl=seeds==seed; folder=a.campaign/f"seed_{seed:04d}"
            wave,y,sigma,g,m=load_segment(folder,fset["variant"],k)
            vwave=vacuum(wave,m["wavelength_medium"])
            jj=(vwave>=fset["window_nm"][0])&(vwave<=fset["window_nm"][1])
            y=y[:,jj]; sigma=sigma[:,jj]; g=g[:,jj]
            np.testing.assert_array_equal(g,valid[sl])
            np.testing.assert_array_equal(m["source_exposures"],exposures[sl])
            detector.append((seed,y,sigma,g))
        norm=float(np.median(np.concatenate([y[(weight[seeds==seed]==0)][g[(weight[seeds==seed]==0)]] for seed,y,sigma,g in detector])))
        bins=[]
        for seed,y,sigma,g in detector:
            raw=sigma/norm; effective=np.maximum(raw,1e-6)
            rr=residual[seeds==seed]
            cw,n1,_,_,_=load_segment(a.campaign/f"seed_{seed:04d}","N1_star",k)
            dw,n2,_,_,_=load_segment(a.campaign/f"seed_{seed:04d}","N2_joint_null",k)
            np.testing.assert_array_equal(cw,dw)
            jj=(vacuum(cw,m["wavelength_medium"])>=fset["window_nm"][0])&(vacuum(cw,m["wavelength_medium"])<=fset["window_nm"][1])
            trans=np.divide(n2[:,jj],n1[:,jj],out=np.full_like(n1[:,jj],np.nan),where=n1[:,jj]>0)
            for lo,hi in zip([-np.inf,.01,.1,.5,.9],[.01,.1,.5,.9,np.inf]):
                mask=g&(trans>=lo)&(trans<hi)
                if not mask.any(): continue
                bins.append(dict(seed=seed,transmission_min=None if not np.isfinite(lo) else lo,
                    transmission_max=None if not np.isfinite(hi) else hi,valid=int(mask.sum()),
                    floored_fraction=float(np.mean(raw[mask]<1e-6)),
                    standardized_power=float(np.mean((rr[mask]/effective[mask])**2)),
                    expected_noise_power=float(np.mean((raw[mask]/effective[mask])**2))))
        result=dict(segment=k,cutoffs=records,detector_bins=bins,
            limitations="Cutoff scan and fitted-star leakage subtraction are diagnostics only; not calibrated corrections. Expected detector noise power ignores fit-induced residual reduction.")
        results.append(result)
        np.savez_compressed(a.output/f"segment_{k:02d}_modes.npz",**arrays)
        fig,ax=plt.subplots(2,1,figsize=(10,7),layout="constrained")
        ax[0].semilogx(arrays["eigenvalue"],arrays["residual"],".",ms=3,label="Best")
        ax[0].semilogx(arrays["eigenvalue"],arrays["leakage"],".",ms=2,label="Local stellar leakage")
        ax[0].set(xlabel="Relative score covariance eigenvalue",ylabel="Whitened mode"); ax[0].legend()
        ax[1].loglog([r["cutoff"] for r in records],[r["best_power"]/r["rank"] for r in records],"o-")
        ax[1].set(xlabel="Relative eigenvalue cutoff",ylabel="Residual power / retained rank")
        fig.savefig(a.output/f"segment_{k:02d}_modes.png",dpi=150); plt.close(fig)
        (a.output/"diagnostics.json").write_text(json.dumps(results,indent=2))
        print(json.dumps(result),flush=True)

def forward(a,s,w):
    raw=np.load(a.original/"diagnostics/poseidon_arrays/wavelength_um.npy",allow_pickle=False)
    ref=np.load(a.original/"diagnostics/poseidon_arrays/transmission.npy",allow_pickle=False)
    with np.load(a.truth,allow_pickle=False) as f:
        vw=vacuum(f["wavelength_nm"],str(f["wavelength_medium"].item()))
        np.testing.assert_array_equal(f["flux"],ref)
    ids=np.searchsorted(vw,w)
    if np.any(ids>=len(vw)): raise ValueError("Grid coverage")
    np.testing.assert_array_equal(vw[ids],w)
    F=Forward(a.original,raw[ids],np.asarray(s["bounds"]))
    origin=np.array([F.T,0.,0.])
    err=float(np.max(abs(F(origin)-ref[ids]))*1e6)
    if err>.1: raise RuntimeError("Reference reproduction failed")
    return F,origin,err

def reweight(a):
    s,rows,w,best,ref=context(a)
    root,path,ix,M=measurement(a,0,s,rows,w)
    F,origin,err=forward(a,s,w)
    post=np.load(a.retrieval/"posterior_equal_weight.npy",allow_pickle=False)
    logw=[]
    for i,theta in enumerate(post[:,:3]):
        logw.append(-M.loglike(M.project(F(theta)[ix])))
        if (i+1)%100==0: print("Evaluated",i+1,len(post),flush=True)
    logw=np.asarray(logw); weights=np.exp(logw-logw.max()); weights/=weights.sum()
    def quant(x,wt):
        j=np.argsort(x); c=np.cumsum(wt[j])-.5*wt[j]
        return np.interp([.025,.16,.5,.84,.975],c,x[j]).tolist()
    ess=float(1/(weights@weights))
    report=dict(samples=len(post),effective_sample_size=ess,ess_fraction=ess/len(post),
        max_weight=float(weights.max()),reference_max_error_ppm=err,
        full_quantiles=np.quantile(post[:,:3],[.025,.16,.5,.84,.975],axis=0).T.tolist(),
        omitted00_quantiles=[quant(post[:,j],weights) for j in range(3)],
        limitations="Importance reweighting only; cannot recover posterior regions absent from original draws. Low ESS or dominant weights require independent rerun. No segment removed from primary retrieval.")
    np.savez_compressed(a.output/"weights.npz",samples=post,weights=weights,log_weights=logw)
    (a.output/"sensitivity.json").write_text(json.dumps(report,indent=2))
    print(json.dumps(report),flush=True)

def library(a):
    s,rows,w,best,ref=context(a)
    F,origin,err=forward(a,s,w)
    # Seven local axis models plus joint best and two correlated posterior draws.
    with np.load(a.retrieval/"posterior_predictive_intrinsic.npz",allow_pickle=False) as f:
        peak=f["best_parameters"]; draws=f["draw_parameters"]
    names=["reference"]; params=[origin]
    for j,(label,step) in enumerate(zip(("temperature","CO","H2O"),(100.,.25,.25))):
        for sign in (-1,1):
            t=origin.copy(); t[j]+=sign*step
            names.append(label+("_minus" if sign<0 else "_plus")); params.append(t)
    names.append("joint_best"); params.append(peak)
    # Draw extremes along the temperature axis from the existing predictive set.
    for name,i in (("posterior_cool",np.argmin(draws[:,0])),("posterior_hot",np.argmax(draws[:,0]))):
        names.append(name); params.append(draws[i])
    flux=np.stack([F(t) for t in params])
    params=np.asarray(params)-origin
    records=[]
    for k in a.segments:
        root,path,ix,M=measurement(a,k,s,rows,w)
        C=np.column_stack([M.project(y[ix]) for y in flux])
        Y=np.column_stack([(1-__import__("exoatmosim.observing.native_pixel_forward",fromlist=["interpolator"]).interpolator(w[ix],y[ix])(M.x))*1000 for y in flux])
        projection=np.sqrt(np.mean((M.B@C-Y)**2,axis=0))*1000
        np.savez_compressed(a.output/f"segment_{k:02d}.npz",coefficients=C,parameters=params,names=np.array(names),planet_knots=M.k)
        records.append(dict(segment=k,measurement_sha256=digest(path),projection_rms_ppm=projection.tolist(),
            marginalized_delta_objective=[float(-2*(M.loglike(c)-M.loglike(C[:,0]))) for c in C.T]))
    (a.output/"library.json").write_text(json.dumps(dict(reference_max_error_ppm=err,names=names,parameters=params.tolist(),segments=records),indent=2))
    print("Physical library complete",flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("diagnose","reweight","library"))
    for n in ("campaign","original","truth"): p.add_argument("--"+n,type=Path)
    for n in ("measurements","retrieval","output"): p.add_argument("--"+n,type=Path,required=True)
    p.add_argument("--segments",type=int,nargs="+",default=list(range(21)))
    a=p.parse_args()
    if a.mode=="diagnose" and a.campaign is None: p.error("diagnose requires campaign")
    if a.mode!="diagnose" and (a.original is None or a.truth is None): p.error("Require original and truth")
    if len(set(a.segments))!=len(a.segments) or any(k not in range(21) for k in a.segments): p.error("Invalid segments")
    a.output.mkdir(parents=True,exist_ok=False)
    globals()[a.mode](a)

if __name__=="__main__": main()
