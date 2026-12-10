"""Native extraction NE0/NE1. Never opens campaign truth or planet FITS.

Fit the rotation-broadened, pre-instrument rest-frame stellar spectrum.
Model selection uses held-out exposures only; a second held-out set is
reserved for reporting. No stellar template, resampling, or predivision.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.interpolate import BSpline
from astropy.io import fits
from .observing.native_orders import vacuum
from .observing.native_pixel_forward import C,pixel_edges,forward
from .observing.native_linear import detector_response,stellar_knots,stellar_design

VARIANTS=("N1_star","N2_joint_null","N3_noisy_null","N4_planet","N5_noisy_planet")


def load_segment(root,variant,k):
    folder=root/variant
    m=json.loads((folder/"run_manifest.json").read_text())
    if m["backend"]!="NATIVE_PIXEL_V1" or m["sampling"]!="integrated":
        raise ValueError("Only native integrated simulations supported")
    arr=[]
    for name in ("wave","order","noise"):
        data,h=fits.getdata(folder/f"{name}_{k}.fits",header=True)
        if str(h["WAVEMED"]).lower()!=m["wavelength_medium"] or h["WAVEFRAM"]!="TOPOCENT" or h["SEGMENT"]!=k:
            raise ValueError("FITS provenance mismatch")
        if name=="wave" and h["BUNIT"]!="nm": raise ValueError("Expected nm")
        arr.append(np.asarray(data,float))
    w,y,s=arr
    if w.ndim!=2 or y.shape!=w.shape or s.shape!=w.shape or len(w)!=len(m["source_exposures"]):
        raise ValueError("Array or exposure mismatch")
    if not np.isfinite(w).all() or np.any(w<=0) or np.any(np.diff(w,axis=1)<=0):
        raise ValueError("Invalid wavelength coordinates")
    if not np.all(w==w[0]): raise ValueError("NE1 currently needs fixed detector coordinates")
    valid=np.isfinite(y)&np.isfinite(s)&(s>0)
    return w[0],y,s,valid,m


def audit(campaign,seeds):
    report=[]
    for seed in seeds:
        root=campaign/f"seed_{seed:04d}"
        m=json.loads((root/"campaign_manifest.json").read_text())
        for k in m["segments"]:
            ref=None
            for v in VARIANTS:
                w,y,s,g,mv=load_segment(root,v,k)
                if ref is None: ref=w
                elif not np.array_equal(ref,w): raise ValueError("Variant wavelength mismatch")
                if np.any(np.isfinite(s)&(s<0)): raise ValueError("Negative uncertainty")
                report.append(dict(seed=seed,segment=k,variant=v,shape=list(y.shape),
                    valid=int(g.sum()),zero_flux=int(np.count_nonzero(y==0)),
                    zero_sigma=int(np.count_nonzero(s==0)),negative_flux=int(np.count_nonzero(y<0)),
                    nonfinite_flux=int(np.count_nonzero(~np.isfinite(y))),
                    nonfinite_sigma=int(np.count_nonzero(~np.isfinite(s)))))
    return report


def select_ids(n,limit):
    ids=np.unique(np.linspace(0,n-1,min(n,limit),dtype=int))
    if len(ids)<12: raise ValueError("Need at least 12 exposures per epoch")
    # Disjoint time-interleaved train, selection and final test exposures.
    role=np.arange(len(ids))%5
    return ids,np.where(role==0,"test",np.where(role==2,"validation","train"))


def fit(campaign,seeds,k,window,limit,oversampling,spacings,penalties,output):
    blocks=[]; allrv=[]; edges=None; centers=None; R=None
    for seed in seeds:
        root=campaign/f"seed_{seed:04d}"
        w,y,s,g,m=load_segment(root,"N1_star",k)
        if m["noise_drawn"]: raise ValueError("NE1 requires noiseless N1")
        rv=np.atleast_1d(np.genfromtxt(root/"rv_kms.csv",names=True,delimiter=","))
        if len(rv)!=len(y) or not np.array_equal(rv["source_exposure"],m["source_exposures"]):
            raise ValueError("RV exposure mismatch")
        vac=vacuum(w,m["wavelength_medium"]); full=vacuum(pixel_edges(w),m["wavelength_medium"])
        ix=np.flatnonzero((vac>=window[0])&(vac<=window[1]))
        if len(ix)<8 or np.any(np.diff(ix)!=1): raise ValueError("Invalid wavelength window")
        e=full[ix[0]:ix[-1]+2]
        if edges is None: edges=e; centers=vac[ix]; R=float(m["resolution"])
        elif not np.array_equal(edges,e) or R!=float(m["resolution"]):
            raise ValueError("NE1 currently needs common grid and resolution across epochs")
        ids,roles=select_ids(len(y),limit)
        for i,role in zip(ids,roles):
            r=float(rv["rvstar_observer_kms"][i]); allrv.append(r)
            blocks.append(dict(seed=seed,exposure=int(rv["source_exposure"][i]),role=str(role),
                rv=r,y=y[i,ix],sigma=s[i,ix],valid=g[i,ix]))
    train=[b for b in blocks if b["role"]=="train"]
    norm=float(np.median(np.concatenate([b["y"][b["valid"]] for b in train])))
    sig0=float(np.median(np.concatenate([b["sigma"][b["valid"]] for b in train])))
    if not np.isfinite([norm,sig0]).all() or min(norm,sig0)<=0: raise ValueError("Invalid training scale")
    x,K=detector_response(edges,R,oversampling)
    trials=[]; best=None
    for spacing in spacings:
        knots=stellar_knots(x,allrv,spacing)
        n=len(knots)-4
        D=sparse.diags([np.ones(n-2),-2*np.ones(n-2),np.ones(n-2)],[0,1,2],shape=(n-2,n),format="csr")
        mats=[stellar_design(x,K,knots,b["rv"]) for b in blocks]
        H=sparse.csr_matrix((n,n)); rhs=np.zeros(n); count=0
        for A,b in zip(mats,blocks):
            if b["role"]!="train": continue
            g=b["valid"]; wt=sig0/b["sigma"][g]
            Aw=A[g].multiply(wt[:,None]).tocsr()
            H=H+Aw.T@Aw; rhs+=Aw.T@(b["y"][g]/norm*wt); count+=int(g.sum())
        if not count: raise ValueError("No valid training pixels")
        for lam in penalties:
            # Dimensionless objective: weighted residual sum / N plus
            # mean squared coefficient curvature times lambda.
            # Tiny ridge anchors wholly unobserved modes to a flat spectrum.
            M=H/count+lam*(D.T@D)/(n-2)+sparse.eye(n)*1e-12
            c=spsolve(M.tocsc(),rhs/count+1e-12)
            if not np.isfinite(c).all(): continue
            ss=0.; nv=0
            for A,b in zip(mats,blocks):
                if b["role"]!="validation": continue
                g=b["valid"]; r=(A@c-b["y"]/norm)[g]*sig0/b["sigma"][g]
                ss+=float(r@r); nv+=len(r)
            if not nv: raise ValueError("No validation pixels")
            score=float(np.sqrt(ss/nv)*1e6)
            rec=dict(spacing_kms=spacing,penalty=lam,validation_weighted_rms_ppm=score,coefficients=n)
            trials.append(rec); print(json.dumps(rec),flush=True)
            if best is None or score<best[0]: best=(score,knots,c,rec)
    if best is None: raise ValueError("No valid candidate")
    _,knots,c,chosen=best
    fn=BSpline(knots,c,3,extrapolate=False)
    pred=[]; ref=[]; observed=[]; valid=[]; residual=[]; meta=[]
    for b in blocks:
        A=stellar_design(x,K,knots,b["rv"])
        y=A@c
        # Independently validate the sparse approximation using the shared
        # production reference, not the generating stellar truth.
        r=forward(edges,fn,rv_star=b["rv"],resolution=R,oversampling=160)
        pred.append(y); ref.append(r); observed.append(b["y"]/norm); valid.append(b["valid"])
        residual.append((y-b["y"]/norm)*1e6)
        meta.append(dict(seed=b["seed"],exposure=b["exposure"],role=b["role"],rv=b["rv"]))
    pred,ref,observed,valid,residual=map(np.asarray,(pred,ref,observed,valid,residual))
    def metrics(v):
        return dict(rms_ppm=float(np.sqrt(np.mean(v*v))),max_abs_ppm=float(np.max(np.abs(v))))
    scores={}
    for role in ("train","validation","test"):
        g=valid&np.array([b["role"]==role for b in blocks])[:,None]
        scores[role]=metrics(residual[g])
    op=metrics((pred-ref)[valid]*1e6)
    rest=np.linspace(knots[3],knots[-4],max(1000,len(c)*3))
    np.savez_compressed(output/"stellar_fit.npz",wavelength_nm=centers,edges_nm=edges,
        rest_wavelength_nm=np.exp(rest),stellar_flux=fn(rest),knots=knots,coefficients=c,
        normalization=norm,predicted=pred,reference=ref,observed=observed,valid=valid,residual_ppm=residual,
        exposure_seed=[b["seed"] for b in blocks],source_exposure=[b["exposure"] for b in blocks],
        role=[b["role"] for b in blocks])
    report=dict(chosen=chosen,candidates=trials,scores=scores,sparse_vs_reference=op,
        exposures=meta,pixels=len(centers),normalization=norm,
        minimum_stellar_flux=float(np.min(fn(rest))),limitations="Noiseless N1 only; fixed common detector grid; rotation-broadened pre-instrument spectrum, not de-rotated; penalized reconstruction, not posterior or intrinsic resolution claim; interleaved holdouts not independent nights; no truth used.")
    (output/"fit_summary.json").write_text(json.dumps(report,indent=2))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(3,1,figsize=(12,9),layout="constrained")
    ax[0].plot(np.exp(rest),fn(rest)); ax[0].set(xlabel="Rest vacuum nm",ylabel="Empirical stellar flux")
    j=next(i for i,b in enumerate(blocks) if b["role"]=="test")
    ax[1].plot(centers,observed[j],label="Observed"); ax[1].plot(centers,pred[j],ls="--",label="Prediction")
    ax[1].legend(); ax[1].set(xlabel="Detector vacuum nm",ylabel="Normalized flux")
    ax[2].plot(centers,residual[j],label="Held-out residual")
    ax[2].plot(centers,(pred[j]-ref[j])*1e6,label="Sparse minus reference")
    ax[2].legend(); ax[2].set(xlabel="Detector vacuum nm",ylabel="Residual ppm")
    fig.savefig(output/"stellar_fit.png",dpi=150); plt.close(fig)
    print(json.dumps(dict(chosen=chosen,scores=scores,sparse_vs_reference=op)),flush=True)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--campaign",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--seeds",type=int,nargs="+",default=[4,5])
    p.add_argument("--segment",type=int,default=18)
    p.add_argument("--window-nm",type=float,nargs=2,default=[2427,2433.5])
    p.add_argument("--exposures-per-seed",type=int,default=40)
    p.add_argument("--oversampling",type=float,default=80)
    p.add_argument("--spacings",type=float,nargs="+",default=[.5,.75,1.,1.5])
    p.add_argument("--penalties",type=float,nargs="+",default=[1e-10,1e-8,1e-6,1e-4])
    p.add_argument("--skip-audit",action="store_true")
    a=p.parse_args(argv)
    if min(a.spacings)<=0 or min(a.penalties)<=0: p.error("Positive spacings and penalties required")
    a.output.mkdir(parents=True,exist_ok=False)
    if not a.skip_audit:
        rows=audit(a.campaign,a.seeds)
        (a.output/"audit.json").write_text(json.dumps(rows,indent=2))
        print(f"NE0 audited {len(rows)} segment/variant combinations",flush=True)
    fit(a.campaign,a.seeds,a.segment,a.window_nm,a.exposures_per_seed,a.oversampling,a.spacings,a.penalties,a.output)


if __name__=="__main__": main()
