"""REAL02: OOT-only model comparison. Never fits a planet or uploads data.

Uses certified training initialization from a previous observational extraction.
Finite exploratory coordinate scans, not calibrated instrumental posteriors.
Every candidate is refit on the same OOT training exposures, scored on the same
disjoint validation pixels. No claim of independent final test after REAL01.
"""
import argparse,json,hashlib,gc
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline
from scipy.sparse.linalg import lsqr
from scipy.ndimage import gaussian_filter1d
from .native_joint import Joint
from .observational_extract import load,sha
from .observing.native_profile import local,optimize_profile
from .observing.native_predictive import partitions,heldout
from .observing.native_pixel_forward import C
from .observational_component_plots import save_components

class DiagnosticJoint(Joint):
    """Only used in this experiment; production extraction is unchanged."""
    def configure(self,degree,tell_shift):
        self.fit_throughput=True
        self.degree=int(degree)
        self.tell_shift=float(tell_shift)
        # Common observer coordinate across all nights. This permits smooth
        # multiplicative corrections BEFORE convolution and pixel integration.
        x=2*(self.x-self.x[0])/(self.x[-1]-self.x[0])-1
        self.poly=np.stack([x,2*x*x-1])
    @property
    def nuisance_size(self):
        return 3+self.degree
    @property
    def nuisance_bounds(self):
        return np.r_[np.log([.1,.005]),-10.,np.full(self.degree,-2.)],np.r_[np.log([5.,30.]),10.,np.full(self.degree,2.)]
    def tau(self,i,q,x=None):
        # Template-only shift is separate from changing detector wavelengths.
        # Positive value shifts absorption to larger observer wavelengths.
        x=self.x if x is None else x
        return super().tau(i,q,x-np.log1p(self.tell_shift/C))
    def transmission(self,i,q):
        a=q[2]+(q[3:]@self.poly[:self.degree] if self.degree else 0.)
        return np.exp(-self.tau(i,q)+a)

def atomic_json(path,data):
    tmp=path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data,indent=2,allow_nan=False))
    tmp.replace(path)

def shifted_edges(edges,d,shifts):
    e=np.broadcast_to(edges,(len(d["seed"]),edges.shape[-1])).copy() if edges.ndim==1 else edges.copy()
    return e*(1+np.asarray(shifts)[d["seed"],None]/C)

def build(edges,d,cfg,master,spacing,norm,spec):
    e=shifted_edges(edges,d,spec["shifts"])
    # All rows are OOT; no in-transit measurements passed to Joint.
    J=DiagnosticJoint(e,spec["R"],d["rv"],d["y"],d["sigma"],d["valid"].copy(),d["am"],master,spacing,cfg["oversampling"],1e-6)
    J.configure(spec["degree"],spec["tell_shift"])
    J.norm=norm
    J.y=np.where(J.g,d["y"]/norm,0.)
    J.raw_sigma=np.where(J.g,d["sigma"]/norm,1.)
    J.sig=np.maximum(J.raw_sigma,1e-6)
    J.w=np.where(J.g,1/J.sig,0.)
    return J

def initial(J,old):
    knots,c,q=old
    if np.array_equal(knots,J.knots): c=c.copy()
    else:
        x=np.linspace(J.knots[3],J.knots[-4],max(1000,8*J.n))
        B=BSpline.design_matrix(x,J.knots,3)
        v=BSpline(knots,c,3)(np.clip(x,knots[3],knots[-4]))
        c=lsqr(B,v,atol=1e-12,btol=1e-12,iter_lim=10*J.n)[0]
    if not np.isfinite(c).all() or c.min()<=1e-4 or c.max()>=20:
        raise ValueError("Warm stellar transfer violates original bounds")
    v=np.zeros((len(q),J.nuisance_size))
    k=min(v.shape[1],q.shape[1]); v[:,:k]=q[:,:k]
    # Do not silently clip an existing physical solution.
    lo,hi=J.nuisance_bounds
    if np.any(v<lo) or np.any(v>hi): raise ValueError("Warm nuisance bounds")
    return c,v

def support(J,c,q,ids,d,out):
    """Local Jacobian support, not a posterior variance or mode rank."""
    nights=np.unique(d["seed"])
    raw=np.zeros((len(nights),J.n)); proj=raw.copy()
    for i in ids:
        _,r,A,Q=local(J,i,np.log(c),q[i],True)
        j=int(np.flatnonzero(nights==d["seed"][i])[0])
        a=np.asarray(A.power(2).sum(axis=0)).ravel()
        raw[j]+=a
        proj[j]+=np.maximum(0,a-np.sum(np.asarray(A.T@Q)**2,axis=1))
    w=np.exp(np.array([J.knots[k+1:k+4].mean() for k in range(J.n)]))
    total=proj.sum(axis=0); positive=total[total>0]
    ref=float(np.median(positive)) if len(positive) else 0.
    np.savez_compressed(out/"stellar_support.npz",wavelength_nm=w,coefficients=c,raw_diagonal=raw,projected_diagonal=proj,night_ids=nights)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,1,figsize=(13,7),sharex=True,layout="constrained")
    ax[0].plot(w,c); ax[0].set_ylabel("Stellar spline coefficient")
    for j,n in enumerate(nights):
        ax[1].plot(w,np.maximum(proj[j],1e-30),label=f"Night {n}",lw=.7)
    ax[1].plot(w,np.maximum(total,1e-30),color="k",lw=1,label="Joint")
    ax[1].set(yscale="log",xlabel="Stellar rest vacuum nm",ylabel="Projected local information diagonal")
    ax[1].legend(); fig.savefig(out/"stellar_support.png",dpi=150); plt.close(fig)
    return dict(reference_diagonal=ref,zero_support=int(np.sum(total<=0)),
        below_1pct_median=int(np.sum(total<.01*ref)) if ref else len(total),
        coefficients=len(total),min_coefficient_support=float(total[np.argmin(c)]),
        max_coefficient_support=float(total[np.argmax(c)]),
        limitations="Diagonal only; does not establish joint identifiability. No pixels or coefficients removed.")

def residual_metrics(J,c,q,ids,score,d,out):
    """Validation calibration pixels fit nuisances; evaluate only score pixels."""
    allg=J.g.copy(); allw=J.w.copy(); records=[]
    raw=[]
    for i in ids:
        hold=allg[i]&score[i]; cal=allg[i]&~score[i]
        try:
            J.g[i]=cal; J.w[i]=np.where(cal,allw[i],0.)
            qi,*_=local(J,i,np.log(c),q[i],True)
        finally:
            J.g[i]=allg[i]; J.w[i]=allw[i]
        pred=J.predict(i,c,qi)
        z=np.where(hold,(J.y[i]-pred)*allw[i],np.nan)
        raw.append(z)
        records.append(dict(night=int(d["seed"][i]),exposure=int(d["exposure"][i]),power=float(np.nanmean(z*z)),
            nuisance=qi.tolist()))
    Z=np.stack(raw)
    np.savez_compressed(out/"validation_residuals.npz",standardized_residual=Z,ids=ids,night=d["seed"][ids])
    atomic_json(out/"validation_exposures.json",records)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    nights=np.unique(d["seed"][ids])
    fig,ax=plt.subplots(len(nights),2,figsize=(13,3*len(nights)),squeeze=False,layout="constrained")
    summary=[]
    for j,night in enumerate(nights):
        zz=Z[d["seed"][ids]==night]
        good=np.isfinite(zz)
        cnt=good.sum(axis=0); mean=np.divide(np.nansum(zz,axis=0),cnt,out=np.zeros(zz.shape[1]),where=cnt>0)
        # Smoothing a diagnostic only, never the observations or likelihood.
        den=gaussian_filter1d((cnt>0).astype(float),20.)
        broad=np.divide(gaussian_filter1d(mean,20.),den,out=np.zeros_like(mean),where=den>1e-8)
        m=cnt>0
        summary.append(dict(night=int(night),chi2_per_valid=float(np.nanmean(zz**2)),
            coherent_mean_rms=float(np.sqrt(np.mean(mean[m]**2))),
            broad_mean_rms=float(np.sqrt(np.mean(broad[m]**2))),
            narrow_mean_rms=float(np.sqrt(np.mean((mean[m]-broad[m])**2)))))
        im=ax[j,0].imshow(zz,aspect="auto",interpolation="nearest",vmin=-5,vmax=5,cmap="RdBu_r")
        fig.colorbar(im,ax=ax[j,0]); ax[j,0].set(title=f"Night {night}: held-out pixels",xlabel="Native pixel",ylabel="Validation exposure")
        ax[j,1].plot(np.where(m,mean,np.nan),lw=.6,label="Coherent mean")
        ax[j,1].plot(np.where(m,broad,np.nan),lw=1,label="Broad diagnostic")
        ax[j,1].legend(); ax[j,1].set(xlabel="Native pixel",ylabel="Standardized residual")
    fig.savefig(out/"validation_residuals.png",dpi=150); plt.close(fig)
    return summary

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True,help="REAL01 extraction directory")
    p.add_argument("--segment",type=int,default=16)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--iterations",type=int,default=80)
    p.add_argument("--shift-kms",type=float,default=.5)
    p.add_argument("--resume",action="store_true")
    a=p.parse_args(argv)
    if a.iterations<1 or a.shift_kms<=0: p.error("Invalid scan settings")
    source=a.source.resolve(); out=a.output.resolve()
    if out==source or source in out.parents: raise ValueError("Output must be separate from source")
    manifest=source/"extraction_manifest.json"
    plan=json.loads(manifest.read_text()); cfg=plan["config"]
    if not cfg.get("fit_throughput",False): raise ValueError("Require scalar throughput source")
    master=Path(plan["master"]); roots=[Path(v) for v in plan["observations"]]
    if sha(master)!=plan["master_sha256"]: raise ValueError("Telluric master changed")
    for r in roots:
        for name in ["observing_conditions.ecsv" if (r/"observing_conditions.ecsv").exists() else "obs_times"]+[f"{s}_{a.segment}.fits" for s in ("order","sigma","wave")]:
            f=r/name
            if sha(f)!=plan["input_sha256"][str(f)]: raise ValueError(f"Input changed: {f}")
    sel=source/f"selection_{a.segment:02d}"
    report=json.loads((sel/"selection.json").read_text())
    spacing=float(report["selected_spacing_kms"]); lam=float(report["selected_penalty"])
    winner=[r for r in report["candidates"] if r["spacing_kms"]==spacing and r["penalty"]==lam and r["status"]=="stationarity_verified"]
    if len(winner)!=1: raise ValueError("Require certified source training candidate")
    warm=sel/"selected_training.npz"
    with np.load(warm,allow_pickle=False) as f:
        start=(f["stellar_knots"],f["stellar_coefficients"],f["log_columns"])
        norm=float(f["normalization"])
    edges,d=load(roots,cfg,a.segment)
    oot=np.flatnonzero(d["weight"]==0)
    if edges.ndim==2: edges=edges[oot]
    d={k:v[oot] for k,v in d.items()}
    train,val,test,score=partitions(d["seed"],d["exposure"],d["weight"],d["y"].shape[1])
    for key,v in (("train_ids",train),("validation_ids",val),("test_ids",test),("exposure_seed",d["seed"]),("source_exposure",d["exposure"])):
        np.testing.assert_array_equal(report[key],v)
    # The previously seen test partition is not used for model selection here.
    # REAL01 already reported it, so it is not a pristine final test.
    # Use the same scoring pixels for baseline and candidates for comparability.
    out.mkdir(parents=True,exist_ok=a.resume)
    settings=dict(source=str(source),manifest_sha256=sha(manifest),selection_sha256=sha(sel/"selection.json"),warm_sha256=sha(warm),
        segment=a.segment,spacing=spacing,penalty=lam,iterations=a.iterations,shift_kms=a.shift_kms,tolerance=.005,
        train=train.tolist(),validation=val.tolist(),reserved_test=test.tolist(),
        limitations="Exploratory one-coordinate scans. Fixed stellar spacing/penalty from REAL01; correlated-noise holdouts not independent. No planet fit. No final scientific calibration or posterior.")
    settings_path=out/"settings.json"
    if settings_path.exists():
        if json.loads(settings_path.read_text())!=settings: raise ValueError("Resume settings changed")
    else: atomic_json(settings_path,settings)
    records=[]
    def run(name,spec,old):
        dest=out/name; dest.mkdir(exist_ok=True)
        record=dest/"result.json"; state=dest/"fit.npz"
        if a.resume and record.exists():
            rec=json.loads(record.read_text())
            if rec["spec"]!=spec: raise ValueError("Candidate settings changed")
            if rec["status"]=="stationarity_verified":
                if sha(state)!=rec["fit_sha256"]: raise ValueError("Checkpoint changed")
                with np.load(state,allow_pickle=False) as f: fit=(f["knots"],f["c"],f["q"])
            else: fit=None
            records.append(rec); return rec,fit
        rec=dict(name=name,spec=spec,status="failed")
        try:
            J=build(edges,d,cfg,master,spacing,norm,spec)
            c,q=initial(J,old)
            c,q,h=optimize_profile(J,train,c,q,lam,a.iterations,"REAL02_"+name,tol=.005)
            atomic_json(dest/"history.json",h)
            status=h[-1]["status"]
            save_components(J,c,q,d,dest,ids=train,status=status)
            np.savez_compressed(state,knots=J.knots,c=c,q=q)
            rec.update(status=status,training=J.metrics(train,c,q),fit_sha256=sha(state))
            if status=="stationarity_verified":
                if c.min()<=1.01e-4 or c.max()>=19.99: raise ValueError("Stellar coefficient boundary")
                v,_=heldout(J,val,c,q,score)
                rec["validation"]=v
                rec["support"]=support(J,c,q,train,d,dest)
                rec["residuals_by_night"]=residual_metrics(J,c,q,val,score,d,dest)
                fit=(J.knots.copy(),c,q)
            else: fit=None
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
            rec.update(status="failed",error=str(exc)); fit=None
        finally:
            if "J" in locals(): del J
            gc.collect()
        atomic_json(record,rec); records.append(rec)
        print(json.dumps(rec),flush=True)
        return rec,fit
    def choose(options):
        good=[(r,f) for r,f in options if r["status"]=="stationarity_verified" and f is not None]
        if not good: raise RuntimeError("No certified candidate in comparison")
        return min(good,key=lambda rf:rf[0]["validation"]["chi2_per_valid"])
    base=dict(shifts=[0.]*len(roots),R=float(cfg["resolution"]),degree=0,tell_shift=0.)
    baseline=run("a_baseline_support",base,start)
    if baseline[1] is None: raise RuntimeError("Baseline failed; inspect local diagnostics")
    best=baseline
    # Greedy coordinate scan for each night's absolute detector wavelength shift.
    for night in range(len(roots)):
        options=[best]
        for dv in (-a.shift_kms,a.shift_kms):
            spec=dict(best[0]["spec"]); spec["shifts"]=list(spec["shifts"]); spec["shifts"][night]=dv
            options.append(run(f"b_night{night}_{dv:+g}kms",spec,best[1]))
        best=choose(options)
    # Compare throughput complexity with calibration held at selected values.
    anchor=best; options=[anchor]
    for degree in (1,2):
        options.append(run(f"c_throughput_degree{degree}",dict(anchor[0]["spec"],degree=degree),anchor[1]))
    best=choose(options)
    # Coarse effective common Gaussian resolving-power scan.
    anchor=best; options=[anchor]
    for factor in (.8,1.2):
        options.append(run(f"d_resolution_{factor:g}",dict(anchor[0]["spec"],R=base["R"]*factor),anchor[1]))
    best=choose(options)
    # Template-only common shift is a diagnostic of model/reference mismatch.
    # It is degenerate with a common detector shift and cannot independently
    # determine absolute wavelength calibration.
    anchor=best; options=[anchor]
    for dv in (-a.shift_kms,a.shift_kms):
        options.append(run(f"e_telluric_shift_{dv:+g}",dict(anchor[0]["spec"],tell_shift=dv),anchor[1]))
    best=choose(options)
    final=run("f_combined_refit",best[0]["spec"],best[1])
    best=choose([best,final])
    summary=dict(baseline=baseline[0],selected=best[0],candidates=records,
        limitations=settings["limitations"],next_step="Inspect support and residual morphology locally before extending production model.")
    atomic_json(out/"summary.json",summary)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    good=[r for r in records if r["status"]=="stationarity_verified"]
    fig,ax=plt.subplots(figsize=(12,max(4,.42*len(good))),layout="constrained")
    ax.barh([r["name"] for r in good],[r["validation"]["chi2_per_valid"] for r in good])
    ax.axvline(baseline[0]["validation"]["chi2_per_valid"],color="k",ls="--",label="Scalar baseline")
    ax.invert_yaxis(); ax.set_xlabel("Held-out OOT chi-square per valid pixel"); ax.legend()
    fig.savefig(out/"model_comparison.png",dpi=150); plt.close(fig)
    print("Selected exploratory model:",best[0]["name"],flush=True)

if __name__=="__main__":
    main()
