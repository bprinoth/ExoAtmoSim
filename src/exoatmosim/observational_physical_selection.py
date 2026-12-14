"""OOT-only staged physical model selection on uncorrected native spectra."""
import argparse,json,fcntl,gc
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline
from scipy.optimize import lsq_linear
from scipy.ndimage import gaussian_filter1d
from .observational_extract import load,sha
from .observational_oot_diagnostics import build,atomic_json
from .observational_component_plots import save_components
from .observing.native_bounded_profile import optimize_bounded
from .observing.native_predictive import partitions,heldout
from .observing.native_profile import local
from .observing.native_pixel_forward import C

def anchor_rows(J,ids,strength):
    raw=np.zeros(J.n)
    for i in ids:
        A=J.detector(i)[J.g[i]]@J.B[i].multiply(J.transmission(i,np.zeros(J.nuisance_size))[:,None]).tocsr()
        A=A.multiply(J.w[i,J.g[i],None])
        raw+=np.asarray(A.power(2).sum(axis=0)).ravel()
    positive=raw[raw>0]
    if not len(positive): raise ValueError("No training coverage for stellar basis")
    ref=float(np.median(positive))
    covered=np.flatnonzero(raw>=.01*ref)
    if not len(covered): raise ValueError("No supported stellar coefficients")
    weak=np.clip(1-raw/(.01*ref),0,1)
    # Anchor contiguous exterior tails only. Interior telluric gaps stay
    # governed by the tested stellar curvature penalty.
    weak[covered[0]:covered[-1]+1]=0.
    return sparse.diags(np.sqrt(strength*ref*weak),format="csr"),raw/ref,weak

def transfer(J,start):
    k,c,q=start
    if np.array_equal(k,J.knots): c=c.copy()
    else:
        x=np.linspace(J.knots[3],J.knots[-4],8*J.n)
        B=BSpline.design_matrix(x,J.knots,3)
        v=BSpline(k,c,3)(np.clip(x,k[3],k[-4]))
        ans=lsq_linear(B,v,bounds=(1e-4,20.),tol=1e-12,lsmr_tol=1e-12,max_iter=200)
        if not ans.success: raise RuntimeError("Warm reprojection failed")
        c=ans.x
    qq=np.zeros((len(q),J.nuisance_size)); n=min(q.shape[1],qq.shape[1]); qq[:,:n]=q[:,:n]
    return c,qq

def validation(J,c,q,ids,score,d):
    """One calibration fit per exposure; score disjoint native pixels only."""
    saved=[]
    for i in ids:
        g=J.g[i].copy(); wt=J.w[i].copy(); hold=g&score[i]; cal=g&~score[i]
        if min(hold.sum(),cal.sum())<10: raise ValueError("Insufficient calibration or score pixels")
        try:
            J.g[i]=cal; J.w[i]=np.where(cal,wt,0.)
            qi,*_=local(J,i,np.log(c),q[i],True)
        finally: J.g[i]=g; J.w[i]=wt
        pred=J.predict(i,c,qi)
        residual=(J.y[i]-pred)[hold]
        e=J.edges if J.edges.ndim==1 else J.edges[i]
        wd=(e[:-1]+e[1:])/2
        saved.append(dict(i=int(i),night=int(d["seed"][i]),exposure=int(d["exposure"][i]),wavelength=wd,
            observed=J.y[i],predicted=pred,hold=hold,valid=g,weights=wt,q=qi,
            squared=float(residual@residual),chi2=float(np.sum((residual*wt[hold])**2)),count=int(hold.sum())))
    def summarize(rows):
        n=sum(r["count"] for r in rows)
        return dict(chi2_per_valid=sum(r["chi2"] for r in rows)/n,rms_ppm=1e6*np.sqrt(sum(r["squared"] for r in rows)/n),valid=n)
    by_night=[dict(night=int(n),**summarize([r for r in saved if r["night"]==n])) for n in np.unique(d["seed"][ids])]
    return summarize(saved),by_night,saved

def atlas(J,c,q,ids,score,d,relative,weak,out,saved):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x=np.linspace(J.knots[3],J.knots[-4],8*J.n)
    w=np.exp(x); B=BSpline.design_matrix(x,J.knots,3)
    s=B@c
    broad=gaussian_filter1d(s,1/(J.R*np.sqrt(8*np.log(2)))/(x[1]-x[0]))
    support=B@relative
    anchor=B@weak
    nights=np.unique(d["seed"][ids])
    chosen=[]
    for night in nights:
        rows=[r for r in saved if r["night"]==night]; r=rows[len(rows)//2]
        i=r["i"]; qi=r["q"]; shift=1+J.rv[i]/C
        # Diagnostic effective transmission, not an optical-depth convolution.
        td=J.detector(i)@np.exp(-J.tau(i,qi))
        chosen.append((night,r["wavelength"]/shift,r["observed"],r["predicted"],td,r["hold"],r["valid"],r["weights"],qi))
    windows=[("full",w[0],w[-1])]
    for center in (2261.5,2264.,2268.3,2270.2,2272.2,2274.5):
        if w[0]<center<w[-1]: windows.append((str(center),center-.35,center+.35))
    for label,lo,hi in windows:
        fig,ax=plt.subplots(5,1,figsize=(14,11),sharex=True,layout="constrained")
        ax[0].plot(w,s,label="Intrinsic",lw=.8); ax[0].plot(w,broad,label="Gaussian broadened",lw=1)
        ax[0].fill_between(w,0,1,where=support<.01,transform=ax[0].get_xaxis_transform(),alpha=.12,color="gray")
        ax[0].set(ylim=(0,2),ylabel="Stellar flux"); ax[0].legend()
        ax[1].plot(w,s-broad,lw=.7); ax[1].set_ylabel("Intrinsic − broadened")
        for night,wd,y,p,td,hold,g,wt,qi in chosen:
            ax[2].plot(wd,td,lw=.8,label=f"Night {night}")
            line,=ax[3].plot(wd,np.where(g,y,np.nan),lw=.6,label=f"N{night} observed")
            ax[3].plot(wd,np.where(g,p,np.nan),ls="--",lw=.8,color=line.get_color())
            ax[4].plot(wd[hold],((y-p)*wt)[hold],".",ms=2,label=f"N{night}")
        ax[2].set_ylabel("Pixel telluric transmission"); ax[2].legend()
        ax[3].set_ylabel("Detector flux (normalized)"); ax[3].legend(ncol=3)
        ax[4].axhline(0,color="k",lw=.5); ax[4].set(ylabel="Held-out residual / sigma",xlabel="Stellar rest vacuum nm",xlim=(lo,hi)); ax[4].legend()
        fig.suptitle("Validation exposure per night | nuisance fit on calibration pixels only")
        fig.savefig(out/f"spectral_atlas_{label}.png",dpi=140); plt.close(fig)
    fig,ax=plt.subplots(3,1,figsize=(13,7),sharex=True,layout="constrained")
    ax[0].plot(w,s); ax[0].set(ylabel="Stellar flux, full range")
    ax[1].plot(w,s); ax[1].set(ylim=(0,2),ylabel="Stellar flux, zoom")
    ax[2].plot(w,np.maximum(support,1e-4),label="Fixed support / median"); ax[2].axhline(.01,ls="--")
    ax[2].fill_between(w,0,1,where=anchor>0,transform=ax[2].get_xaxis_transform(),alpha=.12,color="orange",label="Exterior anchor region (if enabled)")
    ax[2].set(yscale="log",ylim=(1e-4,max(2,float(support.max()))),ylabel="Relative support",xlabel="Stellar rest vacuum nm"); ax[2].legend()
    fig.savefig(out/"coverage.png",dpi=140); plt.close(fig)
    fig,ax=plt.subplots(len(nights),1,figsize=(13,8),squeeze=False,layout="constrained")
    for a,night in zip(ax[:,0],nights):
        for j,r in enumerate([v for v in saved if v["night"]==night]):
            hold=r["hold"]; z=((r["observed"]-r["predicted"])*r["weights"])[hold]
            im=a.scatter(r["wavelength"][hold],np.full(hold.sum(),j),c=z,s=2,cmap="RdBu_r",vmin=-5,vmax=5,rasterized=True)
        a.set(title=f"Night {night}",ylabel="Validation exposure",xlabel="Observer vacuum nm"); fig.colorbar(im,ax=a,label="Residual / sigma")
    fig.savefig(out/"heldout_residual_map.png",dpi=140); plt.close(fig)
    fig,ax=plt.subplots(4,1,figsize=(13,10),layout="constrained")
    for night in nights:
        rows=[r for r in saved if r["night"]==night]; qi=np.stack([r["q"] for r in rows])
        exp=[r["exposure"] for r in rows]
        for j,label in enumerate(("Dry column scale","Wet column scale","Scalar throughput")):
            ax[j].plot(exp,np.exp(qi[:,j]),".-",ms=3,label=f"Night {night}"); ax[j].set(ylabel=label,xlabel="Exposure index")
        dx=J.x[::max(1,len(J.x)//2000)]
        pol=J.poly[:J.degree,::max(1,len(J.x)//2000)]
        shape=np.exp(qi[:,3:]@pol)
        a,b,cq=np.percentile(shape,[5,50,95],axis=0)
        line,=ax[3].plot(np.exp(dx),b,label=f"Night {night}"); ax[3].fill_between(np.exp(dx),a,cq,color=line.get_color(),alpha=.15)
    ax[3].set(xlabel="Observer vacuum nm",ylabel="Relative chromatic throughput")
    for a in ax: a.legend()
    fig.suptitle("Atmospheric / throughput nuisance estimates from calibration pixels")
    fig.savefig(out/"atmospheric_columns_and_throughput.png",dpi=140); plt.close(fig)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True); p.add_argument("--output",type=Path,required=True)
    p.add_argument("--segment",type=int,default=16); p.add_argument("--iterations",type=int,default=40)
    p.add_argument("--resume",action="store_true"); a=p.parse_args(argv)
    source=a.source.resolve(); out=a.output.resolve()
    if source==out or source in out.parents or out in source.parents: raise ValueError("Separate output required")
    if a.iterations<1: raise ValueError("Positive iterations required")
    manifest=source/"extraction_manifest.json"; plan=json.loads(manifest.read_text()); cfg=plan["config"]
    master=Path(plan["master"])
    if sha(master)!=plan["master_sha256"]: raise ValueError("Master changed")
    for path,digest in plan["input_sha256"].items():
        if sha(Path(path))!=digest: raise ValueError(f"Input changed: {path}")
    roots=[Path(v) for v in plan["observations"]]
    if not cfg.get("fit_throughput"): raise ValueError("Scalar throughput source required")
    sel=source/f"selection_{a.segment:02d}"; report=json.loads((sel/"selection.json").read_text())
    sp,lam=report["selected_spacing_kms"],report["selected_penalty"]
    if not any(r["spacing_kms"]==sp and r["penalty"]==lam and r["status"]=="stationarity_verified" for r in report["candidates"]): raise ValueError("Uncertified source")
    warm=sel/"selected_training.npz"
    with np.load(warm,allow_pickle=False) as f:
        start=(f["stellar_knots"],f["stellar_coefficients"],f["log_columns"]); norm=float(f["normalization"])
    edges,d=load(roots,cfg,a.segment); oot=np.flatnonzero(d["weight"]==0)
    if edges.ndim==2: edges=edges[oot]
    d={k:v[oot] for k,v in d.items()}
    train,val,test,score=partitions(d["seed"],d["exposure"],d["weight"],d["y"].shape[1])
    for key,v in (("train_ids",train),("validation_ids",val),("test_ids",test),("exposure_seed",d["seed"]),("source_exposure",d["exposure"])):
        np.testing.assert_array_equal(report[key],v)
    out.mkdir(parents=True,exist_ok=a.resume)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    settings=dict(version=2,source=str(source),manifest_sha256=sha(manifest),selection_sha256=sha(sel/"selection.json"),warm_sha256=sha(warm),iterations=a.iterations,segment=a.segment,train=train.tolist(),validation=val.tolist(),reserved_test=test.tolist(),anchor_threshold=.01,anchor_region="contiguous exterior tails only",anchor_strengths=[0.,.01,.1],spacings=[1.,1.5,2.,3.],penalties=[100.,10.],degrees=[0,1,2],tolerance=.005)
    if (out/"settings.json").exists():
        if json.loads((out/"settings.json").read_text())!=settings: raise ValueError("Resume settings changed")
    else: atomic_json(out/"settings.json",settings)
    base=dict(shifts=[0.]*len(roots),R=float(cfg["resolution"]),degree=0,tell_shift=0.,spacing=sp,lam=lam,anchor=0.)
    records=[]
    def run(name,spec,parent):
        dest=out/name; dest.mkdir(exist_ok=True)
        result=dest/"result.json"; state=dest/"fit.npz"
        if result.exists():
            if not a.resume: raise FileExistsError(result)
            rec=json.loads(result.read_text())
            if rec["spec"]!=spec: raise ValueError("Candidate settings changed")
            records.append(rec)
            if rec.get("eligible"):
                if sha(state)!=rec["fit_sha256"]: raise ValueError("Checkpoint changed")
                with np.load(state,allow_pickle=False) as f: return rec,(f["knots"],f["c"],f["q"])
            return rec,None
        rec=dict(name=name,spec=spec,status="failed",eligible=False)
        # Keep any interrupted checkpoint instead of overwriting it. The
        # candidate restarts from the same deterministic parent.
        if (dest/"bounded_accepted.npz").exists():
            import time
            dest.rename(dest.with_name(dest.name+f".interrupted_{time.time_ns()}"))
            dest.mkdir()
        print("Starting",name,json.dumps(spec),flush=True)
        try:
            J=build(edges,d,cfg,master,spec["spacing"],norm,spec)
            L,relative,weak=anchor_rows(J,train,spec["anchor"])
            c,q=transfer(J,parent)
            c,q,h=optimize_bounded(J,train,c,q,spec["lam"],a.iterations,name,tol=.005,extra_precision_rows=L,output=dest)
            rec.update(status=h[-1]["status"],terminal=h[-1],training=J.metrics(train,c,q))
            np.savez_compressed(state,knots=J.knots,c=c,q=q,relative_support=relative,anchor_weights=weak)
            rec["fit_sha256"]=sha(state)
            save_components(J,c,q,d,dest,ids=train,status=rec["status"])
            rec["exterior_anchor_coefficients"]=int(np.sum(weak>0))
            rec["stellar_bound_count"]=int(np.sum((c<=1e-4*(1+1e-8))|(c>=20*(1-1e-8))))
            v,by_night,saved=validation(J,c,q,val,score,d)
            rec["validation"]=v; rec["by_night"]=by_night
            rec["balanced_validation"]=float(np.mean([v["chi2_per_valid"] for v in by_night]))
            rec["atmospheric_bound_counts"]=np.sum((q[train]<=J.nuisance_bounds[0]+1e-7)|(q[train]>=J.nuisance_bounds[1]-1e-7),axis=0).tolist()
            vq=np.stack([r["q"] for r in saved])
            rec["validation_nuisance_bound_counts"]=np.sum((vq<=J.nuisance_bounds[0]+1e-7)|(vq>=J.nuisance_bounds[1]-1e-7),axis=0).tolist()
            rec["nuisance_names"]=["log_dry","log_wet","log_scalar"]+["chromatic_"+str(j+1) for j in range(J.degree)]
            atomic_json(dest/"validation_columns.json",[dict(night=r["night"],exposure=r["exposure"],q=r["q"].tolist(),chi2_per_valid=r["chi2"]/r["count"],valid=r["count"]) for r in saved])
            atlas(J,c,q,val,score,d,relative,weak,dest,saved)
            rec["eligible"]=rec["status"]=="stationarity_verified" and rec["stellar_bound_count"]==0
            fit=(J.knots.copy(),c,q) if rec["eligible"] else None
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
            rec.update(error=str(exc),eligible=False); fit=None
        finally:
            if "J" in locals(): del J
            gc.collect()
        atomic_json(result,rec); records.append(rec); atomic_json(out/"progress.json",records); print(json.dumps(rec),flush=True)
        return rec,fit
    def choose(opts):
        good=[v for v in opts if v[1] is not None]
        if not good: raise RuntimeError("No eligible certified candidate; inspect progress")
        return min(good,key=lambda v:v[0]["balanced_validation"])
    control=run("a00_control",base,start)
    anchor=choose([run(f"a_anchor_{v:g}",dict(base,anchor=v),start) for v in (.01,.1)])
    grid=[anchor]
    for spacing in (1.,1.5,2.,3.):
        parent=anchor[1]
        for penalty in (100.,10.):
            r,f=run(f"b_s{spacing:g}_l{penalty:g}",dict(anchor[0]["spec"],spacing=spacing,lam=penalty),parent)
            grid.append((r,f))
            if f is not None: parent=f
    best=choose(grid)
    options=[best]+[run(f"c_degree_{deg}",dict(best[0]["spec"],degree=deg),best[1]) for deg in (1,2)]
    best=choose(options)
    # Previously reported test partition is descriptive, not independent.
    J=build(edges,d,cfg,master,best[0]["spec"]["spacing"],norm,best[0]["spec"])
    _,c,q=best[1]; diagnostic,_=heldout(J,test,c,q,score)
    atomic_json(out/"summary.json",dict(selected=best[0],previously_seen_test=diagnostic,candidates=records,
        limitations="Sequential rather than full factorial search; same OOT partitions as REAL01, test previously seen. No planet. Fixed physical library, LSF and wavelength calibration. Chromatic continuum convention remains model dependent. Pixel correlations not calibrated."))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    good=[r for r in records if "balanced_validation" in r]
    fig,ax=plt.subplots(figsize=(11,max(4,.4*len(good))),layout="constrained")
    ax.barh([r["name"] for r in good],[r["balanced_validation"] for r in good]); ax.invert_yaxis(); ax.set_xlabel("Mean per-night held-out chi-square / valid pixel")
    fig.savefig(out/"comparison.png",dpi=150); plt.close(fig)
    lock.close()

if __name__=="__main__": main()
