"""WAVE03: conditional LSF comparison on the exact OOT training grid.

No planet, no resampling, no changed detector masks. Night-shared cubic
distortion and stellar spectrum frozen; local columns, throughput and
zero-point refit for every candidate. Discrete R and illustrative LSF
shapes, not a fully coupled physical instrumental fit.
"""
import argparse,json,fcntl
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
from scipy.interpolate import BSpline
from .observational_tsd import Resolved
from .observational_extract import load,sha
from .observing.native_predictive import partitions
from .observational_oot_diagnostics import atomic_json
from .tsd_res_screen import kernel

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--oot",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--spacing",type=float,default=3.)
    p.add_argument("--resume",action="store_true")
    a=p.parse_args()
    root=a.oot.resolve(); out=a.output.resolve()
    if root==out or root in out.parents or out in root.parents: raise ValueError("Separate output required")
    meta=json.loads((root/"settings.json").read_text())
    folder=root/f"spacing_{a.spacing:g}"; cp=folder/"accepted.npz"
    rec=json.loads((folder/"result.json").read_text())
    if rec["status"]!="alternating_stable" or sha(cp)!=rec["checkpoint_sha256"]: raise ValueError("Require stable verified OOT checkpoint")
    if meta.get("source_kind")!="observation_manifest" or meta.get("wave_degree")!=3 or meta.get("night_share")!=3 or meta.get("vertical_water") or meta.get("hybrid_sigma",0)>0:
        raise ValueError("Require physical WAVE02c-share3 checkpoint")
    manifest=Path(meta["source"])
    if sha(manifest)!=meta["manifest_sha256"]: raise ValueError("Manifest changed")
    plan=json.loads(manifest.read_text()); cfg=plan["config"]; master=Path(plan["master"])
    if sha(master)!=plan["master_sha256"]: raise ValueError("Master changed")
    for path,digest in plan["input_sha256"].items():
        if sha(Path(path))!=digest: raise ValueError(f"Input changed: {path}")
    edges,d=load([Path(v) for v in plan["observations"]],cfg,meta["segment"])
    oot=np.flatnonzero(d["weight"]==0)
    if edges.ndim==2: edges=edges[oot]
    d={k:v[oot] for k,v in d.items()}
    tr,va,te,score=partitions(d["seed"],d["exposure"],d["weight"],d["y"].shape[1])
    np.testing.assert_array_equal(tr,meta["train"]); np.testing.assert_array_equal(va,meta["validation"])
    spec=dict(R=cfg["resolution"],degree=2,shifts=[0.]*len(plan["observations"]),tell_shift=0.)
    M=Resolved(edges,d,meta["normalization"],spec,master,cfg["oversampling"],a.spacing)
    M.configure_wave(3,meta.get("wave_bound",.5)); M.night_share=3; M.fast=True
    with np.load(cp,allow_pickle=False) as f:
        np.testing.assert_array_equal(M.k,f["knots"])
        c=f["c"].copy(); q=f["q"].copy()
    nights=np.unique(d["seed"])
    theta=q.copy()
    for night in nights:
        ii=tr[d["seed"][tr]==night]
        np.testing.assert_array_equal(q[ii,-3:],np.broadcast_to(q[ii[0],-3:],(len(ii),3)))
        theta[d["seed"]==night]=np.median(q[ii],axis=0)
    theta[tr]=q[tr]
    out.mkdir(parents=True,exist_ok=a.resume)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    grid=sorted(set(float(M.R0*v) for v in (.7,.85,1.,1.15,1.3)))
    shapes=("gaussian","super","asymmetric")
    settings=dict(version=1,oot=str(root),oot_fit_sha256=sha(cp),manifest_sha256=sha(manifest),spacing=a.spacing,
        grid=grid,shapes=list(shapes),train=tr.tolist(),validation=va.tolist(),test=te.tolist(),
        limitations="Frozen resolved star and night-shared wavelength distortion; only telluric transmission broadened. Local zero point refit. Discrete R grid; fixed shape parameters. Repeated development holdouts and independent pixel weights.")
    sf=out/"settings.json"
    if sf.exists():
        if json.loads(sf.read_text())!=settings: raise ValueError("Resume settings changed")
    else: atomic_json(sf,settings)
    nominal=M.broaden
    def configure(R,shape):
        if R==M.R0 and shape=="gaussian":
            M.broaden=nominal; return
        k=kernel(M,R,shape); n=len(k)//2
        if not np.isfinite(k).all() or np.any(k<0) or abs(k.sum()-1)>1e-12: raise ValueError("Invalid LSF")
        M.broaden=lambda f: fftconvolve(np.pad(f,n,mode="edge"),k,mode="valid")
    def fit(i,R,shape,training):
        configure(R,shape)
        n=len(M.geometry[i])-1; valid=d["valid"][i,:n]
        cal=valid if training else valid&~score[i,:n]
        hold=valid if training else valid&score[i,:n]
        if min(cal.sum(),hold.sum())<10: raise ValueError("Insufficient pixels")
        v,_,err=M.local(i,c,theta[i],cal)
        pred=M.fast_prediction(i,c,v)
        check=M.design(i,v)@c
        if np.max(abs(check-pred))>1e-6: raise RuntimeError("Forward operator discrepancy")
        r=(M.y[i,:n]-pred)*M.w[i,:n]
        return dict(i=int(i),night=int(d["seed"][i]),R=float(R),shape=shape,q=v.tolist(),gradient=err,
            cal_chi2=float(r[cal]@r[cal]),chi2=float(r[hold]@r[hold]),count=int(hold.sum()))
    def cached(i,R,shape,training):
        f=out/"fits"/("train" if training else "heldout")/shape/f"R{R:.8f}"/f"exposure_{i:04d}.json"
        if f.exists(): return json.loads(f.read_text())
        f.parent.mkdir(parents=True,exist_ok=True)
        r=fit(int(i),R,shape,training); atomic_json(f,r); return r
    def summarize(rows):
        by=[]
        for night in nights:
            rr=[r for r in rows if r["night"]==night]
            if not rr: raise ValueError("Missing night")
            by.append(dict(night=int(night),chi2_per_pixel=sum(r["chi2"] for r in rr)/sum(r["count"] for r in rr)))
        return dict(balanced=float(np.mean([r["chi2_per_pixel"] for r in by])),by_night=by,rows=rows)
    def evaluate(ids,shape,mode,nightR):
        rows=[]
        for i in ids:
            if mode=="local":
                choices=[cached(i,R,shape,False) for R in grid]
                rows.append(min(choices,key=lambda r:r["cal_chi2"]))
            else: rows.append(cached(i,nightR[int(d["seed"][i])],shape,False))
        return summarize(rows)
    candidates=[]; failures=[]
    nominalR={int(n):float(M.R0) for n in nights}
    base=evaluate(va,"gaussian","fixed",nominalR)
    candidates.append(dict(name="nominal",shape="gaussian",mode="fixed",night_R=nominalR,validation=base))
    for shape in shapes:
        try:
            training=[]
            for R in grid:
                training.append(summarize([cached(i,R,shape,True) for i in tr]))
                print(json.dumps(dict(shape=shape,R=R,training_balanced=training[-1]["balanced"])),flush=True)
            nightR={int(n):grid[int(np.argmin([next(r["chi2_per_pixel"] for r in t["by_night"] if r["night"]==n) for t in training]))] for n in nights}
            for mode in ("night","local"):
                try:
                    v=evaluate(va,shape,mode,nightR)
                    candidates.append(dict(name=shape+"_"+mode,shape=shape,mode=mode,night_R=nightR,validation=v))
                    print(json.dumps(dict(candidate=shape+"_"+mode,validation=v["balanced"],night_R=nightR)),flush=True)
                except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
                    failures.append(dict(candidate=shape+"_"+mode,error=str(exc)))
            atomic_json(out/"candidates.json",candidates)
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
            failures.append(dict(candidate=shape,error=str(exc)))
        atomic_json(out/"failures.json",failures)
    chosen=min(candidates,key=lambda r:r["validation"]["balanced"])
    test0=evaluate(te,"gaussian","fixed",nominalR)
    test1=evaluate(te,chosen["shape"],chosen["mode"],chosen["night_R"])
    def compact(r): return {k:v for k,v in r.items() if k!="rows"}
    atomic_json(out/"summary.json",dict(**settings,validation_candidates=[dict(name=r["name"],shape=r["shape"],mode=r["mode"],night_R=r["night_R"],validation=compact(r["validation"])) for r in candidates],
        selected=chosen["name"],baseline_test=compact(test0),selected_test=compact(test1),failures=failures))
    atomic_json(out/"test_fits.json",dict(baseline=test0,selected=test1))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(12,5),layout="constrained")
    ax.bar([r["name"] for r in candidates],[r["validation"]["balanced"] for r in candidates])
    ax.set_ylabel("Balanced validation chi2/pixel"); ax.tick_params(axis="x",rotation=25)
    fig.savefig(out/"candidate_comparison.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(len(nights),1,figsize=(13,3*len(nights)),squeeze=False,layout="constrained")
    for j,night in enumerate(nights):
        rr=[r for r in test1["rows"] if r["night"]==night]
        ax[j,0].plot([d["exposure"][r["i"]] for r in rr],[r["R"] for r in rr],".-")
        ax[j,0].set(title=f"Night {night}",ylabel="Effective R",xlabel="Exposure index")
    fig.savefig(out/"resolution_tracks.png",dpi=150); plt.close(fig)
    x=np.linspace(M.k[3],M.k[-4],8*M.n)
    fig,ax=plt.subplots(figsize=(14,4),layout="constrained")
    ax.plot(np.exp(x),BSpline(M.k,c,3)(x)); ax.set(xlabel="Stellar rest vacuum nm",ylabel="Frozen effective stellar flux")
    fig.savefig(out/"effective_star.png",dpi=150); plt.close(fig)
    for label,limits in (("full",None),("2268.3",(2267.8,2268.8))):
        fig,ax=plt.subplots(len(nights),4,figsize=(19,4*len(nights)),squeeze=False,layout="constrained")
        for j,night in enumerate(nights):
            for col,rec in enumerate((test0,test1)):
                rr=[r for r in rec["rows"] if r["night"]==night]
                for t,r in enumerate(rr):
                    i=r["i"]; configure(r["R"],r["shape"]); v=np.array(r["q"])
                    D,T,A,wave=M.design(i,v,True); pred=D@c
                    g=d["valid"][i,:len(pred)]&score[i,:len(pred)]
                    resid=(M.y[i,:len(pred)]-pred)*M.w[i,:len(pred)]
                    im=ax[j,col+2].scatter(wave[g],np.full(g.sum(),t),c=resid[g],s=3,vmin=-5,vmax=5,cmap="RdBu_r",rasterized=True)
                    if t==len(rr)//2:
                        label1="Nominal" if col==0 else "Selected"
                        ax[j,0].plot(wave,pred,label=label1,lw=.8); ax[j,1].plot(wave,T,label=label1,lw=.8)
                        if col==0: ax[j,0].plot(wave,M.y[i,:len(pred)],label="Observed",lw=.7)
                fig.colorbar(im,ax=ax[j,col+2]); ax[j,col+2].set_title(f"Night {night}, "+("nominal" if col==0 else "selected"))
            ax[j,0].legend(); ax[j,1].legend()
            for a1 in ax[j]:
                a1.set_xlabel("Observer vacuum nm")
                if limits: a1.set_xlim(*limits)
        fig.savefig(out/f"atlas_{label}.png",dpi=150); plt.close(fig)
    lock.close()
if __name__=="__main__": main()
