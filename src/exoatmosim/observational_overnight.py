"""Unattended guarded OOT development; never calls the planetary estimator.

Run each existing diagnostic in an isolated child process. The only adapter
restricts loader output to the frozen REAL01 guarded exposure identities.
No observation files or previous checkpoint files are modified.
"""
import argparse
import importlib
import json
import os
import subprocess
import sys
import time
import traceback
from pathlib import Path
import numpy as np

MODULES = {
    "physical_selection": "observational_physical_selection",
    "calibration": "observational_calibration_screen",
    "joint": "observational_joint_calibration",
    "resolution": "observational_resolution",
    "baseline_scan": "observational_oot_diagnostics",
}

def read(p):
    return json.loads(p.read_text())

def atomic(p, data):
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, allow_nan=False))
    tmp.replace(p)

def guarded_loader(source):
    from .observational_extract import load, sha
    from .observing.native_predictive import partitions
    plan = read(source/"extraction_manifest.json")
    policy = read(source/"oot_selection_policy.json")
    report = read(source/"selection_16"/"selection.json")
    assert plan["config"]["orbital_model"] == policy["orbital_model"] == "rvtrace_v1"
    if not plan["config"].get("fit_throughput"):
        raise ValueError("Require scalar throughput")
    for path, digest in plan["input_sha256"].items():
        if sha(Path(path)) != digest:
            raise ValueError(f"Changed input {path}")
    if sha(Path(plan["master"])) != plan["master_sha256"]:
        raise ValueError("Master changed")
    roots0 = [Path(p).resolve() for p in plan["observations"]]
    if [r.name for r in roots0] != [p["night"] for p in policy["nights"]]:
        raise ValueError("Night identities differ")
    def guarded(roots, cfg, k):
        if k != 16 or [Path(r).resolve() for r in roots] != roots0 or cfg != plan["config"]:
            raise ValueError("Guarded adapter is restricted to frozen segment 16 inputs")
        edges,d = load(roots,cfg,k)
        keep = np.zeros(len(d["seed"]),bool)
        for n,p in enumerate(policy["nights"]):
            ids = np.flatnonzero(d["seed"]==n)
            np.testing.assert_array_equal(d["exposure"][ids], np.arange(p["total"]))
            selected = np.asarray(p["retained_exposures"],int)
            if len(np.unique(selected)) != p["guarded_oot"] or np.any(selected<0) or np.any(selected>=len(ids)):
                raise ValueError("Invalid guard identities")
            keep[ids[selected]]=True
        if not np.all(d["weight"][keep]==0):
            raise ValueError("Guard contains predicted transit")
        if edges.ndim==2:
            edges=edges[keep]
        d={k:v[keep] for k,v in d.items()}
        train,val,test,score=partitions(d["seed"],d["exposure"],d["weight"],d["y"].shape[1])
        for key,v in (("train_ids",train),("validation_ids",val),("test_ids",test),
                      ("exposure_seed",d["seed"]),("source_exposure",d["exposure"])):
            np.testing.assert_array_equal(report[key],v)
        print("Guard verified:",len(train),len(val),len(test),flush=True)
        return edges,d
    return guarded,plan

def child(source, stage, args):
    guarded,plan=guarded_loader(source)
    from . import observational_extract
    # Patch only this isolated diagnostic process, including previously imported
    # aliases. Existing modules' partition and provenance checks stay active.
    original=observational_extract.load
    observational_extract.load=guarded
    if stage=="nonlinear":
        nonlinear(source,args,guarded,plan)
        return
    mod=importlib.import_module("."+MODULES[stage],__package__)
    for name,m in list(sys.modules.items()):
        if name.startswith(__package__+".") and getattr(m,"load",None) is original:
            m.load=guarded
    sys.argv=[mod.__name__,*args]
    mod.main()

def nonlinear(source,args,guarded,plan):
    """Fixed-star, training-median shared quadratic/cubic calibration screen."""
    from .observational_calibration_screen import Screen, CAL_LO, CAL_HI, aggregate
    from .observing.native_predictive import partitions
    from .observing.native_pixel_forward import C
    from .observational_extract import sha
    from scipy.optimize import least_squares
    p=argparse.ArgumentParser()
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--resume",action="store_true")
    a=p.parse_args(args)
    settings=read(a.source/"settings.json")
    selected=read(a.source/"summary.json")["selected"]
    state=a.source/selected["name"]/"fit.npz"
    if not selected["eligible"] or sha(state)!=selected["fit_sha256"]:
        raise ValueError("Uncertified source")
    with np.load(state,allow_pickle=False) as f:
        knots,c,q=f["knots"],f["c"],f["q"]
    with np.load(source/"selection_16"/"selected_training.npz",allow_pickle=False) as f:
        norm=float(f["normalization"])
    edges,d=guarded([Path(v) for v in plan["observations"]],plan["config"],16)
    train,val,test,score=partitions(d["seed"],d["exposure"],d["weight"],d["y"].shape[1])
    for key,v in (("train",train),("validation",val),("reserved_test",test)):
        np.testing.assert_array_equal(settings[key],v)
    class Higher(Screen):
        high=np.zeros(2)
        def native(self,i,cal):
            e=self.edges[i]; z=np.log(e[np.isfinite(e)])
            x=(z-self.mid)/self.half
            p2=(3*x*x-1)/2; p3=(5*x*x*x-3*x)/2
            corrected=np.exp(z+(cal[0]+cal[1]*x+self.high[0]*p2+self.high[1]*p3)/C)
            if np.any(np.diff(corrected)<=0):
                raise ValueError("Nonmonotonic corrected wavelength")
            return corrected
    M=Higher(edges,d,knots,c,norm,selected["spec"],Path(plan["master"]),plan["config"]["oversampling"])
    out=a.output; out.mkdir(parents=True,exist_ok=True)
    meta=dict(state=sha(state),guard=sha(source/"oot_selection_policy.json"),training=train.tolist(),
              validation=val.tolist(),bounds_kms=[-.5,.5],method="Training-only median of exposure-local quadratic/cubic estimates; not a joint night optimum. Fixed star and R.")
    if (out/"settings.json").exists() and read(out/"settings.json")!=meta:
        raise ValueError("Changed nonlinear settings")
    atomic(out/"settings.json",meta)
    checks=M.operator_checks([int(train[d["seed"][train]==n][0]) for n in np.unique(d["seed"])],q)
    atomic(out/"operator_checks.json",checks)
    if max(r["rms_ppm"] for r in checks)>1 or max(r["max_ppm"] for r in checks)>5:
        raise RuntimeError("Quadrature consistency failed")
    def estimate(i,degree):
        n=int(np.isfinite(M.edges[i]).sum()-1)
        cal=d["valid"][i,:n]&~score[i,:n]
        xr=M.x-np.log1p(d["rv"][i]/C)
        star=M.star(np.clip(xr,knots[3],knots[-4]))
        lo=np.r_[M.loq,CAL_LO[:2],np.full(degree,-.5)]
        hi=np.r_[M.hiq,CAL_HI[:2],np.full(degree,.5)]
        def fun(v):
            M.high=np.pad(v[M.nq+2:],(0,2-degree))
            pred=M.predict(i,v[:M.nq],np.r_[v[M.nq:M.nq+2],0.],star)
            return ((pred-M.y[i,:n])*M.w[i,:n])[cal]
        ans=least_squares(fun,np.clip(np.r_[q[i],np.zeros(2+degree)],lo,hi),
                          bounds=(lo,hi),x_scale="jac",diff_step=1e-4,max_nfev=100,
                          ftol=1e-9,xtol=1e-9,gtol=1e-8)
        return dict(i=int(i),success=bool(ans.success),higher=ans.x[M.nq+2:].tolist(),
                    at_bound=bool(np.any(np.abs(ans.x[M.nq+2:])>=.4999)),optimality=float(ans.optimality))
    records={}
    for degree in (0,1,2):
        name=f"degree_{degree+1}"
        folder=out/name; folder.mkdir(exist_ok=True)
        shared={}
        for night in np.unique(d["seed"]):
            if degree==0:
                shared[int(night)]=[0.,0.]; continue
            ids=train[d["seed"][train]==night]
            ids=ids[np.unique(np.linspace(0,len(ids)-1,min(5,len(ids)),dtype=int))]
            rows=[]
            for i in ids:
                rp=folder/f"train_{i:04d}.json"
                r=read(rp) if rp.exists() else estimate(int(i),degree)
                atomic(rp,r); rows.append(r)
            good=[r["higher"] for r in rows if r["success"] and not r["at_bound"]]
            if not good:
                break
            shared[int(night)]=np.pad(np.median(good,axis=0),(0,2-degree)).tolist()
        atomic(folder/"night_coefficients.json",shared)
        if len(shared)!=len(np.unique(d["seed"])):
            records[name]=dict(status="no_eligible_training_estimates")
            atomic(out/"progress.json",records); continue
        rows=[]
        for i in val:
            i=int(i); M.high=np.asarray(shared[int(d["seed"][i])])
            rp=folder/f"val_{i:04d}.json"; sp=folder/f"val_{i:04d}.npz"
            if rp.exists():
                row=read(rp)
                if sha(sp)!=row["spectra_sha256"]:
                    raise ValueError("Changed nonlinear checkpoint")
            else:
                q0=np.median(q[train[d["seed"][train]==d["seed"][i]]],axis=0)
                row,arr=M.fit(i,score,q0,(0,1))
                np.savez_compressed(sp,**arr)
                row["spectra_sha256"]=sha(sp); atomic(rp,row)
            rows.append(row)
        by=[dict(night=int(n),**aggregate([r for r in rows if r["night"]==n])) for n in np.unique(d["seed"])]
        records[name]=dict(status="scored",by_night=by,balanced=float(np.mean([r["chi2_per_valid"] for r in by])),
                           all_success=all(r["success"] for r in rows),shared=shared)
        atomic(out/"progress.json",records)
        # Plot actual held-out native residuals and detector spectra.
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig,ax=plt.subplots(3,2,figsize=(14,9),layout="constrained")
        for j,n in enumerate(np.unique(d["seed"])):
            rr=[r for r in rows if r["night"]==n]
            for t,r in enumerate(rr):
                with np.load(folder/f"val_{r['i']:04d}.npz") as f:
                    h=f["hold"]; im=ax[j,0].scatter(f["nominal_wavelength"][h],np.full(h.sum(),t),c=f["standardized_residual"][h],s=2,vmin=-5,vmax=5,cmap="RdBu_r")
            fig.colorbar(im,ax=ax[j,0]); ax[j,0].set_title(f"Night {n}: held-out residuals")
            with np.load(folder/f"val_{rr[len(rr)//2]['i']:04d}.npz") as f:
                w=f["nominal_wavelength"]; ax[j,1].plot(w,f["observed"],label="Observed"); ax[j,1].plot(w,f["predicted"],label="Model"); ax[j,1].plot(w,f["telluric"],label="Telluric"); ax[j,1].legend()
        fig.savefig(folder/"spectra_residuals.png",dpi=140); plt.close(fig)
    atomic(out/"summary.json",dict(models=records,limitations=meta["method"]))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--output",type=Path)
    p.add_argument("--child",choices=[*MODULES,"nonlinear"])
    p.add_argument("--hours",type=float,default=10.)
    p.add_argument("--iterations",type=int,default=40)
    p.add_argument("--resume",action="store_true")
    a,extra=p.parse_known_args()
    source=a.source.resolve()
    if a.child:
        child(source,a.child,extra); return
    if extra or a.output is None or a.hours<=0 or a.iterations<1:
        p.error("Require output, positive hours and iterations")
    out=a.output.resolve()
    if out==source or source in out.parents or out in source.parents:
        p.error("Separate output required")
    out.mkdir(parents=True,exist_ok=a.resume)
    import fcntl
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    from .observational_extract import sha
    meta=dict(source=str(source),hashes={str(p.relative_to(source)):sha(p) for p in
        [source/"extraction_manifest.json",source/"oot_selection_policy.json",source/"selection_16"/"selection.json",source/"selection_16"/"selected_training.npz"]},
        iterations=a.iterations,driver_sha256=sha(Path(__file__)))
    if (out/"settings.json").exists() and read(out/"settings.json")!=meta:
        raise ValueError("Changed overnight source or settings")
    atomic(out/"settings.json",meta)
    deadline=time.monotonic()+3600*a.hours
    physical=out/"01_stellar_throughput"
    quadrature=out/"05_quadrature"
    stages=[
        ("01_stellar_throughput","physical_selection",source,["--iterations",str(a.iterations)]),
        ("02_calibration_lsf","calibration",physical,["--training-per-night","5"]),
        ("03_nonlinear","nonlinear",physical,[]),
        ("04_joint_physical_hybrid","joint",physical,["--models","physical","hybrid","--iterations",str(a.iterations)]),
        ("05_quadrature","resolution",physical,["--experiment","quadrature","--levels","8","16","32","80"]),
        ("06_stellar_information","resolution",physical,["--experiment","stellar","--quadrature-result",str(quadrature),"--oversampling","80","--widths","0","2","3","--iterations",str(a.iterations)]),
        ("07_nominal_fallback_scan","baseline_scan",source,["--iterations",str(a.iterations)]),
    ]
    status_path=out/"campaign_status.json"
    records=read(status_path) if status_path.exists() else {}
    env=dict(os.environ)
    for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMBA_NUM_THREADS","MKL_NUM_THREADS"):
        env[k]="1"
    for name,stage,parent,opts in stages:
        dest=out/name
        if name=="07_nominal_fallback_scan" and (physical/"summary.json").exists():
            records[name]=dict(status="not_needed"); atomic(status_path,records); continue
        if records.get(name,{}).get("status")=="completed":
            if sha(dest/"summary.json")!=records[name]["summary_sha256"]:
                raise ValueError("Completed stage summary changed")
            continue
        if parent!=source and not (parent/"summary.json").exists() or name=="06_stellar_information" and not (quadrature/"summary.json").exists():
            records[name]=dict(status="skipped_dependency"); atomic(status_path,records); continue
        remaining=deadline-time.monotonic()
        if remaining<=0:
            records[name]=dict(status="budget_exhausted"); atomic(status_path,records); break
        cmd=[sys.executable,"-u","-m",__spec__.name,"--source",str(source),"--child",stage,
             "--", "--source",str(parent),"--output",str(dest),"--resume",*opts]
        # Child args are separated explicitly in the entry point below.
        records[name]=dict(status="running",command=cmd); atomic(status_path,records)
        print("Starting",name,flush=True)
        with (out/(name+".log")).open("a") as log:
            try:
                result=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,env=env,timeout=remaining)
                ok=result.returncode==0 and (dest/"summary.json").is_file()
                records[name]=dict(status="completed" if ok else "failed",returncode=result.returncode)
                if ok:
                    records[name]["summary_sha256"]=sha(dest/"summary.json")
            except subprocess.TimeoutExpired:
                records[name]=dict(status="budget_exhausted")
        atomic(status_path,records)
    print(json.dumps(records,indent=2),flush=True)
    lock.close()

if __name__=="__main__":
    # argparse would otherwise consume the child module's --source/--output.
    if "--child" in sys.argv and "--" in sys.argv:
        j=sys.argv.index("--")
        p=argparse.ArgumentParser()
        p.add_argument("--source",type=Path,required=True)
        p.add_argument("--child",required=True)
        a=p.parse_args(sys.argv[1:j])
        child(a.source.resolve(),a.child,sys.argv[j+1:])
    else:
        main()
