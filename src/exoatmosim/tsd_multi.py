"""Run resolved OOT fits and optional conditional planetary benchmarks per segment.
No truth input, no order rejection, no cross-order covariance or retrieval certification.
"""
import argparse,json,os,sys,subprocess,fcntl,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
from .observational_extract import sha
from .observational_oot_diagnostics import atomic_json

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--segments",type=int,nargs="+")
    p.add_argument("--workers",type=int,default=2)
    p.add_argument("--stellar-spacing",type=float,default=3.)
    p.add_argument("--planet-spacing",type=float,default=3.)
    p.add_argument("--iterations",type=int,default=30)
    p.add_argument("--oot-only",action="store_true")
    p.add_argument("--wave-degree",type=int,choices=(1,2,3),default=1)
    p.add_argument("--wave-bound",type=float,default=.5)
    p.add_argument("--night-share",type=int,choices=(0,2,3),default=0)
    p.add_argument("--resume",action="store_true")
    a=p.parse_args()
    if a.wave_degree>1 and not a.oot_only: p.error("Nonlinear wavelength campaign currently OOT only")
    if a.night_share and a.wave_degree!=3: p.error("Night sharing requires cubic calibration")
    manifest=a.manifest.resolve(); out=a.output.resolve()
    plan=json.loads(manifest.read_text())
    available=plan.get("segments",list(range(21)))
    segments=sorted(set(a.segments if a.segments is not None else available))
    if not segments or not set(segments)<=set(available): p.error("Segments outside manifest")
    if min(a.workers,a.iterations,a.stellar_spacing,a.planet_spacing)<=0: p.error("Positive settings required")
    if out==manifest.parent or out in manifest.parents or manifest.parent in out.parents: raise ValueError("Separate output required")
    for path in plan["observations"]:
        r=Path(path).resolve()
        if out==r or out in r.parents or r in out.parents: raise ValueError("Separate observation and output paths required")
    for path,digest in plan["input_sha256"].items():
        if sha(Path(path))!=digest: raise ValueError(f"Input changed: {path}")
    if sha(Path(plan["master"]))!=plan["master_sha256"]: raise ValueError("Master changed")
    settings=dict(manifest=str(manifest),manifest_sha256=sha(manifest),segments=segments,stellar_spacing=a.stellar_spacing,
        planet_spacing=a.planet_spacing,iterations=a.iterations,oot_only=a.oot_only,version=1)
    if a.wave_degree>1: settings.update(wave_degree=a.wave_degree,wave_bound=a.wave_bound,night_share=a.night_share)
    out.mkdir(parents=True,exist_ok=a.resume)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    sf=out/"settings.json"
    if sf.exists():
        if json.loads(sf.read_text())!=settings: raise ValueError("Resume settings changed")
    else: atomic_json(sf,settings)
    env=os.environ.copy()
    for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMBA_NUM_THREADS","MKL_NUM_THREADS"): env[key]="1"
    def launch(module,args,log):
        with log.open("a") as f:
            subprocess.run([sys.executable,"-u","-m",module,*map(str,args)],env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
    def run(k):
        folder=out/f"segment_{k:02d}"; folder.mkdir(exist_ok=True)
        oot=folder/"oot"; planet=folder/"planet"; done=folder/"complete.json"
        if done.exists():
            rec=json.loads(done.read_text())
            for path,digest in rec["hashes"].items():
                if sha(folder/path)!=digest: raise ValueError("Completed artifact changed")
            return rec
        extra=["--wave-degree",a.wave_degree,"--wave-bound",a.wave_bound,"--night-share",a.night_share] if a.wave_degree>1 else []
        launch("exoatmosim.observational_tsd",["--manifest",manifest,"--segment",k,"--output",oot,"--spacings",a.stellar_spacing,"--iterations",a.iterations,"--fast","--resume",*extra],folder/"oot.log")
        fit=oot/f"spacing_{a.stellar_spacing:g}"
        result=json.loads((fit/"result.json").read_text())
        if result["status"]!="alternating_stable" or sha(fit/"accepted.npz")!=result["checkpoint_sha256"]: raise RuntimeError("OOT not stable")
        hashes={str((fit/"accepted.npz").relative_to(folder)):sha(fit/"accepted.npz"),str((fit/"result.json").relative_to(folder)):sha(fit/"result.json")}
        rec=dict(segment=k,status="oot_complete" if a.oot_only else "conditional_complete",oot_validation=result["balanced"])
        if not a.oot_only:
            if planet.exists(): planet.rename(folder/f"planet.interrupted_{time.time_ns()}")
            launch("exoatmosim.tsd_planet",["--oot",oot,"--output",planet,"--stellar-spacing",a.stellar_spacing,"--planet-spacing",a.planet_spacing,"--actual"],folder/"planet.log")
            for case in ("null_forward","null_reverse","injection","actual"):
                path=planet/case/"measurement.npz"
                summary=json.loads((planet/case/"summary.json").read_text())
                if sha(path)!=summary["measurement_sha256"]: raise ValueError("Measurement hash mismatch")
                hashes[str(path.relative_to(folder))]=sha(path)
                rec[case]=summary
            rec["injection_check"]=json.loads((planet/"injection_summary.json").read_text())
        rec["hashes"]=hashes; atomic_json(done,rec); return rec
    rows={}
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        futures={pool.submit(run,k):k for k in segments}
        for f in as_completed(futures):
            k=futures[f]
            try: rec=f.result()
            except Exception as exc: rec=dict(segment=k,status="failed",error=str(exc))
            rows[k]=rec; atomic_json(out/"segments.json",[rows[j] for j in sorted(rows)])
            print(json.dumps(rec),flush=True)
    # Keep every segment in the overview, including failures.
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    fig,ax=plt.subplots(figsize=(13,4),layout="constrained")
    y=[rows[k].get("oot_validation",np.nan) for k in segments]
    ax.bar(segments,y); ax.axhline(1,color=".5"); ax.set(xlabel="Detector segment",ylabel="OOT validation chi2/pixel",xticks=segments)
    for k in segments:
        if rows[k]["status"]=="failed": ax.text(k,0,"FAILED",rotation=90,color="red",ha="center",va="bottom")
    fig.savefig(out/"order_overview.png",dpi=150); plt.close(fig)
    if not a.oot_only:
        from scipy.interpolate import BSpline
        fig,ax=plt.subplots(len(segments),1,figsize=(15,2*len(segments)),squeeze=False,layout="constrained")
        for a1,k in zip(ax[:,0],segments):
            if rows[k]["status"]=="failed": a1.text(.5,.5,f"Segment {k}: failed",transform=a1.transAxes); continue
            folder=out/f"segment_{k:02d}"/"planet"
            for case in ("actual","null_forward","null_reverse"):
                with np.load(folder/case/"measurement.npz",allow_pickle=False) as f:
                    knots=f["knots"]; c=f["coefficients"]
                x=np.linspace(knots[3],knots[-4],4*len(c))
                a1.plot(np.exp(x),BSpline(knots,c,3)(x)*1000,lw=.6,label=case)
            a1.set(title=f"Segment {k}",ylabel="ppm"); a1.legend(loc="upper right",fontsize=7)
        ax[-1,0].set_xlabel("Planet rest vacuum nm")
        fig.savefig(out/"multi_order_spectra.png",dpi=120); plt.close(fig)
    atomic_json(out/"summary.json",dict(settings=settings,segments=[rows[k] for k in segments],limitations="Conditional independent segment extractions; fixed OOT spectra and orbit, independent pixel weights. No cross-order covariance, systematic calibration or retrieval certification. All failures reported."))
    if any(r["status"]=="failed" for r in rows.values()): raise RuntimeError("Incomplete campaign; see segments.json and per-segment logs")
    lock.close()
if __name__=="__main__": main()
