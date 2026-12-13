"""All native detector segments, blind extraction and portable score products."""
import argparse
import json
import subprocess
import sys
import hashlib
import fcntl
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from threading import Event
from pathlib import Path
import numpy as np
from .native_extraction import load_segment
from .observing.native_orders import vacuum
from .retrieval_information import score_coordinates, ScoreLikelihood


def export(root):
    summary=json.loads((root/"summary.json").read_text())
    if summary["status"]!="stationarity_verified":
        raise RuntimeError("Uncertified extraction")
    with np.load(root/"planet_blind.npz",allow_pickle=False) as f:
        d=f["planet_coefficients_ppm"]/1000
        E,P,N,A=[f[k] for k in ("information","planet_precision","detector_noise_covariance","response")]
        s,G,_=score_coordinates(d,E,P,N,A)
        np.savez_compressed(root/"measurement.npz",planet_knots=f["planet_knots"],
            score=s,score_covariance=G,information=E,planet_precision=P,response=A,
            detector_noise_covariance=N,empirical_coefficients=d,
            coefficient_unit="1000 ppm",wavelength_coordinate="log vacuum nm",schema_version=1)
        rank=ScoreLikelihood(G).rank
    return rank


def overview(out,rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(7,3,figsize=(18,21),layout="constrained")
    for k,a in enumerate(ax.flat):
        root=out/f"segment_{k:02d}"
        a.set_title(f"Segment {k}")
        if not (root/"measurement.npz").exists():
            a.text(.5,.5,"Not certified / not run",ha="center",transform=a.transAxes)
            continue
        if not (root/"spectral_quality.npz").exists():
            a.text(.5,.5,"Differential QC pending; see components.png",ha="center",transform=a.transAxes)
            continue
        with np.load(root/"planet_blind.npz") as f, np.load(root/"spectral_quality.npz") as q:
            w=f["planet_wavelength_nm"]; m=q["spectral_mask"]; y=f["planet_depth_ppm"]; e=f["detector_sigma_ppm"]
            if m.any():
                y=y-np.median(y[m])
                a.plot(w,np.where(m,y,np.nan),lw=.7)
                a.fill_between(w,np.where(m,y-e,np.nan),np.where(m,y+e,np.nan),alpha=.2)
            else: a.text(.5,.5,"No display support",ha="center",transform=a.transAxes)
        a.set(xlabel="Vacuum nm",ylabel="Relative depth [ppm]")
    fig.savefig(out/"empirical_atlas.png",dpi=150); plt.close(fig)
    (out/"segments.json").write_text(json.dumps(rows,indent=2))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("campaign","master","checkpoint","output"): p.add_argument("--"+n,type=Path,required=True)
    p.add_argument("--segments",type=int,nargs="+",default=list(range(21)))
    p.add_argument("--select-stellar",action="store_true")
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--archive-incomplete",action="store_true",help="Preserve interrupted directories before retrying; never overwrite certified fits")
    p.add_argument("--optimized-stellar",action="store_true",help="Six-candidate selection for new segments, warm initialization with cold fallback")
    a=p.parse_args()
    if a.optimized_stellar and not a.select_stellar: p.error("--optimized-stellar requires --select-stellar")
    if a.workers<1: p.error("workers must be positive")
    settings=json.loads((a.checkpoint/"fit_settings.json").read_text())
    summary=json.loads((a.checkpoint/"summary.json").read_text())
    if summary["status"]!="stationarity_verified": raise ValueError("Reference settings must be certified")
    if len(set(a.segments))!=len(a.segments) or any(k not in range(21) for k in a.segments): raise ValueError("Invalid segments")
    a.output.mkdir(parents=True,exist_ok=True)
    lock=(a.output/".driver.lock").open("a")
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    prior={}
    if (a.output/"segments.json").exists():
        prior={r["segment"]:r for r in json.loads((a.output/"segments.json").read_text())}
    rows={k:r for k,r in prior.items() if k not in a.segments}
    stop=Event()
    def archive(root):
        dest=a.output/"interrupted"
        dest.mkdir(exist_ok=True)
        target=dest/f"{root.name}_{time.time_ns()}"
        root.rename(target)
        log=a.output/f"{root.name}.log"
        if log.exists(): log.rename(dest/f"{target.name}.log")
        manifest=a.output/f"{root.name}_settings.json"
        if manifest.exists(): manifest.rename(dest/f"{target.name}_settings.json")
        print(f"Preserved incomplete checkpoint: {target}",flush=True)
    def run_segment(k):
        if stop.is_set(): return dict(segment=k,status="interrupted")
        root=a.output/f"segment_{k:02d}"
        try:
            w,_,_,_,m=load_segment(a.campaign/f"seed_{settings['seeds'][0]:04d}",settings["variant"],k)
            v=vacuum(w,m["wavelength_medium"])
            lo,hi=np.nextafter(v[0],-np.inf),np.nextafter(v[-1],np.inf)
            spacing=settings["stellar_spacing_kms"]
            penalty=settings["stellar_penalty"]
            selection_hash=None
            selection_penalties=None
            if a.select_stellar:
                if settings["variant"]!="N5_noisy_planet":
                    raise ValueError("Automatic selection currently supports N5 only")
                sel=a.output/f"selection_{k:02d}"
                spec=dict(campaign=str(a.campaign.resolve()),master=str(a.master.resolve()),
                    seeds=settings["seeds"],segment=k,window_nm=[lo,hi],
                    oversampling=settings["oversampling"],tolerance=settings["tolerance"],
                    penalties=[100,10,1,.1,.01,.001],iterations=80)
                manifest=a.output/f"selection_{k:02d}_settings.json"
                if sel.exists():
                    old_spec=json.loads(manifest.read_text())
                    old_penalties=old_spec.get("penalties")
                    if old_penalties not in ([100,10,1,.1,.01,.001],[100,10,1]): raise ValueError("Unknown selection grid")
                    if old_spec!=dict(spec,penalties=old_penalties): raise ValueError("Existing selection settings mismatch")
                    spec["penalties"]=old_penalties
                    if a.archive_incomplete and not root.exists():
                        sr0=json.loads((sel/"selection.json").read_text()) if (sel/"selection.json").exists() else {}
                        if "heldout_test" not in sr0: archive(sel)
                if not sel.exists() and a.optimized_stellar: spec["penalties"]=[100,10,1]
                if not sel.exists():
                    if root.exists(): raise ValueError("Extraction exists without its selection")
                    manifest.write_text(json.dumps(spec,indent=2))
                    scmd=[sys.executable,"-u","-m","exoatmosim.native_stellar_selection",
                          "--campaign",str(a.campaign),"--master",str(a.master),
                          "--seeds",*map(str,settings["seeds"]),"--segment",str(k),
                          "--window-nm",str(lo),str(hi),"--output",str(sel),
                          "--oversampling",str(settings["oversampling"]),
                          "--tol",str(settings["tolerance"]),"--iterations","80",
                          "--penalties",*map(str,spec["penalties"])]
                    with (a.output/f"selection_{k:02d}.log").open("w") as log:
                        subprocess.run(scmd,stdout=log,stderr=subprocess.STDOUT,check=True)
                if json.loads(manifest.read_text())!=spec:
                    raise ValueError("Existing selection settings mismatch")
                sr=json.loads((sel/"selection.json").read_text())
                selection_penalties=spec["penalties"]
                if sr["penalties"]!=selection_penalties: raise ValueError("Selection grid mismatch")
                spacing=float(sr["selected_spacing_kms"])
                penalty=float(sr["selected_penalty"])
                if len(sr["candidates"])!=len(sr["spacings"])*len(sr["penalties"]) or "heldout_test" not in sr:
                    raise ValueError("Incomplete stellar selection")
                good=[z for z in sr["candidates"] if z["status"]=="stationarity_verified"]
                winner=min(good,key=lambda z:z["validation"]["chi2_per_valid"])
                if (spacing,penalty)!=(winner["spacing_kms"],winner["penalty"]):
                    raise ValueError("Selection winner mismatch")
                selection_hash=hashlib.sha256((sel/"selection.json").read_bytes()).hexdigest()
            cmd=[sys.executable,"-u","-m","exoatmosim.native_planet_blind",
                 "--campaign",str(a.campaign),"--master",str(a.master),"--variant",settings["variant"],
                 "--seeds",*map(str,settings["seeds"]),"--segment",str(k),
                 "--window-nm",str(lo),str(hi),"--output",str(root),"--single-prior",
                 "--stellar-spacing",str(spacing),"--stellar-penalty",str(penalty),
                 "--planet-spacing",str(settings["planet_spacing_kms"]),"--planet-smooth",str(summary["planet_smooth"]),
                 "--planet-anchor",str(summary["planet_anchor"]),"--oversampling",str(settings["oversampling"]),
                 "--tol",str(settings["tolerance"]),"--iterations",str(settings["iterations"])]
            if root.exists() and a.archive_incomplete and not (root/"summary.json").exists():
                if (root/"measurement.npz").exists(): raise ValueError("Measurement exists without summary")
                archive(root)
            if stop.is_set(): return dict(segment=k,status="interrupted")
            if not root.exists():
                logpath=a.output/f"segment_{k:02d}.log"
                if a.optimized_stellar:
                    with logpath.open("w") as log:
                        attempt=subprocess.run(cmd+["--stellar-warm-start",str(sel)],stdout=log,stderr=subprocess.STDOUT)
                    certified=attempt.returncode==0 and (root/"summary.json").exists() and json.loads((root/"summary.json").read_text())["status"]=="stationarity_verified"
                    if not certified:
                        if stop.is_set() or attempt.returncode<0: raise RuntimeError("Warm fit interrupted; inspect checkpoint")
                        if root.exists():
                            if (root/"summary.json").exists() and json.loads((root/"summary.json").read_text())["status"]=="stationarity_verified": raise RuntimeError("Certified warm fit has incomplete diagnostics; inspect manually")
                            archive(root)
                        elif logpath.exists():
                            dest=a.output/"interrupted"; dest.mkdir(exist_ok=True)
                            logpath.rename(dest/f"{root.name}_warm_{time.time_ns()}.log")
                        print(f"Segment {k}: warm fit failed; retrying original initialization",flush=True)
                        with logpath.open("w") as log:
                            subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
                else:
                    with logpath.open("w") as log:
                        subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
            else:
                f=json.loads((root/"fit_settings.json").read_text())
                for key,val in dict(segment=k,window_nm=[lo,hi],seeds=settings["seeds"],variant=settings["variant"],
                    stellar_spacing_kms=spacing,stellar_penalty=penalty,
                    planet_spacing_kms=settings["planet_spacing_kms"],planet_smooth=summary["planet_smooth"],
                    planet_anchor=summary["planet_anchor"],oversampling=settings["oversampling"],tolerance=settings["tolerance"],
                    iterations=settings["iterations"],single_prior_diagnostic=True).items():
                    if f[key]!=val: raise ValueError(f"Existing checkpoint setting mismatch: {key}")
            saved=prior.get(k,{})
            measurement=root/"measurement.npz"
            if saved.get("status")=="certified" and measurement.exists():
                if json.loads((root/"summary.json").read_text())["status"]!="stationarity_verified": raise ValueError("Existing fit not certified")
                if saved.get("selection_sha256")!=selection_hash or saved.get("measurement_sha256")!=hashlib.sha256(measurement.read_bytes()).hexdigest(): raise ValueError("Existing certified product hash mismatch")
                rank=saved["rank"]
            else:
                rank=export(root)
            rec=dict(segment=k,status="certified",rank=rank,window_nm=[lo,hi],
                stellar_spacing_kms=spacing,stellar_penalty=penalty,selection_sha256=selection_hash,
                selection_penalties=selection_penalties,initialization="warm" if (root/"warm_transfer.json").exists() else "original",
                measurement_sha256=hashlib.sha256((root/"measurement.npz").read_bytes()).hexdigest())
        except Exception as exc:
            rec=dict(segment=k,status="failed",error=str(exc))
        return rec
    def record(rec):
        rows[rec["segment"]]=rec
        print(json.dumps(rec),flush=True)
        tmp=a.output/"segments.json.tmp"
        tmp.write_text(json.dumps([rows[k] for k in sorted(rows)],indent=2))
        tmp.replace(a.output/"segments.json")
    # Threads orchestrate independent Python subprocesses, not numerical work.
    # Only the main thread writes the campaign summary or renders the atlas.
    pool=ThreadPoolExecutor(max_workers=a.workers)
    futures=[]
    try:
        futures=[pool.submit(run_segment,k) for k in a.segments]
        for f in as_completed(futures): record(f.result())
    except KeyboardInterrupt:
        stop.set()
        for f in futures: f.cancel()
        raise
    finally:
        pool.shutdown(wait=True,cancel_futures=True)
    ordered=[rows[k] for k in sorted(rows)]
    overview(a.output,ordered)
    if any(r["status"]!="certified" for r in ordered): raise RuntimeError("Some segments failed; inspect logs before joint retrieval")
    lock.close()


if __name__=="__main__": main()
