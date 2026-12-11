"""Benchmark six-candidate selection and warm extraction against saved full fits.

No original files modified. The reduced grid is a benchmark, not an adaptive
production rule. Truth is used only in the post-fit comparison.
"""
import argparse
import json
import subprocess
import sys
import time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
from scipy.interpolate import BSpline
from scipy.linalg import cho_factor, cho_solve
from .native_retrieval_all_extract import export
from .retrieval_information import ScoreLikelihood
from .observing.native_orders import vacuum
from .observing.native_pixel_forward import interpolator


def compare(old,new,truth):
    so=json.loads((old/"summary.json").read_text())
    sn=json.loads((new/"summary.json").read_text())
    if so["status"]!="stationarity_verified" or sn["status"]!="stationarity_verified":
        raise RuntimeError("Both fits must be certified")
    def rel(a,b):
        return float(np.linalg.norm(a-b)/max(np.linalg.norm(a),1e-300))
    with np.load(old/"planet_blind.npz",allow_pickle=False) as a, np.load(new/"planet_blind.npz",allow_pickle=False) as b:
        for key in ("planet_knots","planet_wavelength_nm","valid","exposure_seed","source_exposure","transit_weight"):
            np.testing.assert_array_equal(a[key],b[key],err_msg=key)
        d=b["planet_depth_ppm"]-a["planet_depth_ppm"]
        g=a["valid"]
        result=dict(objective_reference=so["history"][-1]["objective"],objective_new=sn["history"][-1]["objective"],
            stationarity_reference=so["history"][-1]["undamped_decrease"],stationarity_new=sn["history"][-1]["undamped_decrease"],
            depth_rms_difference_ppm=float(np.sqrt(np.mean(d*d))),depth_max_difference_ppm=float(np.max(abs(d))),
            detector_prediction_rms_difference_ppm=float(np.sqrt(np.mean((b["residual_ppm"][g]-a["residual_ppm"][g])**2))),
            matrix_relative_differences={key:rel(a[key],b[key]) for key in ("information","response","detector_noise_covariance","planet_precision")})
    with np.load(old/"measurement.npz",allow_pickle=False) as a, np.load(new/"measurement.npz",allow_pickle=False) as b:
        k=a["planet_knots"]; np.testing.assert_array_equal(k,b["planet_knots"])
        x=np.linspace(k[3],k[-4],max(12000,(len(k)-4)*20))
        B=BSpline.design_matrix(x,k,3)
        with np.load(truth,allow_pickle=False) as f:
            y=(1-interpolator(vacuum(f["wavelength_nm"],str(f["wavelength_medium"].item())),f["flux"])(x))*1000
        c=cho_solve(cho_factor((B.T@B).toarray()),B.T@y)
        # Compare actual atmospheric amplitude likelihood and deterministic
        # smooth spectral perturbations, all profiled over a broadband offset.
        X=np.column_stack([np.ones(len(c)),c])
        t=np.linspace(0,1,len(c))
        probes=np.column_stack([c*alpha for alpha in (0.,.5,1.,1.5,2.)]+
             [c+amp*np.sin(2*np.pi*freq*t) for freq in (1,5,20,80) for amp in (.05,-.05)])
        curves=[]
        for f in (a,b):
            L=ScoreLikelihood(f["score_covariance"],1e-8)
            E=f["information"]; s=f["score"]
            beta,V=L.fit_linear(s,E,X)
            A=L.W@E; z=L.W@s; v=A@X[:,0]
            rr=z[:,None]-A@probes
            rr-=v[:,None]*(v@rr)/(v@v)
            # Stable difference relative to injected reference column.
            h=rr-rr[:,[2]]
            Q=np.sum(h*h,axis=0)+2*rr[:,2]@h
            curves.append(dict(rank=L.rank,amplitude=float(beta[1]),amplitude_sigma=float(np.sqrt(V[1,1])),delta_objective=Q.tolist()))
        result.update(reference_likelihood=curves[0],new_likelihood=curves[1],
            max_probe_delta_objective_difference=float(np.max(np.abs(np.array(curves[0]["delta_objective"])-curves[1]["delta_objective"]))))
    result["objective_difference"]=result["objective_new"]-result["objective_reference"]
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("campaign","master","reference","truth","output"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--segments",type=int,nargs="+",default=[0,3])
    p.add_argument("--workers",type=int,default=2)
    a=p.parse_args()
    if a.workers<1 or len(set(a.segments))!=len(a.segments): p.error("Invalid workers or repeated segments")
    a.output.mkdir(parents=True,exist_ok=False)
    def run(k):
        old=a.reference/f"segment_{k:02d}"
        out=a.output/f"segment_{k:02d}"; sel=a.output/f"selection_{k:02d}"
        f=json.loads((old/"fit_settings.json").read_text())
        if f["segment"]!=k or f["variant"]!="N5_noisy_planet": raise ValueError("Reference mismatch")
        if json.loads((old/"summary.json").read_text())["status"]!="stationarity_verified": raise ValueError("Reference not certified")
        base=["--campaign",str(a.campaign),"--master",str(a.master),"--seeds",*map(str,f["seeds"]),
              "--segment",str(k),"--window-nm",*map(str,f["window_nm"]),"--oversampling",str(f["oversampling"]),"--tol",str(f["tolerance"])]
        def execute(module,args,log):
            t=time.monotonic()
            with (a.output/log).open("w") as stream:
                subprocess.run([sys.executable,"-u","-m",module,*args],stdout=stream,stderr=subprocess.STDOUT,check=True)
            return time.monotonic()-t
        ts=execute("exoatmosim.native_stellar_selection",base+["--output",str(sel),"--penalties","100","10","1","--iterations","80"],f"selection_{k:02d}.log")
        report=json.loads((sel/"selection.json").read_text())
        spacing=report["selected_spacing_kms"]; penalty=report["selected_penalty"]
        same=(spacing,penalty)==(f["stellar_spacing_kms"],f["stellar_penalty"])
        # Only compare the warm-start optimization if the objective is identical.
        if not same:
            return dict(segment=k,status="selection_changed",selection_seconds=ts,spacing=spacing,penalty=penalty)
        te=execute("exoatmosim.native_planet_blind",base+["--output",str(out),"--variant",f["variant"],"--single-prior",
             "--stellar-spacing",str(spacing),"--stellar-penalty",str(penalty),"--planet-spacing",str(f["planet_spacing_kms"]),
             "--planet-smooth",str(f["planet_smooth"]),"--planet-anchor",str(f["planet_anchor"]),"--iterations",str(f["iterations"]),
             "--stellar-warm-start",str(sel)],f"segment_{k:02d}.log")
        export(out)
        result=compare(old,out,a.truth)
        result.update(segment=k,status="compared",selection_seconds=ts,extraction_seconds=te,spacing=spacing,penalty=penalty,
            warm_transfer=json.loads((out/"warm_transfer.json").read_text()))
        (out/"benchmark.json").write_text(json.dumps(result,indent=2))
        return result
    rows=[]
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        futures={pool.submit(run,k):k for k in a.segments}
        for fut in as_completed(futures):
            k=futures[fut]
            try: rec=fut.result()
            except Exception as exc: rec=dict(segment=k,status="failed",error=repr(exc))
            rows.append(rec)
            (a.output/"benchmark.json").write_text(json.dumps(sorted(rows,key=lambda r:r["segment"]),indent=2))
            print(json.dumps(rec),flush=True)
    if any(r["status"]!="compared" for r in rows): raise RuntimeError("Benchmark incomplete; inspect logs")


if __name__=="__main__": main()
