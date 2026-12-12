"""Parallel finite physical-library detector validation; never overwrites HD05."""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("campaign","master","measurements","library","output"):
        p.add_argument("--"+n,type=Path,required=True)
    p.add_argument("--segments",type=int,nargs="+",default=list(range(21)))
    p.add_argument("--workers",type=int,default=4)
    p.add_argument("--iterations",type=int,default=40)
    a=p.parse_args()
    if a.workers<1 or a.iterations<1 or len(set(a.segments))!=len(a.segments) or any(k not in range(21) for k in a.segments): p.error("Invalid settings")
    a.output.mkdir(parents=True,exist_ok=False)
    library=json.loads((a.library/"library.json").read_text())
    records={r["segment"]:r for r in library["segments"]}
    def run(k):
        ref=a.measurements/f"segment_{k:02d}"
        out=a.output/f"segment_{k:02d}"
        if hashlib.sha256((ref/"measurement.npz").read_bytes()).hexdigest()!=records[k]["measurement_sha256"]:
            raise ValueError("Measurement hash mismatch")
        with (a.output/f"segment_{k:02d}.log").open("w") as log:
            subprocess.run([sys.executable,"-u","-m","exoatmosim.native_planet_blind",
                "--campaign",str(a.campaign),"--master",str(a.master),"--variant","N5_noisy_planet",
                "--retrieval-checkpoint",str(ref),"--retrieval-physical",str(a.library/f"segment_{k:02d}.npz"),
                "--output",str(out),"--iterations",str(a.iterations)],stdout=log,stderr=subprocess.STDOUT,check=True)
        r=json.loads((out/"physical_detector.json").read_text())
        if r["certified"]!=r["expected"]: raise RuntimeError("Uncertified profiles")
        trials=r["trials"]
        direct=np.array([t["direct_delta_vs_reference"] for t in trials])
        local=np.array([t["local_delta_vs_reference"] for t in trials])
        sampling=np.array([t["sampling_delta_vs_reference"] for t in trials])
        return dict(segment=k,status="certified",trials=trials,
            max_local_direct_difference=float(np.max(abs(local-direct))),
            max_sampling_direct_difference=float(np.max(abs(sampling-direct))))
    rows=[]
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        futures={pool.submit(run,k):k for k in a.segments}
        for future in as_completed(futures):
            k=futures[future]
            try: r=future.result()
            except Exception as exc: r=dict(segment=k,status="failed",error=repr(exc))
            rows.append(r)
            (a.output/"summary.json").write_text(json.dumps(sorted(rows,key=lambda x:x["segment"]),indent=2))
            print(json.dumps({key:v for key,v in r.items() if key!="trials"}),flush=True)
    if any(r["status"]!="certified" for r in rows): raise RuntimeError("Incomplete detector validation")
    names=library["names"]
    for r in rows:
        if [t["name"] for t in r["trials"]]!=names: raise ValueError("Model ordering mismatch")
    result=dict(names=names,segments=sorted(a.segments))
    for key in ("direct_delta_vs_reference","local_delta_vs_reference","sampling_delta_vs_reference"):
        result[key]=np.sum([[t[key] for t in r["trials"]] for r in rows],axis=0).tolist()
    result["limitations"]="Finite spline-projected spectra with free broadband offsets; stellar penalty retained. Direct profile is not marginalized likelihood. No cross-segment covariance."
    (a.output/"joint_comparison.json").write_text(json.dumps(result,indent=2))
    print(json.dumps(result),flush=True)

if __name__=="__main__": main()
