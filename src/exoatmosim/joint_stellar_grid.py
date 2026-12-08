"""Small shared stellar grid search using the native joint spectral fitter."""
import argparse
import json
from pathlib import Path
import numpy as np

def rank_trials(trials):
    good=[r for r in trials if r["success"] and np.isfinite(r["training_cost"])]
    if not good: raise RuntimeError("No converged stellar grid trials")
    return sorted(good,key=lambda r:r["training_cost"])

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("config",type=Path)
    p.add_argument("--night",required=True)
    p.add_argument("--segment",required=True)
    p.add_argument("--raw-dir",type=Path,required=True)
    p.add_argument("--exposures",nargs="+",type=int,required=True)
    p.add_argument("--spectra",nargs="+",type=Path,required=True)
    p.add_argument("--rv-offsets",nargs="+",type=float,default=[-2.,0.,2.])
    p.add_argument("--resolution-bounds",nargs=2,type=float,default=[90000.,125000.])
    p.add_argument("--min-transmission",type=float,default=.4)
    p.add_argument("--seed",type=int,default=0)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args(argv)
    if len(set(a.rv_offsets))!=len(a.rv_offsets) or not np.isfinite(a.rv_offsets).all(): p.error("Invalid RV grid")
    if len(set(a.spectra))!=len(a.spectra): p.error("Duplicate spectra")
    spectra=[]
    common=None
    for path in a.spectra:
        meta=json.loads(path.with_suffix(path.suffix+".json").read_text())
        if meta["wavelength_medium"]!="vacuum" or meta["instrumental_resolution"]!=0: raise ValueError("Require intrinsic vacuum spectra")
        fixed={k:meta[k] for k in ("teff","logg","monh","vmic","lo_nm","hi_nm","sampling","linelist_sha256","atmosphere","pysme_version")}
        if common is not None and fixed!=common: raise ValueError("Grid changes parameters other than rotation and macroturbulence")
        common=fixed
        spectra.append((path,meta))
    from .joint_spectral_fit import main as fit
    a.output.mkdir(parents=True,exist_ok=False)
    trials=[]; reference=None
    for j,(path,meta) in enumerate(spectra):
        for k,offset in enumerate(a.rv_offsets):
            folder=a.output/f"trial_{j:02d}_{k:02d}"
            args=[str(a.config),"--night",a.night,"--segment",a.segment,"--raw-dir",str(a.raw_dir),"--exposures",*map(str,a.exposures),"--seed",str(a.seed),"--stellar-spectrum",str(path),"--stellar-rv-offset",str(offset),"--resolution-bounds",*map(str,a.resolution_bounds),"--min-transmission",str(a.min_transmission),"--output",str(folder)]
            fit(args)
            result=json.loads((folder/"fits.json").read_text())["results"]
            # Verify actual train/hold selections and observations are identical.
            signatures=[]
            import hashlib
            for i in a.exposures:
                with np.load(folder/f"exposure_{i:04d}.npz",allow_pickle=False) as d:
                    signatures.append(tuple(hashlib.sha256(d[n].tobytes()).hexdigest() for n in ("wavelength_nm","flux","sigma","train","hold")))
            if reference is not None and signatures!=reference: raise ValueError("Trial data or masks differ")
            reference=signatures
            row=dict(folder=folder.name,spectrum=str(path),vsini=meta["vsini"],vmac=meta["vmac"],rv_offset=offset,success=all(r["joint"]["success"] for r in result),training_cost=sum(r["joint"]["training_cost"] for r in result),resolutions=[r["joint"]["resolution"] for r in result])
            trials.append(row)
            (a.output/"trials.json").write_text(json.dumps(trials,indent=2))
            print("Grid trial:",row,flush=True)
    ranked=rank_trials(trials)
    best=ranked[0]
    result=json.loads((a.output/best["folder"]/"fits.json").read_text())["results"]
    report=dict(best=best,ranked=ranked,holdout=[dict(exposure=r["exposure"],flat=r["flat_hold"],joint=r["joint_hold"],pixels=r["hold_pixels"]) for r in result],resolution_bounds=a.resolution_bounds,rv_offsets=a.rv_offsets,limitations="Discrete shared stellar parameters, not a posterior; training-only selection; previous atmospheric fits initialize parameters and masks; held-out pixels not fully independent; resolution bounds are provisional; no planet")
    (a.output/"grid_result.json").write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2),flush=True)
    return 0

if __name__=="__main__":
    raise SystemExit(main())
