"""Truth-isolated legacy simulation workflow.

Prepare writes only observation exports to data/ and comparison spectra to
a separate truth directory. Fit accepts no simulation path or truth option.
Score opens truth only after the fit has finished.
"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import numpy as np
from .template_free_planet import read_epoch, synthetic_inputs, main as fit_main, plot_result


def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""): h.update(chunk)
    return h.hexdigest()


def prepare(a):
    data=a.output/"data"; truth=a.output/"truth"
    data.mkdir(parents=True,exist_ok=False); truth.mkdir()
    for order in a.orders:
        src=a.root/f"order_{order}"; dst=data/f"order_{order}"; dst.mkdir()
        fit=src/"stellar_selected"
        (dst/"stellar_selected").mkdir()
        for name in ("fit.json","stellar.npz"): shutil.copy2(fit/name,dst/"stellar_selected"/name)
        settings=json.loads((fit/"fit.json").read_text())["settings"]
        with np.load(fit/"stellar.npz",allow_pickle=False) as f:
            wave=f["wavelength_nm"]; star=f["flux"]; info=f["diagonal_information"]
        support=info>float(settings["min_information_fraction"])*info.max()
        for seed in a.seeds:
            tag=f"seed_{seed:04d}"; run=a.sim/tag
            manifest=json.loads((run/"run_manifest.json").read_text())
            source=src/f"transit_{tag}"
            ds=read_epoch(source,wave,star,support,seed)
            # Remove original injection only in the synthetic preparation adapter.
            custom=a.component in ("isolated","forest")
            pw,pf,b=synthetic_inputs(ds,run/f"{a.planet}.fits",manifest,(wave[0],wave[-1]),
                "null" if custom else a.component,False if custom else a.noisy,a.noise_seed,seed,order)
            if custom:
                from .template_free_benchmark import make_lines,evaluate
                lines=make_lines((wave[0],wave[-1]),float(ds[0]["resolution"]),a.component,a.line_seed+order)
                for d in ds:
                    mask=d["mask"]
                    factor=1-float(d["transit_weight"])*evaluate(d["planet_rest"][mask],lines)*1e-6
                    if np.any(factor<=0): raise ValueError("Invalid benchmark injection")
                    y=d["y"][mask]*factor
                    sig=y/float(a.snr or manifest["constant_snr"])
                    if a.noisy:
                        rng=np.random.default_rng(np.random.SeedSequence([a.noise_seed,seed,order,int(d["exposure"])]))
                        y+=sig*rng.standard_normal(len(y))
                    d["y"][mask]=y; d["sigma"][mask]=sig
                # Dense independent truth grid, finer than any recovery grid.
                pw=np.exp(np.linspace(np.log(wave[0])-0.002,np.log(wave[-1])+0.002,
                    int(np.ceil((np.log(wave[-1]/wave[0])+.004)*299792.458/.1))+1))
                np.savez_compressed(truth/f"lines_{order}_{tag}.npz",**lines)
            elif a.snr is not None:
                # Reweight and regenerate noise from exact noiseless control.
                raise ValueError("--snr currently supported for analytic benchmarks only")
            dest=dst/f"transit_{tag}"; dest.mkdir()
            meta=json.loads((source/"selection.json").read_text())
            # No source simulation path is necessary for the blind estimator.
            if Path(meta["run"]).resolve()!=run.resolve() or int(meta["order"])!=order: raise ValueError("Source provenance mismatch")
            meta["run"]=str((data/tag).resolve())
            (dest/"selection.json").write_text(json.dumps(meta,indent=2))
            for d in ds:
                path=Path(d["path"])
                with np.load(path,allow_pickle=False) as f:
                    arrays={k:f[k] for k in f.files}
                arrays.update(y=d["y"],sigma=d["sigma"])
                np.savez_compressed(dest/path.name,**arrays)
            oot=dst/f"oot_{tag}"
            oot.mkdir(); shutil.copytree(src/f"oot_{tag}"/"train",oot/"train")
            shutil.copy2(src/f"oot_{tag}"/"selection.json",oot/"selection.json")
            om=json.loads((oot/"selection.json").read_text()); om["run"]=str((data/tag).resolve())
            (oot/"selection.json").write_text(json.dumps(om,indent=2))
            if a.oot_noiseless or a.snr is not None:
                for path in (oot/"train").glob("jax_*.npz"):
                    with np.load(path,allow_pickle=False) as f: arrays={k:f[k] for k in f.files}
                    mask=arrays["train"]
                    arrays["y"]=arrays["y"].copy()
                    noiseless=arrays["sigma"][mask]*float(manifest["constant_snr"])
                    if a.snr is not None: arrays["sigma"][mask]=noiseless/a.snr
                    arrays["y"][mask]=noiseless
                    if not a.oot_noiseless:
                        # independent OOT noise stream, stable per exposure file
                        index=int(path.stem.split("_")[-1])
                        rng=np.random.default_rng(np.random.SeedSequence([a.noise_seed,seed,order,index,987]))
                        arrays["y"][mask]+=arrays["sigma"][mask]*rng.standard_normal(mask.sum())
                    np.savez_compressed(path,**arrays)
            v=evaluate(pw,lines) if custom else (-1e6*(pf-1-b) if a.component=="differential" else np.zeros_like(pf))
            np.savez_compressed(truth/f"order_{order}_{tag}.npz",wavelength_nm=pw,depth=v)
    (data/"dataset.json").write_text(json.dumps(dict(orders=a.orders,seeds=a.seeds,synthetic_noiseless=bool(a.oot_noiseless and not a.noisy)),indent=2))


def fit(a):
    meta=json.loads((a.data/"dataset.json").read_text())
    # Legacy observed CLI uses sim only for matching the synthetic export
    # provenance string; no simulation file is opened in observed mode.
    args=["--root",str(a.data),"--sim",str(a.data),"--planet","blind",
          "--seeds",*map(str,meta["seeds"]),"--orders",*map(str,meta["orders"]),
          "--stellar-mode","joint","--joint-curvature","--simultaneous",
          "--cycles","30","--star-iterations","50","--output",str(a.output),
          "--smooth-ppm",str(a.smooth_ppm),"--anchor-ppm",str(a.anchor_ppm)]
    if getattr(a,"stellar_window_nm",None) is not None: args.extend(["--stellar-window-nm",*map(str,a.stellar_window_nm)])
    if getattr(a,"diagnostic_weight_scale",1.)!=1.:
        if not meta.get("synthetic_noiseless",False): raise ValueError("Weight stress test requires explicitly prepared noiseless synthetic data")
        args.extend(["--diagnostic-weight-scale",str(a.diagnostic_weight_scale)])
    if getattr(a,"direct_joint",False): args.extend(["--direct-joint","--joint-iterations","15"])
    if getattr(a,"oversampling",None) is not None:
        from .template_free_benchmark import C
        resolutions=[]
        for order in meta["orders"]:
            for seed in meta["seeds"]:
                for path in sorted((a.data/f"order_{order}"/f"transit_seed_{seed:04d}").glob("jax_*.npz")):
                    with np.load(path,allow_pickle=False) as f: resolutions.append(float(f["resolution"]))
        if not resolutions or not np.allclose(resolutions,resolutions[0],rtol=1e-10): raise ValueError("Oversampling requires a common instrumental resolution")
        dv=C/resolutions[0]/a.oversampling
        print(f"  oversampling={a.oversampling:g}, R={resolutions[0]:g}, dv={dv:.9g} km/s",flush=True)
        args.extend(["--dv",str(dv)])
    elif getattr(a,"dv",None) is not None: args.extend(["--dv",str(a.dv)])
    if getattr(a,"holdout_stride",0): args.extend(["--holdout-stride",str(a.holdout_stride)])
    return fit_main(args)


def score(a):
    report=json.loads((a.fit/"summary.json").read_text())
    if not all(v["converged"] for v in report["orders"].values()): raise ValueError("Fit not converged")
    for order in report["orders"]:
        folder=a.fit/f"order_{order}"; path=folder/"planet_spectrum.npz"
        before=digest(path)
        with np.load(path,allow_pickle=False) as f:
            result={k:f[k] for k in ("depth","covariance","response","information")}
            grid=f["wavelength_nm"]
        curves=[]
        for p in sorted(a.truth.glob(f"order_{order}_seed_*.npz")):
            with np.load(p,allow_pickle=False) as f:
                if grid.min()<f["wavelength_nm"][0] or grid.max()>f["wavelength_nm"][-1]: raise ValueError("Truth coverage")
                curves.append(np.interp(grid,f["wavelength_nm"],f["depth"]))
        if not curves or not all(np.allclose(v,curves[0],atol=.001) for v in curves): raise ValueError("Missing or variable truth")
        truth=curves[0]; expected=result["response"]@truth
        result["joint_curvature_used"]=True
        analytic=bool(list(a.truth.glob(f"lines_{order}_seed_*.npz")))
        plot_result(folder/"blind_validation.png",grid,result,truth,"Independent extraction | post-fit validation",
                    truth_label="Injected analytic benchmark (post-LSF)" if analytic else "Injected POSEIDON (differential)")
        np.savez_compressed(folder/"blind_validation.npz",wavelength_nm=grid,truth_ppm=truth,expected_ppm=expected)
        linefiles=sorted(a.truth.glob(f"lines_{order}_seed_*.npz"))
        if linefiles:
            with np.load(linefiles[0],allow_pickle=False) as f: lines={k:f[k] for k in f.files}
            if str(lines["kind"])=="isolated":
                from .template_free_benchmark import resolution_report
                resolution_report(grid,result["depth"],expected,truth,lines,folder)
        assert before==digest(path)
        (folder/"blind_validation.json").write_text(json.dumps(dict(fit_sha256=before,
            rms_error_ppm=float(np.sqrt(np.mean((result["depth"]-expected)**2))),
            raw_truth_error_ppm=float(np.sqrt(np.mean((result["depth"]-truth)**2))),
            truth_rms_ppm=float(np.sqrt(np.mean(truth**2)))),indent=2))


def main():
    p=argparse.ArgumentParser(description=__doc__); sub=p.add_subparsers(dest="command",required=True)
    q=sub.add_parser("prepare")
    for key in ("root","sim","output"): q.add_argument("--"+key,type=Path,required=True)
    q.add_argument("--planet",required=True); q.add_argument("--orders",type=int,nargs="+",default=[6])
    q.add_argument("--seeds",type=int,nargs="+",default=[4,5])
    q.add_argument("--component",choices=("differential","null","broadband","isolated","forest"),required=True)
    q.add_argument("--noisy",action="store_true"); q.add_argument("--oot-noiseless",action="store_true")
    q.add_argument("--noise-seed",type=int,default=2001)
    q.add_argument("--line-seed",type=int,default=4817)
    q.add_argument("--snr",type=float)
    q=sub.add_parser("fit"); q.add_argument("--data",type=Path,required=True); q.add_argument("--output",type=Path,required=True)
    q.add_argument("--smooth-ppm",type=float,default=300.); q.add_argument("--anchor-ppm",type=float,default=1000.)
    q.add_argument("--holdout-stride",type=int,default=0)
    grid=q.add_mutually_exclusive_group()
    grid.add_argument("--dv",type=float,default=3.)
    grid.add_argument("--oversampling",type=float,help="Latent nodes per instrumental FWHM; reads R from observations")
    q.add_argument("--stellar-window-nm",type=float,nargs=2)
    q.add_argument("--diagnostic-weight-scale",type=float,default=1.)
    q.add_argument("--direct-joint",action="store_true")
    q=sub.add_parser("score"); q.add_argument("--fit",type=Path,required=True); q.add_argument("--truth",type=Path,required=True)
    a=p.parse_args()
    if getattr(a,"oversampling",None) is not None and (not np.isfinite(a.oversampling) or a.oversampling<=0): p.error("Oversampling must be positive")
    if getattr(a,"snr",None) is not None and (not np.isfinite(a.snr) or a.snr<=0): p.error("SNR must be positive")
    return {"prepare":prepare,"fit":fit,"score":score}[a.command](a)


if __name__=="__main__":
    raise SystemExit(main())
