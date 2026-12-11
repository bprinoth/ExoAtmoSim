"""OOT-only regularization selection and conditional stellar bootstrap draws."""
import argparse
import json
from pathlib import Path
import numpy as np
from .empirical_stellar import load_datasets,prepare,fit,prediction,response


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--seeds",nargs="+",type=int,default=[4,5])
    p.add_argument("--orders",nargs="+",type=int,default=list(range(7)))
    p.add_argument("--iterations",type=int,default=50)
    p.add_argument("--bootstrap",type=int,default=0,help="Parametric OOT noise draws using selected fit")
    p.add_argument("--seed",type=int,default=2026)
    a=p.parse_args(argv)
    candidates=[(1.,30.),(1.,100.),(1.,300.),(2.,30.),(3.,30.)]
    for order in a.orders:
        folder=a.root/f"order_{order}"
        trains=[folder/f"oot_seed_{s:04d}"/"train" for s in a.seeds]
        vals=[folder/f"oot_seed_{s:04d}"/"validation" for s in a.seeds]
        out=folder/"stellar_selected"
        if out.exists(): raise FileExistsError(out)
        results=[]; best=None
        # Compare on identical held-out detector pixels, not each candidate's
        # changing stellar support mask. No in-transit data are loaded.
        for dv,smooth in candidates:
            data=load_datasets(trains)+load_datasets(vals,True)
            grid=prepare(data,dv)
            star,info,hist,base=fit(data,grid,a.iterations,smooth,.3)
            rss=0.; count=0
            for d in data:
                if d["validation"]:
                    ix=d["hold"]; r=(prediction(d,star)[ix]-d["y"][ix])/d["sigma"][ix]
                    rss+=float(r@r); count+=len(r)
            if not count: raise ValueError("No validation holdout")
            rms=float(np.sqrt(rss/count))
            converged=len(hist)>1 and abs(hist[-2]-hist[-1])<=1e-5*max(hist[-1],1.)
            results.append(dict(dv=dv,smooth=smooth,rms=rms,converged=converged,iterations=len(hist)))
            print(order,results[-1],flush=True)
            if best is None or rms<best[0]:
                best=(rms,dv,smooth,grid.copy(),star.copy(),info.copy(),converged)
        rms,dv,smooth,grid,star,info,converged=best
        out.mkdir()
        np.savez_compressed(out/"stellar.npz",wavelength_nm=np.exp(grid),flux=star,diagonal_information=info,wavelength_medium="air",sampling="prebroadened")
        report=dict(sampling="prebroadened",wavelength_medium="air",objective_converged=converged,settings=dict(dv=dv,smooth=smooth,min_information_fraction=.01),candidates=results,validation_rms=rms)
        (out/"fit.json").write_text(json.dumps(report,indent=2))
        if a.bootstrap:
            data=load_datasets(trains); g=prepare(data,dv)
            # Fit using training exposures only. Validation wavelength coverage
            # can extend the grid, so interpolate the selected star with
            # explicit edge checking instead of silently extrapolating.
            if g.min()<grid.min() or g.max()>grid.max(): raise ValueError("Bootstrap grid exceeds selected grid")
            from .empirical_stellar import fit_nuisance
            selected=np.interp(g,grid,star)
            for d in data: fit_nuisance(d,selected)
            means=[prediction(d,selected) for d in data]
            for b in range(a.bootstrap):
                draw=load_datasets(trains); bg=prepare(draw,dv)
                if not np.array_equal(bg,g): raise ValueError("Bootstrap grid changed")
                for i,(d,mu) in enumerate(zip(draw,means)):
                    rng=np.random.default_rng(np.random.SeedSequence([a.seed,b,order,i]))
                    ix=d["train"]; d["y"]=d["y"].copy()
                    d["y"][ix]=mu[ix]+d["sigma"][ix]*rng.standard_normal(ix.sum())
                bs,bi,bh,_=fit(draw,bg,a.iterations,smooth,.3)
                # Center perturbations on selected star; preserve selected
                # baseline support and mask for subsequent conditional fits.
                delta=np.interp(grid,bg,bs-selected,left=0.,right=0.)
                path=folder/f"stellar_bootstrap_{b:03d}"; path.mkdir()
                np.savez_compressed(path/"stellar.npz",wavelength_nm=np.exp(grid),flux=np.clip(star+delta,.001,2.),diagonal_information=info,wavelength_medium="air",sampling="prebroadened")
                br=dict(report,objective_converged=len(bh)>1 and abs(bh[-2]-bh[-1])<=1e-5*max(bh[-1],1.),bootstrap_index=b,limitations="Conditional parametric OOT pixel noise only; not full stellar posterior.")
                (path/"fit.json").write_text(json.dumps(br,indent=2))
    return 0


if __name__=="__main__":
    raise SystemExit(main())
