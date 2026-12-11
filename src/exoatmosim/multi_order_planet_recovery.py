"""Shared planet amplitude across independently trained simulated orders.

The joint objective sums native-pixel profiled chi squares, not CCFs or
averaged order amplitudes. Each order/epoch/exposure has independent water
and continuum nuisance parameters. Fixed stellar templates, conditional
errors; legacy prebroadened simulations only.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from .joint_planet_recovery import read_star, load_epoch, profile, fit_exposure
from .empirical_stellar import C


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True,help="Directory containing order_0, order_1, ...")
    p.add_argument("--sim",type=Path,required=True,help="Simulation instrument directory")
    p.add_argument("--planet",required=True,help="Planet FITS basename without extension")
    p.add_argument("--seeds",nargs="+",type=int,required=True)
    p.add_argument("--orders",nargs="+",type=int,default=list(range(7)))
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--alpha-bounds",nargs=2,type=float,default=(-3.,5.))
    p.add_argument("--fixed-columns",action="store_true")
    p.add_argument("--no-truth",action="store_true")
    p.add_argument("--control",choices=("observed","noiseless","null","null-noiseless","repeat"),default="observed")
    p.add_argument("--noise-seed",type=int,default=1001)
    p.add_argument("--stellar-fit-name",default="stellar_fit")
    p.add_argument("--leave-one-out",action="store_true")
    p.add_argument("--skip-trails",action="store_true")
    a=p.parse_args(argv)
    if a.output.exists(): p.error("Output exists")
    if len(set(a.orders))!=len(a.orders) or len(set(a.seeds))!=len(a.seeds): p.error("Duplicate orders/seeds")
    if not a.alpha_bounds[0]<0<1<a.alpha_bounds[1]: p.error("Bounds must contain 0 and 1")
    data=[]; truth_stars=[]; groups={}; templates={}
    for order in a.orders:
        folder=a.root/f"order_{order}"
        fitdir=folder/a.stellar_fit_name
        report=json.loads((fitdir/"fit.json").read_text())
        if report["sampling"]!="prebroadened" or report["wavelength_medium"]!="air":
            raise ValueError(f"{fitdir}: require prebroadened air fit")
        with np.load(fitdir/"stellar.npz",allow_pickle=False) as f:
            sw=f["wavelength_nm"]; info=f["diagonal_information"]
        wave,star=read_star(fitdir/"stellar.npz")
        support=info>float(report["settings"]["min_information_fraction"])*info.max()
        groups[order]=[]
        for seed in a.seeds:
            run=a.sim/f"seed_{seed:04d}"
            transit=folder/f"transit_seed_{seed:04d}"
            meta=json.loads((transit/"selection.json").read_text())
            if int(meta["order"])!=order or Path(meta["run"]).resolve()!=run.resolve():
                raise ValueError(f"{transit}: wrong order or seed")
            if not meta["sigma_exact"]: raise ValueError("Multi-order benchmark requires exact sigma")
            truth=read_star(run/"truth"/"stellar_prebroadened.npz") if not a.no_truth else None
            rows,pw,pf=load_epoch(transit,run/f"{a.planet}.fits",wave,star,sw,support,truth)
            templates[order,seed]=(pw,pf)
            if a.control!="observed":
                manifest=json.loads((run/"run_manifest.json").read_text())
                if manifest.get("noise_model")!="constant" or manifest.get("observer_frame_stellar_input") is not False:
                    raise ValueError("Controls require legacy constant SNR positive noiseless flux")
                snr=float(manifest["constant_snr"])
                if not np.isfinite(snr) or snr<=0: raise ValueError("Invalid SNR")
                from .planet_validation import synthetic_control
                for d in rows:
                    synthetic_control(d,snr,a.control,a.noise_seed,seed,order)
            for d in rows:
                if str(d["segment"])!=f"order_{order}": raise ValueError("Mixed order")
                d.update(order=order,seed=seed)
                groups[order].append(len(data)); data.append(d)
                if truth is not None: truth_stars.append(np.interp(d["rest"],truth[0],truth[1]))
        print(f"Loaded order {order}: {len(groups[order])} exposure-order records, stellar outer convergence={report['objective_converged']}",flush=True)
    if len({str(d["source_id"]) for d in data})!=len(data): raise ValueError("Duplicate physical exposure/order")
    a.output.mkdir(parents=True)
    output=dict(orders=a.orders,seeds=a.seeds,sigma_exact=True,
        control=a.control,noise_seed=a.noise_seed,stellar_fit_name=a.stellar_fit_name,
        n_exposure_orders=len(data),n_pixels=sum(int(d["mask"].sum()) for d in data),
        limitations="Conditional fixed-star profile; independent nuisance parameters per order/exposure; diagonal exact injected noise; no stellar uncertainty, no independent null injection. Legacy prebroadened model.")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    offsets=np.linspace(-100,100,101)
    for label,stars in [("empirical",[d["star_native"] for d in data])]+([] if a.no_truth else [("truth",truth_stars)]):
        # Independent order profiles diagnose inconsistent orders, but the
        # combined fit evaluates the actual joint objective at each alpha.
        order_results={}
        for order,indices in groups.items():
            ds=[data[i] for i in indices]; ss=[stars[i] for i in indices]
            res,_=profile(ds,ss,a.alpha_bounds,a.fixed_columns)
            res["n_pixels"]=sum(int(d["mask"].sum()) for d in ds)
            order_results[str(order)]=res
            print(label,"order",order,"alpha",res["alpha"],res["interval_delta_chi2_1"],flush=True)
        result,fits=profile(data,stars,a.alpha_bounds,a.fixed_columns)
        output[label]=dict(**result,per_order=order_results)
        print(label,"ALL ORDERS",result["alpha"],result["interval_delta_chi2_1"],flush=True)
        if a.leave_one_out and len(groups)>1:
            loo={}
            for order,indices in groups.items():
                excluded=set(indices)
                keep=[i for i in range(len(data)) if i not in excluded]
                res,_=profile([data[i] for i in keep],[stars[i] for i in keep],a.alpha_bounds,a.fixed_columns)
                loo[str(order)]=res
                print(label,"omit order",order,"alpha",res["alpha"],flush=True)
            output[label]["leave_one_order_out"]=loo
        (a.output/"recovery.json").write_text(json.dumps(output,indent=2))
        if a.skip_trails: continue
        # Aggregate matched-filter numerators and information across orders
        # at the same actual exposure time, never average per-order S/N.
        trails={}
        for d,s,(chi,pred,q) in zip(data,stars,fits):
            mask=d["mask"]; obs=d["observed"][mask]; sig=d["sigma"][mask]
            _,null,_=fit_exposure(d,0.,s,a.fixed_columns)
            residual=(d["y"][mask]-null[mask])/sig
            pw,pf=templates[d["order"],d["seed"]]
            trial=obs[None,:]/(1+(float(d["planet_rv"])+offsets[:,None])/C)
            delta=np.interp(trial,pw,pf,left=np.nan,right=np.nan)-1
            X=d["design"][mask]
            free=d["free"] if not a.fixed_columns else np.array([],int)
            X=np.column_stack((X,-float(d["airmass"])*d["tau_native"][free][:,mask].T))
            X=X*(null[mask]/sig)[:,None]
            U,sv,_=np.linalg.svd(X,full_matrices=False)
            Q=U[:,sv>sv.max()*1e-10]
            t=delta*float(d["transit_weight"])*null[mask]/sig
            t=t-(t@Q)@Q.T
            num=t@residual; den=np.sum(t*t,axis=1)
            key=(d["seed"],int(d["exposure"]))
            tm=float(d["mid_jd_utc"])
            if key not in trails: trails[key]=[tm,np.zeros_like(offsets),np.zeros_like(offsets)]
            row=trails[key]
            if abs(row[0]-tm)>1e-8: raise ValueError("Order exposure timestamps differ")
            valid=np.isfinite(num)&np.isfinite(den)
            row[1][valid]+=num[valid]; row[2][valid]+=den[valid]
        for seed in a.seeds:
            rows=sorted((r for k,r in trails.items() if k[0]==seed),key=lambda r:r[0])
            times=np.array([r[0] for r in rows]); num=np.stack([r[1] for r in rows]); den=np.stack([r[2] for r in rows])
            score=np.divide(num,np.sqrt(den),out=np.full_like(num,np.nan),where=den>0)
            hours=(times-(times.min()+times.max())/2)*24
            np.savez_compressed(a.output/f"{label}_seed_{seed:04d}_trail.npz",mid_jd_utc=times,rv_offset_kms=offsets,numerator=num,information=den,score=score)
            fig,ax=plt.subplots(figsize=(8,5),layout="constrained")
            im=ax.pcolormesh(offsets,hours,score,shading="nearest",cmap="RdBu_r",vmin=-4,vmax=4)
            ax.axvline(0,color="k",ls="--")
            ax.set(xlabel="RV offset from injected planet (km/s)",ylabel="Hours from transit sample midpoint",title=f"{label}, seed {seed}: combined matched filter")
            fig.colorbar(im,ax=ax,label="Conditional score")
            fig.savefig(a.output/f"{label}_seed_{seed:04d}_trail.png",dpi=150); plt.close(fig)
        (a.output/"recovery.json").write_text(json.dumps(output,indent=2))
    fig,ax=plt.subplots(figsize=(8,5),layout="constrained")
    for label in ("empirical","truth"):
        if label not in output: continue
        r=output[label]; v=np.asarray(r["profile"])
        ax.plot(v[:,0],v[:,1]-r["chi2"],".-",label=label)
    ax.axvline(1,ls="--",color="k"); ax.axhline(1,ls=":",color="gray")
    ax.set(xlabel="Shared planet amplitude",ylabel="Profile delta chi-square")
    ax.legend(); fig.savefig(a.output/"amplitude.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,5),layout="constrained")
    for label,shift in (("empirical",-.12),("truth",.12)):
        if label not in output: continue
        for j,order in enumerate(a.orders):
            r=output[label]["per_order"][str(order)]; lo,hi=r["interval_delta_chi2_1"]
            if lo is not None and hi is not None:
                ax.errorbar(r["alpha"],j+shift,xerr=[[r["alpha"]-lo],[hi-r["alpha"]]],fmt="o",color="C0" if label=="empirical" else "C1",label=label if j==0 else None)
            else: ax.plot(r["alpha"],j+shift,"x",color="C0" if label=="empirical" else "C1")
    ax.axvline(1,ls="--",color="k"); ax.set(yticks=np.arange(len(a.orders)),yticklabels=[str(o) for o in a.orders],xlabel="Planet amplitude",ylabel="Simulated order")
    ax.legend(); fig.savefig(a.output/"per_order.png",dpi=150); plt.close(fig)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
