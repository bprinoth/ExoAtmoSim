"""FM0/FM1: stellar representation error only, no atmospheric or planet fit.

Analytic Gaussian reference plus saved prebroadened stellar truth evaluated
on native detector centers at actual simulator RVs. The saved truth is
interpolated with its original linear interpolator (legacy simulator
convention); it is not assumed to be exact intrinsic stellar physics.
"""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline

C=299792.458


def metrics(error):
    e=np.asarray(error,float)*1e6
    return dict(rms_ppm=float(np.sqrt(np.mean(e**2))),
                p99_abs_ppm=float(np.percentile(np.abs(e),99)),
                max_abs_ppm=float(np.max(np.abs(e))),
                mean_ppm=float(np.mean(e)),n=int(e.size))


def sample_error(reference,queries,lo,hi,dv,method,offset=0.):
    # Uniform log wavelength in velocity coordinates, with padded endpoints.
    nodes=np.arange(lo-4*dv+offset*dv,hi+5*dv,dv)
    flux=reference(nodes)
    if method=="linear": prediction=np.interp(queries,nodes,flux)
    elif method=="cubic": prediction=CubicSpline(nodes,flux,extrapolate=False)(queries)
    else: raise ValueError(method)
    if not np.isfinite(prediction).all(): raise ValueError("Interpolation coverage")
    return prediction-reference(queries)


def analytic_reference(v):
    v=np.asarray(v)
    return 1.-sum(a*np.exp(-4*np.log(2)*((v-c)/w)**2)
                  for a,c,w in ((.5,-25.,3.),(.15,-7.,4.24),(.65,11.,8.54),(.25,23.,3.)))


def run_cases(reference,queries,dvs):
    lo=float(np.min(queries)); hi=float(np.max(queries))
    records=[]; errors={}
    for dv in dvs:
        for method in ("linear","cubic"):
            values=[]
            for offset in (0.,.25,.5,.75):
                e=sample_error(reference,queries,lo,hi,dv,method,offset)
                records.append(dict(dv_kms=dv,method=method,grid_phase=offset,**metrics(e)))
                values.append(e)
            errors[(dv,method)]=values[0]
            records.append(dict(dv_kms=dv,method=method,grid_phase="pooled",**metrics(np.concatenate([v.ravel() for v in values]))))
    return records,errors


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sim",type=Path,required=True)
    p.add_argument("--seeds",type=int,nargs="+",default=[4,5])
    p.add_argument("--order",type=int,default=6)
    p.add_argument("--window-nm",type=float,nargs=2,default=[2427.,2433.5])
    p.add_argument("--dv",type=float,nargs="+",default=[1.,.6,.3,.15,.075])
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args(argv)
    if not np.isfinite(a.dv).all() or min(a.dv)<=0: p.error("Positive finite grid spacing required")
    if not 0<a.window_nm[0]<a.window_nm[1]: p.error("Invalid window")
    a.output.mkdir(parents=True,exist_ok=False)
    from astropy.io import fits
    origin=np.sqrt(np.prod(a.window_nm))
    to_v=lambda w:C*np.log(np.asarray(w)/origin)
    analytic_queries=np.linspace(-40,40,4001)
    records,errors=run_cases(analytic_reference,analytic_queries,a.dv)
    all_records=[dict(case="analytic",seed=-1,**r) for r in records]
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,1,figsize=(10,8),layout="constrained")
    for method in ("linear","cubic"):
        rr=[r for r in records if r["method"]==method and r["grid_phase"]=="pooled"]
        ax[0].loglog([r["dv_kms"] for r in rr],[r["rms_ppm"] for r in rr],"o-",label=method)
    ax[0].set(title="FM0: analytic stellar profiles",xlabel="Grid spacing (km/s)",ylabel="Absolute flux RMS (ppm)")
    ax[0].legend(); ax[0].grid(alpha=.25)
    for seed in a.seeds:
        run=a.sim/f"seed_{seed:04d}"
        with np.load(run/"truth"/"stellar_prebroadened.npz",allow_pickle=False) as f:
            if str(f["wavelength_medium"])!="air": raise ValueError("Expected air wavelengths")
            wave=f["wavelength_nm"]; flux=f["flux"]
        if np.any(np.diff(wave)<=0) or not np.isfinite(flux).all(): raise ValueError("Invalid stellar truth")
        # Use the same linear interpolation in wavelength as legacy simulator.
        norm=float(np.median(flux[(wave>=a.window_nm[0])&(wave<=a.window_nm[1])]))
        if not np.isfinite(norm) or norm<=0: raise ValueError("Invalid reference scale")
        def reference(v):
            w=origin*np.exp(np.asarray(v)/C)
            if np.min(w)<wave[0] or np.max(w)>wave[-1]: raise ValueError("Reference coverage")
            return np.interp(w,wave,flux)/norm
        rv=np.atleast_1d(np.genfromtxt(run/"diagnostics"/"rv_kms.csv",delimiter=",",names=True))
        native=np.asarray(fits.getdata(run/f"wave_{a.order}.fits"),float)
        if native.ndim==1: native=np.broadcast_to(native,(len(rv),len(native)))
        if native.shape[0]!=len(rv): raise ValueError("RV/native exposure mismatch")
        if not np.isfinite(rv["rvstar_observer_kms"]).all(): raise ValueError("Invalid RV")
        rest=native/(1+rv["rvstar_observer_kms"][:,None]/C)
        mask=(rest>=a.window_nm[0])&(rest<=a.window_nm[1])
        q=to_v(rest[mask])
        if not q.size: raise ValueError("Empty window")
        rec,err=run_cases(reference,q,a.dv)
        all_records.extend(dict(case="native_doppler",seed=seed,**r) for r in rec)
        for method in ("linear","cubic"):
            rr=[r for r in rec if r["method"]==method and r["grid_phase"]=="pooled"]
            ax[1].loglog([r["dv_kms"] for r in rr],[r["rms_ppm"] for r in rr],"o-",label=f"seed {seed}: {method}")
        # A local profile selected solely by deepest stellar reference line.
        dense=np.linspace(q.min(),q.max(),20001)
        center=dense[np.argmin(reference(dense))]
        local=np.linspace(max(q.min(),center-15),min(q.max(),center+15),1001)
        fig2,aa=plt.subplots(2,1,sharex=True,figsize=(10,6),layout="constrained")
        aa[0].plot(local-center,reference(local),color=".2",label="Saved stellar reference")
        for dv in a.dv:
            for method in ("linear","cubic"):
                e=sample_error(reference,local,q.min(),q.max(),dv,method)
                aa[1].plot(local-center,e*1e6,label=f"{dv:g} {method}")
        aa[0].legend(); aa[0].set_ylabel("Normalized flux")
        aa[1].set(xlabel="Velocity relative to stellar minimum (km/s)",ylabel="Interpolation error (ppm)")
        aa[1].legend(ncol=3,fontsize=8)
        fig2.savefig(a.output/f"stellar_zoom_seed_{seed:04d}.png",dpi=160); plt.close(fig2)
    ax[1].set(title="FM1: actual native detector centers and stellar RVs",xlabel="Grid spacing (km/s)",ylabel="Absolute flux RMS (ppm)")
    ax[1].legend(); ax[1].grid(alpha=.25)
    fig.savefig(a.output/"sampling_convergence.png",dpi=180); plt.close(fig)
    with (a.output/"errors.csv").open("w") as f:
        writer=csv.DictWriter(f,fieldnames=list(all_records[0])); writer.writeheader(); writer.writerows(all_records)
    (a.output/"summary.json").write_text(json.dumps(dict(window_nm=a.window_nm,order=a.order,
        records=all_records,limitations="Representation error only. Saved prebroadened reference uses legacy linear wavelength interpolation. No stellar reconstruction, tellurics, planet, or pixel integration tested."),indent=2))
    for r in all_records:
        if r["grid_phase"]=="pooled": print(r,flush=True)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
