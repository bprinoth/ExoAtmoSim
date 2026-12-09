"""Adapt existing ExoAtmoSim simulated orders to the empirical OOT solver.

The legacy sampled-order simulator broadens the star before applying
tellurics; the native VIOLA backend instead convolves the product and samples
centers. Keep these conventions separate from native CRIRES+ pixel averages.
No stellar truth, noiseless model flux or planetary spectrum is read here.
"""
import argparse
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from .empirical_stellar import C,pixel_operator
from .empirical_export import masks


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("run",type=Path,help="Existing simulation seed directory")
    p.add_argument("--in-transit",action="store_true",help="Export only positive transit weights for planet recovery; rejected by OOT trainer")
    p.add_argument("--order",type=int,required=True)
    p.add_argument("--output",type=Path,required=True)
    library=p.add_mutually_exclusive_group()
    library.add_argument("--grid-file",type=Path,help="Original air-nm HDF5 telluric transmission grid")
    library.add_argument("--master-library",type=Path,help="Vacuum molecular optical-depth master; model-mismatch experiment unless generation provenance matches")
    p.add_argument("--rv-csv",type=Path,help="Defaults to diagnostics/rv_kms.csv; must contain the actual simulation RVs and weights")
    p.add_argument("--sigma-file",type=Path,help="Exact per-pixel sigma FITS; defaults to noise_N.fits")
    p.add_argument("--allow-approximate-sigma",action="store_true",help="For legacy constant-SNR outputs without saved sigma, use an approximate per-exposure constant sigma")
    p.add_argument("--sampling",choices=("prebroadened","center"),help="Override only with a verified simulator convention")
    p.add_argument("--night-label",help="Label for this simulation epoch")
    p.add_argument("--target",help="Consistent target label when fitting multiple runs")
    p.add_argument("--range-nm",nargs=2,type=float,help="Crop a common AIR-nm interval")
    p.add_argument("--max-exposures",type=int,default=6)
    p.add_argument("--validation-count",type=int,default=1)
    p.add_argument("--min-transmission",type=float,default=.4)
    p.add_argument("--fit-telluric-scale",action="store_true",help="Fit one effective optical-depth multiplier per exposure instead of fixing known simulated transmission")
    a=p.parse_args(argv)
    if a.output.exists(): p.error("Output already exists")
    if a.order<0 or a.max_exposures<0 or not 0<=a.min_transmission<1:
        p.error("Invalid order/exposure/mask settings")
    from astropy.io import fits
    from .config import Config
    from .observing.conditions import read_observing_conditions
    from .observing.telluric_grid import grid_transmission
    run=a.run
    manifest=json.loads((run/"run_manifest.json").read_text())
    cfg=Config.from_file(run/"config")
    cfg_hash=hashlib.sha256((run/"config").read_bytes()).hexdigest()
    if manifest.get("config_sha256")!=cfg_hash:
        raise ValueError("Simulation config does not match run manifest")
    R=cfg.get_float("resolution")
    if not np.isfinite(R) or R<=0: raise ValueError("Invalid simulation resolution")
    sampling=a.sampling
    if sampling is None:
        if str(manifest.get("backend","")).startswith("VIOLA_NATIVE_PHOENIX_HDF5_ETC"):
            sampling="center"
        elif manifest.get("observer_frame_stellar_input") is False and manifest.get("noise_model") in ("constant","andes_etc"):
            sampling="prebroadened"
        else:
            raise ValueError("Unknown simulator convention; verify and specify --sampling")
    wavepath=run/f"wave_{a.order}.fits"; fluxpath=run/f"order_{a.order}.fits"
    w=np.asarray(fits.getdata(wavepath),float); y=np.asarray(fits.getdata(fluxpath),float)
    medium=fits.getheader(wavepath).get("WAVEMED","AIR").upper()
    if medium!="AIR": raise ValueError("This adapter expects simulator AIR-nm wavelengths")
    if y.ndim!=2: raise ValueError("Expected Nexp x Npixel observed flux")
    if w.ndim==1: w=np.broadcast_to(w,y.shape)
    if w.shape!=y.shape or np.any(~np.isfinite(w)) or np.any(w<=0) or np.any(np.diff(w,axis=1)<=0):
        raise ValueError("Invalid simulated wavelengths")
    rvpath=a.rv_csv or run/"diagnostics"/"rv_kms.csv"
    if not rvpath.is_file():
        raise FileNotFoundError(f"{rvpath}: need actual simulation RVs and transit weights, not a guessed orbit")
    rv=np.atleast_1d(np.genfromtxt(rvpath,delimiter=",",names=True))
    for k in ("mid_jd_utc","rvstar_observer_kms","transit_weight"):
        if k not in rv.dtype.names or not np.isfinite(rv[k]).all():
            raise ValueError(f"Missing/nonfinite RV CSV column {k}")
    if len(rv)!=len(y) or np.any((rv["transit_weight"]<0)|(rv["transit_weight"]>1)):
        raise ValueError("RV/weight exposure mismatch")
    conditions=read_observing_conditions(run/"observing_conditions.ecsv")
    if len(conditions)!=len(y) or not np.allclose(rv["mid_jd_utc"],conditions["midpoint_jd_utc"],rtol=0,atol=1e-8):
        raise ValueError("Conditions and RV timestamps do not match")
    am=np.asarray(conditions["airmass"],float)
    if np.any(~np.isfinite(am)) or np.any(am<1): raise ValueError("Invalid airmass")
    oot=np.flatnonzero(rv["transit_weight"]==0)
    if len(oot)<2: raise ValueError("Need at least two fully OOT exposures")
    ids=np.flatnonzero(rv["transit_weight"]>0) if a.in_transit else oot
    if a.in_transit and (a.validation_count!=0 or sampling!="prebroadened"):
        p.error("In-transit export requires --validation-count 0 and legacy prebroadened sampling")
    if a.in_transit and ("rvplanet_observer_kms" not in rv.dtype.names or not np.isfinite(rv["rvplanet_observer_kms"]).all()):
        raise ValueError("Missing actual planet RVs")
    if not len(ids): raise ValueError("No selected exposures")
    if a.max_exposures and len(ids)>a.max_exposures:
        ids=ids[np.linspace(0,len(ids)-1,a.max_exposures,dtype=int)]
    if not 0<=a.validation_count<len(ids): p.error("Invalid validation count")
    if a.range_nm and (not np.isfinite(a.range_nm).all() or a.range_nm[0]>=a.range_nm[1]):
        p.error("Invalid wavelength interval")
    sigpath=a.sigma_file or run/f"noise_{a.order}.fits"
    exact_sigma=sigpath.is_file()
    if exact_sigma:
        sigma=np.asarray(fits.getdata(sigpath),float)
        if sigma.shape!=y.shape: raise ValueError("Sigma shape mismatch")
        invalid_sigma=~np.isfinite(sigma)|(sigma<=0)
        if invalid_sigma.any():
            print(f"WARNING: {int(invalid_sigma.sum())}/{sigma.size} pixels in saved order have nonpositive or nonfinite sigma; excluded from all fitting masks, original values preserved.",flush=True)
    elif a.sigma_file is not None:
        raise FileNotFoundError(sigpath)
    elif a.allow_approximate_sigma and manifest.get("noise_model")=="constant":
        snr=float(manifest["constant_snr"])
        if not np.isfinite(snr) or snr<=0: raise ValueError("Invalid constant SNR")
        sigma=None
        print("WARNING: exact sigma not saved; approximate constant per-exposure noise, not calibrated recovery statistics.",flush=True)
    else:
        raise FileNotFoundError(f"{sigpath}: provide exact sigma or explicitly allow approximation for constant-SNR simulations")
    selections=[]
    for i in ids:
        sel=np.ones(w.shape[1],bool) if not a.range_nm else (w[i]>=a.range_nm[0])&(w[i]<=a.range_nm[1])
        if sel.sum()<50: raise ValueError("Too few samples in selected interval")
        centers=np.log(w[i,sel])
        edges=np.r_[centers[0]-(centers[1]-centers[0])/2,
                    (centers[1:]+centers[:-1])/2,centers[-1]+(centers[-1]-centers[-2])/2]
        selections.append((i,sel,centers,edges))
    lo=min(t[3][0] for t in selections)-7/(2.35482*R)
    hi=max(t[3][-1] for t in selections)+7/(2.35482*R)
    dx=min(.1/C,1/(10*R))
    n=int(np.ceil((hi-lo)/dx))+1
    if n>300000: p.error("Crop to a smaller common interval with --range-nm")
    x=np.linspace(lo,hi,n)
    master_tau=None; names=None; reference_pwv=None
    if cfg.get_bool("tellurics",False):
        if a.grid_file is None and a.master_library is None: p.error("Specify --grid-file or --master-library")
        if "pwv_mm" not in conditions.colnames: raise ValueError("Missing simulated PWV")
        water=np.asarray(conditions["pwv_mm"],float)[ids]
        if not np.isfinite(water).all() or np.any(water<=0): raise ValueError("Invalid simulated PWV")
        if a.master_library is not None:
            from .telluric_correction.optical_depth import read_library
            from .observing.telluric_utils import air_to_vacuum_nm
            vacuum=air_to_vacuum_nm(np.exp(x))
            wave,names,depth,master_meta=read_library(a.master_library,vacuum[0],vacuum[-1])
            if master_meta.get("master_schema")!=1 or master_meta.get("medium")!="vacuum" or master_meta.get("frame")!="topocentric":
                raise ValueError("Expected vacuum topocentric master schema 1")
            reference_pwv=float(master_meta["reference_pwv_mm"])
            if not np.isfinite(reference_pwv) or reference_pwv<=0 or not np.isfinite(depth).all() or np.any(depth<0):
                raise ValueError("Invalid master optical depths or PWV")
            master_tau=np.stack([np.interp(vacuum,wave,row) for row in depth])
            water_mask=np.array([name=="H2O" or name.startswith("H2O_group") for name in names])
            if not water_mask.any(): raise ValueError("Master has no water components")
            print("Master library: fixed reference dry atmosphere; water initialized from simulated PWV. Generation provenance not established; treat as model mismatch.",flush=True)
        else:
            _,T=grid_transmission(SimpleNamespace(airmass=am[ids]),np.exp(x),pwv_mm=water,grid_file=a.grid_file)
    else:
        T=np.ones((len(ids),len(x)))
    a.output.mkdir(parents=True,exist_ok=False)
    ident=hashlib.sha256(wavepath.read_bytes()+fluxpath.read_bytes()).hexdigest()
    rows=[]
    label=a.night_label or run.name
    for j,(i,sel,centers,edges) in enumerate(selections):
        if master_tau is not None:
            tau=master_tau
            columns=np.ones(len(names)); columns[water_mask]=water[j]/reference_pwv
            free=np.flatnonzero(water_mask & (tau.max(axis=1)>1e-5)) if a.fit_telluric_scale else np.array([],int)
        else:
            tau=(-np.log(np.clip(T[j].astype(float),1e-10,1.))/am[i])[None,:]
            columns=np.ones(1)
            free=np.array([0],int) if a.fit_telluric_scale and np.max(tau)>1e-5 else np.array([],int)
        P=pixel_operator(x,edges,R,0.,sampling,centers)
        tr=P@np.exp(-am[i]*(columns@tau))
        flux=y[i,sel].copy(); good=np.isfinite(flux)
        if exact_sigma: err=sigma[i,sel].copy()
        else: err=np.full(len(flux),1.)
        good&=np.isfinite(err)&(err>0)
        train,hold=masks(good,tr,a.min_transmission,j)
        scale=np.median(flux[train])
        if not np.isfinite(scale) or scale<=0: raise ValueError("Invalid flux scale")
        if not exact_sigma: err[:]=scale/snr
        z=2*(centers-centers[0])/(centers[-1]-centers[0])-1
        design=np.polynomial.chebyshev.chebvander(z,3)
        validation=j>=len(ids)-a.validation_count
        folder=a.output/("validation" if validation else "train") if a.validation_count else a.output
        folder.mkdir(exist_ok=True)
        meta=dict(oot_verified=not a.in_transit,night=label,segment=f"order_{a.order}",
                  setting=str(manifest["instrument"]),source_id=f"{ident}:{i}",
                  sampling=sampling,wavelength_medium="air",centers=centers,
                  species=np.asarray(names if master_tau is not None else ["effective"],dtype=str))
        if a.target: meta["object"]=a.target
        if a.in_transit:
            meta.update(planet_rv=rv["rvplanet_observer_kms"][i],transit_weight=rv["transit_weight"][i],mid_jd_utc=rv["mid_jd_utc"][i])
        # Transit recovery uses only native samples in the legacy convention.
        # Avoid storing the identical fine atmospheric grid in hundreds of
        # files per order. Keep the original format for OOT stellar training.
        atmospheric_arrays=dict(x=x,tau=tau)
        if a.in_transit:
            atmospheric_arrays=dict(tau_native=np.stack([np.interp(np.exp(centers),np.exp(x),t) for t in tau]))
        np.savez_compressed(folder/f"jax_{i:04d}.npz",**atmospheric_arrays,edges=edges,y=flux,
            sigma=err,train=train,hold=hold,airmass=am[i],columns=columns,free=free,
            stellar_rv=rv["rvstar_observer_kms"][i],resolution=R,shift=0.,design=design,
            continuum=np.zeros(4),scale=scale,exposure=i,**meta)
        rows.append(dict(exposure=int(i),validation=bool(validation),rv=float(rv["rvstar_observer_kms"][i]),
                         train=int(train.sum()),hold=int(hold.sum()),
                         invalid_sigma_pixels=int((~np.isfinite(err)|(err<=0)).sum())))
    (a.output/"selection.json").write_text(json.dumps(dict(run=str(run.resolve()),order=a.order,
        sampling=sampling,wavelength_medium="air",sigma_exact=exact_sigma,in_transit=a.in_transit,grid_file=str(a.grid_file),
        master_library=str(a.master_library),telluric_backend="master_reference" if master_tau is not None else "transmission_grid",
        master_reference_pwv_mm=reference_pwv,master_reference_pressure_hpa=master_meta["profile"]["pressure_hpa"] if master_tau is not None else None,
        config_sha256=cfg_hash,source_hash=ident,exposures=rows,
        limitations="Master mode uses reference dry atmosphere and PWV-scaled water; not a verified match to generating library or pressure profile. No stellar truth used. Legacy prebroadened mode learns the already instrument-broadened stellar profile, not an intrinsic profile. Approximate sigma cannot calibrate recovery."),indent=2))
    print(json.dumps(rows,indent=2))
    return 0


if __name__=="__main__":
    raise SystemExit(main())
