"""SIM03: star and reference-profile tellurics on actual detector coordinates.

Wavelength medium must be explicitly supplied; internal model is vacuum.
No observed flux, planetary spectrum, or random noise is read.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from .config import Config
from .objects import Star
from .stellar_spectra import PhoenixSpectrumProvider
from .instruments import instrument_resource
from .observing.conditions import read_observing_conditions
from .observing.native_pixel_forward import C,forward,pixel_edges,interpolator
from .observing.rotation_reference import rotated_spectrum
from .observing.native_telluric import load_master,optical_depth_callable
from .observing.telluric_utils import air_to_vacuum_nm


def stats(a,b):
    e=(np.asarray(a)-np.asarray(b))*1e6
    return dict(rms_ppm=float(np.sqrt(np.mean(e**2))),max_abs_ppm=float(np.max(np.abs(e))))


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sim",type=Path,required=True)
    p.add_argument("--master",type=Path,required=True)
    p.add_argument("--detector-medium",choices=("air","vacuum"),required=True)
    p.add_argument("--seeds",type=int,nargs="+",default=[4,5])
    p.add_argument("--segment",type=int,default=18)
    p.add_argument("--window-nm",type=float,nargs=2,default=[2427,2433.5],help="Vacuum nm")
    p.add_argument("--exposures",type=int,default=3)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args(argv)
    if a.exposures<1 or not 0<a.window_nm[0]<a.window_nm[1]: p.error("Invalid settings")
    resource=instrument_resource("CRIRES_K")
    native=np.load(resource,allow_pickle=False)
    if native.shape!=(21,2048) or not np.isfinite(native).all() or np.any(native<=0) or np.any(np.diff(native,axis=1)<=0):
        raise ValueError("Expected corrected 21 x 2048 CRIRES+ resource")
    if not 0<=a.segment<len(native): p.error("Invalid segment")
    original=native[a.segment]
    original_edges=pixel_edges(original)
    vac=air_to_vacuum_nm(original) if a.detector_medium=="air" else original
    edges=air_to_vacuum_nm(original_edges) if a.detector_medium=="air" else original_edges
    ix=np.flatnonzero((vac>=a.window_nm[0])&(vac<=a.window_nm[1]))
    if len(ix)<8 or np.any(np.diff(ix)!=1): raise ValueError("Window must cover contiguous native pixels")
    edges=edges[ix[0]:ix[-1]+2]; wave=vac[ix]
    # Pad the library beyond the Gaussian convolution extent.
    w,dry,wet,ref,names,meta=load_master(a.master,edges[0]-.5,edges[-1]+.5)
    a.output.mkdir(parents=True,exist_ok=False)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    records=[]
    for seed in a.seeds:
        run=a.sim/f"seed_{seed:04d}"; cfg=Config.from_file(run/"config")
        manifest=json.loads((run/"run_manifest.json").read_text())
        if hashlib.sha256((run/"config").read_bytes()).hexdigest()!=manifest["config_sha256"]: raise ValueError("Config hash mismatch")
        R=cfg.get_float("resolution"); vsini=cfg.get_float("vsini",0.)
        rv=np.atleast_1d(np.genfromtxt(run/"diagnostics"/"rv_kms.csv",delimiter=",",names=True))
        conditions=read_observing_conditions(run/"observing_conditions.ecsv")
        vel=rv["rvstar_observer_kms"]; am=np.asarray(conditions["airmass"],float); pwv=np.asarray(conditions["pwv_mm"],float)
        if len(rv)!=len(am) or not np.allclose(rv["mid_jd_utc"],conditions["midpoint_jd_utc"],rtol=0,atol=1e-8): raise ValueError("Exposure timestamps mismatch")
        if not np.isfinite(np.r_[vel,am,pwv]).all() or np.any(am<1) or np.any(pwv<=0): raise ValueError("Invalid observing conditions")
        margin=max(1.,edges[-1]*(np.max(np.abs(vel))+vsini+15*C/R)/C+.2)
        provider=PhoenixSpectrumProvider((edges[0]-margin)/1000,(edges[-1]+margin)/1000,vacuum=True)
        spec=provider.get_spectrum(Star.from_config(cfg))
        norm=float(np.median(spec.flux_erg_s_cm2_nm))
        if not np.isfinite(norm) or norm<=0: raise ValueError("Invalid normalization")
        star=rotated_spectrum(interpolator(spec.wavelength_nm,spec.flux_erg_s_cm2_nm/norm),vsini,n=128)
        ids=np.unique(np.linspace(0,len(rv)-1,a.exposures,dtype=int))
        dst=a.output/f"seed_{seed:04d}"; dst.mkdir()
        fig,ax=plt.subplots(3,1,figsize=(12,9),layout="constrained")
        for j,i in enumerate(ids):
            tau=optical_depth_callable(w,dry,wet,am[i],pwv[i],ref)
            linear=optical_depth_callable(w,dry,wet,am[i],pwv[i],ref,"linear")
            kw=dict(rv_star=float(vel[i]),resolution=R)
            y={os:forward(edges,star,tau,oversampling=os,**kw) for os in (20,40,80,160,320)}
            truth=y[320]
            lin=forward(edges,star,linear,oversampling=320,**kw)
            s=forward(edges,star,oversampling=320,**kw)
            t=forward(edges,lambda x:np.ones_like(x),tau,oversampling=320,resolution=R)
            separate=s*t
            entry=dict(seed=seed,exposure=int(i),rv_star_kms=float(vel[i]),airmass=float(am[i]),pwv_mm=float(pwv[i]),
                convergence=[dict(oversampling=os,**stats(y[os],truth)) for os in (20,40,80,160)],
                linear_vs_pchip=stats(lin,truth),separate_vs_combined=stats(separate,truth))
            records.append(entry)
            np.savez_compressed(dst/f"detector_{i:04d}.npz",wavelength_nm=wave,edges_nm=edges,
                original_wavelength_nm=original[ix],pixel_index=ix,normalization=norm,
                noiseless_flux=truth,stellar_only=s,telluric_only=t,separate_product=separate,
                linear_tau_flux=lin,**{f"flux_os{os}":v for os,v in y.items()})
            if j==0:
                ax[0].plot(wave,s,label="Star only"); ax[0].plot(wave,t,label="Telluric only"); ax[0].plot(wave,truth,label="Combined")
                ax[1].plot(wave,(separate-truth)*1e6,label="Separate product minus combined")
                for os in (20,40,80,160): ax[2].plot(wave,(y[os]-truth)*1e6,label=f"{os}x")
                ax[2].plot(wave,(lin-truth)*1e6,ls="--",label="Linear vs PCHIP tau")
            print(json.dumps(entry),flush=True)
        for k,b in enumerate(ax):
            b.legend(); b.set(xlabel="Vacuum wavelength (nm)",ylabel="Normalized flux" if k==0 else "Difference (ppm)")
        fig.savefig(dst/"telluric_chain.png",dpi=160); plt.close(fig)
    report=dict(records=records,segment=a.segment,pixels=len(ix),detector_medium_assumed=a.detector_medium,
        internal_medium="vacuum",frame_assumed="topocentric",resource_sha256=hashlib.sha256(resource.read_bytes()).hexdigest(),
        master=str(a.master),master_species=names,reference_pwv_mm=ref,reference_profile=meta.get("profile"),
        master_dv_kms=float(np.median(np.diff(np.log(w)))*C),
        detector_dv_kms=float(np.median(np.diff(np.log(wave)))*C),
        limitations="Reference dry columns and pressure fixed, water scaled by PWV, midpoint RV, fixed detector grid, inferred edges, Gaussian LSF. Medium and topocentric frame assumed from supplied archive metadata, not independently calibrated. 320x is numerical reference, not physical truth. No planet or noise.")
    (a.output/"summary.json").write_text(json.dumps(report,indent=2))


if __name__=="__main__": main()
