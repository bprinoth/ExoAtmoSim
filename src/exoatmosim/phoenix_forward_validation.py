"""SIM02: original PHOENIX -> rotation -> LSF -> native detector pixels.
No planets, tellurics or random noise. Uses existing simulation geometry.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from .config import Config
from .objects import Star
from .stellar_spectra import PhoenixSpectrumProvider
from .phoenix import get_url
from .observing.native_pixel_forward import C,pixel_edges,interpolator,forward
from .observing.rotation_reference import rotated_spectrum


def stats(a,b):
    d=(np.asarray(a)-np.asarray(b))*1e6
    return dict(rms_ppm=float(np.sqrt(np.mean(d*d))),max_abs_ppm=float(np.max(np.abs(d))))


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sim",type=Path,required=True)
    p.add_argument("--seeds",type=int,nargs="+",default=[4,5])
    p.add_argument("--order",type=int,default=6)
    p.add_argument("--window-nm",type=float,nargs=2,default=[2427.,2433.5])
    p.add_argument("--exposures",type=int,default=5)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args(argv)
    if a.exposures<1 or not 0<a.window_nm[0]<a.window_nm[1]: p.error("Invalid settings")
    from astropy.io import fits
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    a.output.mkdir(parents=True,exist_ok=False)
    report=[]
    for seed in a.seeds:
        run=a.sim/f"seed_{seed:04d}"; cfg=Config.from_file(run/"config")
        manifest=json.loads((run/"run_manifest.json").read_text())
        if hashlib.sha256((run/"config").read_bytes()).hexdigest()!=manifest["config_sha256"]: raise ValueError("Config hash mismatch")
        if not cfg.get_bool("air",True): raise ValueError("Expected air grid")
        R=cfg.get_float("resolution"); vsini=cfg.get_float("vsini",0.)
        rv=np.atleast_1d(np.genfromtxt(run/"diagnostics"/"rv_kms.csv",delimiter=",",names=True))
        native=np.asarray(fits.getdata(run/f"wave_{a.order}.fits"),float)
        if native.ndim==1: native=np.broadcast_to(native,(len(rv),len(native)))
        if native.shape[0]!=len(rv): raise ValueError("Exposure mismatch")
        vel=rv["rvstar_observer_kms"]
        if not np.isfinite(vel).all(): raise ValueError("Invalid RV")
        ids=np.unique(np.linspace(0,len(rv)-1,a.exposures,dtype=int))
        # Crop source only after allowing RV, rotation, LSF and spline padding.
        margin=max(1.,a.window_nm[1]*(np.max(np.abs(vel))+vsini+15*C/R)/C+.2)
        provider=PhoenixSpectrumProvider((a.window_nm[0]-margin)/1000,(a.window_nm[1]+margin)/1000,vacuum=False)
        star=Star.from_config(cfg); spec=provider.get_spectrum(star)
        w=spec.wavelength_nm; raw=spec.flux_erg_s_cm2_nm
        norm=float(np.median(raw)); f=raw/norm
        if not np.isfinite(norm) or norm<=0: raise ValueError("Invalid normalization")
        base=interpolator(w,f); shape=interpolator(w,f,"pchip")
        rot={n:rotated_spectrum(base,vsini,n=n) for n in (16,32,64,128,256)}
        rot_pchip=rotated_spectrum(shape,vsini,n=256)
        x=np.linspace(np.log(a.window_nm[0]),np.log(a.window_nm[1]),int(np.ceil(np.log(a.window_nm[1]/a.window_nm[0])*R*80))+1)
        refrot=rot[256](x)
        rotation=[dict(nodes=n,**stats(rot[n](x),refrot)) for n in (16,32,64,128)]
        dst=a.output/f"seed_{seed:04d}"; dst.mkdir()
        np.savez_compressed(dst/"stellar_original.npz",wavelength_nm=w,flux=raw,wavelength_medium="air")
        np.savez_compressed(dst/"stellar_rotated.npz",wavelength_nm=np.exp(x),flux=refrot*norm,wavelength_medium="air",vsini_kms=vsini)
        spectra=[]; grid=[]; all_edges=[]; results={os:[] for os in (20,40,80,160)}
        interp=[]; rot_detector=[]
        for i in ids:
            full_edges=pixel_edges(native[i])
            ix=np.flatnonzero((native[i]>=a.window_nm[0])&(native[i]<=a.window_nm[1]))
            if len(ix)<8 or np.any(np.diff(ix)!=1): raise ValueError("Window must cover contiguous native samples")
            edges=full_edges[ix[0]:ix[-1]+2]
            kwargs=dict(rv_star=float(vel[i]),resolution=R)
            ref=forward(edges,rot[256],oversampling=160,**kwargs)
            spectra.append(ref*norm); grid.append(native[i,ix]); all_edges.append(edges)
            for os in results: results[os].append(forward(edges,rot[256],oversampling=os,**kwargs))
            interp.append(stats(forward(edges,rot_pchip,oversampling=160,**kwargs),ref))
            rot_detector.append(stats(forward(edges,rot[64],oversampling=160,**kwargs),ref))
        # Native arrays may have different sample counts, save per exposure.
        for j,i in enumerate(ids):
            np.savez_compressed(dst/f"detector_{i:04d}.npz",wavelength_nm=grid[j],edges_nm=all_edges[j],
                noiseless_flux=spectra[j],rv_star_kms=vel[i],mid_jd_utc=rv["mid_jd_utc"][i],
                **{f"flux_os{os}":results[os][j]*norm for os in results})
        convergence=[dict(oversampling=os,**stats(np.concatenate(results[os]),np.concatenate(results[160]))) for os in (20,40,80)]
        dv=C*np.diff(np.log(w))
        entry=dict(seed=seed,phoenix_url=get_url(star.teff_k,star.logg_cgs),resolution=R,vsini_kms=vsini,
            source_grid=dict(n=len(w),dv_min=float(dv.min()),dv_median=float(np.median(dv)),dv_max=float(dv.max())),
            exposure_ids=ids.tolist(),stellar_rvs_kms=vel[ids].tolist(),rotation=rotation,
            detector_convergence=convergence,cubic_vs_pchip=interp,rotation64_vs256_detector=rot_detector)
        report.append(entry)
        fig,ax=plt.subplots(3,1,figsize=(12,9),layout="constrained")
        ax[0].plot(w,f,color=".65",label="Original PHOENIX")
        ax[0].plot(np.exp(x),refrot,label="Rotation only")
        ax[0].set(xlim=a.window_nm,ylabel="Normalized flux"); ax[0].legend()
        ax[1].plot(grid[0],spectra[0]/norm,".",ms=3,label="Native detector, 160x")
        ax[1].set(ylabel="Normalized flux"); ax[1].legend()
        for os in (20,40,80):
            ax[2].plot(grid[0],(results[os][0]-results[160][0])*1e6,label=f"{os}x")
        ax[2].set(xlabel="Air wavelength (nm)",ylabel="Residual (ppm)"); ax[2].legend()
        fig.savefig(dst/"stellar_chain.png",dpi=160); plt.close(fig)
        print(json.dumps(entry,indent=2),flush=True)
    (a.output/"summary.json").write_text(json.dumps(dict(records=report,window_nm=a.window_nm,
        limitations="Source-grid interpolation not exact physical truth; cubic/PCHIP sensitivity only. Rotation 256 nodes and LSF 160x numerical references. Inferred pixel edges, midpoint RV, zero limb darkening. No planet, telluric, noise or stellar reconstruction."),indent=2))


if __name__=="__main__": main()
