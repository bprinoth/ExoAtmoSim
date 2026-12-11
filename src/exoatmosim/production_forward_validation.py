"""SIM04: shared production synthesis smoke test using existing observing geometry.

No regeneration of schedules or planetary models. Read original planet FITS,
PHOENIX and master telluric library; never read observed flux or old simulated
flux. Compare cached production synthesis to direct reference on native pixels.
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
from .observing.native_orders import synthesize,vacuum
from .observing.native_pixel_forward import C,forward,pixel_edges,interpolator
from .observing.rotation_reference import rotated_spectrum
from .observing.native_atmosphere import atmosphere_factory


def stats(a,b,norm):
    e=(np.asarray(a)-np.asarray(b))/norm*1e6
    return dict(rms_ppm=float(np.sqrt(np.mean(e**2))),max_abs_ppm=float(np.max(np.abs(e))))


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sim",type=Path,required=True)
    p.add_argument("--master",type=Path,required=True)
    p.add_argument("--planet-file-name",default="HD_1397_b.fits")
    p.add_argument("--detector-medium",choices=("air","vacuum"),required=True)
    p.add_argument("--planet-medium",choices=("air","vacuum"),required=True)
    p.add_argument("--seeds",type=int,nargs="+",default=[4,5])
    p.add_argument("--segment",type=int,default=18)
    p.add_argument("--window-nm",type=float,nargs=2,default=[2427,2433.5])
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args(argv)
    from astropy.io import fits
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    resource=instrument_resource("CRIRES_K")
    native=np.load(resource,allow_pickle=False)
    if native.shape!=(21,2048): raise ValueError("Expected 21 native detector segments")
    if not 0<=a.segment<len(native): raise ValueError("Invalid segment")
    full=native[a.segment]
    vfull=vacuum(full,a.detector_medium)
    ix=np.flatnonzero((vfull>=a.window_nm[0])&(vfull<=a.window_nm[1]))
    if len(ix)<8 or np.any(np.diff(ix)!=1): raise ValueError("Invalid native window")
    # Include adjoining centers so the cropped edge convention can be checked.
    native=full[ix]
    edges=vacuum(pixel_edges(native),a.detector_medium)
    a.output.mkdir(parents=True,exist_ok=False)
    records=[]
    for seed in a.seeds:
        run=a.sim/f"seed_{seed:04d}"; cfg=Config.from_file(run/"config")
        manifest=json.loads((run/"run_manifest.json").read_text())
        if hashlib.sha256((run/"config").read_bytes()).hexdigest()!=manifest["config_sha256"]: raise ValueError("Config hash mismatch")
        if not cfg.get_bool("tellurics",False): raise ValueError("Expected tellurics enabled")
        if cfg.get_bool("air",True)!=(a.planet_medium=="air"):
            raise ValueError("Planet medium contradicts saved configuration; verify FITS provenance")
        rv=np.atleast_1d(np.genfromtxt(run/"diagnostics"/"rv_kms.csv",delimiter=",",names=True))
        cond=read_observing_conditions(run/"observing_conditions.ecsv")
        if len(rv)!=len(cond) or not np.allclose(rv["mid_jd_utc"],cond["midpoint_jd_utc"],rtol=0,atol=1e-8): raise ValueError("Timestamp mismatch")
        weight=rv["transit_weight"]; oot=np.flatnonzero(weight==0); inside=np.flatnonzero(weight>0)
        if not len(oot) or not len(inside): raise ValueError("Need OOT and transit")
        ids=np.unique([oot[0],inside[0],inside[np.argmax(weight[inside])],inside[-1],oot[-1]])
        vs=rv["rvstar_observer_kms"][ids]; vp=rv["rvplanet_observer_kms"][ids]; weights=weight[ids]
        R=cfg.get_float("resolution"); vsini=cfg.get_float("vsini",0.)
        margin=max(1.,edges[-1]*(np.max(np.abs(vs))+vsini+15*C/R)/C+.2)
        spec=PhoenixSpectrumProvider((edges[0]-margin)/1000,(edges[-1]+margin)/1000,vacuum=True).get_spectrum(Star.from_config(cfg))
        sw=spec.wavelength_nm; sf=spec.flux_erg_s_cm2_nm; norm=float(np.median(sf))
        planet_file=run/a.planet_file_name
        with fits.open(planet_file) as h:
            pw=np.asarray(h[1].data,float); pf=np.asarray(h[2].data,float)
            declared=h[1].header.get("WAVEMED",h[0].header.get("WAVEMED"))
            if declared and str(declared).lower()!=a.planet_medium: raise ValueError("Planet FITS medium mismatch")
        factory=atmosphere_factory(cfg,run/"config",np.asarray(cond["airmass"])[ids],np.asarray(cond["pwv_mm"])[ids],master=a.master)
        kw=dict(resolution=R,vsini=vsini,detector_medium=a.detector_medium,stellar_medium="vacuum",
            planet_medium=a.planet_medium,telluric_factory=factory,snr=100.,seed=seed,add_noise=False)
        def run_model(weights,os):
            return next(synthesize([native],sw,sf,pw,pf,vs,vp,weights,oversampling=os,**kw))
        wave,draw,sigma,model=run_model(weights,80)
        _,_,_,null=run_model(np.zeros_like(weights),80)
        _,_,_,fine=run_model(weights,160)
        star=rotated_spectrum(interpolator(sw,sf/norm),vsini,n=128)
        planet=interpolator(vacuum(pw,a.planet_medium),pf)
        tau=factory(0,edges)
        direct=np.stack([forward(edges,star,tau(i),planet,rv_star=vs[i],rv_planet=vp[i],
            weight=weights[i],resolution=R,oversampling=160)*norm for i in range(len(ids))])
        np.testing.assert_array_equal(draw,model)
        np.testing.assert_array_equal(wave[0],native)
        np.testing.assert_array_equal(model[weights==0],null[weights==0])
        entry=dict(seed=seed,exposure_ids=ids.tolist(),weights=weights.tolist(),pixels=len(native),
            planet_sha256=hashlib.sha256(planet_file.read_bytes()).hexdigest(),
            production80_vs160=stats(model,fine,norm),cached160_vs_direct160=stats(fine,direct,norm),
            production80_vs_direct160=stats(model,direct,norm),
            planet_signal=stats(model,null,norm))
        records.append(entry); print(json.dumps(entry),flush=True)
        dst=a.output/f"seed_{seed:04d}"; dst.mkdir()
        np.savez_compressed(dst/"detector.npz",wavelength_nm=wave,normalization=norm,
            exposure_ids=ids,weights=weights,rv_star=vs,rv_planet=vp,
            model=model,null=null,reference=direct,model160=fine,sigma=sigma)
        j=int(np.argmax(weights))
        fig,ax=plt.subplots(3,1,figsize=(11,8),layout="constrained",sharex=True)
        ax[0].plot(vfull[ix],model[j]/norm,label="Combined model")
        ax[0].plot(vfull[ix],null[j]/norm,ls="--",label="Planet-free")
        ax[0].set_ylabel("Normalized flux"); ax[0].legend()
        ax[1].plot(vfull[ix],(null[j]-model[j])/norm*1e6)
        ax[1].set_ylabel("Planet contribution (ppm)")
        ax[2].plot(vfull[ix],(model[j]-direct[j])/norm*1e6,label="80x production - direct 160x")
        ax[2].plot(vfull[ix],(fine[j]-direct[j])/norm*1e6,label="160x cache - direct")
        ax[2].legend(); ax[2].set(xlabel="Vacuum wavelength (nm)",ylabel="Residual (ppm)")
        fig.savefig(dst/"production_chain.png",dpi=160); plt.close(fig)
    (a.output/"summary.json").write_text(json.dumps(dict(records=records,
        resource_sha256=hashlib.sha256(resource.read_bytes()).hexdigest(),
        detector_medium_assumed=a.detector_medium,planet_medium_assumed=a.planet_medium,
        limitations="Shared synthesis smoke test, not full production CLI. Fixed detector grid, inferred crop edge boundaries, Gaussian LSF, reference atmosphere, midpoint velocities. Same intrinsic inputs in direct and cached calculations; no independent physical truth. No random noise."),indent=2))


if __name__=="__main__": main()
