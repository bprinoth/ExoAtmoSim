"""Generate controlled native-pixel datasets using saved observing geometry.

The production synthesize operator is used unchanged. No old flux is read.
Campaign uses bundled native wavelength resources and constant fractional SNR.
N3 and N5 reuse the same standard-normal draws for paired diagnostics;
independent noise seeds must be used for independent recovery validation.
"""
import argparse
import hashlib
import json
import shutil
from pathlib import Path
import numpy as np
from .config import Config
from .objects import Star
from .stellar_spectra import PhoenixSpectrumProvider
from .instruments import instrument_resource, load_instrument_orders, canonical_instrument
from .observing.conditions import read_observing_conditions
from .observing.native_orders import synthesize,vacuum
from .observing.native_atmosphere import atmosphere_factory
from .observing.native_pixel_forward import C,pixel_edges


def digest(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""): h.update(chunk)
    return h.hexdigest()


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sim",type=Path,required=True)
    p.add_argument("--master",type=Path,required=True)
    p.add_argument("--instrument",default="CRIRES_K")
    p.add_argument("--planet-file",default="HD_1397_b.fits",help="Intrinsic transmission-factor FITS filename within each source seed")
    p.add_argument("--audit-only",action="store_true",help="Check geometry, wavelength coverage and source metadata without generating flux")
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--seeds",type=int,nargs="+",default=[4,5])
    p.add_argument("--detector-medium",choices=("air","vacuum"),required=True)
    p.add_argument("--planet-medium",choices=("air","vacuum"),required=True)
    p.add_argument("--exposures",type=int,default=5,help="0 means all saved exposures")
    p.add_argument("--segments",type=int,nargs="+")
    p.add_argument("--oversampling",type=float,default=80.)
    p.add_argument("--snr",type=float,default=100.)
    p.add_argument("--independent-noise",action="store_true")
    a=p.parse_args(argv)
    from astropy.io import fits
    if a.exposures<0 or (0<a.exposures<3) or not np.isfinite([a.oversampling,a.snr]).all() or a.oversampling<2 or a.snr<=0:
        p.error("Invalid exposure count, oversampling or SNR")
    instrument=canonical_instrument(a.instrument)
    resource=instrument_resource(instrument)
    native=load_instrument_orders(instrument)
    if instrument=="CRIRES_K" and (len(native)!=21 or any(len(w)!=2048 for w in native)):
        raise ValueError("Expected corrected CRIRES+ detector resource")
    segments=list(range(len(native))) if a.segments is None else a.segments
    if len(set(segments))!=len(segments) or min(segments)<0 or max(segments)>=len(native):
        raise ValueError("Invalid segment selection")
    master_hash=digest(a.master); resource_hash=digest(resource)
    if not a.audit_only: a.output.mkdir(parents=True,exist_ok=False)
    summary=[]
    for seed in a.seeds:
        run=a.sim/f"seed_{seed:04d}"; cfg=Config.from_file(run/"config")
        manifest=json.loads((run/"run_manifest.json").read_text())
        if digest(run/"config")!=manifest["config_sha256"]: raise ValueError("Config hash mismatch")
        if canonical_instrument(cfg["instrument"])!=instrument or not cfg.get_bool("tellurics",False):
            raise ValueError("Expected matching instrument config with tellurics enabled")
        if cfg.get_bool("air",True)!=(a.planet_medium=="air"):
            raise ValueError("Planet wavelength convention disagrees with saved config")
        rvpath=run/"diagnostics"/"rv_kms.csv"
        rv=np.atleast_1d(np.genfromtxt(rvpath,delimiter=",",names=True))
        cond=read_observing_conditions(run/"observing_conditions.ecsv")
        if len(rv)!=len(cond) or not np.allclose(rv["mid_jd_utc"],cond["midpoint_jd_utc"],rtol=0,atol=1e-8):
            raise ValueError("Geometry timestamps disagree")
        weight=rv["transit_weight"]; oot=np.flatnonzero(weight==0); inside=np.flatnonzero(weight>0)
        if not len(oot) or not len(inside): raise ValueError("Need both OOT and transit")
        if a.exposures==0: ids=np.arange(len(rv))
        else:
            required=np.unique([oot[0],inside[np.argmax(weight[inside])],oot[-1]])
            ids=np.unique(np.r_[required,np.linspace(0,len(rv)-1,a.exposures,dtype=int)])
        vs=rv["rvstar_observer_kms"][ids]; vp=rv["rvplanet_observer_kms"][ids]; weights=weight[ids]
        R=cfg.get_float("resolution"); vsini=cfg.get_float("vsini",0.)
        pfpath=run/a.planet_file
        with fits.open(pfpath) as h:
            pw=np.asarray(h[1].data,float); pf=np.asarray(h[2].data,float)
            declared=h[1].header.get("WAVEMED",h[0].header.get("WAVEMED"))
            if declared and str(declared).lower()!=a.planet_medium: raise ValueError("Planet FITS medium mismatch")
        p_vac=vacuum(pw,a.planet_medium)
        # Preflight every selected segment before creating any detector products.
        for k in segments:
            e=vacuum(pixel_edges(native[k]),a.detector_medium)
            pad=9/(R*np.sqrt(8*np.log(2)))
            lo=e[0]*np.exp(-pad)/np.max(1+vp[weights>0]/C)
            hi=e[-1]*np.exp(pad)/np.min(1+vp[weights>0]/C)
            if lo<p_vac[0] or hi>p_vac[-1]:
                raise ValueError(f"Planet FITS coverage insufficient at segment {k}: need {lo:.6f}--{hi:.6f} vacuum nm, have {p_vac[0]:.6f}--{p_vac[-1]:.6f}; regenerate intrinsic model with margins")
        allvac=vacuum(np.concatenate([native[k] for k in segments]),a.detector_medium)
        if a.audit_only:
            entry=dict(seed=seed,instrument=instrument,segments=segments,exposures=len(ids),oot=int(np.sum(weights==0)),in_transit=int(np.sum(weights>0)),resolution=R,vsini_kms=vsini,planet_file=str(pfpath),planet_medium=a.planet_medium,detector_medium=a.detector_medium,detector_range_vacuum_nm=[float(allvac.min()),float(allvac.max())],planet_range_vacuum_nm=[float(p_vac.min()),float(p_vac.max())],planet_rv_range_kms=[float(vp[weights>0].min()),float(vp[weights>0].max())])
            print(json.dumps(entry),flush=True); summary.append(entry); continue
        margin=max(2.,float(allvac.max())*(np.max(np.abs(vs))+vsini+15*C/R)/C+.5)
        spec=PhoenixSpectrumProvider((allvac.min()-margin)/1000,(allvac.max()+margin)/1000,vacuum=True).get_spectrum(Star.from_config(cfg))
        sw=spec.wavelength_nm; sf=spec.flux_erg_s_cm2_nm
        norm=float(np.median(sf))
        factory=atmosphere_factory(cfg,run/"config",np.asarray(cond["airmass"])[ids],np.asarray(cond["pwv_mm"])[ids],master=a.master)
        root=a.output/f"seed_{seed:04d}"; root.mkdir()
        # Metadata common to all variants; truth remains separate from observed files.
        shutil.copy2(run/"config",root/"source_config")
        cond[ids].write(root/"observing_conditions.ecsv",format="ascii.ecsv")
        np.savetxt(root/"rv_kms.csv",np.column_stack([ids]+[rv[n][ids] for n in rv.dtype.names]),
                   delimiter=",",header="source_exposure,"+",".join(rv.dtype.names),comments="")
        truth=root/"truth"; truth.mkdir()
        np.savez_compressed(truth/"stellar_intrinsic.npz",wavelength_nm=sw,flux=sf,wavelength_medium="vacuum")
        np.savez_compressed(truth/"planet_intrinsic.npz",wavelength_nm=pw,flux=pf,wavelength_medium=a.planet_medium)
        variants=("N1_star","N2_joint_null","N3_noisy_null","N4_planet","N5_noisy_planet")
        for label in variants: (root/label).mkdir()
        for k in segments:
            kw=dict(resolution=R,vsini=vsini,detector_medium=a.detector_medium,stellar_medium="vacuum",
                planet_medium=a.planet_medium,oversampling=a.oversampling,snr=a.snr,add_noise=False,seed=seed)
            def model(w,f):
                # synthesize sees a single segment; remap its local index.
                adapter=(lambda index,e:f(k,e)) if f else None
                return next(synthesize([native[k]],sw,sf,pw,pf,vs,vp,w,telluric_factory=adapter,**kw))
            wave,_,s1,f1=model(np.zeros_like(weights),None)
            _,_,s2,f2=model(np.zeros_like(weights),factory)
            _,_,s4,f4=model(weights,factory)
            np.testing.assert_array_equal(f2[weights==0],f4[weights==0])
            z=np.random.default_rng(np.random.SeedSequence([seed,k,3])).normal(size=f2.shape)
            z5=np.random.default_rng(np.random.SeedSequence([seed,k,5])).normal(size=f4.shape) if a.independent_noise else z
            for label,f,s,draw in zip(variants,(f1,f2,f2,f4,f4),(s1,s2,s2,s4,s4),(f1,f2,f2+s2*z,f4,f4+s4*z5)):
                hdr=fits.Header(dict(WAVEMED=a.detector_medium.upper(),WAVEFRAM="TOPOCENT",INSTRUME=instrument,SEGMENT=k))
                for kind,data in (("wave",wave),("order",draw),("noise",s)):
                    if kind=="wave": hdr["BUNIT"]="nm"
                    elif "BUNIT" in hdr: del hdr["BUNIT"]
                    fits.writeto(root/label/f"{kind}_{k}.fits",data,header=hdr)
                fits.writeto(truth/f"{label}_noiseless_{k}.fits",f,header=hdr)
            entry=dict(seed=seed,segment=k,exposures=len(ids),pixels=len(native[k]),
                planet_rms_ppm=float(np.sqrt(np.mean(((f4-f2)/norm)**2))*1e6),
                min_flux=float(np.min(f4)),max_flux=float(np.max(f4)))
            summary.append(entry); print(json.dumps(entry),flush=True)
        meta=dict(backend="NATIVE_PIXEL_V1",instrument=instrument,sampling="integrated",
            wavelength_medium=a.detector_medium,internal_medium="vacuum",frame_assumed="topocentric",
            planet_medium=a.planet_medium,source_config_sha256=digest(run/"config"),
            source_rv_sha256=digest(rvpath),master_sha256=master_hash,master_path=str(a.master),
            instrument_resource_sha256=resource_hash,planet_sha256=digest(pfpath),source_seed=seed,
            source_exposures=ids.tolist(),segments=segments,forward_oversampling=a.oversampling,
            resolution=R,vsini_kms=vsini,constant_snr=a.snr,independent_noise=a.independent_noise,
            limitations="Constant fractional SNR, Gaussian LSF, fixed detector grid, inferred edges, midpoint RVs; medium/frame provisional. Campaign is not the full scheduling CLI.")
        for label in variants:
            (root/label/"run_manifest.json").write_text(json.dumps(dict(meta,variant=label,noise_drawn=label in ("N3_noisy_null","N5_noisy_planet")),indent=2))
        (root/"campaign_manifest.json").write_text(json.dumps(meta,indent=2))
    if not a.audit_only: (a.output/"summary.json").write_text(json.dumps(summary,indent=2))


if __name__=="__main__": main()
