"""Export uncorrected real CRIRES+ OOT segments for empirical stellar training.

Uses local native FITS reader, orbital geometry and physical RADIS/HITRAN
optical-depth library (see telluric_correction/). No theoretical stellar
spectrum, planetary model, corrected flux, or previous fit is needed.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from .empirical_stellar import C,pixel_operator


def oot_selection(cfg, records, guard_minutes=10.):
    from .cc import true_anomaly
    if cfg.get("Tc_scale","").upper()!="BJD_TDB":
        raise ValueError("Verify the ephemeris and set Tc_scale BJD_TDB")
    tc,P,e,omega,inc,a,rp,K,vsys=[cfg.get_float(k) for k in
        ("Tc","P","ecc","omega","inclination","aRstar","RpRstar","K","vsys")]
    if not np.isfinite([tc,P,e,omega,inc,a,rp,K,vsys,guard_minutes]).all() or not (
        tc>2400000 and P>0 and 0<=e<1 and 0<inc<180 and a>0 and 0<rp<1 and K>=0 and guard_minutes>=0):
        raise ValueError("Invalid ephemeris or OOT guard")
    t=np.array([r["bjd_tdb"] for r in records])
    duration=np.array([r["exposure_s"] for r in records])
    berv=np.array([r["berv_kms"] for r in records])
    w,i=np.deg2rad([omega,inc])
    f=true_anomaly(t,tc,P,e,w)
    rv=vsys+K*(np.cos(f+w)+e*np.cos(w))-berv
    # Deliberately exclude exposures close to predicted contacts, including
    # endpoints and an explicit time guard. Ephemeris error must be checked.
    safe=np.ones(len(t),bool)
    for q in np.linspace(-1,1,65):
        f=true_anomaly(t+q*(duration/2+guard_minutes*60)/86400,tc,P,e,w)
        r=a*(1-e*e)/(1+e*np.cos(f))
        x=r*np.cos(f+w); y=r*np.sin(f+w)*np.cos(i); z=r*np.sin(f+w)*np.sin(i)
        safe&=~((z>0)&(np.hypot(x,y)<=1+rp))
    return safe,rv


def native_arrays(order):
    ix=np.flatnonzero(np.isfinite(order.wavelength_nm)&(order.wavelength_nm>0))
    if len(ix)<3:
        raise ValueError("Insufficient finite native wavelengths")
    if order.wavelength_nm[ix[0]]>order.wavelength_nm[ix[-1]]:
        ix=ix[::-1]
    x=np.log(order.wavelength_nm[ix])
    if np.any(np.diff(x)<=0): raise ValueError("Nonmonotonic native wavelengths")
    edges=np.r_[x[0]-(x[1]-x[0])/2,(x[1:]+x[:-1])/2,x[-1]+(x[-1]-x[-2])/2]
    good=order.valid[ix].copy()
    # Do not let missing wavelength centers create spuriously wide pixels.
    gaps=np.flatnonzero((np.abs(np.diff(ix))!=1)|(np.diff(x)>3*np.median(np.diff(x))))
    good[gaps]=False; good[gaps+1]=False
    return edges,order.flux[ix].copy(),order.sigma[ix].copy(),good,ix


def masks(good,transmission,min_transmission,phase):
    good=good&np.isfinite(transmission)&(transmission>=min_transmission)
    hold=good&(((np.arange(len(good))//16+phase)%5)==0)
    train=good&~hold
    if train.sum()<30 or hold.sum()<10:
        raise ValueError("Insufficient usable pixels after masking")
    return train,hold


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("config",type=Path)
    p.add_argument("--night",required=True)
    p.add_argument("--raw-dir",required=True,type=Path)
    p.add_argument("--segment",required=True)
    p.add_argument("--library",required=True,type=Path)
    p.add_argument("--profile",type=Path,help="Explicit profile JSON; otherwise read nightly manifest")
    p.add_argument("--manifest",type=Path)
    p.add_argument("--fits-target",help="Exact FITS OBJECT; mandatory without manifest")
    p.add_argument("--pattern",default="*.fits")
    p.add_argument("--pressure-tolerance-hpa",type=float)
    p.add_argument("--exposures",nargs="+",type=int)
    p.add_argument("--max-exposures",type=int,default=6,help="Evenly spaced OOT subset, 0=all")
    p.add_argument("--guard-minutes",type=float,default=10.)
    p.add_argument("--validation-count",type=int,default=0,help="Last N selected exposures withheld from stellar training; output train/ and validation/")
    p.add_argument("--resolution",type=float,default=100000.)
    p.add_argument("--min-transmission",type=float,default=.4)
    p.add_argument("--output",required=True,type=Path)
    a=p.parse_args(argv)
    if a.output.exists(): p.error("Output already exists")
    if not (50000<=a.resolution<=150000 and 0<=a.min_transmission<1 and a.max_exposures>=0):
        p.error("Invalid R/mask/exposure settings")
    from datetime import date
    if date.fromisoformat(a.night).isoformat()!=a.night: p.error("Invalid night")
    from .config import Config
    from .telluric_correction.night import metadata
    from .telluric_correction.io import read_orders
    from .telluric_correction.full_exposure import key
    from .telluric_correction.master import read_for_profile
    cfg=Config.from_file(a.config)
    mp=a.manifest or a.config.parent/"observations"/a.night/"manifest.json"
    manifest=json.loads(mp.read_text()) if mp.is_file() else None
    if manifest is None and (a.profile is None or a.fits_target is None):
        p.error("Without a night manifest, provide --profile and --fits-target")
    profile=json.loads(a.profile.read_text()) if a.profile else manifest["profile"]
    tol=a.pressure_tolerance_hpa
    if tol is None:
        tol=(manifest or {}).get("master_library",{}).get("pressure_tolerance_hpa",0.)
    if not np.isfinite(tol) or tol<0: p.error("Invalid pressure tolerance")
    if manifest:
        records=manifest["exposures"]
        paths=[a.raw_dir/r["filename"] for r in records]
        if any(Path(r["filename"]).name!=r["filename"] for r in records):
            raise ValueError("Manifest contains nonlocal filenames")
    else:
        pairs=[]
        for path in sorted(a.raw_dir.glob(a.pattern)):
            m=metadata(path)
            if m["object"]==a.fits_target: pairs.append((path,m))
        pairs.sort(key=lambda t:t[1]["bjd_tdb"])
        paths=[v[0] for v in pairs]; records=[v[1] for v in pairs]
    if not records: raise ValueError("No matching observations")
    if len({r["filename"] for r in records})!=len(records):
        raise ValueError("Duplicate manifest files")
    if np.any(np.diff([r["bjd_tdb"] for r in records])<=0):
        raise ValueError("Manifest must be chronological")
    safe,rv=oot_selection(cfg,records,a.guard_minutes)
    oot=np.flatnonzero(safe)
    ids=a.exposures if a.exposures is not None else oot.tolist()
    if a.exposures is None and a.max_exposures and len(ids)>a.max_exposures:
        ids=oot[np.linspace(0,len(oot)-1,a.max_exposures,dtype=int)].tolist()
    if not ids or len(set(ids))!=len(ids) or any(i not in oot for i in ids):
        raise ValueError("Select distinct fully OOT exposures: "+str(oot.tolist()))
    ids=sorted(ids)
    if not 0<=a.validation_count<len(ids): p.error("Invalid validation count")
    prepared=[]; settings=set(); objects=set()
    for i in ids:
        path=paths[i]; m=metadata(path)
        if a.fits_target and m["object"]!=a.fits_target:
            raise ValueError("Raw FITS target mismatch")
        for field,tolerance in (("mjd_utc",1e-8),("bjd_tdb",1e-8),("berv_kms",1e-5),("exposure_s",1e-4),("airmass",1e-5)):
            if not np.isclose(m[field],records[i][field],rtol=0,atol=tolerance):
                raise ValueError("Raw FITS metadata mismatch: "+str(path))
        settings.add(m["setting"]); objects.add(m["object"])
        matches=[o for o in read_orders(path) if key(o)==a.segment]
        if len(matches)!=1: raise ValueError(f"{path}: missing/duplicate segment")
        prepared.append((i,path,m,native_arrays(matches[0])))
    if len(settings)!=1 or len(objects)!=1: raise ValueError("Mixed target or wavelength setting")
    lo=min(np.exp(v[3][0][0]) for v in prepared)-.35
    hi=max(np.exp(v[3][0][-1]) for v in prepared)+.35
    wave,names,tau,_=read_for_profile(a.library,lo,hi,profile,tol)
    x=np.log(wave); columns=np.ones(len(names))
    free=np.array([j for j,n in enumerate(names) if n.startswith("H2O") and np.max(tau[j])>.001],int)
    a.output.mkdir(parents=True,exist_ok=False)
    rows=[]
    for j,(i,path,m,arrays) in enumerate(prepared):
        edges,y,sigma,good,ix=arrays
        P=pixel_operator(x,edges,a.resolution,0.)
        tr=P@np.exp(-m["airmass"]*(columns@tau))
        train,hold=masks(good,tr,a.min_transmission,j)
        scale=np.median(y[train])
        if not np.isfinite(scale) or scale<=0: raise ValueError("Invalid raw flux scale")
        z=2*((edges[1:]+edges[:-1])/2-edges[0])/(edges[-1]-edges[0])-1
        design=np.polynomial.chebyshev.chebvander(z,3)
        validation=j>=len(prepared)-a.validation_count
        folder=a.output/("validation" if validation else "train") if a.validation_count else a.output
        folder.mkdir(exist_ok=True)
        raw_sha=hashlib.sha256(path.read_bytes()).hexdigest()
        np.savez_compressed(folder/f"jax_{i:04d}.npz",x=x,tau=tau,edges=edges,
            y=y,sigma=sigma,train=train,hold=hold,airmass=m["airmass"],columns=columns,
            free=free,stellar_rv=rv[i],resolution=a.resolution,shift=0.,design=design,
            continuum=np.zeros(4),scale=scale,exposure=i,night=a.night,segment=a.segment,
            oot_verified=True,native_indices=ix,species=np.asarray(names,dtype=str),
            source_id=f"{raw_sha}:{a.segment}",object=m["object"],setting=m["setting"],
            wavelength_medium="vacuum",sampling="integrated")
        rows.append(dict(exposure=i,filename=path.name,raw_sha256=raw_sha,validation=validation,
            rv=float(rv[i]),airmass=m["airmass"],train=int(train.sum()),hold=int(hold.sum())))
        print(rows[-1],flush=True)
    (a.output/"selection.json").write_text(json.dumps(dict(night=a.night,segment=a.segment,
        object=next(iter(objects)),setting=next(iter(settings)),profile=profile,library=str(a.library),
        pressure_tolerance_hpa=tol,config_sha256=hashlib.sha256(a.config.read_bytes()).hexdigest(),
        guard_minutes=a.guard_minutes,eligible_oot=oot.tolist(),exposures=rows,
        resolution=a.resolution,min_transmission=a.min_transmission,
        limitations="Nominal fixed R and zero wavelength shift; nightly profile, unity initial columns; OOT based on configured geometry; no previous telluric-corrected flux or stellar model."),indent=2))
    return 0


if __name__=="__main__":
    raise SystemExit(main())
