"""Export original VIPER extracted spectra without telluric correction.

Read-only source; no atmospheric library, normalization, interpolation, or
transmission mask. Explicit wavelength convention required. Invalid wavelength
padding at detector ends is recorded; internal invalid coordinates fail closed.
"""
import argparse,datetime,json,tempfile,os,hashlib
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.table import Table
from .telluric_correction.io import read_orders
from .telluric_correction.night import metadata
from .telluric_correction.conditions import exposure_conditions
def sha(p):
    with p.open("rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()

def normalized(s):
    return "".join(c.lower() for c in s if c.isalnum())

def prepare_order(o):
    w,y,s=map(lambda a:np.asarray(a,float),(o.wavelength_nm,o.flux,o.sigma))
    if w.ndim!=1 or y.shape!=w.shape or s.shape!=w.shape:
        raise ValueError("Expected one-dimensional matched VIPER columns")
    valid=np.isfinite(w)&(w>0)
    idx=np.flatnonzero(valid)
    if len(idx)<2 or not valid[idx[0]:idx[-1]+1].all():
        raise ValueError("Internal invalid wavelength or insufficient coordinates; no interpolation allowed")
    l,r=int(idx[0]),int(idx[-1]+1)
    w,y,s=w[l:r],y[l:r],s[l:r]
    reverse=bool(np.all(np.diff(w)<0))
    if reverse: w,y,s=w[::-1],y[::-1],s[::-1]
    if np.any(np.diff(w)<=0): raise ValueError("Nonmonotonic wavelength solution")
    if np.any(np.isfinite(s)&(s<0)): raise ValueError("Negative input uncertainty")
    return w,y,s,dict(original_pixels=len(valid),first_original_pixel=l,last_original_pixel_exclusive=r,reversed=reverse,
        valid_flux_sigma=int(np.sum(np.isfinite(y)&np.isfinite(s)&(s>0))))

def main(argv=None):
    import sys
    dispatch=argparse.ArgumentParser(add_help=False)
    dispatch.add_argument('--format',choices=['viper','excalibuhr'],default='viper')
    fmt,argv=dispatch.parse_known_args(sys.argv[1:] if argv is None else argv)
    if fmt.format=='excalibuhr':
        from .observational_ingest_excalibuhr import main as exc_main
        return exc_main(argv)
    p=argparse.ArgumentParser(description=__doc__,epilog='Use --format excalibuhr --help for Excalibuhr input.')
    p.add_argument("--planet",required=True); p.add_argument("--date",required=True)
    p.add_argument("--input",type=Path,required=True); p.add_argument("--data-dir",type=Path,default=Path(os.environ.get("EXOATMOSIM_DATA_ROOT","data")))
    p.add_argument("--pattern",default="VIPER_Extr1D_PRIMARY__STARE_*.fits")
    p.add_argument("--fits-target"); p.add_argument("--wavelength-medium",choices=["air","vacuum"],help="Declare verified input medium; otherwise leave unconfirmed")
    p.add_argument("--wavelength-frame",choices=["topocentric"],help="Declare verified input frame; otherwise leave unconfirmed")
    p.add_argument("--expected-segments",type=int,default=21)
    p.add_argument("--dry-run",action="store_true")
    a=p.parse_args(argv)
    if datetime.date.fromisoformat(a.date).isoformat()!=a.date: raise ValueError("Expected YYYY-MM-DD")
    target="_".join(a.planet.split())
    if not target or target in (".","..") or "/" in target or chr(92) in target: raise ValueError("Invalid target")
    dest=(a.data_dir/target/"observations_uncorrected"/a.date).resolve()
    src=a.input.resolve()
    if dest==src or dest in src.parents or src in dest.parents: raise ValueError("Separate input and output required")
    files=sorted(src.glob(a.pattern))
    if not files: raise FileNotFoundError(f"No {a.pattern} in {src}")
    if dest.exists() and not a.dry_run: raise FileExistsError(f"Preserve existing destination: {dest}")
    allowed={normalized(a.planet)}
    host=a.planet.rsplit(" ",1)
    if len(host)==2 and len(host[1])==1 and host[1].lower() in "bcdefghijklmnopqrstuvwxyz": allowed.add(normalized(host[0]))
    if a.fits_target: allowed={normalized(a.fits_target)}
    pairs=[]
    for f in files:
        h=fits.getheader(f)
        flag=h.get("TELLCORR",False)
        if str(flag).strip().lower() not in ("false","f","0","no","none",""):
            raise ValueError(f"Input marked telluric corrected: {f.name}")
        if any("exoatmosim: native-grid telluric correction" in str(v).lower() for v in h.get("HISTORY",[])):
            raise ValueError(f"Input history indicates telluric correction: {f.name}")
        m=metadata(f)
        if normalized(m["object"]) not in allowed: raise ValueError(f"Unexpected OBJECT {m['object']}: {f.name}")
        m.update(exposure_conditions(h))
        pairs.append((m,f))
    pairs.sort(key=lambda v:v[0]["mjd_utc"])
    meta=[m for m,f in pairs]
    if len({normalized(m["object"]) for m in meta})!=1 or len({m["setting"] for m in meta})!=1:
        raise ValueError("Mixed OBJECT or wavelength setting")
    if np.any(np.diff([m["mjd_utc"] for m in meta])<=0): raise ValueError("Duplicate or unordered exposure time")
    rows={}; names=None
    for i,(m,f) in enumerate(pairs):
        orders=read_orders(f)
        current={f"D{o.detector}_{o.segment}":o for o in orders}
        if len(current)!=len(orders): raise ValueError("Duplicate segment")
        if names is None:
            names=sorted(current)
            if len(names)!=a.expected_segments: raise ValueError(f"Expected {a.expected_segments} segments, found {names}")
            rows={n:[] for n in names}
        if set(current)!=set(names): raise ValueError(f"Segment identity mismatch in {f.name}")
        for n in names: rows[n].append(prepare_order(current[n]))
        if i==0 or (i+1)%25==0 or i+1==len(pairs): print(f"Read {i+1}/{len(pairs)} exposures",flush=True)
    records=[]
    for k,n in enumerate(names):
        rr=rows[n]; counts=[len(v[0]) for v in rr]
        records.append(dict(index=k,segment=n,status="retained",native_pixels_min=min(counts),native_pixels_max=max(counts),
            distinct_grids=sum(1 for _ in {v[0].tobytes() for v in rr}),
            exposure_pixels=[v[3] for v in rr]))
        print(json.dumps({key:v for key,v in records[-1].items() if key!="exposure_pixels"}),flush=True)
    summary=dict(schema="exoatmosim.observation.native.v1",data_kind="real_observation",night=a.date,target=target,
        preprocessing=dict(telluric_correction_applied_by_ingest=False,continuum_normalization=False,
            wavelength_resampling=False,transmission_mask=False,input_assumption="Original uncorrected VIPER extractions; explicit TELLCORR checked, absent flag is not proof"),
        wavelength_medium=a.wavelength_medium,wavelength_frame=a.wavelength_frame,wavelength_unit="nm",
        source=str(src),pattern=a.pattern,orders=records,exposures=meta,
        wavelength_padding="NaN suffix only; invalid exterior coordinates excluded with original index bounds recorded",
        uncertainties="Original VIPER ERR values, not rescaled. Finite flux and positive finite sigma determine usable samples.")
    if not a.wavelength_medium or not a.wavelength_frame:
        print("Wavelength convention not fully confirmed; extraction requires explicit confirmation before use",flush=True)
    if a.dry_run:
        print(f"DRY RUN: {len(meta)} exposures, {len(names)} segments; no output written",flush=True); return
    dest.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".ingest-",dir=dest.parent) as tmp:
        stage=Path(tmp)/"night"; stage.mkdir()
        for k,n in enumerate(names):
            rr=rows[n]; width=max(len(v[0]) for v in rr)
            arrays=[np.stack([np.pad(v[j],(0,width-len(v[j])),constant_values=np.nan) for v in rr]) for j in range(3)]
            hdr=fits.Header(dict(DATATYPE="REAL",SEGMENT=n,TELLCORR=False))
            wh=hdr.copy(); wh["BUNIT"]="nm"
            if a.wavelength_medium: wh["WAVEMED"]=a.wavelength_medium.upper()
            if a.wavelength_frame: wh["WAVEFRAM"]="TOPOCENT"
            for label,arr,h in zip(("wave","order","sigma"),arrays,(wh,hdr,hdr)):
                fits.writeto(stage/f"{label}_{k}.fits",arr,h,checksum=True)
        tab=Table(dict(exposure_id=np.arange(len(meta)),midpoint_jd_utc=[m["mjd_utc"]+2400000.5 for m in meta],
            mjd_utc=[m["mjd_utc"] for m in meta],utc=[m["iso_utc"] for m in meta],
            exposure_seconds=[m["exposure_s"] for m in meta],airmass=[m["airmass"] for m in meta],
            berv_kms=[m["berv_kms"] for m in meta],bjd_tdb=[m["bjd_tdb"] for m in meta]))
        tab.write(stage/"observing_conditions.ecsv",format="ascii.ecsv")
        with (stage/"obs_times").open("w") as f:
            for m in meta: f.write(f"{m['mjd_utc']:.11f}\t{m['iso_utc']}\t{m['exposure_s']:.4f}\t{m['airmass']:.8f}\t{m['berv_kms']:.8f}\n")
        summary["source_sha256"]={f.name:sha(f) for m,f in pairs}
        (stage/"manifest.json").write_text(json.dumps(summary,indent=2,allow_nan=False))
        if dest.exists(): raise FileExistsError(dest)
        os.rename(stage,dest)
    print(f"Exported {len(meta)} uncorrected exposures, {len(names)} segments: {dest}",flush=True)

if __name__=="__main__": main()
