"""Native Excalibuhr ingestion, with explicit calibration provenance."""
import argparse,datetime,json,os,tempfile
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.table import Table
from .observational_ingest import sha,normalized
from .telluric_correction.night import metadata
from .telluric_correction.conditions import exposure_conditions

def main(argv=None):
    p=argparse.ArgumentParser(prog="exoatmosim read --format excalibuhr",description=__doc__)
    p.add_argument("--planet",required=True)
    p.add_argument("--date",required=True)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--wavelength-file",type=Path,required=True)
    p.add_argument("--blaze-file",type=Path,required=True)
    p.add_argument("--data-dir",type=Path,default=Path(os.environ.get("EXOATMOSIM_DATA_ROOT","data")))
    p.add_argument("--pattern",default="Extr1D_PRIMARY__STARE_HD1397_K2166_*.fits")
    p.add_argument("--fits-target")
    p.add_argument("--wavelength-medium",choices=["vacuum"],required=True)
    p.add_argument("--wavelength-frame",choices=["topocentric"],required=True)
    p.add_argument("--blaze-state",choices=["uncorrected"],required=True)
    p.add_argument("--reference",type=Path,required=True,help="Existing VIPER night directory for identity validation")
    p.add_argument("--expected-exposures",type=int,required=True)
    p.add_argument("--dry-run",action="store_true")
    a=p.parse_args(argv)
    if datetime.date.fromisoformat(a.date).isoformat()!=a.date: p.error("Expected YYYY-MM-DD")
    target="_".join(a.planet.split())
    if not target or target in (".","..") or "/" in target or chr(92) in target: p.error("Invalid planet")
    dest=(a.data_dir/target/"observations_excalibuhr"/a.date).resolve()
    src=a.input.resolve()
    if dest==src or dest in src.parents or src in dest.parents: p.error("Separate source and destination required")
    if dest.exists() and not a.dry_run: raise FileExistsError(dest)
    files=sorted(src.glob(a.pattern))
    if len(files)!=a.expected_exposures: raise ValueError(f"Expected {a.expected_exposures} science frames, got {len(files)}")
    calpaths=[a.wavelength_file.resolve(),a.blaze_file.resolve()]
    w=np.asarray(fits.getdata(calpaths[0],extname="WAVE"))
    b=np.asarray(fits.getdata(calpaths[1],extname="FLUX"))
    shape=(3,7,2048)
    if w.shape!=shape or b.shape!=shape or not np.isfinite(w).all() or not np.isfinite(b).all() or np.any(b<=0) or np.any(np.diff(w,axis=-1)<=0):
        raise ValueError("Invalid wavelength/blaze calibration arrays")
    if np.min(w)<1000 or np.max(w)>3000: raise ValueError("Expected K-band wavelength coordinates in nm")
    allowed={normalized(a.fits_target or a.planet.rsplit(" ",1)[0]),normalized(a.planet)}
    rows=[]
    for f in files:
        h=fits.getheader(f)
        if str(h.get("TELLCORR",False)).lower() not in ("false","f","0","no","none",""): raise ValueError(f"Telluric corrected input {f}")
        m=metadata(f); m.update(exposure_conditions(h))
        if normalized(m["object"]) not in allowed or m["setting"]!="K2166": raise ValueError(f"Unexpected target/setting {f}")
        rows.append((m,f))
    rows.sort(key=lambda t:t[0]["mjd_utc"])
    meta=[m for m,f in rows]
    times=np.array([m["mjd_utc"] for m in meta])
    ref=Table.read(a.reference/"observing_conditions.ecsv",format="ascii.ecsv")
    rt=np.asarray(ref["mjd_utc"],float)
    if len(rt)!=len(times) or np.any(np.diff(times)<=0) or np.max(abs(times-rt))*86400>.1:
        raise ValueError("Exposure midpoint correspondence failed (0.1 second tolerance)")
    for name,key,tol in [("exposure_seconds","exposure_s",.01),("airmass","airmass",1e-5),("berv_kms","berv_kms",.002)]:
        if np.max(abs(np.asarray(ref[name],float)-np.array([m[key] for m in meta])))>tol:
            raise ValueError(f"Reference metadata mismatch: {name}")
    flux=[]; err=[]; hashes={}
    for i,(m,f) in enumerate(rows):
        with fits.open(f,memmap=False) as h:
            y=np.array(h["FLUX"].data); s=np.array(h["FLUX_ERR"].data)
        if y.shape!=shape or s.shape!=shape or np.any(np.isfinite(s)&(s<0)): raise ValueError(f"Invalid science arrays {f}")
        if not np.all(np.any(np.isfinite(y)&np.isfinite(s)&(s>0),axis=-1)): raise ValueError(f"Empty segment {f}")
        flux.append(y); err.append(s); hashes[str(f.resolve())]=sha(f)
        if i%25==0: print("Read",i+1,"/",len(rows),flush=True)
    flux=np.stack(flux); err=np.stack(err)
    hashes.update({str(f):sha(f) for f in calpaths})
    orders=[]
    for d in range(3):
        for o in range(7):
            k=7*d+o
            orders.append(dict(index=k,segment=f"EXC_D{d+1}_O{o}",detector_index=d,array_order_index=o,
                               native_pixels=2048,wavelength_min_nm=float(w[d,o,0]),wavelength_max_nm=float(w[d,o,-1]),
                               blaze_median=float(np.median(b[d,o]))))
    manifest=dict(schema="exoatmosim.observation.native.v1",data_kind="real_observation",reduction="excalibuhr",
        night=a.date,target=target,source=str(src),pattern=a.pattern,wavelength_medium="vacuum",wavelength_frame="topocentric",wavelength_unit="nm",
        blaze_state="uncorrected",wavelength_file=str(calpaths[0]),blaze_file=str(calpaths[1]),source_sha256=hashes,
        orders=orders,exposures=meta,reference=str(a.reference.resolve()),reference_metadata_sha256=sha(a.reference/"observing_conditions.ecsv"),
        reference_exposure_indices=list(range(len(meta))),max_midpoint_difference_s=float(np.max(abs(times-rt))*86400),
        preprocessing=dict(telluric_correction_applied_by_ingest=False,continuum_normalization=False,
                           wavelength_resampling=False,transmission_mask=False,blaze_division=False))
    print("Verified",len(meta),"exposures, 21 segments; maximum time difference",manifest["max_midpoint_difference_s"],"s",flush=True)
    if a.dry_run: return
    dest.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".ingest-",dir=dest.parent) as tmp:
        stage=Path(tmp)/"night"; stage.mkdir()
        for r in orders:
            k,d,o=r["index"],r["detector_index"],r["array_order_index"]
            hdr=fits.Header(dict(DATATYPE="REAL",SEGMENT=r["segment"],TELLCORR=False,BLAZECOR=False,DETECTOR=d,ARRORDER=o))
            wh=hdr.copy(); wh["BUNIT"]="nm"; wh["WAVEMED"]="VACUUM"; wh["WAVEFRAM"]="TOPOCENT"
            for label,arr,h in [("order",flux[:,d,o],hdr),("sigma",err[:,d,o],hdr),("wave",w[d,o],wh),("blaze",b[d,o],hdr)]:
                f=stage/f"{label}_{k}.fits"; fits.writeto(f,arr,h,checksum=True)
                np.testing.assert_array_equal(fits.getdata(f),arr)
        tab=Table(dict(exposure_id=np.arange(len(meta)),midpoint_jd_utc=times+2400000.5,mjd_utc=times,
            utc=[m["iso_utc"] for m in meta],exposure_seconds=[m["exposure_s"] for m in meta],
            airmass=[m["airmass"] for m in meta],berv_kms=[m["berv_kms"] for m in meta],bjd_tdb=[m["bjd_tdb"] for m in meta]))
        tab.write(stage/"observing_conditions.ecsv",format="ascii.ecsv")
        with (stage/"obs_times").open("w") as f:
            for m in meta: f.write(f"{m['mjd_utc']:.11f}\t{m['iso_utc']}\t{m['exposure_s']:.4f}\t{m['airmass']:.8f}\t{m['berv_kms']:.8f}\n")
        manifest["output_sha256"]={f.name:sha(f) for f in stage.iterdir()}
        (stage/"manifest.json").write_text(json.dumps(manifest,indent=2,allow_nan=False))
        if dest.exists(): raise FileExistsError(dest)
        os.rename(stage,dest)
    print("Exported",dest,flush=True)

if __name__=="__main__": main()
