"""Read-only native telluric audit; no refitting or planetary CCF selection."""
import argparse
import json
from pathlib import Path
import numpy as np

def native_brackets(w,grid):
    """Match exporter interpolation brackets, never bridge missing pixels."""
    pos=np.flatnonzero(np.isfinite(w)&(w>0))
    if len(pos)<2: raise ValueError("Insufficient native wavelengths")
    if w[pos[0]]>w[pos[-1]]: pos=pos[::-1]
    x=w[pos]
    if np.any(np.diff(x)<=0): raise ValueError("Nonmonotonic native wavelengths")
    j=np.searchsorted(x,grid)
    right=pos[np.clip(j,0,len(pos)-1)]
    left=pos[np.clip(j-1,0,len(pos)-1)]
    exact=np.isclose(w[right],grid,rtol=0,atol=1e-9)
    # Unit conversion can move an exact grid point just above the native value.
    exact_left=np.isclose(w[left],grid,rtol=0,atol=1e-9)
    right=np.where(exact_left,left,right)
    exact=exact|exact_left
    left=np.where(exact,right,left)
    if not np.all(exact|((j>0)&(j<len(pos))&(np.abs(right-left)==1))):
        raise ValueError("Export grid has unmatched native samples")
    return left,right

def correlation(x,y):
    x=x-x.mean(axis=0); y=y-y.mean(axis=0)
    den=np.sqrt(np.sum(x*x,axis=0)*np.sum(y*y,axis=0))
    return np.divide(np.sum(x*y,axis=0),den,out=np.zeros_like(den),where=den>0)

def audit_order(obs,path,manifest,cfg):
    import h5py
    from .cc_real import load_order,orbit,digest
    from .cc_trail import normalize_oot
    from .telluric_correction.night import on_grid
    d=load_order(path)
    with h5py.File(path,"r") as h:
        segment=h.attrs["segment"]
    if isinstance(segment,bytes): segment=segment.decode()
    record=[r for r in manifest["orders"] if r.get("status")=="retained" and r.get("index")==int(path.stem.split("_")[-1])]
    if len(record)!=1 or record[0]["segment"]!=segment: raise ValueError("Segment mapping mismatch")
    exposures=manifest["exposures"]
    if len(exposures)!=len(d["bjd_tdb"]): raise ValueError("Exposure count mismatch")
    for field,key in (("mjd_utc","mjd_utc"),("bjd_tdb","bjd_tdb"),("berv_kms","V_bary")):
        if not np.allclose([r[field] for r in exposures],d[key],rtol=0,atol=1e-9): raise ValueError("Manifest timing mismatch")
    duration=np.array([r["exposure_s"] for r in exposures])
    airmass=np.array([r["airmass"] for r in exposures])
    _,light,_,_,_=orbit(cfg,d["bjd_tdb"],duration)
    inside=light<1
    # Use the original nanometre FITS grid, not a floating-point round trip
    # through the HDF5 micron grid. The exporter tests exact sample equality.
    from astropy.io import fits
    grid=np.asarray(fits.getdata(obs/("wave_"+path.stem.split("_")[-1]+".fits")),float)
    if grid.shape!=d["wl_grid"][0].shape or not np.allclose(grid/1000,d["wl_grid"][0],rtol=0,atol=1e-12):
        raise ValueError("FITS and HDF5 wavelength grids differ: "+str(path))
    T=[]; raw=[]; corrected=[]; native_hashes=[]
    for i in range(len(exposures)):
        p=obs/"native"/f"exposure_{i:04d}"/(segment+".npz")
        native_hashes.append(digest(p))
        with np.load(p,allow_pickle=False) as n:
            w=n["wavelength_nm"]; tr=n["transmission"]; keep=n["science_keep_mask"].astype(bool)
            left,right=native_brackets(w,grid)
            if not np.all(keep[left]&keep[right]): raise ValueError("Export includes rejected native pixel")
            # Conservative minimum of BOTH contributing detector samples.
            t=np.minimum(tr[left],tr[right])
            if not np.isfinite(t).all() or np.any(t<=0): raise ValueError("Invalid native transmission")
            f,s=on_grid(w,n["corrected_flux"],n["corrected_sigma"],keep,grid)
            if not np.allclose(f,d["flux"][0,i],rtol=1e-6,atol=1e-10) or not np.allclose(s,d["sigma"][0,i],rtol=1e-6,atol=1e-10):
                bad_f=~np.isclose(f,d["flux"][0,i],rtol=1e-6,atol=1e-10)
                bad_s=~np.isclose(s,d["sigma"][0,i],rtol=1e-6,atol=1e-10)
                idx=np.flatnonzero(bad_f|bad_s)
                j=int(idx[0])
                raise ValueError(f"Native correction does not reproduce HDF5 export: {p}; order={path.stem}, bad flux={bad_f.sum()}, bad sigma={bad_s.sum()}, first pixel={j}, wavelength_nm={grid[j]:.16g}, reconstructed flux/sigma={f[j]}/{s[j]}, exported flux/sigma={d['flux'][0,i,j]}/{d['sigma'][0,i,j]}")
            r,_=on_grid(w,n["flux"],n["sigma"],keep,grid)
            T.append(t); raw.append(r); corrected.append(f)
    T=np.array(T); raw=np.array(raw); corrected=np.array(corrected)
    residual,sigma=normalize_oot(d["flux"][0],d["sigma"][0],inside)
    iv=1/sigma**2
    residual-= (np.sum(residual*iv,axis=1)/np.sum(iv,axis=1))[:,None]
    oot=residual[~inside]
    scatter=1.4826*np.median(np.abs(oot-np.median(oot,axis=0)),axis=0)
    return dict(wavelength_um=grid/1000,bjd_tdb=d["bjd_tdb"],inside=inside,airmass=airmass,
        transmission=T,min_transmission=T.min(axis=0),raw_flux=raw,corrected_flux=corrected,
        residual=residual,sigma=sigma,oot_scatter_over_sigma=scatter/np.median(sigma[~inside],axis=0),
        oot_airmass_corr=correlation(oot,np.broadcast_to(airmass[~inside,None],oot.shape)),
        oot_transmission_corr=correlation(oot,T[~inside]),native_sha256=np.array(native_hashes),
        raw_sha256=np.array(digest(path)),segment=np.array(segment))

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("config",type=Path)
    p.add_argument("--night",nargs="+",required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--threshold",nargs="+",type=float,default=[.8,.9,.95,.98])
    a=p.parse_args(argv)
    if len(set(a.night))!=len(a.night) or any(not np.isfinite(x) or not 0<x<=1 for x in a.threshold): p.error("Invalid night list or threshold")
    from datetime import date
    from .config import Config
    from .cc_real import digest
    import csv
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    config=a.config.resolve(); cfg=Config.from_file(config)
    a.output.mkdir(parents=True,exist_ok=False)
    rows=[]
    for night in sorted(a.night):
        if date.fromisoformat(night).isoformat()!=night: raise ValueError("Invalid night")
        obs=config.parent/"observations"/night
        manifest=json.loads((obs/"manifest.json").read_text())
        folder=a.output/night; folder.mkdir()
        paths=sorted((obs/"poseidon_raw").glob("order_*.h5"))
        if not paths: raise FileNotFoundError(obs)
        for path in paths:
            q=audit_order(obs,path,manifest,cfg)
            np.savez_compressed(folder/(path.stem+".npz"),**q)
            w=q["wavelength_um"]; t=q["min_transmission"]
            for threshold in a.threshold:
                rows.append(dict(night=night,order=path.stem,segment=str(q["segment"]),threshold=threshold,pixels=len(w),retained=int(np.sum(t>=threshold)),fraction=float(np.mean(t>=threshold))))
            fig,axs=plt.subplots(5,1,figsize=(12,10),sharex=True,layout="constrained")
            for ax,key,title in zip(axs[:3],["raw_flux","corrected_flux","residual"],["Original flux / exposure median","Corrected flux / exposure median","OOT-normalized continuum-centred residual"]):
                v=q[key]
                if key!="residual": v=v/np.median(v,axis=1)[:,None]-1
                bound=np.percentile(np.abs(v),98) or 1
                im=ax.pcolormesh(w,np.arange(len(v)),v,shading="auto",cmap="RdBu_r",vmin=-bound,vmax=bound)
                ax.set(ylabel="Exposure",title=title); fig.colorbar(im,ax=ax)
            axs[3].plot(w,t,label="Minimum transmission")
            for threshold in a.threshold: axs[3].axhline(threshold,ls=":",lw=.7)
            axs[3].set(ylabel="Transmission",ylim=(0,1.05))
            axs[4].plot(w,q["oot_airmass_corr"],label="Airmass")
            axs[4].plot(w,q["oot_transmission_corr"],label="Transmission",alpha=.7)
            axs[4].set(ylabel="OOT correlation",xlabel="Vacuum wavelength (um)"); axs[4].legend()
            fig.suptitle(night+" "+path.stem+" "+str(q["segment"]))
            fig.savefig(folder/(path.stem+".png"),dpi=140); plt.close(fig)
            print(night,path.stem,flush=True)
    with (a.output/"retention.csv").open("w") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)
    (a.output/"audit.json").write_text(json.dumps(dict(config_sha256=digest(config),nights=sorted(a.night),thresholds=a.threshold,method="minimum native model transmission over both interpolation brackets and all exposures; native corrected flux/sigma checked against export; OOT correlations descriptive only"),indent=2))
    return 0

if __name__=="__main__":
    raise SystemExit(main())
