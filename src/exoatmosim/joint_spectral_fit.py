"""Experimental native-pixel joint spectral fit. No SYSREM; OOT only.

Stellar and terrestrial spectral inputs come from the separate PySME/VALD
and RADIS/HITRAN workflows; see stellar_synthesis.py and
 telluric_correction/precompute.py for source citations. The reference
planetary template uses POSEIDON; optimization uses SciPy least_squares.
"""
import argparse
import json
from pathlib import Path
import numpy as np
C=299792.458

def pixel_model(x,high,edges,R,shift):
    from scipy.ndimage import gaussian_filter1d
    dx=np.diff(x).mean()
    blur=gaussian_filter1d(high,1/(2.35482*R*dx),mode="nearest",truncate=5.)
    integral=np.r_[0.,np.cumsum((blur[1:]+blur[:-1])*dx/2)]
    mapped=edges-shift/C
    if mapped.min()<x[0] or mapped.max()>x[-1]: raise ValueError("Insufficient optical-depth padding")
    return np.diff(np.interp(mapped,x,integral))/np.diff(mapped)

def fit_pixels(wave,tau,stellar,edges,y,sigma,train,airmass,columns,free,R0,shift0,degree=3,resolution_bounds=(50000.,150000.)):
    from scipy.optimize import least_squares
    x=np.log(wave)
    if not np.allclose(np.diff(x),np.diff(x).mean(),rtol=1e-5,atol=1e-12): raise ValueError("Nonuniform log grid")
    if edges.min()-5/C-6/(50000*2.35482)<x[0] or edges.max()+5/C+6/(50000*2.35482)>x[-1]: raise ValueError("Insufficient library padding")
    rlo,rhi=np.asarray(resolution_bounds,float)/1e5
    if not .5<=rlo<rhi<=1.5: raise ValueError("Invalid resolution bounds")
    scale=np.median(y[train])
    if not np.isfinite(scale) or scale<=0: raise ValueError("Invalid flux scale")
    z=2*((edges[1:]+edges[:-1])/2-edges.min())/(edges.max()-edges.min())-1
    design=np.polynomial.chebyshev.chebvander(z,degree)
    n=len(free)
    def model(p):
        col=columns.copy(); col[free]=p[:n]
        T=np.exp(-airmass*(col@tau))
        m=pixel_model(x,stellar*T,edges,p[n]*1e5,p[n+1])
        return m*np.exp(design@p[n+2:])*scale
    p0=np.r_[np.clip(columns[free],.001,29.99),np.clip(R0/1e5,rlo+1e-6,rhi-1e-6),np.clip(shift0,-4.99,4.99),np.zeros(degree+1)]
    lower=np.r_[np.zeros(n),rlo,-5.,-5.,np.full(degree,-2.)]
    upper=np.r_[np.full(n,30.),rhi,5.,5.,np.full(degree,2.)]
    fit=least_squares(lambda p:((model(p)-y)/sigma)[train],p0,bounds=(lower,upper),x_scale="jac",loss="soft_l1",f_scale=3.,max_nfev=100)
    col=columns.copy(); col[free]=fit.x[:n]
    return model(fit.x),dict(success=bool(fit.success),nfev=fit.nfev,training_cost=float(fit.cost),columns=col.tolist(),resolution=float(fit.x[n]*1e5),shift_kms=float(fit.x[n+1]),continuum=fit.x[n+2:].tolist())

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("config",type=Path)
    p.add_argument("--night",required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--segment",default="auto")
    p.add_argument("--raw-dir",type=Path,help="Original extracted FITS directory; required for fitting")
    p.add_argument("--stellar-spectrum",type=Path,help="Two columns: vacuum nm, intrinsic continuum-normalized stellar flux; no instrument LSF")
    p.add_argument("--exposures",nargs="+",type=int)
    p.add_argument("--seed",type=int,default=0)
    p.add_argument("--library",type=Path,help="Override missing native optical-depth library path")
    p.add_argument("--stellar-rv-offset",type=float,default=0.,help="Shared additive stellar RV offset in km/s")
    p.add_argument("--resolution-bounds",nargs=2,type=float,default=[50000.,150000.])
    p.add_argument("--export-jax",action="store_true",help="Export portable numerical inputs and SciPy reference fits")
    p.add_argument("--min-transmission",type=float,default=.4)
    a=p.parse_args(argv)
    if not np.isfinite(a.min_transmission) or not 0<=a.min_transmission<1: p.error("Invalid minimum transmission")
    if not np.isfinite(a.stellar_rv_offset) or abs(a.stellar_rv_offset)>20: p.error("Invalid stellar RV offset")
    if not 50000<=a.resolution_bounds[0]<a.resolution_bounds[1]<=150000: p.error("Invalid resolution bounds")
    from datetime import date
    from .config import Config
    from .cc_real import orbit,template_vacuum,digest
    from .workflow import _locations
    from .cc import expected_planet_kp
    from .telluric_correction.master import read_for_profile
    from .telluric_correction.optical_depth import read_library
    if date.fromisoformat(a.night).isoformat()!=a.night: p.error("Invalid night")
    if a.stellar_spectrum is not None and a.raw_dir is None: p.error("Fitting requires --raw-dir with original uncorrected extracted FITS")
    config,model,_=_locations(a.config,a.seed); cfg=Config.from_file(config)
    root=config.parent/"observations"/a.night
    manifest=json.loads((root/"manifest.json").read_text())
    exposures=manifest["exposures"]
    t=np.array([r["bjd_tdb"] for r in exposures]); duration=np.array([r["exposure_s"] for r in exposures]); berv=np.array([r["berv_kms"] for r in exposures])
    phi,light,_,e,w=orbit(cfg,t,duration)
    g=np.cos(phi+w)+e*np.cos(w)
    star=cfg.get_float("vsys")+cfg.get_float("K")*g-berv
    planet=cfg.get_float("vsys")-expected_planet_kp(config)*g-berv
    oot=np.flatnonzero(light==1); it=np.flatnonzero(light<1)
    ids=a.exposures if a.exposures is not None else sorted(set(oot[np.linspace(0,len(oot)-1,3,dtype=int)].tolist()))
    if len(set(ids))!=len(ids) or any(i not in oot for i in ids): p.error("Select distinct fully OOT exposure indices")
    template=model/"templates"/"H2O.fits"
    if digest(model/"config")!=digest(config): raise ValueError("Template configuration mismatch")
    pw,pd=template_vacuum(template)
    # Rank by expected planetary template information, never observed CCF.
    import h5py
    ranks=[]
    for r in manifest["orders"]:
        if r["status"]!="retained": continue
        path=root/"poseidon_raw"/f"order_{r['index']}.h5"
        with h5py.File(path,"r") as h:
            wl=h["wl_grid"][0]; sig=h["sigma"][0]; flux=h["flux"][0]
        ref=np.median(flux[oot],axis=0)
        rest=wl[None,:]/(1+planet[it,None]/C)
        if rest.min()<pw[0] or rest.max()>pw[-1]: continue
        m=np.interp(rest,pw,pd)
        iv=(ref[None,:]/sig[it])**2
        m-=(np.sum(m*iv,axis=1)/np.sum(iv,axis=1))[:,None]
        info=float(np.sum(m*m*iv*((1-light[it])/cfg.get_float("RpRstar")**2)[:,None]**2))
        ranks.append(dict(segment=r["segment"],order=r["index"],information=info,lo_nm=float(wl.min()*1000),hi_nm=float(wl.max()*1000)))
    ranks.sort(key=lambda r:r["information"],reverse=True)
    if not ranks: raise ValueError("No template-covered segments")
    segment=ranks[0]["segment"] if a.segment=="auto" else a.segment
    if segment not in [r["segment"] for r in ranks]: raise ValueError("Unknown segment")
    raw_orders={}
    if a.raw_dir is not None:
        from .telluric_correction.io import read_orders
        from .telluric_correction.full_exposure import key
        from .telluric_correction.night import metadata
        for i in ids:
            filename=exposures[i]["filename"]
            if Path(filename).name!=filename: raise ValueError("Invalid manifest filename")
            rawpath=a.raw_dir/filename
            m=metadata(rawpath)
            for field,tolerance in (("mjd_utc",1e-8),("bjd_tdb",1e-8),("berv_kms",1e-5),("exposure_s",1e-4)):
                if not np.isclose(m[field],exposures[i][field],rtol=0,atol=tolerance): raise ValueError("Raw FITS metadata mismatch: "+str(rawpath))
            matches=[o for o in read_orders(rawpath) if key(o)==segment]
            if len(matches)!=1: raise ValueError("Missing or duplicate raw segment")
            raw_orders[i]=(rawpath,matches[0])
    a.output.mkdir(parents=True,exist_ok=False)
    (a.output/"selection.json").write_text(json.dumps(dict(segment=segment,ranking=ranks,exposures=ids,stellar_rv_kms=star[ids].tolist(),raw_inputs=[dict(exposure=i,path=str(p),sha256=digest(p),lo_nm=float(np.min(o.wavelength_nm[np.isfinite(o.wavelength_nm)&(o.wavelength_nm>0)])),hi_nm=float(np.max(o.wavelength_nm[np.isfinite(o.wavelength_nm)&(o.wavelength_nm>0)]))) for i,(p,o) in raw_orders.items()]),indent=2))
    print(json.dumps(dict(segment=segment,exposures=ids,ranking=ranks[:5]),indent=2),flush=True)
    for i,(p,o) in raw_orders.items():
        w=o.wavelength_nm[np.isfinite(o.wavelength_nm)&(o.wavelength_nm>0)]
        print(f"Raw exposure {i}: {p.name}; native vacuum range {w.min():.6f}–{w.max():.6f} nm",flush=True)
    if a.stellar_spectrum is None:
        print("Selection only: provide --stellar-spectrum for fitting.",flush=True); return 0
    sw,sf=np.loadtxt(a.stellar_spectrum,unpack=True)
    if not np.isfinite(sw).all() or not np.isfinite(sf).all() or np.any(np.diff(sw)<=0) or np.any(sf<=0): raise ValueError("Invalid stellar spectrum")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    results=[]
    for i in ids:
        folder=root/"native"/f"exposure_{i:04d}"
        record=next(r for r in json.loads((folder/"summary.json").read_text()) if r["order"]==segment)
        lib=a.library or Path(record["library"])
        with np.load(folder/(segment+".npz"),allow_pickle=False) as d:
            native={k:d[k].copy() for k in ("wavelength_nm","flux","sigma","transmission","model","parameters","species")}
        rawpath,raw_order=raw_orders[i]
        # The previous correction is used only for initial parameters and
        # comparison, never as the data or quality mask for the new fit.
        w=raw_order.wavelength_nm
        if w.shape!=native["wavelength_nm"].shape or not np.allclose(w,native["wavelength_nm"],rtol=0,atol=1e-9,equal_nan=True):
            raise ValueError("Native fit and original FITS wavelength mismatch")
        valid=np.isfinite(w)&(w>0)
        ix=np.flatnonzero(valid)
        if w[ix[0]]>w[ix[-1]]: ix=ix[::-1]
        w=w[ix]; x=np.log(w)
        if np.any(np.diff(x)<=0): raise ValueError("Native wavelength not monotonic")
        edges=np.r_[x[0]-(x[1]-x[0])/2,(x[1:]+x[:-1])/2,x[-1]+(x[-1]-x[-2])/2]
        wave,names,tau,meta=read_for_profile(lib,w.min()-.35,w.max()+.35,manifest["profile"],manifest.get("master_library",{}).get("pressure_tolerance_hpa",0.))
        cols=dict(zip(native["species"].astype(str),native["parameters"][:len(native["species"])]))
        if not set(cols)<=set(names): raise ValueError("Native species missing from library")
        columns=np.array([cols.get(n,0.) for n in names])
        free=np.array([j for j,n in enumerate(names) if n in cols and n.startswith("H2O") and np.max(tau[j])>.001],int)
        if not len(free): raise ValueError("No measurable H2O groups")
        rest=wave/(1+(star[i]+a.stellar_rv_offset)/C)
        if rest.min()<sw[0] or rest.max()>sw[-1]: raise ValueError("Stellar template does not cover padded optical-depth grid")
        S=np.interp(rest,sw,sf)
        y=raw_order.flux[ix].copy(); sig=raw_order.sigma[ix].copy()
        n=len(cols); R0=native["parameters"][n+3]*1e5; shift0=native["parameters"][n+2]
        # Freeze saturation selection from physical library at initial parameters,
        # not from a previously saved telluric quality mask.
        tr=pixel_model(np.log(wave),np.exp(-exposures[i]["airmass"]*(columns@tau)),edges,R0,shift0)
        good=raw_order.valid[ix]&np.isfinite(tr)&(tr>=a.min_transmission)
        # Deterministic interleaved wavelength blocks withheld from optimization.
        hold=good&((np.arange(len(w))//16)%5==0); train=good&~hold
        if train.sum()<100 or hold.sum()<20: raise ValueError("Insufficient native fit/validation pixels")
        y=np.where(good,y,1.); sig=np.where(good,sig,1.)
        flat,A=fit_pixels(wave,tau,np.ones_like(S),edges,y,sig,train,exposures[i]["airmass"],columns,free,R0,shift0,resolution_bounds=a.resolution_bounds)
        joint,B=fit_pixels(wave,tau,S,edges,y,sig,train,exposures[i]["airmass"],columns,free,R0,shift0,resolution_bounds=a.resolution_bounds)
        old=native["model"][ix]
        def rms(m,mask): return float(np.sqrt(np.mean(((m[mask]-y[mask])/sig[mask])**2)))
        result=dict(exposure=i,raw_input=str(rawpath),raw_sha256=digest(rawpath),segment=segment,flat=A,joint=B,flat_train=rms(flat,train),joint_train=rms(joint,train),flat_hold=rms(flat,hold),joint_hold=rms(joint,hold),old_hold=rms(old,hold),train_pixels=int(train.sum()),hold_pixels=int(hold.sum()),library=str(lib),species=list(names))
        results.append(result)
        if a.export_jax:
            scale=np.median(y[train])
            z=2*((edges[1:]+edges[:-1])/2-edges.min())/(edges.max()-edges.min())-1
            design=np.polynomial.chebyshev.chebvander(z,3)
            np.savez_compressed(a.output/f"jax_{i:04d}.npz",x=np.log(wave),tau=tau,stellar_wave=sw,stellar_flux=sf,edges=edges,y=y,sigma=sig,train=train,hold=hold,airmass=exposures[i]["airmass"],columns=np.asarray(B["columns"]),free=free,stellar_rv=star[i],rv_offset=a.stellar_rv_offset,resolution=B["resolution"],shift=B["shift_kms"],design=design,continuum=np.asarray(B["continuum"]),scale=scale,reference=joint,resolution_bounds=a.resolution_bounds,exposure=i)
        np.savez_compressed(a.output/f"exposure_{i:04d}.npz",wavelength_nm=w,flux=y,sigma=sig,train=train,hold=hold,flat=flat,joint=joint,old=old,transmission=tr)
        fig,axs=plt.subplots(2,1,figsize=(14,6),sharex=True,layout="constrained")
        axs[0].plot(w[good],y[good],lw=.6,label="Data")
        for m,label in ((flat,"Flat source"),(joint,"Star + tellurics")):
            axs[0].plot(w[good],m[good],lw=.7,label=label)
            axs[1].plot(w[good],((y-m)/sig)[good],lw=.6,label=label)
        axs[0].legend(); axs[1].legend(); axs[1].set(xlabel="Vacuum wavelength (nm)",ylabel="Residual / sigma")
        fig.savefig(a.output/f"exposure_{i:04d}.png",dpi=150); plt.close(fig)
        print(result,flush=True)
    (a.output/"fits.json").write_text(json.dumps(dict(config_sha256=digest(config),stellar_sha256=digest(a.stellar_spectrum),stellar_rv_offset=a.stellar_rv_offset,resolution_bounds=a.resolution_bounds,results=results,limitations="Fixed synthetic star and predicted RV plus specified shared offset; Gaussian LSF; continuum outside convolution; OOT only; holdout pixels share original-fit initial values and physical mask; no calibrated significance"),indent=2))
    return 0

if __name__=="__main__":
    raise SystemExit(main())
