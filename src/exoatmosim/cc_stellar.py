"""Empirical stellar references from original OOT observations only.

RV measurements are diagnostics, not fitted to in-transit data. The reference
uses predicted relative stellar shifts, avoiding fitting away moving signals.
"""
import argparse
import json
from pathlib import Path
import numpy as np
C=299792.458

def interp_valid(x,y,keep,target):
    """Interpolate only between adjacent valid samples; do not bridge holes."""
    j=np.searchsorted(x,target)
    r=np.clip(j,0,len(x)-1); l=np.clip(j-1,0,len(x)-1)
    exact=x[r]==target
    good=exact&keep[r]
    out=np.full(target.shape,np.nan)
    out[good]=y[r[good]]
    good=(j>0)&(j<len(x))&keep[l]&keep[r]&~exact
    # Reject large gaps in the already masked common grid.
    good &= (x[r]-x[l])<=3*np.median(np.diff(x))
    a,b=l[good],r[good]
    q=(target[good]-x[a])/(x[b]-x[a])
    out[good]=(1-q)*y[a]+q*y[b]
    return out

def scaled(flux,keep):
    if keep.sum()<20: raise ValueError("Too few continuum samples")
    scale=np.median(flux[keep])
    if not np.isfinite(scale) or scale<=0: raise ValueError("Invalid scale")
    return flux/scale,scale

def build_master(rows,grid,min_count=3):
    """Equal exposure weights within each night, equal weight across nights."""
    import warnings
    nights=[]; counts=[]
    for wl,flux,trans,rv,oot,threshold in rows:
        stack=[]
        for i in np.flatnonzero(oot):
            keep=trans[i]>=threshold
            if keep.sum()<20: continue
            f,_=scaled(flux[i],keep)
            stack.append(interp_valid(wl/(1+rv[i]/C),f,keep,grid))
        if not stack: continue
        stack=np.array(stack)
        count=np.isfinite(stack).sum(axis=0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore",RuntimeWarning)
            master=np.nanmedian(stack,axis=0)
        master[count<min_count]=np.nan
        nights.append(master); counts.append(count)
    if not nights: raise ValueError("No usable OOT spectra")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        master=np.nanmedian(np.array(nights),axis=0)
    return master,np.array(nights),np.array(counts)

def evaluate(grid,master,wl,rv):
    good=np.isfinite(master)&(master>0)
    return np.array([interp_valid(grid,master,good,wl/(1+v/C)) for v in rv])

def rv_diagnostic(grid,master,wl,flux,trans,predicted,threshold,offsets):
    """Profile scalar normalization, on identical pixels for all RV trials."""
    refs=evaluate(grid,master,wl,predicted+offsets)
    keep=np.isfinite(refs).all(axis=0)&(trans>=threshold)
    if keep.sum()<30: return np.nan,np.nan,int(keep.sum())
    # Remove smooth slope in log flux to avoid measuring the blaze rather than lines.
    x=wl[keep]; x=(x-x.mean())/np.ptp(x)
    X=np.column_stack([np.ones(len(x)),x,x*x])
    Q,_=np.linalg.qr(X)
    y=np.log(flux[keep]); y-=Q@(Q.T@y)
    m=np.log(refs[:,keep]); m-= (m@Q)@Q.T
    den=np.linalg.norm(m,axis=1)*np.linalg.norm(y)
    corr=np.divide(m@y,den,out=np.full(len(offsets),np.nan),where=den>0)
    if not np.isfinite(corr).any(): return np.nan,np.nan,int(keep.sum())
    j=np.nanargmax(corr)
    return offsets[j],corr[j],int(keep.sum())

def normalize_reference(flux,sigma,reference,keep,oot):
    """Fixed reference, fixed OOT-only scalar scale; no temporal basis."""
    ref=reference[:,keep]
    if not np.isfinite(ref).all() or np.any(ref<=0): raise ValueError("Invalid stellar reference support")
    # Per exposure scalar normalization using the same fixed pixel set; this
    # can remove broadband transit depth, not intended for absolute photometry.
    ratio=flux[:,keep]/ref
    scale=np.median(ratio,axis=1)
    if np.any(scale<=0): raise ValueError("Invalid stellar normalization")
    return ratio/scale[:,None]-1,sigma[:,keep]/ref/scale[:,None]

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("config",type=Path)
    p.add_argument("--night",nargs="+",required=True)
    p.add_argument("--telluric-audit",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--master-transmission",type=float,default=.95)
    p.add_argument("--order-mask",type=Path)
    p.add_argument("--leave-one-night-out",action="store_true")
    a=p.parse_args(argv)
    if len(set(a.night))!=len(a.night) or len(a.night)<2 or not 0<a.master_transmission<=1: p.error("Invalid nights or threshold")
    from datetime import date
    from .cc_real import load_order,orbit,digest
    from .config import Config
    from .cc_grid import load_mask
    from .cc_trail import normalize_oot
    import h5py
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import csv
    config=a.config.resolve(); cfg=Config.from_file(config)
    root=config.parent/"observations"
    audit=json.loads((a.telluric_audit/"audit.json").read_text())
    if audit["config_sha256"]!=digest(config) or not set(a.night)<=set(audit["nights"]): raise ValueError("Audit provenance mismatch")
    data={}
    for night in sorted(a.night):
        if date.fromisoformat(night).isoformat()!=night: raise ValueError("Invalid night")
        for path in sorted((root/night/"poseidon_raw").glob("order_*.h5")):
            with h5py.File(path,"r") as h:
                segment=h.attrs["segment"]
            if isinstance(segment,bytes): segment=segment.decode()
            data[night,path.stem]=(path,str(segment))
    excluded,_,mask=load_mask(a.order_mask,[f"{n}/{o}" for n,o in data])
    groups={}
    for (night,order),(path,segment) in data.items():
        if f"{night}/{order}" in excluded: continue
        groups.setdefault(segment,[]).append((night,order,path))
    a.output.mkdir(parents=True,exist_ok=False)
    summaries=[]
    for segment,entries in sorted(groups.items()):
        records=[]
        for night,order,path in entries:
            d=load_order(path)
            wl=d["wl_grid"][0]
            with np.load(a.telluric_audit/night/(order+".npz"),allow_pickle=False) as q:
                if str(q["raw_sha256"])!=digest(path) or not np.allclose(q["wavelength_um"],wl,rtol=0,atol=1e-12): raise ValueError("Audit order mismatch")
                T=q["transmission"].copy(); oot=~q["inside"].astype(bool)
                if not np.array_equal(q["bjd_tdb"],d["bjd_tdb"]): raise ValueError("Audit timing mismatch")
            rows=[r.split() for r in (root/night/"obs_times").read_text().splitlines() if r.strip() and not r.lstrip().startswith("#")]
            duration=np.array([float(r[2]) for r in rows])
            phi,light,_,e,w=orbit(cfg,d["bjd_tdb"],duration)
            if not np.array_equal(oot,light==1): raise ValueError("OOT mismatch")
            rv=cfg.get_float("vsys")+cfg.get_float("K")*(np.cos(phi+w)+e*np.cos(w))-d["V_bary"]
            records.append(dict(night=night,order=order,path=path,d=d,wl=wl,T=T,oot=oot,rv=rv))
        if a.leave_one_night_out and len(records)<2: continue
        # Uniform log grid at half the finest median native sampling.
        step=min(np.median(np.diff(np.log(r["wl"]))) for r in records)/2
        lo=min(np.log(r["wl"][0]/(1+r["rv"].max()/C)) for r in records)
        hi=max(np.log(r["wl"][-1]/(1+r["rv"].min()/C)) for r in records)
        grid=np.exp(np.arange(lo,hi+step,step))
        for target in records:
            source=[r for r in records if not a.leave_one_night_out or r["night"]!=target["night"]]
            rows=[(r["wl"],r["d"]["flux"][0],r["T"],r["rv"],r["oot"],a.master_transmission) for r in source]
            try:
                master,night_masters,counts=build_master(rows,grid)
            except ValueError as exc:
                print(segment,target["night"],exc,flush=True); continue
            wl=target["wl"]; d=target["d"]; oot=target["oot"]
            ref=evaluate(grid,master,wl,target["rv"])
            keep=np.isfinite(ref).all(axis=0)&(ref>0).all(axis=0)
            if keep.sum()<20:
                print(segment,target["night"],"insufficient common stellar support",flush=True); continue
            offsets=np.arange(-5.,5.01,.25)
            diagnostics=np.array([rv_diagnostic(grid,master,wl,f,t,v,a.master_transmission,offsets) for f,t,v in zip(d["flux"][0],target["T"],target["rv"])])
            old,_=normalize_oot(d["flux"][0],d["sigma"][0],~oot)
            new,_=normalize_reference(d["flux"][0],d["sigma"][0],ref,keep,oot)
            old=old[:,keep]; old-=np.median(old,axis=1)[:,None]
            folder=a.output/target["night"]; folder.mkdir(exist_ok=True)
            np.savez_compressed(folder/(target["order"]+".npz"),wavelength_um=wl,bjd_tdb=d["bjd_tdb"],reference=ref,keep=keep,stellar_grid=grid,master=master,night_masters=night_masters,counts=counts,source_nights=np.array([r["night"] for r in source]),source_sha256=np.array([digest(r["path"]) for r in source]),source_orders=np.array([r["order"] for r in source]),raw_sha256=np.array(digest(target["path"])),predicted_rv=target["rv"],rv_offset=diagnostics[:,0],rv_corr=diagnostics[:,1],rv_pixels=diagnostics[:,2],oot=oot,old_rms=np.sqrt(np.mean(old**2,axis=1)),new_rms=np.sqrt(np.mean(new**2,axis=1)))
            fig,axs=plt.subplots(3,1,figsize=(10,8),layout="constrained")
            for m,r in zip(night_masters,source): axs[0].plot(grid,m,lw=.6,label=r["night"])
            axs[0].plot(grid,master,lw=.8,label="Master"); axs[0].legend(); axs[0].set(xlabel="Stellar-frame wavelength (um)",ylabel="Relative flux")
            axs[1].plot(diagnostics[:,0],".",label="Measured minus predicted"); axs[1].axhline(0,color="k",ls=":"); axs[1].set(ylabel="Relative RV (km/s)")
            axs[2].plot(np.sqrt(np.mean(old**2,axis=1)),label="Topocentric OOT")
            axs[2].plot(np.sqrt(np.mean(new**2,axis=1)),label="Stellar reference")
            axs[2].legend(); axs[2].set(xlabel="Exposure",ylabel="Residual RMS")
            fig.savefig(folder/(target["order"]+".png"),dpi=140); plt.close(fig)
            summaries.append(dict(night=target["night"],order=target["order"],segment=segment,pixels=len(wl),retained=int(keep.sum()),oot_old_rms=float(np.median(np.sqrt(np.mean(old[oot]**2,axis=1)))),oot_new_rms=float(np.median(np.sqrt(np.mean(new[oot]**2,axis=1)))),it_old_rms=float(np.median(np.sqrt(np.mean(old[~oot]**2,axis=1)))),it_new_rms=float(np.median(np.sqrt(np.mean(new[~oot]**2,axis=1))))))
            print(target["night"],target["order"],int(keep.sum()),flush=True)
    if not summaries: raise ValueError("No usable stellar references")
    with (a.output/"summary.csv").open("w") as f:
        writer=csv.DictWriter(f,fieldnames=list(summaries[0])); writer.writeheader(); writer.writerows(summaries)
    (a.output/"stellar.json").write_text(json.dumps(dict(config_sha256=digest(config),nights=sorted(a.night),master_transmission=a.master_transmission,leave_one_night_out=a.leave_one_night_out,mask=mask,limitations="Predicted relative RV used for master; measured RV offsets diagnostic only; scalar continuum scaling; reference noise and interpolation covariance not propagated; no LSF matching or RM/CLV"),indent=2))
    return 0

if __name__=="__main__":
    raise SystemExit(main())
