"""Profile a shared signed planet amplitude in legacy sampled-order simulations.

Fixed OOT star, physical telluric optical depths, per-exposure continuum.
No division of observations. Conditional errors exclude stellar uncertainty.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares, minimize_scalar, brentq
from .empirical_stellar import C
from .observing.spectral_processing import broaden_spectrum


def read_star(path):
    with np.load(path,allow_pickle=False) as f:
        w=f["wavelength_nm"]; s=f["flux"]
    if not np.isfinite(w).all() or not np.isfinite(s).all() or np.any(np.diff(w)<=0):
        raise ValueError("Invalid stellar template")
    return w,s/np.median(s)


def load_epoch(folder, model, wave, star, support_wave, support, truth=None):
    from astropy.io import fits
    folder=Path(folder)
    meta=json.loads((folder/"selection.json").read_text())
    if not meta.get("in_transit") or meta["sampling"]!="prebroadened":
        raise ValueError("Require separate in-transit legacy export")
    with fits.open(model) as h:
        pw=np.asarray(h[1].data,float); pf=np.asarray(h[2].data,float)
    rows=[]
    for path in sorted(folder.glob("jax_*.npz")):
        with np.load(path,allow_pickle=False) as f:
            d={k:f[k] for k in f.files}
        if bool(d["oot_verified"]) or not 0<float(d["transit_weight"])<=1:
            raise ValueError("Require positive transit weights")
        if str(d["wavelength_medium"])!="air" or str(d["sampling"])!="prebroadened":
            raise ValueError("Unsupported sampling")
        if not rows:
            p_wave,p_flux=broaden_spectrum(pw,pf,resolution=float(d["resolution"]))
        observed=np.exp(d["centers"])
        rest=observed/(1+float(d["stellar_rv"])/C)
        p_rest=observed/(1+float(d["planet_rv"])/C)
        if p_rest.min()<p_wave[0] or p_rest.max()>p_wave[-1]:
            raise ValueError("Planet model lacks wavelength coverage")
        # Require both interpolation neighbours to be supported, even in truth control.
        j=np.clip(np.searchsorted(support_wave,rest)-1,0,len(support_wave)-2)
        mask=(d["train"]|d["hold"]) & (rest>=support_wave[0]) & (rest<=support_wave[-1]) & support[j] & support[j+1]
        mask &= (rest>=wave[0]) & (rest<=wave[-1])
        if truth is not None:
            mask &= (rest>=truth[0][0]) & (rest<=truth[0][-1])
        if mask.sum()<30: raise ValueError(f"Too few supported pixels: {path}")
        # Legacy injection samples each component directly at detector centers.
        tau=d["tau_native"] if "tau_native" in d else np.stack([np.interp(observed,np.exp(d["x"]),t) for t in d["tau"]])
        if tau.shape!=(len(d["columns"]),len(observed)) or not np.isfinite(tau).all() or np.any(tau<0):
            raise ValueError(f"Invalid native optical depths: {path}")
        d.update(mask=mask,observed=observed,rest=rest,tau_native=tau,
                 star_native=np.interp(rest,wave,star),
                 planet_delta=float(d["transit_weight"])*(np.interp(p_rest,p_wave,p_flux)-1),
                 sigma_exact=bool(meta["sigma_exact"]),path=str(path))
        # Only native-pixel arrays are needed for recovery. Do not retain the
        # large high-resolution optical-depth arrays across all orders.
        for key in ("x","tau","edges","centers"):
            d.pop(key,None)
        rows.append(d)
    if not rows: raise ValueError("No transit exports")
    return rows,p_wave,p_flux


def fit_exposure(d,alpha,star,fixed_columns=False):
    ix=d["mask"]; free=d["free"] if not fixed_columns else np.array([],int)
    col=d["columns"].copy(); n=len(free)
    design=d["design"]; tau=d["tau_native"]; airmass=float(d["airmass"])
    scale=float(d["scale"]); sigma=d["sigma"]; y=d["y"]
    base=star*(1+alpha*d["planet_delta"])*scale
    if np.any(base[ix]<=0): raise ValueError("Nonpositive planet/star product")
    fixed=col.copy(); fixed[free]=0
    base=base*np.exp(-airmass*(fixed@tau))
    X=np.column_stack((-airmass*tau[free].T,design))
    Xm=X[ix]; bm=base[ix]; ym=y[ix]; sm=sigma[ix]
    def predict(q): return base*np.exp(X@q)
    def residual(q): return (bm*np.exp(Xm@q)-ym)/sm
    def jac(q): return (bm*np.exp(Xm@q)/sm)[:,None]*Xm
    lo=np.r_[np.zeros(n),-10.,np.full(design.shape[1]-1,-2.)]
    hi=np.r_[np.full(n,30.),10.,np.full(design.shape[1]-1,2.)]
    q=np.clip(np.r_[col[free],np.zeros(design.shape[1])],lo+1e-8,hi-1e-8)
    fit=least_squares(residual,q,jac=jac,bounds=(lo,hi),x_scale="jac",max_nfev=200)
    if not fit.success: raise RuntimeError(f"Nuisance fit failed: {d['path']}: {fit.message}")
    return float(fit.fun@fit.fun),predict(fit.x),fit.x


def profile(data,stars,bounds,fixed_columns=False):
    cache={}
    def cost(alpha):
        alpha=float(alpha)
        if alpha not in cache:
            cache[alpha]=sum(fit_exposure(d,alpha,s,fixed_columns)[0] for d,s in zip(data,stars))
        return cache[alpha]
    fit=minimize_scalar(cost,bounds=bounds,method="bounded",options={"xatol":1e-4})
    if not fit.success: raise RuntimeError("Amplitude optimization failed")
    a=float(fit.x); best=cost(a)
    def edge(b):
        return float(brentq(lambda v:cost(v)-best-1,a,b,xtol=1e-4)) if cost(b)>best+1 else None
    low,high=edge(bounds[0]),edge(bounds[1])
    null=cost(0.); injected=cost(1.)
    return dict(alpha=a,chi2=best,interval_delta_chi2_1=[low,high],
                chi2_null=null,chi2_injected=injected,delta_chi2_null=null-best,
                profile=sorted(cache.items())),[fit_exposure(d,a,s,fixed_columns) for d,s in zip(data,stars)]


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stellar-fit",type=Path,required=True)
    p.add_argument("--epoch",nargs=2,action="append",required=True,metavar=("TRANSIT_EXPORT","PLANET_FITS"))
    p.add_argument("--truth",type=Path,action="append",help="One injected stellar NPZ per epoch, optional")
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--alpha-bounds",nargs=2,type=float,default=(-3.,5.))
    p.add_argument("--fixed-columns",action="store_true")
    a=p.parse_args(argv)
    if a.output.exists(): p.error("Output exists")
    if not a.alpha_bounds[0]<0<1<a.alpha_bounds[1]: p.error("Bounds must contain 0 and 1")
    if a.truth and len(a.truth)!=len(a.epoch): p.error("One truth file per epoch")
    report=json.loads((a.stellar_fit/"fit.json").read_text())
    if report["sampling"]!="prebroadened" or report["wavelength_medium"]!="air":
        p.error("Require legacy sampled AIR stellar fit")
    with np.load(a.stellar_fit/"stellar.npz") as f:
        sw=f["wavelength_nm"]; info=f["diagonal_information"]
    wave,star=read_star(a.stellar_fit/"stellar.npz")
    support=info>float(report["settings"]["min_information_fraction"])*info.max()
    data=[]; truth_stars=[]; templates=[]
    for i,(folder,model) in enumerate(a.epoch):
        truth=read_star(a.truth[i]) if a.truth else None
        rows,pw,pf=load_epoch(folder,model,wave,star,sw,support,truth)
        for d in rows:
            d["epoch_index"]=i
            if truth is not None: truth_stars.append(np.interp(d["rest"],truth[0],truth[1]))
        data.extend(rows); templates.append((pw,pf))
    if len({str(d["source_id"]) for d in data})!=len(data): p.error("Duplicate transit exposures")
    exact=all(d["sigma_exact"] for d in data)
    a.output.mkdir(parents=True)
    output=dict(sigma_exact=exact,n_exposures=len(data),n_pixels=sum(int(d["mask"].sum()) for d in data),
                limitations="Conditional profile only; fixed star and orbit, legacy prebroadened convention, no stellar uncertainty. Approximate sigma invalidates calibrated intervals. No independent null injection.")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for label,stars in [("empirical",[d["star_native"] for d in data])]+([("truth",truth_stars)] if a.truth else []):
        result,fits=profile(data,stars,a.alpha_bounds,a.fixed_columns)
        output[label]=result
        print(label,result["alpha"],result["interval_delta_chi2_1"],flush=True)
        for i,(d,s,(_,pred,q)) in enumerate(zip(data,stars,fits)):
            np.savez_compressed(a.output/f"{label}_{i:04d}.npz",wavelength_nm=d["observed"],
                flux=d["y"],sigma=d["sigma"],prediction=pred,mask=d["mask"],
                planet_rv=d["planet_rv"],mid_jd_utc=d["mid_jd_utc"],transit_weight=d["transit_weight"],
                exposure=d["exposure"],epoch=d["epoch_index"],nuisance=q)
        # Matched filter at trial observer-frame RV offset, holding null-fit
        # nuisance fixed. Diagnostic only, not a velocity-profile likelihood.
        offsets=np.linspace(-100,100,101)
        for epoch,(pw,pf) in enumerate(templates):
            indices=[i for i,d in enumerate(data) if d["epoch_index"]==epoch]
            trail=[]
            for i in indices:
                d=data[i]; mask=d["mask"]; obs=d["observed"][mask]; sig=d["sigma"][mask]
                _,null,_=fit_exposure(d,0.,stars[i],a.fixed_columns)
                residual=(d["y"][mask]-null[mask])/sig
                trial=obs[None,:]/(1+(float(d["planet_rv"])+offsets[:,None])/C)
                delta=np.interp(trial,pw,pf,left=np.nan,right=np.nan)-1
                X=d["design"][mask]
                free=d["free"] if not a.fixed_columns else np.array([],int)
                X=np.column_stack((X,-float(d["airmass"])*d["tau_native"][free][:,mask].T))
                X=X*(null[mask]/sig)[:,None]
                U,sval,_=np.linalg.svd(X,full_matrices=False)
                Q=U[:,sval>max(sval)*1e-10]
                t=delta*float(d["transit_weight"])*null[mask]/sig
                t=t-(t@Q)@Q.T
                norm=np.sqrt(np.sum(t*t,axis=1))
                trail.append(np.divide(t@residual,norm,out=np.full(len(offsets),np.nan),where=norm>0))
            times=np.array([float(data[i]["mid_jd_utc"]) for i in indices])
            hours=(times-(times.min()+times.max())/2)*24
            fig,ax=plt.subplots(figsize=(8,5),layout="constrained")
            im=ax.pcolormesh(offsets,hours,np.array(trail),shading="nearest",cmap="RdBu_r",vmin=-4,vmax=4)
            ax.axvline(0,color="k",ls="--"); ax.set(xlabel="RV offset from injected planet (km/s)",ylabel="Hours from transit sample midpoint",title=f"{label}, epoch {epoch}: nuisance-projected matched filter")
            fig.colorbar(im,ax=ax,label="Conditional matched-filter score")
            fig.savefig(a.output/f"{label}_epoch{epoch}_trail.png",dpi=150); plt.close(fig)
        (a.output/"recovery.json").write_text(json.dumps(output,indent=2))
    fig,ax=plt.subplots(figsize=(7,4),layout="constrained")
    for label in ("empirical","truth"):
        if label in output:
            v=np.asarray(output[label]["profile"]); ax.plot(v[:,0],v[:,1]-output[label]["chi2"],".-",label=label)
    ax.axvline(1,ls="--",color="k"); ax.axhline(1,ls=":",color="gray")
    ax.set(xlabel="Planet amplitude",ylabel="Profile delta chi-square"); ax.legend()
    fig.savefig(a.output/"amplitude.png",dpi=150); plt.close(fig)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
