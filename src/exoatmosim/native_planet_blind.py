"""Blind native planet extraction from N4/N5 only. No truth input."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline
from .native_joint import Joint
from .native_extraction import load_segment
from .native_campaign import digest
from .observing.conditions import read_observing_conditions
from .observing.native_orders import vacuum
from .observing.native_pixel_forward import pixel_edges
from .observing.native_profile import penalty
from .observing.native_planet_information import planet_basis,refine,row,conditional_planet_start
from .observing.native_profile import optimize_profile


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--campaign",type=Path,required=True)
    p.add_argument("--master",type=Path,required=True)
    p.add_argument("--variant",choices=["N4_planet","N5_noisy_planet"],required=True)
    p.add_argument("--seeds",type=int,nargs="+",default=[4,5])
    p.add_argument("--window-nm",type=float,nargs=2,default=[2427,2433.5])
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--planet-spacing",type=float,default=1.5)
    p.add_argument("--stellar-spacing",type=float,default=None,help="Explicit stellar spline spacing in km/s; default depends on noise variant")
    p.add_argument("--stellar-penalty",type=float,default=None,help="Explicit stellar curvature penalty; default depends on noise variant")
    p.add_argument("--planet-smooth",type=float,default=1.)
    p.add_argument("--planet-anchor",type=float,default=.01)
    p.add_argument("--iterations",type=int,default=12)
    p.add_argument("--single-prior",action="store_true",help="Diagnostic only: skip predictive prior selection")
    p.add_argument("--tol",type=float,default=None,help="Absolute predicted chi-square decrease tolerance")
    p.add_argument("--segment",type=int,default=18)
    p.add_argument("--oversampling",type=float,default=80.)
    a=p.parse_args()
    if min(a.planet_spacing,a.planet_smooth,a.planet_anchor)<=0: p.error("Positive prior settings required")
    variant=a.variant
    noisy=variant=="N5_noisy_planet"
    spacing=(1.5 if noisy else 1.) if a.stellar_spacing is None else a.stellar_spacing
    stellar_penalty=(100. if noisy else 1e-10) if a.stellar_penalty is None else a.stellar_penalty
    if not np.isfinite([spacing,stellar_penalty]).all() or min(spacing,stellar_penalty)<=0:
        p.error("Positive finite stellar spacing and penalty required")
    tol=a.tol if a.tol is not None else (.005 if noisy else 1e-12)
    if not np.isfinite(tol) or tol<=0: p.error("Positive finite tolerance required")
    centers=None; edges=None
    arrays={k:[] for k in ("y","sigma","valid","rv","vp","weight","am","seed","exposure")}
    master_hash=digest(a.master); R=None
    for seed in sorted(a.seeds):
        root=a.campaign/f"seed_{seed:04d}"
        w,y,s,g,m=load_segment(root,variant,a.segment)
        if m["master_sha256"]!=master_hash: raise ValueError("Master mismatch")
        rv=np.atleast_1d(np.genfromtxt(root/"rv_kms.csv",names=True,delimiter=","))
        cond=read_observing_conditions(root/"observing_conditions.ecsv")
        if not np.array_equal(rv["source_exposure"],m["source_exposures"]) or len(cond)!=len(y) or not np.allclose(rv["mid_jd_utc"],cond["midpoint_jd_utc"],rtol=0,atol=1e-8): raise ValueError("Geometry mismatch")
        vac=vacuum(w,m["wavelength_medium"])
        ix=np.flatnonzero((vac>=a.window_nm[0])&(vac<=a.window_nm[1]))
        if len(ix)<8 or np.any(np.diff(ix)!=1): raise ValueError("Invalid window")
        e=vacuum(pixel_edges(w),m["wavelength_medium"])[ix[0]:ix[-1]+2]
        if R is None:
            R=float(m["resolution"]); centers=vac[ix]; edges=e
        elif R!=float(m["resolution"]) or not np.array_equal(vac[ix],centers) or not np.array_equal(e,edges): raise ValueError("Detector mismatch")
        for k,v in dict(y=y[:,ix],sigma=s[:,ix],valid=g[:,ix],rv=rv["rvstar_observer_kms"],vp=rv["rvplanet_observer_kms"],weight=rv["transit_weight"],am=np.asarray(cond["airmass"]),seed=np.full(len(y),seed),exposure=rv["source_exposure"]).items(): arrays[k].append(v)
    d={k:np.concatenate(v) for k,v in arrays.items()}
    oot=np.flatnonzero(d["weight"]==0)
    if not len(oot): raise ValueError("Need OOT observations")
    # Use only OOT measurements to set the numerical flux scale.
    norm=float(np.median(d["y"][oot][d["valid"][oot]]))
    J=Joint(edges,R,d["rv"],d["y"],d["sigma"],d["valid"].copy(),d["am"],a.master,spacing,a.oversampling,1e-6)
    J.norm=norm
    J.y=np.where(J.g,d["y"]/norm,0.)
    J.raw_sigma=d["sigma"]/norm
    J.sig=np.maximum(J.raw_sigma,1e-6)
    J.w=np.zeros_like(J.y); J.w[J.g]=1/J.sig[J.g]
    knots,basis=planet_basis(J,d["vp"],d["weight"],a.planet_spacing)
    n=len(knots)-4; N=int(J.g.sum())
    D=sparse.diags([np.ones(n-2),-2*np.ones(n-2),np.ones(n-2)],[0,1,2],shape=(n-2,n))
    a.output.mkdir(parents=True,exist_ok=False)
    (a.output/"fit_settings.json").write_text(json.dumps(dict(stellar_spacing_kms=spacing,stellar_penalty=stellar_penalty,planet_spacing_kms=a.planet_spacing,planet_smooth=a.planet_smooth,planet_anchor=a.planet_anchor,single_prior_diagnostic=a.single_prior,tolerance=tol,iterations=a.iterations,variant=variant,segment=a.segment,window_nm=a.window_nm,seeds=a.seeds),indent=2))
    c=np.ones(J.n); q=np.zeros((len(d["weight"]),2)); warm=[]
    sig=J.sig.copy(); weights=J.w.copy()
    for floor,lam in [(0.01,max(stellar_penalty,1e-4)),(.001,max(stellar_penalty,1e-6)),(1e-6,stellar_penalty)]:
        J.sig=np.maximum(sig,floor); J.w[J.g]=1/J.sig[J.g]
        c,q,h=optimize_profile(J,oot,c,q,lam,80,"oot",tol=(tol if floor==1e-6 else .005))
        warm+=h
    J.sig=sig; J.w=weights
    (a.output/"oot_history.json").write_text(json.dumps(warm,indent=2))
    if warm[-1]["status"]!="stationarity_verified": raise RuntimeError("OOT initialization not certified")
    train=list(oot); val=[]; test=[]
    for seed in sorted(a.seeds):
        ids=np.flatnonzero((d["seed"]==seed)&(d["weight"]>0))
        ids=ids[np.argsort(d["exposure"][ids])]
        role=np.arange(len(ids))%5
        train.extend(ids[(role!=0)&(role!=2)]); val.extend(ids[role==2]); test.extend(ids[role==0])
    train=np.array(sorted(train)); val=np.array(val); test=np.array(test)
    if not len(val) or not len(test): raise ValueError("Need transit holdouts")
    def score(ids,c,depth,q):
        chi=0.; sq=0.; count=0
        for i in ids:
            g=J.g[i].copy(); w=J.w[i].copy()
            mask=(np.arange(J.y.shape[1])//3+d["exposure"][i])%4==0
            cal=g&~mask; hold=g&mask
            if min(cal.sum(),hold.sum())<10: raise ValueError("Insufficient holdout pixels")
            try:
                J.g[i]=cal; J.w[i]=np.where(cal,w,0.)
                qi,_,_,_=row(J,i,np.log(c),depth,q[i],basis(i),d["weight"][i],False)
            finally:
                J.g[i]=g; J.w[i]=w
            pred=J.K@((J.B[i]@c)*J.transmission(i,qi)*(1-1e-3*d["weight"][i]*(basis(i)@depth)))
            r=(pred-J.y[i])[hold]
            chi+=float(np.sum((r*w[hold])**2)); sq+=float(r@r); count+=len(r)
        return dict(chi2_per_valid=chi/count,rms_ppm=float(np.sqrt(sq/count)*1e6),valid=count)
    def precision(ids,sm,an):
        L=penalty(J,stellar_penalty,int(J.g[ids].sum()))
        Rp=sm*(D.T@D)+an*sparse.eye(n)
        return sparse.block_diag((L.T@L,Rp)).toarray(),Rp
    candidates=[(a.planet_smooth,a.planet_anchor)] if a.single_prior else [(1.,.01),(.01,.01),(.001,.001),(.0001,.0001)]
    np.savez_compressed(a.output/"oot_initialization.npz",stellar_knots=J.knots,stellar_coefficients=c,log_columns=q,planet_knots=knots)
    trials=[]; best=None
    for sm,an in candidates:
        Rjoint,Rp=precision(train,sm,an)
        di0,qi0,start_history=conditional_planet_start(J,c,np.zeros(n),q.copy(),basis,d["weight"],Rjoint,ids=train)
        np.savez_compressed(a.output/f"start_{sm}_{an}.npz",planet_coefficients_ppm=di0*1000,log_columns=qi0)
        ci,di,qi,_,h,status=refine(J,c.copy(),di0,qi0,basis,d["weight"],Rjoint,a.iterations,tol=tol,ids=train)
        np.savez_compressed(a.output/f"terminal_{sm}_{an}.npz",stellar_coefficients=ci,planet_coefficients_ppm=di*1000,log_columns=qi)
        v=score(val,ci,di,qi)
        rec=dict(smooth=sm,anchor=an,validation=v,status=status,history=h,start_history=start_history)
        trials.append(rec)
        (a.output/"candidate_diagnostics.json").write_text(json.dumps(trials,indent=2))
        if status=="stationarity_verified" and (best is None or v["chi2_per_valid"]<best[0]):
            best=(v["chi2_per_valid"],sm,an,ci,di,qi)
    if best is None: raise RuntimeError("No certified candidate")
    _,sm,an,c,depth,q=best
    test_result=score(test,c,depth,q)
    selection=dict(single_prior_diagnostic=a.single_prior,selected_smooth=sm,selected_anchor=an,test=test_result,candidates=trials,train=train.tolist(),validation=val.tolist(),test_ids=test.tolist())
    (a.output/"selection.json").write_text(json.dumps(selection,indent=2))
    a.planet_smooth=sm; a.planet_anchor=an
    Rjoint,Rp=precision(np.arange(len(q)),sm,an)
    c,depth,q,info,h,status=refine(J,c,depth,q,basis,d["weight"],Rjoint,a.iterations,tol=tol)
    pred=np.stack([J.K@((J.B[i]@c)*J.transmission(i,q[i])*(1-1e-3*d["weight"][i]*(basis(i)@depth))) for i in range(len(q))])
    residual=pred-J.y
    grid=np.linspace(knots[3],knots[-4],3*n)
    B=BSpline.design_matrix(grid,knots,3).toarray()
    spectrum=B@depth*1000
    var=np.einsum("ij,jk,ik->i",B,info["covariance"],B)*1e6
    noisevar=np.einsum("ij,jk,ik->i",B,info["detector_noise_covariance"],B)*1e6
    eigen=np.linalg.eigvalsh(info["information"])
    se=np.sqrt(np.maximum(var,0)); ne=np.sqrt(np.maximum(noisevar,0))
    rest=np.linspace(J.knots[3],J.knots[-4],3*J.n)
    star=BSpline(J.knots,c,3)(rest)
    report=dict(variant=variant,status=status,tolerance=tol,history=h,exposures=len(q),pixels=len(centers),
        planet_spacing_kms=a.planet_spacing,planet_smooth=a.planet_smooth,planet_anchor=a.planet_anchor,
        stellar_spacing_kms=spacing,stellar_penalty=stellar_penalty,stellar_min=float(star.min()),stellar_max=float(star.max()),
        residual_rms_ppm=float(np.sqrt(np.mean(residual[J.g]**2))*1e6),
        chi2_per_valid=float(np.mean((residual[J.g]*J.w[J.g])**2)),
        planet_rms_ppm=float(np.sqrt(np.mean(spectrum**2))),planet_max_abs_ppm=float(np.max(np.abs(spectrum))),
        response_trace=float(np.trace(info["response"])),planet_coefficients=n,
        information_eigen_min=float(eigen.min()),information_eigen_max=float(eigen.max()),
        limitations="Local Gauss Newton; planet prior is fixed for single-prior diagnostics, otherwise selected predictively using transit holdouts. Full padded rest grid includes weakly supported edges. Covariance conditional on model and priors; not calibrated posterior. No truth or planetary template used. Noisy and noiseless stellar settings differ.")
    np.savez_compressed(a.output/"planet_blind.npz",planet_knots=knots,planet_coefficients_ppm=depth*1000,
        planet_wavelength_nm=np.exp(grid),planet_depth_ppm=spectrum,local_sigma_ppm=se,detector_sigma_ppm=ne,
        stellar_knots=J.knots,stellar_coefficients=c,stellar_wavelength_nm=np.exp(rest),stellar_flux=star,
        log_columns=q,residual_ppm=residual*1e6,valid=J.g,transit_weight=d["weight"],exposure_seed=d["seed"],
        source_exposure=d["exposure"],planet_precision=Rp.toarray(),**info)
    (a.output/"summary.json").write_text(json.dumps(report,indent=2))
    print(json.dumps(report),flush=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(3,1,figsize=(12,9),layout="constrained")
    ax[0].plot(np.exp(rest),star); ax[0].set_ylabel("Stellar flux")
    ax[1].plot(np.exp(grid),spectrum); ax[1].fill_between(np.exp(grid),spectrum-se,spectrum+se,alpha=.2)
    ax[1].axhline(0,color="k",lw=.6); ax[1].set_ylabel("Planet depth [ppm]")
    ax[2].plot(np.exp(grid),se,label="Local curvature"); ax[2].plot(np.exp(grid),ne,label="Detector noise")
    ax[2].legend(); ax[2].set(xlabel="Planet rest vacuum nm",ylabel="Uncertainty [ppm]")
    fig.savefig(a.output/"planet_blind.png",dpi=150)
    plt.close(fig)
    if status=="stationarity_verified":
        from .native_spectral_quality import export_quality
        with np.load(a.output/"planet_blind.npz",allow_pickle=False) as saved:
            export_quality(saved,a.output)


if __name__=="__main__": main()
