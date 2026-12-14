"""Blind native planet extraction and explicit null controls. No atmospheric truth input."""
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
from .observing.native_pixel_forward import pixel_edges, C
from .observing.native_linear import stellar_knots
from .config import Config
from .observing.native_profile import penalty
from .observing.native_planet_information import planet_basis,refine,row,conditional_planet_start
from .observing.native_profile import optimize_profile


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--campaign",type=Path,required=True)
    p.add_argument("--master",type=Path,required=True)
    p.add_argument("--variant",choices=["N2_joint_null","N3_noisy_null","N4_planet","N5_noisy_planet"],required=True)
    p.add_argument("--seeds",type=int,nargs="+",default=[4,5])
    p.add_argument("--window-nm",type=float,nargs=2,default=[2427,2433.5])
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--planet-spacing",type=float,default=1.5)
    p.add_argument("--stellar-spacing",type=float,default=None,help="Explicit stellar spline spacing in km/s; default depends on noise variant")
    p.add_argument("--stellar-penalty",type=float,default=None,help="Explicit stellar curvature penalty; default depends on noise variant")
    p.add_argument("--planet-smooth",type=float,default=1.)
    p.add_argument("--planet-anchor",type=float,default=.01)
    p.add_argument("--iterations",type=int,default=12)
    p.add_argument("--orbital-checkpoints",type=Path,help="Reassemble information at saved certified orbital solutions; no spectral refit")
    p.add_argument("--noise-realization",type=int,help="Independent Gaussian redraw from native noiseless detector data, calibration only")
    p.add_argument("--retrieval-checkpoint",type=Path,help="Post-fit detector likelihood diagnostic from certified fixed-orbit fit")
    p.add_argument("--retrieval-legacy-settings",action="store_true",help="Allow missing fit_settings.json using original explicitly supplied geometry and summary settings")
    p.add_argument("--retrieval-physical",type=Path,help="Post-fit physical coefficient library for detector validation")
    p.add_argument("--retrieval-truth",type=Path,help="Post-fit test spectral shape only")
    p.add_argument("--kp-grid",type=float,nargs="+",help="Circular orbit profile diagnostic; fixed prior, common basis, full detector likelihood")
    p.add_argument("--fixed-orbit-null",action="store_true",help="Explicit null control using saved planetary RV trajectory and transit weights; no atmospheric truth")
    p.add_argument("--single-prior",action="store_true",help="Diagnostic only: skip predictive prior selection")
    p.add_argument("--tol",type=float,default=None,help="Absolute predicted chi-square decrease tolerance")
    p.add_argument("--segment",type=int,default=18)
    p.add_argument("--oversampling",type=float,default=80.)
    p.add_argument("--stellar-warm-start",type=Path,help="Certified OOT selection directory; initialization only")
    a=p.parse_args()
    if a.stellar_warm_start is not None and (a.variant!="N5_noisy_planet" or a.kp_grid is not None or a.orbital_checkpoints is not None or a.retrieval_checkpoint is not None or a.noise_realization is not None): p.error("Warm start supports ordinary N5 fixed-orbit extraction only")
    if min(a.planet_spacing,a.planet_smooth,a.planet_anchor)<=0: p.error("Positive prior settings required")
    variant=a.variant
    checkpoint=a.orbital_checkpoints
    if a.retrieval_checkpoint is not None:
        from .native_retrieval_detector import settings
        a=settings(a)
    elif a.retrieval_truth is not None or a.retrieval_physical is not None:
        p.error("--retrieval-truth requires --retrieval-checkpoint")
    if checkpoint is not None:
        from .native_orbit_uncertainty import load_profile_settings
        a=load_profile_settings(a,checkpoint)
    variant=a.variant
    orbital=a.kp_grid is not None
    if a.noise_realization is not None and (a.noise_realization<0 or not orbital or checkpoint is not None or variant not in ("N3_noisy_null","N5_noisy_planet")):
        p.error("Noise redraw requires nonnegative realization ID and noisy orbital variant")
    null=variant in ("N2_joint_null","N3_noisy_null")
    if a.fixed_orbit_null and (orbital or not null): p.error("--fixed-orbit-null requires a null variant without --kp-grid")
    if not orbital and null and not a.fixed_orbit_null: p.error("Null variants require --kp-grid or explicit --fixed-orbit-null")
    if orbital and (not a.single_prior or len(a.kp_grid)<2 or not np.isfinite(a.kp_grid).all() or min(a.kp_grid)<=0 or len(set(a.kp_grid))!=len(a.kp_grid)):
        p.error("Use --single-prior and at least two distinct positive trial Kp values")
    noisy=variant in ("N3_noisy_null","N5_noisy_planet")
    spacing=(1.5 if noisy else 1.) if a.stellar_spacing is None else a.stellar_spacing
    stellar_penalty=(100. if noisy else 1e-10) if a.stellar_penalty is None else a.stellar_penalty
    if not np.isfinite([spacing,stellar_penalty]).all() or min(spacing,stellar_penalty)<=0:
        p.error("Positive finite stellar spacing and penalty required")
    tol=a.tol if a.tol is not None else (.005 if noisy else 1e-12)
    if not np.isfinite(tol) or tol<=0: p.error("Positive finite tolerance required")
    centers=None; edges=None
    arrays={k:[] for k in ("y","sigma","valid","rv","vp","weight","am","seed","exposure","phase_sin","offset")}
    master_hash=digest(a.master); R=None
    for seed in sorted(a.seeds):
        root=a.campaign/f"seed_{seed:04d}"
        if a.noise_realization is None:
            w,y,s,g,m=load_segment(root,variant,a.segment)
        else:
            from .native_orbit_calibration import redraw
            source="N2_joint_null" if variant=="N3_noisy_null" else "N4_planet"
            w,y,s,g,m=load_segment(root,source,a.segment)
            if m.get("noise_drawn") is not False: raise ValueError("Expected noiseless source")
            y=redraw(y,s,g,a.noise_realization,seed,a.segment,variant)
        if m["master_sha256"]!=master_hash: raise ValueError("Master mismatch")
        cols=["source_exposure","mid_jd_utc","rvstar_observer_kms","transit_weight","berv_kms","vsys_kms"]
        if not orbital: cols.append("rvplanet_observer_kms")
        rv=np.atleast_1d(np.genfromtxt(root/"rv_kms.csv",names=True,delimiter=",",usecols=cols))
        if orbital:
            cfg=Config.from_file(root/"source_config")
            if cfg.get_float("ecc")!=0: raise ValueError("Circular pilot only")
            # This controlled campaign has complete, symmetric transit weights.
            # Photometric centroid estimates the epoch independently of RV truth.
            t=rv["mid_jd_utc"]; wphot=rv["transit_weight"]
            if not np.any(wphot>0) or wphot[0]!=0 or wphot[-1]!=0: raise ValueError("Need complete transit and OOT on both sides")
            tc=float(np.average(t,weights=wphot))
            phase_sin=np.sin(2*np.pi*(t-tc)/cfg.get_float("P"))
            offset=rv["vsys_kms"]-rv["berv_kms"]
            vp=np.zeros(len(t)) # never read generating planet velocities
        else:
            vp=rv["rvplanet_observer_kms"]; phase_sin=np.zeros(len(rv)); offset=np.zeros(len(rv))
        cond=read_observing_conditions(root/"observing_conditions.ecsv")
        if not np.array_equal(rv["source_exposure"],m["source_exposures"]) or len(cond)!=len(y) or not np.allclose(rv["mid_jd_utc"],cond["midpoint_jd_utc"],rtol=0,atol=1e-8): raise ValueError("Geometry mismatch")
        vac=vacuum(w,m["wavelength_medium"])
        ix=np.flatnonzero((vac>=a.window_nm[0])&(vac<=a.window_nm[1]))
        if len(ix)<8 or np.any(np.diff(ix)!=1): raise ValueError("Invalid window")
        e=vacuum(pixel_edges(w),m["wavelength_medium"])[ix[0]:ix[-1]+2]
        if R is None:
            R=float(m["resolution"]); centers=vac[ix]; edges=e
        elif R!=float(m["resolution"]) or not np.array_equal(vac[ix],centers) or not np.array_equal(e,edges): raise ValueError("Detector mismatch")
        for k,v in dict(y=y[:,ix],sigma=s[:,ix],valid=g[:,ix],rv=rv["rvstar_observer_kms"],vp=vp,phase_sin=phase_sin,offset=offset,weight=rv["transit_weight"],am=np.asarray(cond["airmass"]),seed=np.full(len(y),seed),exposure=rv["source_exposure"]).items(): arrays[k].append(v)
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
    if orbital:
        inside=d["weight"]>0
        extremes=np.concatenate([d["offset"][inside]+k*d["phase_sin"][inside] for k in (min(a.kp_grid),max(a.kp_grid))])
        knots=stellar_knots(J.x,extremes,a.planet_spacing)
    else:
        knots,basis=planet_basis(J,d["vp"],d["weight"],a.planet_spacing)
    n=len(knots)-4; N=int(J.g.sum())
    D=sparse.diags([np.ones(n-2),-2*np.ones(n-2),np.ones(n-2)],[0,1,2],shape=(n-2,n))
    a.output.mkdir(parents=True,exist_ok=False)
    (a.output/"fit_settings.json").write_text(json.dumps(dict(stellar_spacing_kms=spacing,stellar_penalty=stellar_penalty,planet_spacing_kms=a.planet_spacing,planet_smooth=a.planet_smooth,planet_anchor=a.planet_anchor,single_prior_diagnostic=a.single_prior,tolerance=tol,iterations=a.iterations,variant=variant,segment=a.segment,window_nm=a.window_nm,seeds=a.seeds,oversampling=a.oversampling,noise_realization=a.noise_realization,fixed_orbit_null=a.fixed_orbit_null),indent=2))
    if checkpoint is not None:
        from .native_orbit_uncertainty import evaluate_checkpoints
        evaluate_checkpoints(J,d,knots,D,stellar_penalty,a,checkpoint)
        return
    if a.retrieval_checkpoint is not None:
        from .native_retrieval_detector import compare
        compare(J,d,knots,basis,a)
        return
    c=np.ones(J.n); q=np.zeros((len(d["weight"]),2)); warm=[]
    sig=J.sig.copy(); weights=J.w.copy()
    stages=[(0.01,max(stellar_penalty,1e-4)),(.001,max(stellar_penalty,1e-6)),(1e-6,stellar_penalty)]
    if a.stellar_warm_start is not None:
        from .native_stellar_warm import initialize
        c,q,transfer=initialize(J,d,oot,a.stellar_warm_start,spacing,stellar_penalty)
        (a.output/"warm_transfer.json").write_text(json.dumps(transfer,indent=2))
        stages=[(1e-6,stellar_penalty)]
    for floor,lam in stages:
        J.sig=np.maximum(sig,floor); J.w[J.g]=1/J.sig[J.g]
        c,q,h=optimize_profile(J,oot,c,q,lam,80,"oot",tol=(tol if floor==1e-6 else .005))
        warm+=h
    J.sig=sig; J.w=weights
    (a.output/"oot_history.json").write_text(json.dumps(warm,indent=2))
    if warm[-1]["status"]!="stationarity_verified": raise RuntimeError("OOT initialization not certified")
    if orbital:
        # All exposures and detector masks fixed; each trial starts from the
        # same OOT fit and zero planet. No post-fit truth module imported.
        from .observing.native_planet_information import assemble
        L=penalty(J,stellar_penalty,N)
        Rp=a.planet_smooth*(D.T@D)+a.planet_anchor*sparse.eye(n)
        Rjoint=sparse.block_diag((L.T@L,Rp)).toarray()
        trials=[]
        np.savez_compressed(a.output/"orbital_geometry.npz",phase_sin=d["phase_sin"],offset_kms=d["offset"],transit_weight=d["weight"],seed=d["seed"],exposure=d["exposure"],planet_knots=knots)
        for kp in sorted(a.kp_grid):
            vp=d["offset"]+kp*d["phase_sin"]
            def basis(i):
                if d["weight"][i]==0: return sparse.csr_matrix((len(J.x),n))
                return sparse.csr_matrix(BSpline.design_matrix(J.x-np.log1p(vp[i]/C),knots,3,extrapolate=False))
            rec=dict(kp_kms=kp)
            try:
                di,qi,start=conditional_planet_start(J,c,np.zeros(n),q.copy(),basis,d["weight"],Rjoint)
                ci,di,qi,info,h,status=refine(J,c.copy(),di,qi,basis,d["weight"],Rjoint,a.iterations,tol=tol)
                chi,qi,_,_,_=assemble(J,np.log(ci),di,qi,basis,d["weight"],False)
                z=np.r_[np.log(ci),di]
                prior=float(z@Rjoint@z)
                rec.update(status=status,chi2=float(chi),penalty=prior,objective=float(chi+prior),history=h,start_history=start)
                np.savez_compressed(a.output/f"trial_{kp:g}.npz",planet_knots=knots,planet_coefficients_ppm=di*1000,stellar_coefficients=ci,log_columns=qi)
            except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
                rec.update(status="failed",error=str(exc))
            trials.append(rec)
            (a.output/"orbital_profile.json").write_text(json.dumps(dict(trials=trials,variant=variant,segment=a.segment,window_nm=a.window_nm,valid=N,stellar_spacing_kms=spacing,stellar_penalty=stellar_penalty,planet_spacing_kms=a.planet_spacing,planet_smooth=a.planet_smooth,planet_anchor=a.planet_anchor,limitations="Conditional circular orbit, fixed photometric centroid, systemic and stellar velocities; fixed prior and common basis. Penalized profile is not a calibrated posterior. Generating planet velocities and atmosphere not read."),indent=2))
            print(json.dumps({k:v for k,v in rec.items() if k not in ("history","start_history")}),flush=True)
        if a.noise_realization is not None:
            from .native_orbit_calibration import summarize_profile
            result=summarize_profile(trials)
            result.update(realization=a.noise_realization,variant=variant)
            (a.output/"calibration.json").write_text(json.dumps(result,indent=2))
        good=[v for v in trials if v["status"]=="stationarity_verified"]
        if good:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig,ax=plt.subplots(figsize=(8,4),layout="constrained")
            k=[v["kp_kms"] for v in trials]
            for field,label in (("objective","Penalized objective"),("chi2","Detector chi-square")):
                minimum=min(v[field] for v in good)
                ax.plot(k,[v[field]-minimum if v["status"]=="stationarity_verified" else np.nan for v in trials],"o-",label=label)
            ax.set(xlabel="Trial Kp [km/s]",ylabel="Difference from grid minimum",title="Certified trials only — diagnostic profile")
            ax.legend(); fig.savefig(a.output/"orbital_profile.png",dpi=180); plt.close(fig)
        return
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
            pred=J.detector(i)@((J.B[i]@c)*J.transmission(i,qi)*(1-1e-3*d["weight"][i]*(basis(i)@depth)))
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
    pred=np.stack([J.detector(i)@((J.B[i]@c)*J.transmission(i,q[i])*(1-1e-3*d["weight"][i]*(basis(i)@depth))) for i in range(len(q))])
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
    report=dict(variant=variant,status=status,tolerance=tol,history=h,exposures=len(q),pixels=centers.shape[-1],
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


def fit_observation_arrays(edges,d,cfg,master,output,spacing,stellar_penalty,selection,segment):
    """Reuse the certified native numerical solver with observation-only arrays."""
    from types import SimpleNamespace
    from .observational_extract import make_joint
    from .native_stellar_warm import initialize
    a=SimpleNamespace(output=output,seeds=np.unique(d["seed"]).tolist(),planet_spacing=cfg["planet_spacing_kms"],
        planet_smooth=cfg["planet_smooth"],planet_anchor=cfg["planet_anchor"],single_prior=True,iterations=cfg["iterations"])
    tol=.005; variant="observations"; oot=np.flatnonzero(d["weight"]==0)
    norm=float(np.median(d["y"][oot][d["valid"][oot]]))
    if not np.isfinite(norm) or norm<=0: raise ValueError("Invalid normalization")
    J=make_joint(edges,d,cfg,master,spacing,np.arange(len(d["weight"])),norm)
    centers=(edges[..., :-1]+edges[..., 1:])/2
    knots,basis=planet_basis(J,d["vp"],d["weight"],a.planet_spacing)
    n=len(knots)-4
    D=sparse.diags([np.ones(n-2),-2*np.ones(n-2),np.ones(n-2)],[0,1,2],shape=(n-2,n))
    output.mkdir()
    (output/"fit_settings.json").write_text(json.dumps(dict(segment=segment,variant=variant,stellar_spacing_kms=spacing,stellar_penalty=stellar_penalty,planet_spacing_kms=a.planet_spacing,planet_smooth=a.planet_smooth,planet_anchor=a.planet_anchor,oversampling=cfg["oversampling"],tolerance=tol,iterations=a.iterations,orbit="fixed",normalization=norm),indent=2))
    sig=J.sig.copy(); weights=J.w.copy()
    bounded=cfg.get("bounded_stellar",False)
    if bounded:
        from .observing.native_bounded_profile import optimize_bounded,support_atlas
        def stellar_fit(*args,**kwargs): return optimize_bounded(*args,**kwargs,output=output)
    else: stellar_fit=optimize_profile
    try:
        c,q,transfer=initialize(J,d,oot,selection,spacing,stellar_penalty,bounded=bounded)
        (output/"warm_transfer.json").write_text(json.dumps(transfer,indent=2))
        if bounded:
            initial=output/"initial_support"; initial.mkdir()
            support_atlas(J,oot,c,q,d,initial,"Transferred selection")
        c,q,warm=stellar_fit(J,oot,c,q,stellar_penalty,80,"oot",tol=tol)
        if not bounded and warm[-1]["status"]!="stationarity_verified": raise RuntimeError("Warm fit not certified")
        (output/"warm_transfer.json").write_text(json.dumps(transfer,indent=2))
    except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
        if bounded: raise RuntimeError("Bounded OOT initialization or fit failed; preserve diagnostics, no silent cold restart") from exc
        print("Warm initialization fallback",repr(exc),flush=True)
        c=np.ones(J.n); q=np.zeros((len(d["weight"]),J.nuisance_size)); warm=[]
        for floor,lam in ((.01,max(stellar_penalty,1e-4)),(.001,max(stellar_penalty,1e-6)),(1e-6,stellar_penalty)):
            J.sig=np.maximum(sig,floor); J.w=np.where(J.g,1/J.sig,0)
            c,q,h=optimize_profile(J,oot,c,q,lam,80,"oot",tol=tol)
            warm+=h
    J.sig=sig; J.w=weights
    (output/"oot_history.json").write_text(json.dumps(warm,indent=2))
    from .observational_component_plots import save_components
    save_components(J,c,q,d,a.output/"oot_components",ids=oot,status=warm[-1]["status"])
    if bounded:
        support_atlas(J,oot,c,q,d,output,"Final OOT: "+warm[-1]["status"])
    if warm[-1]["status"]!="stationarity_verified": raise RuntimeError("OOT fit not certified")
    if bounded and warm[-1].get("stellar_bound_count",0):
        raise RuntimeError("OOT bounded optimum touches stellar limits; inspect support before planetary extraction")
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
            pred=J.detector(i)@((J.B[i]@c)*J.transmission(i,qi)*(1-1e-3*d["weight"][i]*(basis(i)@depth)))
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
        trial_grid=np.linspace(knots[3],knots[-4],3*n)
        trial_B=BSpline.design_matrix(trial_grid,knots,3)
        trial_p=np.asarray(trial_B@di)*1000
        if J.fit_throughput: trial_p-=trial_p.mean()
        trial_pred=np.stack([J.detector(i)@((J.B[i]@ci)*J.transmission(i,qi[i])*(1-1e-3*d["weight"][i]*(basis(i)@di))) for i in train])
        save_components(J,ci,qi,d,a.output/f"candidate_{sm}_{an}",ids=train,status=status,planet=(np.exp(trial_grid),trial_p,None),pred=trial_pred)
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
    pred=np.stack([J.detector(i)@((J.B[i]@c)*J.transmission(i,q[i])*(1-1e-3*d["weight"][i]*(basis(i)@depth))) for i in range(len(q))])
    residual=pred-J.y
    grid=np.linspace(knots[3],knots[-4],3*n)
    B=BSpline.design_matrix(grid,knots,3).toarray()
    spectrum=B@depth*1000
    var=np.einsum("ij,jk,ik->i",B,info["covariance"],B)*1e6
    noisevar=np.einsum("ij,jk,ik->i",B,info["detector_noise_covariance"],B)*1e6
    eigen=np.linalg.eigvalsh(info["information"])
    se=np.sqrt(np.maximum(var,0)); ne=np.sqrt(np.maximum(noisevar,0))
    display=spectrum; display_se=se; display_ne=ne
    if J.fit_throughput:
        # Linear mean removal on the full displayed rest grid, display only.
        # Transform the FULL covariance, not just its diagonal.
        Bc=B-B.mean(axis=0)
        display=Bc@depth*1000
        display_se=np.sqrt(np.maximum(np.einsum("ij,jk,ik->i",Bc,info["covariance"],Bc),0))*1000
        display_ne=np.sqrt(np.maximum(np.einsum("ij,jk,ik->i",Bc,info["detector_noise_covariance"],Bc),0))*1000
    rest=np.linspace(J.knots[3],J.knots[-4],3*J.n)
    star=BSpline(J.knots,c,3)(rest)
    report=dict(variant=variant,status=status,tolerance=tol,history=h,exposures=len(q),pixels=centers.shape[-1],native_pixels_by_night={str(night):int(d['native_pixel_count'][d['seed']==night][0]) for night in a.seeds},
        planet_spacing_kms=a.planet_spacing,planet_smooth=a.planet_smooth,planet_anchor=a.planet_anchor,
        stellar_spacing_kms=spacing,stellar_penalty=stellar_penalty,stellar_min=float(star.min()),stellar_max=float(star.max()),
        residual_rms_ppm=float(np.sqrt(np.mean(residual[J.g]**2))*1e6),
        chi2_per_valid=float(np.mean((residual[J.g]*J.w[J.g])**2)),
        planet_rms_ppm=float(np.sqrt(np.mean(spectrum**2))),planet_max_abs_ppm=float(np.max(np.abs(spectrum))),
        response_trace=float(np.trace(info["response"])),planet_coefficients=n,
        information_eigen_min=float(eigen.min()),information_eigen_max=float(eigen.max()),
        limitations="Local Gauss Newton; planet prior is fixed for single-prior diagnostics, otherwise selected predictively using transit holdouts. Full padded rest grid includes weakly supported edges. Covariance conditional on model and priors; not calibrated posterior. No truth or planetary template used. Observational fixed orbit; independent detector noise.")
    np.savez_compressed(a.output/"planet_blind.npz",planet_knots=knots,planet_coefficients_ppm=depth*1000,
        planet_wavelength_nm=np.exp(grid),planet_depth_ppm=spectrum,local_sigma_ppm=se,detector_sigma_ppm=ne,
        stellar_knots=J.knots,stellar_coefficients=c,stellar_wavelength_nm=np.exp(rest),stellar_flux=star,
        log_columns=q[:,:2],log_throughput=q[:,2] if J.fit_throughput else np.zeros(len(q)),residual_ppm=residual*1e6,valid=J.g,transit_weight=d["weight"],exposure_seed=d["seed"],
        display_depth_ppm=display,display_local_sigma_ppm=display_se,display_detector_sigma_ppm=display_ne,
        display_reference="mean over full rest grid" if J.fit_throughput else "absolute fitted coordinate",
        source_exposure=d["exposure"],native_pixel_count=d["native_pixel_count"],detector_edges_nm=edges,planet_precision=Rp.toarray(),**info)
    report["fit_throughput"]=J.fit_throughput
    from .observational_component_plots import save_components
    save_components(J,c,q,d,a.output,ids=np.arange(len(q)),status=status,planet=(np.exp(grid),display,display_se),pred=pred)
    (a.output/"summary.json").write_text(json.dumps(report,indent=2))
    print(json.dumps(report),flush=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(3,1,figsize=(12,9),layout="constrained")
    ax[0].plot(np.exp(rest),star); ax[0].set_ylabel("Stellar flux")
    ax[1].plot(np.exp(grid),display); ax[1].fill_between(np.exp(grid),display-display_se,display+display_se,alpha=.2)
    ax[1].axhline(0,color="k",lw=.6); ax[1].set_ylabel("Mean-relative depth [ppm]" if J.fit_throughput else "Planet depth [ppm]")
    ax[2].plot(np.exp(grid),display_se,label="Local curvature"); ax[2].plot(np.exp(grid),display_ne,label="Detector noise")
    ax[2].legend(); ax[2].set(xlabel="Planet rest vacuum nm",ylabel="Uncertainty [ppm]")
    fig.savefig(a.output/"planet_blind.png",dpi=150)
    plt.close(fig)
    if status=="stationarity_verified":
        if J.fit_throughput:
            (a.output/"spectral_quality.json").write_text(json.dumps(dict(status="not_applicable",reason="Broadband response QC is not valid for free throughput. Differential line-support QC not yet calibrated; display includes all wavelengths."),indent=2))
        else:
            from .native_spectral_quality import export_quality
            with np.load(a.output/"planet_blind.npz",allow_pickle=False) as saved:
                export_quality(saved,a.output)

    if status!="stationarity_verified": raise RuntimeError("Uncertified joint fit")
    z=np.where(J.g,residual*J.w,np.nan)
    def lag(z,k,axis):
        a,b=(z[:,:-k],z[:,k:]) if axis==1 else (z[:-k],z[k:])
        good=np.isfinite(a)&np.isfinite(b)
        if good.sum()<2: return None
        a,b=a[good],b[good]
        return float(np.corrcoef(a,b)[0,1]) if min(a.std(),b.std())>0 else None
    noise=dict(floored_valid_fraction=float(np.mean(J.raw_sigma[J.g]<1e-6)),nights=[])
    for night in a.seeds:
        ix=(d["seed"]==night)&(d["weight"]==0); zz=z[ix]
        noise["nights"].append(dict(night=night,oot_standardized_power=float(np.nanmean(zz**2)),wavelength_lag_correlation=[lag(zz,k,1) for k in (1,2,4,8)],temporal_lag_correlation=[lag(zz,k,0) for k in (1,2,4,8)]))
    noise["limitations"]="In-sample OOT residual diagnostics only; not a calibrated detector covariance. Temporal lag counts OOT rows, not equal time intervals."
    (output/"noise_diagnostics.json").write_text(json.dumps(noise,indent=2))


if __name__=="__main__": main()
