"""Stationary, signed differential planet extraction on native detector pixels.

First-stage conditional extraction: OOT stellar spectrum fixed, physical
telluric and continuum nuisance projected locally. No planetary template
in the estimator. Legacy prebroadened simulations only. Synthetic truth
is used only to construct controls and after fitting for validation.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.linalg import cholesky_banded, cho_solve_banded
from .empirical_stellar import C, interpolation_matrix
from .joint_stellar_planet import native_row, configure_continuum, nuisance, load_oot, solve as solve_star
from .planet_validation import split_planet_delta, component_control
from .observing.spectral_processing import broaden_spectrum


def read_epoch(folder,wave,star,support,epoch):
    """No template argument: geometry and masks derive only from exports."""
    meta=json.loads((folder/"selection.json").read_text())
    if not meta.get("in_transit") or meta["sampling"]!="prebroadened" or not meta["sigma_exact"]:
        raise ValueError("Require exact-sigma in-transit legacy export")
    rows=[]
    for path in sorted(folder.glob("jax_*.npz")):
        with np.load(path,allow_pickle=False) as f:
            d={k:f[k] for k in f.files}
        if bool(d["oot_verified"]) or str(d["wavelength_medium"])!="air" or str(d["sampling"])!="prebroadened":
            raise ValueError("Invalid transit export")
        weight=float(d["transit_weight"])
        if not 0<weight<=1: raise ValueError("Invalid transit weight")
        obs=np.exp(d["centers"])
        rest=obs/(1+float(d["stellar_rv"])/C)
        prest=obs/(1+float(d["planet_rv"])/C)
        j=np.clip(np.searchsorted(wave,rest)-1,0,len(wave)-2)
        mask=(d["train"]|d["hold"])&(rest>=wave[0])&(rest<=wave[-1])&support[j]&support[j+1]
        mask &= np.isfinite(d["y"])&np.isfinite(d["sigma"])&(d["sigma"]>0)
        if mask.sum()<30: raise ValueError("Insufficient supported pixels "+str(path))
        tau=d["tau_native"] if "tau_native" in d else np.stack([np.interp(obs,np.exp(d["x"]),t) for t in d["tau"]])
        d.update(mask=mask,rest=rest,planet_rest=prest,tau_native=tau,
                 planet_delta=np.zeros(len(obs)),path=str(path),epoch=epoch)
        for key in ("x","tau","edges","centers"): d.pop(key,None)
        rows.append(d)
    if not rows: raise ValueError("No transit exports")
    return rows


def synthetic_inputs(data,model,manifest,bounds,component,noisy,noise_seed,seed,order):
    """Isolated simulation adapter. Does not pass truth to the estimator."""
    from astropy.io import fits
    if manifest.get("noise_model")!="constant" or manifest.get("observer_frame_stellar_input") is not False:
        raise ValueError("Unsupported synthetic control")
    with fits.open(model) as f:
        pw,pf=broaden_spectrum(np.asarray(f[1].data,float),np.asarray(f[2].data,float),
                              resolution=float(data[0]["resolution"]))
    for d in data:
        if float(d["resolution"])!=float(data[0]["resolution"]):
            raise ValueError("Mixed resolution within epoch")
        p=d["planet_rest"]
        if p.min()<pw[0] or p.max()>pw[-1]: raise ValueError("Truth coverage")
        d["planet_delta"]=float(d["transit_weight"])*(np.interp(p,pw,pf)-1)
        components,baseline=split_planet_delta(d,pw,pf,bounds)
        component_control(d,float(manifest["constant_snr"]),components,component,"null",
                          noisy,noise_seed,seed,order)
    return pw,pf,baseline


def prepare_rows(data,wave,grid,rv_offset=0.):
    rows=[]
    for d in data:
        mask=d["mask"]
        r=native_row(d,wave,mask)
        rest=d["planet_rest"][mask]*(1+float(d["planet_rv"])/C)/(1+(float(d["planet_rv"])+rv_offset)/C)
        r.update(B=interpolation_matrix(grid,rest),weight=float(d["transit_weight"]),
                 epoch=d["epoch"],time=float(d["mid_jd_utc"]),exposure=int(d["exposure"]),
                 planet_rv=float(d["planet_rv"]),stellar_rv=float(d["stellar_rv"]),
                 native_pixel=np.flatnonzero(mask))
        rows.append(r)
    configure_continuum(rows,"constrained")
    return rows


def projected_system(rows,star,depth):
    """Return sparse unprojected normal matrix and low-rank nuisance
    correction factors. Depth coordinates are ppm. Refit nuisance exactly
    at current depth; projected local curvature includes Gaussian priors.
    """
    n=len(depth); H=sparse.csr_matrix((n,n)); rhs=np.zeros(n); blocks=[]; objective=0.
    for r in rows:
        B=r["B"]; w=r["weight"]
        r["delta"]=-w*(B@depth)*1e-6
        res=nuisance(r,star,1.)
        objective+=float(res@res)
        base=(r["S"]@star)*r["factor"]*np.exp(r["X"]@r["q"])/r["sigma"]
        A=B.multiply((-w*1e-6*base)[:,None]).tocsr()
        m=len(base); prior=r["prior"]; penalized=prior>0
        J=np.vstack(((base*(1+r["delta"]))[:,None]*r["X"],np.diag(prior)[penalized]))
        # Active nuisance bounds: conditional local derivative.
        free=(r["q"]>r["lo"]+1e-7)&(r["q"]<r["hi"]-1e-7)
        J=J[:,free]
        if J.shape[1]:
            U,s,_=np.linalg.svd(J,full_matrices=False)
            Q=U[:,s>s[0]*1e-10] if s[0]>0 else U[:,:0]
            V=np.asarray(A.T@Q[:m])
            rhs-=A.T@res[:m]-V@(Q.T@res)
            blocks.append(V)
        else:
            rhs-=A.T@res[:m]
        H+=A.T@A
    return H,rhs,blocks,objective


def dense_profile(H,blocks):
    """Small per-order pilot: exact dense Schur complement, bounded size."""
    out=H.toarray()
    for start in range(0,len(blocks),64):
        V=np.concatenate(blocks[start:start+64],axis=1)
        out-=V@V.T
    return (out+out.T)*.5


def solve_spectrum(rows,star,n,smooth,anchor,iterations=8,tol=.005,initial_depth=None):
    from scipy.linalg import cho_factor,cho_solve
    if n<3: raise ValueError("Need at least three planetary nodes")
    if n>3000: raise ValueError("Pilot dense covariance limited to 3000 nodes; increase --dv")
    D=sparse.diags([1.,-2.,1.],[0,1,2],shape=(n-2,n))
    # Prior widths specified in ppm, not flux units.
    R=(D.T@D/smooth**2+sparse.eye(n)/anchor**2).toarray()
    depth=np.zeros(n) if initial_depth is None else np.asarray(initial_depth,float).copy()
    history=[]; converged=False
    for i in range(iterations+1):
        H,b,blocks,obj=projected_system(rows,star,depth)
        K=dense_profile(H,blocks)
        cost=obj+float(depth@R@depth)
        history.append(cost)
        fac=cho_factor(K+R,check_finite=True)
        step=cho_solve(fac,b-R@depth)
        predicted=float((b-R@depth)@step)
        print(f"  iteration {i}: objective={cost:.9f}, predicted decrease={predicted:.6g}, max step={np.max(np.abs(step)):.3g} ppm",flush=True)
        if 0<=predicted<tol:
            converged=True; break
        if i==iterations: break
        # The multiplicative model is nearly linear at ppm amplitudes;
        # nevertheless require an actual objective decrease.
        oldq=[r["q"].copy() for r in rows]
        for k in range(12):
            trial=depth+step*2.**(-k)
            if np.max(np.abs(trial))>1e5: continue
            value=float(trial@R@trial)
            for r,q in zip(rows,oldq):
                r["q"]=q.copy()
                r["delta"]=-r["weight"]*(r["B"]@trial)*1e-6
                res=nuisance(r,star,1.)
                value+=float(res@res)
            if value<cost: depth=trial; break
        else: raise RuntimeError("Template-free step failed")
    covariance=cho_solve(fac,np.eye(n))
    response=covariance@K
    # Augmented-likelihood sandwich: treats nuisance prior pseudo-data
    # as random too; not a calibrated repeated-detector-noise covariance.
    noise_covariance=response@covariance
    return dict(depth=depth,information=K,covariance=covariance,response=response,
                augmented_noise_covariance=(noise_covariance+noise_covariance.T)*.5,
                history=history,converged=converged,prior_precision=R)


def alternate(oot,rows,star,support,n,smooth,anchor,stellar_smooth,stellar_anchor,
              cycles=12,iterations=8,tol=.005,star_iterations=30,checkpoint=None):
    """Block coordinate MAP refinement, with fixed OOT normalization gauge.

    Both blocks optimize the same penalized objective. Conditional planet
    covariance is deliberately labelled; alternating convergence is not a
    joint Hessian or a proof of global stationarity.
    """
    from .empirical_stellar import regularizer
    gauge=support.astype(float)/support.sum()
    target=float(gauge@np.log(star))
    L=regularizer(len(star),stellar_smooth,stellar_anchor)
    depth=np.zeros(n); history=[]; converged=False
    def stellar_penalty(s):
        z=L@np.log(s)
        return float(z@z)
    def oot_cost(s):
        return sum(float(v@v) for v in (nuisance(r,s,1.) for r in oot))
    result=solve_spectrum(rows,star,n,smooth,anchor,iterations,tol,depth)
    if not result["converged"]: raise RuntimeError("Initial planet block failed")
    depth=result["depth"]
    previous=result["history"][-1]+oot_cost(star)+stellar_penalty(star)
    history.append(dict(cycle=0,objective=previous))
    for cycle in range(1,cycles+1):
        for r in rows: r["delta"]=-r["weight"]*(r["B"]@depth)*1e-6
        star,cost,_,ok=solve_star(oot+rows,star,1.,stellar_smooth,stellar_anchor,
            star_iterations,tol,log_space=True,gauge=gauge,gauge_target=target)
        if not ok: raise RuntimeError("Stellar block failed to converge")
        result=solve_spectrum(rows,star,n,smooth,anchor,iterations,tol,depth)
        if not result["converged"]: raise RuntimeError("Planet block failed")
        new=result["depth"]
        total=result["history"][-1]+oot_cost(star)+stellar_penalty(star)
        decrease=previous-total
        history.append(dict(cycle=cycle,objective=total,decrease=decrease,
                            max_planet_change_ppm=float(np.max(np.abs(new-depth)))))
        print("  alternating",json.dumps(history[-1]),flush=True)
        if decrease < -tol: raise RuntimeError("Alternating objective increased")
        depth=new
        if checkpoint is not None: checkpoint(star,depth,history)
        if abs(decrease)<tol:
            converged=True; break
        previous=total
    result.update(converged=converged,alternating_history=history)
    return star,result


def read_stellar_truth(paths,wave):
    curves=[]
    for path in paths:
        with np.load(path,allow_pickle=False) as f:
            if str(f["wavelength_medium"])!="air": raise ValueError("Wrong stellar truth medium")
            x=f["wavelength_nm"]; y=f["flux"]
        if x[0]>wave[0] or x[-1]<wave[-1]: raise ValueError("Stellar truth coverage")
        v=np.interp(wave,x,y)
        curves.append(v/np.median(v))
    if not all(np.allclose(v,curves[0],rtol=1e-7,atol=1e-9) for v in curves):
        raise ValueError("Stationary stellar truth differs across epochs")
    return curves[0]


def plot_result(path,grid,result,truth,label,truth_label="Injected POSEIDON (differential)"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    d=result["depth"]; sigma=np.sqrt(np.maximum(0,np.diag(result["covariance"])))
    info=np.diag(result["information"]); response=result["response"]
    fig,ax=plt.subplots(3,1,figsize=(14,8),sharex=True,layout="constrained",
                        gridspec_kw={"height_ratios":[3,2,1]})
    if truth is not None:
        ax[0].plot(grid,truth,color=".6",lw=.8,label=truth_label)
        filtered=response@truth
        ax[0].plot(grid,filtered,color=".25",lw=1,label=("Joint" if result.get("joint_curvature_used",False) else "Conditional")+" response × injected truth")
        ax[1].plot(grid,d-filtered,".",ms=2,color="tab:purple")
        ax[1].set_ylabel("Recovered − expected (ppm)")
    else:
        ax[1].plot(grid,d/sigma,".",ms=2,color="tab:purple")
        ax[1].set_ylabel("Depth / curvature sigma")
    ax[0].fill_between(grid,d-sigma,d+sigma,color="tab:purple",alpha=.14,label=("Joint" if result.get("joint_curvature_used",False) else "Conditional")+" curvature ±1σ")
    ax[0].plot(grid,d,".",ms=2,color="tab:purple",label="Template-free absorption")
    ax[0].axhline(0,color=".6",lw=.7); ax[0].set_ylabel("Differential absorption (ppm)")
    ax[0].legend(ncol=2,fontsize=9); ax[0].set_title(label)
    ax[1].axhline(0,color=".6",lw=.7)
    ax[2].plot(grid,np.maximum(0,info),".",ms=2); ax[2].set_ylabel("Local information")
    ax[2].set_xlabel("Planet rest-frame air wavelength (nm)")
    fig.savefig(path,dpi=180); plt.close(fig)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--sim",type=Path,required=True)
    p.add_argument("--planet",required=True)
    p.add_argument("--seeds",type=int,nargs="+",default=[4,5])
    p.add_argument("--orders",type=int,nargs="+",default=[6])
    p.add_argument("--stellar-fit-name",default="stellar_selected")
    p.add_argument("--component",choices=("observed","differential","broadband","null"),default="observed")
    p.add_argument("--noisy",action="store_true")
    p.add_argument("--noise-seed",type=int,default=2001)
    p.add_argument("--dv",type=float,default=3.)
    p.add_argument("--stellar-window-nm",type=float,nargs=2,help="Crop stellar grid by a predetermined wavelength interval; planet grid follows native coverage")
    p.add_argument("--diagnostic-weight-scale",type=float,default=1.,help="Synthetic-only information stress test: divide sigma by this factor, do not change flux")
    p.add_argument("--direct-joint",action="store_true",help="Start simultaneous GN from empirical star and zero planet, without alternating warm-up")
    p.add_argument("--smooth-ppm",type=float,default=300.)
    p.add_argument("--anchor-ppm",type=float,default=1000.)
    p.add_argument("--rv-offset",type=float,default=0.)
    p.add_argument("--iterations",type=int,default=8)
    p.add_argument("--stellar-mode",choices=("fixed","truth","joint"),default="fixed")
    p.add_argument("--oot-noiseless",action="store_true")
    p.add_argument("--joint-curvature",action="store_true",help="Propagate stellar and exposure nuisance freedom through local joint curvature")
    p.add_argument("--holdout-stride",type=int,default=0,help="Hold out every Nth transit exposure within each epoch; score separate pixel blocks")
    p.add_argument("--simultaneous",action="store_true")
    p.add_argument("--joint-tol",type=float,default=.0005)
    p.add_argument("--joint-iterations",type=int,default=6)
    p.add_argument("--cycles",type=int,default=12)
    p.add_argument("--star-iterations",type=int,default=30)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args(argv)
    if not np.isfinite([a.dv,a.smooth_ppm,a.anchor_ppm,a.rv_offset]).all() or min(a.dv,a.smooth_ppm,a.anchor_ppm)<=0 or a.iterations<1: p.error("Invalid solver settings")
    if a.noisy and a.component=="observed": p.error("--noisy applies only to synthetic controls")
    if len(set(a.orders))!=len(a.orders) or len(set(a.seeds))!=len(a.seeds): p.error("Duplicate orders or seeds")
    if a.holdout_stride and (a.holdout_stride<3 or a.stellar_mode!="joint" or a.component!="observed"): p.error("Holdout requires observed joint fit and stride >=3")
    if not np.isfinite(a.diagnostic_weight_scale) or a.diagnostic_weight_scale<=0: p.error("Invalid diagnostic weight scale")
    if a.diagnostic_weight_scale!=1 and a.component!="observed": p.error("Use prepared synthetic observations for weight stress tests")
    if a.stellar_window_nm is not None and (not np.isfinite(a.stellar_window_nm).all() or not 0<a.stellar_window_nm[0]<a.stellar_window_nm[1]): p.error("Invalid stellar window")
    if a.direct_joint and not a.simultaneous: p.error("Direct joint requires simultaneous refinement")
    if a.simultaneous and not a.joint_curvature: p.error("Simultaneous refinement requires --joint-curvature")
    if not np.isfinite(a.joint_tol) or a.joint_tol<=0 or a.joint_iterations<1: p.error("Invalid joint tolerance")
    if a.joint_curvature and a.stellar_mode!="joint": p.error("Joint curvature requires joint stellar mode")
    if a.stellar_mode=="truth" and a.component=="observed": p.error("Truth star is synthetic-control only")
    if a.oot_noiseless and (a.stellar_mode!="joint" or a.component=="observed"): p.error("Noiseless OOT requires joint synthetic control")
    if min(a.cycles,a.star_iterations)<1: p.error("Invalid alternating settings")
    a.output.mkdir(parents=True,exist_ok=False)
    report=dict(settings={k:str(v) if isinstance(v,Path) else v for k,v in vars(a).items()},orders={},
                limitations="Stationary shared spectrum; fixed, truth-control or alternating star; local Gauss-Newton curvature; stellar freedom included only with --joint-curvature; no full nonlinear posterior; legacy prebroadened simulation; regularized continuum gauge; synthetic controls use injection truth only outside estimator.")
    for order in a.orders:
        folder=a.root/f"order_{order}"; fitdir=folder/a.stellar_fit_name
        settings=json.loads((fitdir/"fit.json").read_text())["settings"]
        with np.load(fitdir/"stellar.npz",allow_pickle=False) as f:
            wave=f["wavelength_nm"]; star=f["flux"]; info=f["diagonal_information"]
            if str(f["sampling"])!="prebroadened" or str(f["wavelength_medium"])!="air": raise ValueError("Wrong stellar convention")
        # Freeze the support threshold on the full original stellar grid.
        support=info>float(settings["min_information_fraction"])*info.max()
        if a.stellar_window_nm is not None:
            lo,hi=a.stellar_window_nm
            keep=(wave>=lo)&(wave<=hi)
            if keep.sum()<30: raise ValueError("Too few stellar nodes in window")
            wave,star,info,support=(v[keep].copy() for v in (wave,star,info,support))
        if not support.any(): raise ValueError("No supported stellar nodes in window")
        initial_star=star.copy()
        data=[]; truths=[]; oot=[]; stellar_truth_paths=[]
        for seed in a.seeds:
            run=a.sim/f"seed_{seed:04d}"; transit=folder/f"transit_seed_{seed:04d}"
            meta=json.loads((transit/"selection.json").read_text())
            if Path(meta["run"]).resolve()!=run.resolve() or int(meta["order"])!=order: raise ValueError("Provenance mismatch")
            ds=read_epoch(transit,wave,star,support,seed)
            if a.stellar_mode=="truth": stellar_truth_paths.append(run/"truth"/"stellar_prebroadened.npz")
            if a.stellar_mode=="joint":
                extra=load_oot(folder/f"oot_seed_{seed:04d}",wave)
                if a.oot_noiseless:
                    manifest=json.loads((run/"run_manifest.json").read_text())
                    if manifest.get("noise_model")!="constant" or manifest.get("observer_frame_stellar_input") is not False: raise ValueError("Unsupported OOT control")
                    for row in extra: row["y"]=row["sigma"]*float(manifest["constant_snr"])
                oot.extend(extra)
            if a.component!="observed":
                truths.append(synthetic_inputs(ds,run/f"{a.planet}.fits",json.loads((run/"run_manifest.json").read_text()),
                                               (wave[0],wave[-1]),a.component,a.noisy,a.noise_seed,seed,order))
            data.extend(ds)
        # Grid depends exclusively on wavelength coverage and recovery RV.
        lo=min(np.log(d["planet_rest"][d["mask"]].min()*(1+float(d["planet_rv"])/C)/(1+(float(d["planet_rv"])+a.rv_offset)/C)) for d in data)
        hi=max(np.log(d["planet_rest"][d["mask"]].max()*(1+float(d["planet_rv"])/C)/(1+(float(d["planet_rv"])+a.rv_offset)/C)) for d in data)
        grid=np.exp(np.linspace(lo-1e-10,hi+1e-10,int(np.ceil((hi-lo)*C/a.dv))+1))
        rows=prepare_rows(data,wave,grid,a.rv_offset)
        if a.diagnostic_weight_scale!=1:
            for row in oot+rows: row["sigma"]=row["sigma"]/a.diagnostic_weight_scale
        del data
        held=[]
        if a.holdout_stride:
            counts={}
            train=[]
            for row in rows:
                k=counts.get(row["epoch"],0); counts[row["epoch"]]=k+1
                (held if k%a.holdout_stride==0 else train).append(row)
            rows=train
            if not rows or not held: raise ValueError("Empty split")
        print(f"Order {order}: {len(rows)} exposures, {len(grid)} planet nodes",flush=True)
        out=a.output/f"order_{order}"; out.mkdir()
        if a.stellar_mode=="truth": star=read_stellar_truth(stellar_truth_paths,wave)
        if a.stellar_mode=="joint":
            configure_continuum(oot,"constrained")
            def checkpoint(s,d,h):
                tmp=out/"alternating_checkpoint.tmp.npz"
                np.savez_compressed(tmp,stellar_flux=s,depth=d,history=json.dumps(h))
                tmp.replace(out/"alternating_checkpoint.npz")
            if a.direct_joint:
                n=len(grid)
                if not 3<=n<=3000: raise ValueError("Direct dense pilot requires 3–3000 planetary nodes")
                D=sparse.diags([1.,-2.,1.],[0,1,2],shape=(n-2,n))
                R=(D.T@D/a.smooth_ppm**2+sparse.eye(n)/a.anchor_ppm**2).toarray()
                result=dict(depth=np.zeros(n),prior_precision=R,history=[],converged=True)
            else:
                star,result=alternate(oot,rows,star,support,len(grid),a.smooth_ppm,a.anchor_ppm,
                    float(settings["smooth"]),float(settings.get("anchor",.3)),a.cycles,a.iterations,
                    star_iterations=a.star_iterations,checkpoint=checkpoint)
        else:
            result=solve_spectrum(rows,star,len(grid),a.smooth_ppm,a.anchor_ppm,a.iterations)
        if a.joint_curvature:
            if not result["converged"]: raise RuntimeError("Alternating fit not converged; refusing joint uncertainty calculation")
            from .template_free_curvature import joint_curvature
            args=(support,float(settings["smooth"]),float(settings.get("anchor",.3)),result["prior_precision"])
            if a.simultaneous:
                from .template_free_curvature import refine_joint
                star,depth,joint,hist,ok=refine_joint(oot,rows,star,result["depth"],*args,tol=a.joint_tol,iterations=a.joint_iterations)
                result.update(depth=depth,converged=ok,simultaneous_history=hist)
                if a.direct_joint: result["history"]=[v["objective"] for v in hist]
                # Recompute conditional comparison at the final joint point.
                from scipy.linalg import cho_factor,cho_solve
                P=joint["conditional_information"]
                result["covariance"]=cho_solve(cho_factor(P+result["prior_precision"]),np.eye(len(depth)))
                result["response"]=result["covariance"]@P
            else:
                joint=joint_curvature(oot,rows,star,result["depth"],*args)
                joint.pop("stellar_step"); joint.pop("planet_step")
            result["conditional_covariance"]=result["covariance"]
            result["conditional_response"]=result["response"]
            result.pop("augmented_noise_covariance",None)
            result.update(joint)
            result["joint_curvature_used"]=True
        if a.joint_curvature:
            from .template_free_modes import mode_summary
            eigenvalues,modes=mode_summary(result["information"])
            result["information_eigenvalues"]=eigenvalues
            (out/"information_modes.json").write_text(json.dumps(modes,indent=2))
        predictive=None
        if held:
            from .template_free_predict import score_heldout
            predictive=score_heldout(held,star,result["depth"])
            (out/"predictive.json").write_text(json.dumps(predictive,indent=2))
        truth=None
        if truths and a.rv_offset==0:
            curves=[]
            for pw,pf,b in truths:
                v=-1e6*(np.interp(grid,pw,pf)-1-b) if a.component=="differential" else np.zeros(len(grid))
                curves.append(v)
            if not all(np.allclose(v,curves[0],atol=1e-3,rtol=1e-5) for v in curves): raise ValueError("Epoch truth differs; stationary validation inappropriate")
            truth=curves[0]
            # Preserve the actual injected baseline; response accounts for
            # regularization and weak continuum gauge information.
        np.savez_compressed(out/"stellar_spectrum.npz",wavelength_nm=wave,flux=star,initial_flux=initial_star,support=support)
        from .joint_pixel_plots import plot_stellar_pixels
        plot_stellar_pixels(out/"stellar_recovery.png",wave,initial_star,star,support,f"Order {order} | {a.stellar_mode}")
        arrays={k:v for k,v in result.items() if k not in ("history","converged","alternating_history","simultaneous_history")}
        np.savez_compressed(out/"planet_spectrum.npz",wavelength_nm=grid,**arrays,
                            **({"truth_ppm":truth,"expected_ppm":result["response"]@truth} if truth is not None else {}))
        np.savez_compressed(out/"exposures.npz",epoch=[r["epoch"] for r in rows],time_jd_utc=[r["time"] for r in rows],
                            exposure=[r["exposure"] for r in rows],transit_weight=[r["weight"] for r in rows],
                            planet_rv=[r["planet_rv"] for r in rows],stellar_rv=[r["stellar_rv"] for r in rows])
        plot_result(out/"planet_recovery.png",grid,result,truth,f"Order {order} | {a.component} | converged={result['converged']}")
        report["orders"][str(order)]=dict(n_exposures=len(rows),n_nodes=len(grid),history=result["history"],alternating_history=result.get("alternating_history",[]),converged=result["converged"],
            rms_ppm=float(np.sqrt(np.mean(result["depth"]**2))),effective_dof=float(np.trace(result["response"])),
            median_curvature_sigma_ppm=float(np.median(np.sqrt(np.diag(result["covariance"])))),
            predictive=predictive,simultaneous_history=result.get("simultaneous_history",[]),joint_curvature_used=a.joint_curvature,joint_predicted_decrease=result.get("joint_predicted_decrease"),
            diagnostic_weight_scale=a.diagnostic_weight_scale,stellar_window_nm=a.stellar_window_nm,
            median_detector_sigma_ppm=float(np.median(np.sqrt(np.maximum(0,np.diag(result["detector_noise_covariance"]))))) if a.joint_curvature else None)
        (a.output/"summary.json").write_text(json.dumps(report,indent=2))
    return 0 if all(v["converged"] for v in report["orders"].values()) else 1


if __name__=="__main__":
    raise SystemExit(main())
