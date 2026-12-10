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
from .joint_stellar_planet import native_row, configure_continuum, nuisance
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


def solve_spectrum(rows,star,n,smooth,anchor,iterations=8,tol=.005):
    from scipy.linalg import cho_factor,cho_solve
    if n<3: raise ValueError("Need at least three planetary nodes")
    if n>3000: raise ValueError("Pilot dense covariance limited to 3000 nodes; increase --dv")
    D=sparse.diags([1.,-2.,1.],[0,1,2],shape=(n-2,n))
    # Prior widths specified in ppm, not flux units.
    R=(D.T@D/smooth**2+sparse.eye(n)/anchor**2).toarray()
    depth=np.zeros(n); history=[]; converged=False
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


def plot_result(path,grid,result,truth,label):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    d=result["depth"]; sigma=np.sqrt(np.maximum(0,np.diag(result["covariance"])))
    info=np.diag(result["information"]); response=result["response"]
    fig,ax=plt.subplots(3,1,figsize=(14,8),sharex=True,layout="constrained",
                        gridspec_kw={"height_ratios":[3,2,1]})
    if truth is not None:
        ax[0].plot(grid,truth,color=".6",lw=.8,label="Injected POSEIDON (differential)")
        filtered=response@truth
        ax[0].plot(grid,filtered,color=".25",lw=1,label="Expected reconstruction (response applied)")
        ax[1].plot(grid,d-filtered,".",ms=2,color="tab:purple")
        ax[1].set_ylabel("Recovered − expected (ppm)")
    else:
        ax[1].plot(grid,d/sigma,".",ms=2,color="tab:purple")
        ax[1].set_ylabel("Depth / conditional sigma")
    ax[0].fill_between(grid,d-sigma,d+sigma,color="tab:purple",alpha=.14,label="Conditional curvature ±1σ")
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
    p.add_argument("--smooth-ppm",type=float,default=300.)
    p.add_argument("--anchor-ppm",type=float,default=1000.)
    p.add_argument("--rv-offset",type=float,default=0.)
    p.add_argument("--iterations",type=int,default=8)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args(argv)
    if not np.isfinite([a.dv,a.smooth_ppm,a.anchor_ppm,a.rv_offset]).all() or min(a.dv,a.smooth_ppm,a.anchor_ppm)<=0 or a.iterations<1: p.error("Invalid solver settings")
    if a.noisy and a.component=="observed": p.error("--noisy applies only to synthetic controls")
    if len(set(a.orders))!=len(a.orders) or len(set(a.seeds))!=len(a.seeds): p.error("Duplicate orders or seeds")
    a.output.mkdir(parents=True,exist_ok=False)
    report=dict(settings={k:str(v) if isinstance(v,Path) else v for k,v in vars(a).items()},orders={},
                limitations="Stationary shared spectrum; fixed OOT star; conditional local curvature only; no stellar uncertainty; legacy prebroadened simulation; regularized continuum gauge; synthetic controls use injection truth only outside estimator.")
    for order in a.orders:
        folder=a.root/f"order_{order}"; fitdir=folder/a.stellar_fit_name
        settings=json.loads((fitdir/"fit.json").read_text())["settings"]
        with np.load(fitdir/"stellar.npz",allow_pickle=False) as f:
            wave=f["wavelength_nm"]; star=f["flux"]; info=f["diagonal_information"]
            if str(f["sampling"])!="prebroadened" or str(f["wavelength_medium"])!="air": raise ValueError("Wrong stellar convention")
        support=info>float(settings["min_information_fraction"])*info.max()
        data=[]; truths=[]
        for seed in a.seeds:
            run=a.sim/f"seed_{seed:04d}"; transit=folder/f"transit_seed_{seed:04d}"
            meta=json.loads((transit/"selection.json").read_text())
            if Path(meta["run"]).resolve()!=run.resolve() or int(meta["order"])!=order: raise ValueError("Provenance mismatch")
            ds=read_epoch(transit,wave,star,support,seed)
            if a.component!="observed":
                truths.append(synthetic_inputs(ds,run/f"{a.planet}.fits",json.loads((run/"run_manifest.json").read_text()),
                                               (wave[0],wave[-1]),a.component,a.noisy,a.noise_seed,seed,order))
            data.extend(ds)
        # Grid depends exclusively on wavelength coverage and recovery RV.
        lo=min(np.log(d["planet_rest"][d["mask"]].min()*(1+float(d["planet_rv"])/C)/(1+(float(d["planet_rv"])+a.rv_offset)/C)) for d in data)
        hi=max(np.log(d["planet_rest"][d["mask"]].max()*(1+float(d["planet_rv"])/C)/(1+(float(d["planet_rv"])+a.rv_offset)/C)) for d in data)
        grid=np.exp(np.linspace(lo-1e-10,hi+1e-10,int(np.ceil((hi-lo)*C/a.dv))+1))
        rows=prepare_rows(data,wave,grid,a.rv_offset)
        print(f"Order {order}: {len(rows)} exposures, {len(grid)} planet nodes",flush=True)
        result=solve_spectrum(rows,star,len(grid),a.smooth_ppm,a.anchor_ppm,a.iterations)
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
        out=a.output/f"order_{order}"; out.mkdir()
        arrays={k:v for k,v in result.items() if k not in ("history","converged")}
        np.savez_compressed(out/"planet_spectrum.npz",wavelength_nm=grid,**arrays,
                            **({"truth_ppm":truth,"expected_ppm":result["response"]@truth} if truth is not None else {}))
        np.savez_compressed(out/"exposures.npz",epoch=[r["epoch"] for r in rows],time_jd_utc=[r["time"] for r in rows],
                            exposure=[r["exposure"] for r in rows],transit_weight=[r["weight"] for r in rows],
                            planet_rv=[r["planet_rv"] for r in rows],stellar_rv=[r["stellar_rv"] for r in rows])
        plot_result(out/"planet_recovery.png",grid,result,truth,f"Order {order} | {a.component} | converged={result['converged']}")
        report["orders"][str(order)]=dict(n_exposures=len(rows),n_nodes=len(grid),history=result["history"],converged=result["converged"],
            rms_ppm=float(np.sqrt(np.mean(result["depth"]**2))),effective_dof=float(np.trace(result["response"])),
            median_conditional_sigma_ppm=float(np.median(np.sqrt(np.diag(result["covariance"])))))
        (a.output/"summary.json").write_text(json.dumps(report,indent=2))
    return 0 if all(v["converged"] for v in report["orders"].values()) else 1


if __name__=="__main__":
    raise SystemExit(main())
