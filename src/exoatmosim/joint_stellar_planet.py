"""Joint native-center stellar/planet inference for legacy simulations.

Variable projection via sparse Gauss-Newton with per-exposure nuisance
elimination. The stellar regularizer is fixed from OOT selection. No
stellar truth is used. Only OOT training pixels and frozen transit masks
enter the fit. This is penalized profiling, not posterior marginalization.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.linalg import solve_banded
from scipy.optimize import least_squares
from .empirical_stellar import C, interpolation_matrix, regularizer
from .joint_planet_recovery import load_epoch
from .planet_validation import synthetic_control, split_planet_delta, component_control


def native_row(d,wave,mask):
    """Prepare a compact row, retaining only selected detector pixels."""
    rest=d["rest"][mask]
    S=interpolation_matrix(wave,rest)
    free=d["free"]
    tau=d["tau_native"][:,mask]
    fixed=d["columns"].copy()
    fixed[free]=0
    X=np.column_stack((-float(d["airmass"])*tau[free].T,d["design"][mask]))
    factor=float(d["scale"])*np.exp(-float(d["airmass"])*(fixed@tau))
    n=len(free); m=d["design"].shape[1]
    lo=np.r_[np.zeros(n),-10.,np.full(m-1,-2.)]
    hi=np.r_[np.full(n,30.),10.,np.full(m-1,2.)]
    q=np.clip(np.r_[d["columns"][free],np.zeros(m)],lo+1e-8,hi-1e-8)
    return dict(S=S,X=X,factor=factor,y=d["y"][mask],sigma=d["sigma"][mask],
                delta=d["planet_delta"][mask],q=q,lo=lo,hi=hi,n=n,scale=float(d["scale"]),
                transit=bool(float(d.get("transit_weight",0.))>0 or np.any(d["planet_delta"])),path=d["path"],
                observed=rest*(1+float(d.get("stellar_rv",0.))/C),rest=rest,
                fixed_transmission=factor/float(d["scale"]))


def configure_continuum(rows,mode,constant_sigma=1.,shape_sigma=.3,reference_star=None):
    """C0: one fixed order-wide flux unit, no exposure-dependent throughput.
    C1: free log continuum with the original OOT Gaussian widths.
    Legacy: unpenalized continuum and linear-flux regularization.
    """
    common_scale=1.
    if mode=="fixed":
        if reference_star is None:
            raise ValueError("Fixed continuum requires OOT reference spectrum")
        # Estimate a single numerical flux unit from OOT training pixels.
        # This is not a fitted exposure-specific continuum and is identical
        # at every trial amplitude. No simulated stellar truth is read.
        ratios=[]
        for row in rows:
            if row["transit"]: continue
            n=row["n"]
            transmission=(row["factor"]/row["scale"])*np.exp(row["X"][:,:n]@row["q"][:n])
            model=(row["S"]@reference_star)*transmission
            valid=np.isfinite(model)&(model>0)&np.isfinite(row["y"])&(row["y"]>0)
            if valid.any():
                ratios.append(float(np.median(row["y"][valid]/model[valid])))
        if not ratios: raise ValueError("No OOT flux scale estimates")
        common_scale=float(np.median(ratios))
        if not np.isfinite(common_scale) or common_scale<=0:
            raise ValueError("Invalid common flux unit")
        scales=np.array([row["scale"] for row in rows])
        print(f"  C0 common flux unit={common_scale:.9g}; export scale min/median/max={scales.min():.9g}/{np.median(scales):.9g}/{scales.max():.9g}",flush=True)
    for row in rows:
        n=row["n"]
        if mode=="fixed":
            row["factor"]=row["factor"]/row["scale"]*common_scale
            for key in ("q","lo","hi"):
                row[key]=row[key][:n].copy()
            row["X"]=row["X"][:,:n].copy()
        row["prior"]=np.zeros(len(row["q"]))
        if mode=="constrained":
            row["prior"][n:]=np.r_[1/constant_sigma,np.full(len(row["q"])-n-1,1/shape_sigma)]
    return common_scale


def nuisance(row,star,alpha):
    S,X=row["S"],row["X"]
    base=(S@star)*(1+alpha*row["delta"])*row["factor"]/row["sigma"]
    y=row["y"]/row["sigma"]
    if np.any(base<=0): raise ValueError("Nonpositive flux factor")
    prior=row.get("prior",np.zeros(len(row["q"])))
    penalized=prior>0
    def fun(q): return np.r_[base*np.exp(X@q)-y,(prior*q)[penalized]]
    def jac(q): return np.vstack(((base*np.exp(X@q))[:,None]*X,np.diag(prior)[penalized]))
    if not len(row["q"]): return fun(row["q"])
    f=least_squares(fun,row["q"],jac=jac,bounds=(row["lo"],row["hi"]),
                    x_scale="jac",ftol=1e-11,xtol=1e-11,gtol=1e-9,max_nfev=200)
    if not f.success: raise RuntimeError(f"Nuisance fit failed {row['path']}: {f.message}")
    row["q"]=f.x
    return f.fun


def linearize(rows,star,alpha,L,anchor,fit_alpha,damping=0.,log_space=False,gauge=None):
    """Stack sparse blocks once; right-precondition by the banded unprojected
    normal matrix. The nuisance projection and least-squares objective are
    unchanged. Never form the dense projected normal matrix.
    """
    from scipy.linalg import cholesky_banded
    from scipy.sparse.linalg import LinearOperator
    if fit_alpha:
        raise ValueError("This solver profiles at fixed amplitude")
    n=len(star); blocks=[]; qs=[]; residuals=[]
    for row in rows:
        r=nuisance(row,star,alpha)
        X=row["X"]; mdata=len(row["y"]); p=r[:mdata]+row["y"]/row["sigma"]
        coeff=row["factor"]*np.exp(X@row["q"])/row["sigma"]
        A=row["S"].multiply((coeff*(1+alpha*row["delta"]))[:,None]).tocsr()
        active=(row["q"]-row["lo"]>1e-6)&(row["hi"]-row["q"]>1e-6)
        if log_space:
            A=A.multiply(star[None,:]).tocsr()
        prior=row.get("prior",np.zeros(len(row["q"])))
        penalized=prior>0
        if penalized.any():
            A=sparse.vstack((A,sparse.csr_matrix((int(penalized.sum()),n))),format="csr")
        J=np.vstack((p[:,None]*X,np.diag(prior)[penalized]))[:,active]
        if J.shape[1]:
            U,sv,_=np.linalg.svd(J,full_matrices=False)
            Q=U[:,sv>sv.max()*1e-10]
        else:
            Q=np.empty((len(r),0))
        blocks.append(A); qs.append(sparse.csr_matrix(Q))
        residuals.append(r-Q@(Q.T@r))
    A=sparse.vstack(blocks,format="csr")
    AT=A.T.tocsr()
    Q=sparse.block_diag(qs,format="csr")
    QT=Q.T.tocsr()
    LT=L.T.tocsr()
    H=(AT@A+LT@L).tocsr()
    D=sparse.diags(np.sqrt(damping*np.maximum(H.diagonal(),1e-12)),format='csr') if damping>0 else sparse.csr_matrix((0,n))
    H=H+D.T@D
    # Linear interpolation has two adjacent nodes; D2 regularization
    # extends the normal matrix to at most two off-diagonals.
    coo=H.tocoo()
    if np.any(np.abs(coo.row-coo.col)>2):
        raise ValueError("Unexpected stellar normal matrix bandwidth")
    upper=np.zeros((3,n))
    for k in range(3):
        upper[2-k,k:]=H.diagonal(k)
    R=cholesky_banded(upper,lower=False,check_finite=True)
    RT=np.zeros_like(R)
    for k in range(3):
        RT[k,:n-k]=R[2-k,k:]
    # Enforce gauge @ delta(log S) = 0 by orthogonal projection in
    # right-preconditioned coordinates, retaining the exact adjoint.
    normal=None
    if gauge is not None:
        normal=solve_banded((2,0),RT,gauge,check_finite=False)
        normal/=np.linalg.norm(normal)
    def tangent(v):
        return v if normal is None else v-normal*(normal@v)
    def unscale(v):
        return solve_banded((0,2),R,tangent(v),check_finite=False)
    def adjoint_scale(v):
        return tangent(solve_banded((2,0),RT,v,check_finite=False))
    def project(v):
        return v-Q@(QT@v)
    m=A.shape[0]
    def mv(v):
        x=unscale(v)
        return np.r_[project(A@x),L@x,D@x]
    def rm(v):
        return adjoint_scale(AT@project(v[:m])+LT@v[m:m+L.shape[0]]+D.T@v[m+L.shape[0]:])
    target=np.zeros(L.shape[0]) if log_space else np.r_[np.zeros(n-2),np.full(n,anchor)]
    residuals.append(L@(np.log(star) if log_space else star)-target)
    residuals.append(np.zeros(D.shape[0]))
    op=LinearOperator((m+L.shape[0]+D.shape[0],n),matvec=mv,rmatvec=rm,dtype=float)
    return op,np.concatenate(residuals),unscale


def objective_parts(rows,star,alpha,L,anchor,log_space=False,refit=True):
    z=np.log(star) if log_space else star-1.
    smooth_r=(L@z)[:len(star)-2]
    anchor_r=(L@z)[len(star)-2:]
    parts=dict(chi2_oot=0.,chi2_transit=0.,continuum_penalty=0.,
               smooth_penalty=float(smooth_r@smooth_r),anchor_penalty=float(anchor_r@anchor_r))
    for row in rows:
        if refit:
            r=nuisance(row,star,alpha)
        else:
            pred=(row["S"]@star)*(1+alpha*row["delta"])*row["factor"]*np.exp(row["X"]@row["q"])
            prior=row.get("prior",np.zeros(len(row["q"])))
            r=np.r_[(pred-row["y"])/row["sigma"],(prior*row["q"])[prior>0]]
        m=len(row["y"])
        parts["chi2_transit" if row["transit"] else "chi2_oot"]+=float(r[:m]@r[:m])
        parts["continuum_penalty"]+=float(r[m:]@r[m:])
    return parts


def objective(rows,star,alpha,L,anchor,log_space=False):
    return sum(objective_parts(rows,star,alpha,L,anchor,log_space).values())


def model_decrease(op,r,z):
    """Stable quadratic decrease without subtracting two large norms."""
    u=op@z
    return float(-2*(r@u)-u@u)


def solve(rows,initial,alpha,smooth,anchor,iterations=20,tol=.005,*,state=None,checkpoint=None,log_space=False,gauge=None,gauge_target=None):
    """Optimize at fixed alpha; require absolute objective convergence.

    The stopping tolerance is in chi-square units, not a fraction of the
    millions of pixels, since the amplitude interval uses delta chi-square=1.
    """
    from scipy.sparse.linalg import lsmr
    star=initial.copy(); L=regularizer(len(star),smooth,anchor)
    if log_space and np.any(star<=0): raise ValueError("Log stellar spectrum must be positive")
    if gauge is not None:
        star*=np.exp(gauge_target-gauge@np.log(star))
    cost=objective(rows,star,alpha,L,anchor,log_space); hist=[cost]
    print(f"  alpha={alpha:g}: initial objective {cost:.9f}",flush=True)
    # Levenberg-Marquardt damping is applied to increments only, not
    # to the physical objective. Adapt it using actual/predicted decrease.
    damping=1e-3 if state is None else float(state["damping"])
    if state is not None:
        hist=list(state["history"])
        if abs(hist[-1]-cost)>tol:
            raise ValueError(f"Checkpoint objective mismatch: {hist[-1]} vs {cost}")
        hist[-1]=cost
    for k in range(iterations):
        oldq=[d["q"].copy() for d in rows]
        accepted=False; stationary=False
        for attempt in range(12):
            for d,q in zip(rows,oldq): d["q"]=q.copy()
            print(f"  iteration {k+1}/{iterations}, damping={damping:.3g}, attempt={attempt+1}",flush=True)
            op,r,unscale=linearize(rows,star,alpha,L,anchor,False,damping=damping,log_space=log_space,gauge=gauge)
            sol=lsmr(op,-r,atol=1e-8,btol=1e-8,maxiter=max(2000,3*len(star)))
            if sol[1] not in (0,1,2,4,5): raise RuntimeError(f"Joint LSMR status {sol[1]}")
            step=unscale(sol[0])
            if log_space:
                if np.max(np.abs(step))>2.:
                    damping*=10.
                    continue
                trial=star*np.exp(step)
                if gauge is not None:
                    trial*=np.exp(gauge_target-gauge@np.log(trial))
                # Wide numerical safety bounds, not a normalization prior.
                if trial.min()<1e-6 or trial.max()>100.:
                    damping*=10.
                    continue
            else:
                trial=np.clip(star+step,.001,2.)
                if np.max(np.abs(trial-star-step))>1e-8:
                    damping*=10.
                    continue
            print(f"  LSMR iterations={sol[2]}, max physical flux increment={np.max(np.abs(trial-star)):.6g}",flush=True)
            predicted=model_decrease(op,r,sol[0])
            v=objective(rows,trial,alpha,L,anchor,log_space)
            decrease=cost-v
            ratio=decrease/predicted if predicted>0 else -np.inf
            print(f"  objective={v:.9f}, decrease={decrease:.6g}, predicted={predicted:.6g}, ratio={ratio:.4g}",flush=True)
            # A heavily damped increment cannot certify stationarity.
            # Check the full undamped local model before interpreting a
            # tiny reduction or a rounding-level rejection as convergence.
            if predicted<tol and abs(decrease)<tol:
                for d,q in zip(rows,oldq): d["q"]=q.copy()
                op0,r0,unscale0=linearize(rows,star,alpha,L,anchor,False,
                    damping=0.,log_space=log_space,gauge=gauge)
                check=lsmr(op0,-r0,atol=1e-10,btol=1e-10,maxiter=max(2000,3*len(star)))
                undamped=model_decrease(op0,r0,check[0])
                print(f"  stationarity check: undamped decrease={undamped:.9g}, LSMR status={check[1]}, max increment={np.max(np.abs(unscale0(check[0]))):.6g}",flush=True)
                if check[1] in (0,1,2,4,5) and 0<=undamped<tol:
                    # Checkpoint the current point, not the rejected trial.
                    v=objective(rows,star,alpha,L,anchor,log_space)
                    if abs(cost-v)<tol:
                        trial=star.copy(); step=np.zeros_like(star)
                        decrease=cost-v; predicted=undamped; ratio=1.
                        stationary=True; accepted=True
                        break
                # Restore the evaluated trial's nuisance optimum before
                # accepting it under the usual trust-region rule.
                v=objective(rows,trial,alpha,L,anchor,log_space)
                decrease=cost-v
                ratio=decrease/predicted if predicted>0 else -np.inf
            if decrease>=0 and ratio>.1:
                accepted=True
                break
            damping*=10.
        if not accepted:
            for d,q in zip(rows,oldq): d["q"]=q
            raise RuntimeError(f"Damped joint step failed at alpha={alpha:g}, iteration={len(hist)}, objective={cost:.9f}, damping={damping:.3g}; inspect preceding diagnostics; checkpoint preserved")
        hist.append(v)
        star,cost=trial,v
        # Preserve the original convergence criterion.
        converged=stationary
        if ratio>.75:
            damping=max(1e-10,damping/5.)
        elif ratio<.25:
            damping*=2.
        co=np.stack([d["q"][d["n"]:] for d in rows])
        diag=dict(iteration=len(hist)-1,objective=cost,decrease=decrease,
                  predicted=predicted,ratio=ratio,damping=damping,stationarity_verified=stationary,
                  max_increment=float(np.max(np.abs(step))),
                  step_coordinates="log_flux" if log_space else "flux",
                  stellar_min=float(star.min()),stellar_median=float(np.median(star)),
                  stellar_max=float(star.max()),continuum_mean=co.mean(axis=0).tolist(),
                  continuum_std=co.std(axis=0).tolist(),
                  continuum_max_abs=np.max(np.abs(co),axis=0).tolist())
        diag.update(objective_parts(rows,star,alpha,L,anchor,log_space,refit=False))
        if gauge is not None:
            diag["gauge_log_mean"]=float(gauge@np.log(star))
            diag["gauge_target"]=float(gauge_target)
        print("  diagnostics",json.dumps(diag),flush=True)
        if checkpoint is not None:
            checkpoint(star,rows,hist,damping,converged,diag)
        if converged:
            return star,cost,hist,True
    return star,cost,hist,False


def load_oot(folder,wave):
    meta=json.loads((folder/"selection.json").read_text())
    if not meta["sigma_exact"] or meta.get("in_transit") or meta["sampling"]!="prebroadened":
        raise ValueError("Require exact-sigma legacy OOT export")
    rows=[]
    for path in sorted((folder/"train").glob("jax_*.npz")):
        with np.load(path,allow_pickle=False) as f:
            if not bool(f["oot_verified"]): raise ValueError("Not OOT")
            d={k:f[k] for k in ("centers","stellar_rv","columns","free","airmass","design","scale","y","sigma","train","x","tau")}
        obs=np.exp(d["centers"]); rest=obs/(1+float(d["stellar_rv"])/C)
        mask=d["train"]&(rest>=wave[0])&(rest<=wave[-1])
        if mask.sum()<30: raise ValueError(f"Too few OOT pixels {path}")
        d.update(rest=rest,tau_native=np.stack([np.interp(obs,np.exp(d["x"]),t) for t in d["tau"]]),
                 planet_delta=np.zeros(len(obs)),path=str(path))
        rows.append(native_row(d,wave,mask))
    if not rows: raise ValueError(f"No OOT training files {folder}")
    return rows


def plot_diagnostics(out,order,wave,initial,star,rows,alpha,converged):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    label=f"Order {order}, alpha={alpha:g}, converged={converged}"
    fig,ax=plt.subplots(figsize=(12,4),layout="constrained")
    ax.plot(wave,initial,label="OOT initialization",alpha=.7)
    ax.plot(wave,star,label="Joint stellar spectrum",lw=.8)
    ax.set(xlabel="Stellar rest air wavelength (nm)",ylabel="Relative stellar flux",title=label)
    ax.legend()
    fig.savefig(out/f"order_{order}_stellar.png",dpi=160); plt.close(fig)
    # Choose middle exposure of each class, independent of residual quality.
    for transit in (False,True):
        indices=[i for i,d in enumerate(rows) if d["transit"]==transit]
        if not indices: continue
        d=rows[indices[len(indices)//2]]
        n=d["n"]; x=d["observed"]; q=d["q"]; X=d["X"]
        stellar=d["S"]@star
        tell=d["fixed_transmission"]*np.exp(X[:,:n]@q[:n])
        cont=np.exp(X[:,n:]@q[n:])
        planet=1+alpha*d["delta"]
        pred=stellar*planet*d["factor"]*np.exp(X@q)
        unit=float(np.median(d["y"]))
        fig,ax=plt.subplots(5,1,figsize=(12,10),sharex=True,layout="constrained")
        ax[0].plot(x,d["y"]/unit,label="Input",lw=.8)
        ax[0].plot(x,pred/unit,label="Joint model",lw=.8)
        ax[0].set_ylabel("Flux / median"); ax[0].legend()
        ax[1].plot(x,stellar,lw=.8); ax[1].set_ylabel("Star")
        ax[2].plot(x,tell,lw=.8); ax[2].set_ylabel("Telluric T")
        ax[3].plot(x,1e6*(1-planet),lw=.8,label="Planet")
        ax[3].set_ylabel("Planet (ppm)")
        twin=ax[3].twinx(); twin.plot(x,cont,color="0.5",alpha=.6); twin.set_ylabel("Continuum")
        ax[4].plot(x,(d["y"]-pred)/d["sigma"],lw=.7)
        ax[4].axhline(0,color="0.5"); ax[4].set_ylabel("Residual / sigma")
        ax[4].set_xlabel("Observer-frame air wavelength (nm)")
        fig.suptitle(label+" | "+("transit" if transit else "OOT")+" | "+Path(d["path"]).name)
        tag="transit" if transit else "oot"
        fig.savefig(out/f"order_{order}_{tag}_components.png",dpi=160); plt.close(fig)
        np.savez_compressed(out/f"order_{order}_{tag}_components.npz",wavelength_nm=x,
            stellar_rest_nm=d["rest"],input_flux=d["y"],sigma=d["sigma"],prediction=pred,
            stellar=stellar,telluric=tell,continuum=cont,planet=planet,alpha=alpha,path=d["path"])


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--sim",type=Path,required=True)
    p.add_argument("--planet",required=True)
    p.add_argument("--seeds",nargs="+",type=int,default=[4,5])
    p.add_argument("--orders",nargs="+",type=int,default=list(range(7)))
    p.add_argument("--stellar-fit-name",default="stellar_selected")
    p.add_argument("--control",choices=("observed","noiseless","null","null-noiseless","repeat"),default="observed")
    p.add_argument("--noise-seed",type=int,default=1001)
    p.add_argument("--alpha-grid",nargs="+",type=float,default=[-0.5,0.,.5,1.,1.5,2.])
    p.add_argument("--iterations",type=int,default=25)
    p.add_argument("--tol",type=float,default=.005)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--resume",action="store_true",help="Resume matching checkpoints in output")
    p.add_argument("--initial-from",type=Path,help="Previous profile directory; use matching order/alpha spectrum as initialization only")
    p.add_argument("--warm-start",action="store_true",help="Solve central amplitude first, then neighboring amplitudes from nearest converged point")
    p.add_argument("--continuum-mode",choices=("legacy","fixed","constrained"),default="legacy")
    p.add_argument("--continuum-constant-sigma",type=float,default=1.)
    p.add_argument("--continuum-shape-sigma",type=float,default=.3)
    p.add_argument("--inject-component",choices=("full","broadband","differential","null"))
    p.add_argument("--recover-component",choices=("full","broadband","differential"),default="full")
    p.add_argument("--diagnostic-plots",action="store_true")
    a=p.parse_args(argv)
    if a.inject_component is not None and a.control not in ("noiseless","repeat"):
        p.error("Component injection requires --control noiseless or repeat")
    if a.inject_component is None and a.recover_component!="full":
        p.error("Specify --inject-component for component experiments")
    if not np.isfinite([a.continuum_constant_sigma,a.continuum_shape_sigma]).all() or min(a.continuum_constant_sigma,a.continuum_shape_sigma)<=0:
        p.error("Continuum prior widths must be positive")
    alphas=sorted(set(a.alpha_grid))
    if len(alphas)<3 or not np.isfinite(alphas).all() or a.tol<=0 or a.iterations<1: p.error("Invalid profile settings")
    if len(set(a.orders))!=len(a.orders) or len(set(a.seeds))!=len(a.seeds): p.error("Duplicate orders or seeds")
    import hashlib
    run_settings=dict(root=str(a.root.resolve()),sim=str(a.sim.resolve()),planet=a.planet,
                      seeds=a.seeds,orders=a.orders,stellar_fit_name=a.stellar_fit_name,
                      control=a.control,noise_seed=a.noise_seed,alpha_grid=alphas,tol=a.tol,
                      warm_start=a.warm_start,initial_from=str(a.initial_from.resolve()) if a.initial_from else None)
    if a.continuum_mode!="legacy":
        run_settings.update(continuum_mode=a.continuum_mode,continuum_constant_sigma=a.continuum_constant_sigma,continuum_shape_sigma=a.continuum_shape_sigma)
    if a.continuum_mode=="fixed":
        run_settings["fixed_flux_unit_version"]=2
    if a.inject_component is not None:
        run_settings.update(inject_component=a.inject_component,recover_component=a.recover_component,component_version=1)
    if a.resume:
        if json.loads((a.output/"run_settings.json").read_text())!=run_settings:
            p.error("Resume settings differ from saved run")
    else:
        a.output.mkdir(parents=True,exist_ok=False)
        (a.output/"run_settings.json").write_text(json.dumps(run_settings,indent=2))
    report=dict(control=a.control,noise_seed=a.noise_seed,alpha_grid=alphas,orders={},limitations="Penalized profile, fixed orbital velocities and masks, diagonal noise, per-order/exposure nuisance. No full Bayesian marginalization. OOT validation pixels excluded. Legacy prebroadened only.")
    for order in a.orders:
        print(f"Loading order {order}",flush=True)
        folder=a.root/f"order_{order}"; fitdir=folder/a.stellar_fit_name
        settings=json.loads((fitdir/"fit.json").read_text())["settings"]
        with np.load(fitdir/"stellar.npz",allow_pickle=False) as f:
            if str(f["sampling"])!="prebroadened" or str(f["wavelength_medium"])!="air": raise ValueError("Wrong convention")
            wave=f["wavelength_nm"]; initial=f["flux"]; info=f["diagonal_information"]
        support=info>float(settings["min_information_fraction"])*info.max()
        smooth=float(settings["smooth"]); anchor=float(settings.get("anchor",.3))
        rows=[]; n_oot=0; n_transit=0; baselines={}
        for seed in a.seeds:
            run=a.sim/f"seed_{seed:04d}"; tag=f"seed_{seed:04d}"
            print(f"  loading OOT {tag}",flush=True)
            oot=load_oot(folder/f"oot_{tag}",wave); rows.extend(oot); n_oot+=len(oot)
            transit=folder/f"transit_{tag}"
            meta=json.loads((transit/"selection.json").read_text())
            if Path(meta["run"]).resolve()!=run.resolve() or int(meta["order"])!=order or not meta["sigma_exact"]: raise ValueError("Transit provenance mismatch")
            print(f"  loading transit {tag}",flush=True)
            ds,pw,pf=load_epoch(transit,run/f"{a.planet}.fits",wave,initial,wave,support)
            for d in ds:
                if a.control!="observed":
                    manifest=json.loads((run/"run_manifest.json").read_text())
                    if manifest.get("noise_model")!="constant" or manifest.get("observer_frame_stellar_input") is not False: raise ValueError("Unsupported synthetic control")
                    if a.inject_component is None:
                        synthetic_control(d,float(manifest["constant_snr"]),a.control,a.noise_seed,seed,order)
                    else:
                        components,baseline=split_planet_delta(d,pw,pf,(wave[0],wave[-1]))
                        baselines[str(seed)]=baseline
                        component_control(d,float(manifest["constant_snr"]),components,a.inject_component,a.recover_component,a.control=="repeat",a.noise_seed,seed,order)
                rows.append(native_row(d,wave,d["mask"])); n_transit+=1
        print(f"Order {order}: {n_oot} OOT + {n_transit} transit exposures, {len(wave)} stellar nodes",flush=True)
        common_scale=configure_continuum(rows,a.continuum_mode,a.continuum_constant_sigma,a.continuum_shape_sigma,reference_star=initial)
        log_space=a.continuum_mode!="legacy"
        gauge=None; gauge_target=None
        if a.continuum_mode=="constrained":
            if not support.any() or np.any(initial<=0): raise ValueError("Invalid OOT gauge reference")
            gauge=support.astype(float)/support.sum()
            gauge_target=float(gauge@np.log(initial))
        results={}; finished={}
        q0=[d["q"].copy() for d in rows]
        # Fingerprint actual fitted native arrays and stellar regularization;
        # do not silently resume against modified exports or masks.
        h=hashlib.sha256()
        for v in (wave,initial,info,np.array([smooth,anchor])):
            h.update(np.ascontiguousarray(v).tobytes())
        for d in rows:
            h.update(d["path"].encode())
            for v in (d["S"].data,d["S"].indices,d["S"].indptr,d["X"],d["factor"],d["y"],d["sigma"],d["delta"],d["lo"],d["hi"]):
                h.update(np.ascontiguousarray(v).tobytes())
        if log_space:
            h.update(a.continuum_mode.encode())
            for d in rows: h.update(d["prior"].tobytes())
        fingerprint=h.hexdigest()
        center=0. if a.control.startswith("null") or a.inject_component=="null" else 1.
        sequence=sorted(range(len(alphas)),key=lambda j:abs(alphas[j]-center)) if a.warm_start else list(range(len(alphas)))
        for j in sequence:
            alpha=alphas[j]
            stem=f"order_{order}_alpha_{j:03d}"
            cp=a.output/f"{stem}_checkpoint.npz"
            state=None; start=initial.copy(); diagnostics=[]
            for d,q in zip(rows,q0): d["q"]=q.copy()
            if cp.exists():
                if not a.resume: raise FileExistsError(cp)
                with np.load(cp,allow_pickle=False) as f:
                    if str(f["fingerprint"])!=fingerprint or float(f["alpha"])!=alpha:
                        raise ValueError("Checkpoint data mismatch")
                    start=f["flux"].copy()
                    packed=f["q"]
                    offsets=f["offsets"]
                    for i,d in enumerate(rows):
                        d["q"]=packed[offsets[i]:offsets[i+1]].copy()
                    state=dict(history=f["history"].tolist(),damping=float(f["damping"]))
                    diagnostics=json.loads(str(f["diagnostics"]))
                    ok=bool(f["converged"])
                print("Resuming",stem,"after",len(state["history"])-1,"iterations",flush=True)
            elif a.warm_start and finished:
                nearest=min(finished,key=lambda k:abs(alphas[k]-alpha))
                start,qs=finished[nearest]
                start=start.copy()
                for d,q in zip(rows,qs): d["q"]=q.copy()
                print("Warm start from alpha",alphas[nearest],flush=True)
            elif a.initial_from:
                for old in sorted(a.initial_from.glob(f"order_{order}_alpha_*.npz")):
                    with np.load(old,allow_pickle=False) as f:
                        if float(f["alpha"])==alpha:
                            if not np.array_equal(f["wavelength_nm"],wave): raise ValueError("Initial spectrum grid mismatch")
                            start=f["flux"].copy()
                            print("Initializing from",old,flush=True)
                            break
            def save_checkpoint(star,rows,hist,damping,ok,diag):
                diagnostics.append(diag)
                tmp=cp.with_suffix(".tmp.npz")
                np.savez_compressed(tmp,flux=star,alpha=alpha,fingerprint=fingerprint,
                    q=np.concatenate([d["q"] for d in rows]),
                    offsets=np.r_[0,np.cumsum([len(d["q"]) for d in rows])],
                    history=hist,damping=damping,converged=ok,diagnostics=json.dumps(diagnostics))
                tmp.replace(cp)
            if state is not None and ok:
                star,cost,hist=start,state["history"][-1],state["history"]
            else:
                star,cost,hist,ok=solve(rows,start,alpha,smooth,anchor,a.iterations,a.tol,state=state,checkpoint=save_checkpoint,log_space=log_space,gauge=gauge,gauge_target=gauge_target)
            if ok: finished[j]=(star.copy(),[d["q"].copy() for d in rows])
            results[j]=dict(alpha=alpha,objective=cost,history=hist,converged=ok,diagnostics=diagnostics)
            np.savez_compressed(a.output/f"{stem}.npz",wavelength_nm=wave,flux=star,alpha=alpha)
            print("order",order,"alpha",alpha,"objective",cost,"converged",ok,flush=True)
            report["orders"][str(order)]=dict(n_oot=n_oot,n_transit=n_transit,n_pixels=sum(len(d["y"]) for d in rows),smooth=smooth,anchor=anchor,common_flux_unit=common_scale,planet_baseline_by_seed=baselines,profile=[results[k] for k in sorted(results)])
            (a.output/"joint_profile.json").write_text(json.dumps(report,indent=2))
        if a.diagnostic_plots:
            best=min(results,key=lambda j:results[j]["objective"])
            with np.load(a.output/f"order_{order}_alpha_{best:03d}_checkpoint.npz",allow_pickle=False) as f:
                fitted=f["flux"]; packed=f["q"]; offsets=f["offsets"]
                for i,d in enumerate(rows): d["q"]=packed[offsets[i]:offsets[i+1]].copy()
            plot_diagnostics(a.output,order,wave,initial,fitted,rows,alphas[best],results[best]["converged"])
    report.update(inject_component=a.inject_component,recover_component=a.recover_component,continuum_mode=a.continuum_mode,stellar_regularizer="log_flux" if a.continuum_mode!="legacy" else "linear_flux",continuum_constant_sigma=a.continuum_constant_sigma,continuum_shape_sigma=a.continuum_shape_sigma)
    total=np.sum([[r["objective"] for r in v["profile"]] for v in report["orders"].values()],axis=0)
    rel=total-total.min()
    report["combined"]=dict(alpha_grid=alphas,objective=total.tolist(),delta_objective=rel.tolist(),grid_best=float(alphas[int(np.argmin(total))]),all_converged=all(r["converged"] for v in report["orders"].values() for r in v["profile"]))
    # Do not quote sub-grid estimates or intervals from a coarse profile.
    (a.output/"joint_profile.json").write_text(json.dumps(report,indent=2))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(layout="constrained")
    ax.plot(alphas,rel,"o-"); ax.axvline(0 if a.control.startswith("null") or a.inject_component=="null" else 1,ls="--",color="k")
    ax.axhline(1,ls=":",color="gray"); ax.set(xlabel="Shared planetary amplitude",ylabel="Delta penalized objective")
    fig.savefig(a.output/"joint_profile.png",dpi=150); plt.close(fig)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
