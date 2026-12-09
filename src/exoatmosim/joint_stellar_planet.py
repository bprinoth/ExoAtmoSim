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
from .planet_validation import synthetic_control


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
                delta=d["planet_delta"][mask],q=q,lo=lo,hi=hi,n=n,
                transit=bool(np.any(d["planet_delta"])),path=d["path"])


def nuisance(row,star,alpha):
    S,X=row["S"],row["X"]
    base=(S@star)*(1+alpha*row["delta"])*row["factor"]/row["sigma"]
    y=row["y"]/row["sigma"]
    if np.any(base<=0): raise ValueError("Nonpositive flux factor")
    def fun(q): return base*np.exp(X@q)-y
    def jac(q): return (base*np.exp(X@q))[:,None]*X
    f=least_squares(fun,row["q"],jac=jac,bounds=(row["lo"],row["hi"]),
                    x_scale="jac",ftol=1e-11,xtol=1e-11,gtol=1e-9,max_nfev=200)
    if not f.success: raise RuntimeError(f"Nuisance fit failed {row['path']}: {f.message}")
    row["q"]=f.x
    return f.fun


def linearize(rows,star,alpha,L,anchor,fit_alpha,damping=0.):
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
        X=row["X"]; p=r+row["y"]/row["sigma"]
        coeff=row["factor"]*np.exp(X@row["q"])/row["sigma"]
        A=row["S"].multiply((coeff*(1+alpha*row["delta"]))[:,None]).tocsr()
        active=(row["q"]-row["lo"]>1e-6)&(row["hi"]-row["q"]>1e-6)
        J=p[:,None]*X[:,active]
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
    def unscale(v):
        return solve_banded((0,2),R,v,check_finite=False)
    def adjoint_scale(v):
        return solve_banded((2,0),RT,v,check_finite=False)
    def project(v):
        return v-Q@(QT@v)
    m=A.shape[0]
    def mv(v):
        x=unscale(v)
        return np.r_[project(A@x),L@x,D@x]
    def rm(v):
        return adjoint_scale(AT@project(v[:m])+LT@v[m:m+L.shape[0]]+D.T@v[m+L.shape[0]:])
    target=np.r_[np.zeros(n-2),np.full(n,anchor)]
    residuals.append(L@star-target)
    residuals.append(np.zeros(D.shape[0]))
    op=LinearOperator((m+L.shape[0]+D.shape[0],n),matvec=mv,rmatvec=rm,dtype=float)
    return op,np.concatenate(residuals),unscale


def objective(rows,star,alpha,L,anchor):
    r=L@star-np.r_[np.zeros(len(star)-2),np.full(len(star),anchor)]
    val=float(r@r)
    for row in rows:
        r=nuisance(row,star,alpha)
        val+=float(r@r)
    return val


def solve(rows,initial,alpha,smooth,anchor,iterations=20,tol=.005):
    """Optimize at fixed alpha; require absolute objective convergence.

    The stopping tolerance is in chi-square units, not a fraction of the
    millions of pixels, since the amplitude interval uses delta chi-square=1.
    """
    from scipy.sparse.linalg import lsmr
    star=initial.copy(); L=regularizer(len(star),smooth,anchor)
    cost=objective(rows,star,alpha,L,anchor); hist=[cost]
    print(f"  alpha={alpha:g}: initial objective {cost:.9f}",flush=True)
    # Levenberg-Marquardt damping is applied to increments only, not
    # to the physical objective. Adapt it using actual/predicted decrease.
    damping=1e-3
    for k in range(iterations):
        oldq=[d["q"].copy() for d in rows]
        accepted=False
        for attempt in range(12):
            for d,q in zip(rows,oldq): d["q"]=q.copy()
            print(f"  iteration {k+1}/{iterations}, damping={damping:.3g}, attempt={attempt+1}",flush=True)
            op,r,unscale=linearize(rows,star,alpha,L,anchor,False,damping=damping)
            sol=lsmr(op,-r,atol=1e-8,btol=1e-8,maxiter=max(2000,3*len(star)))
            if sol[1] not in (0,1,2,4,5): raise RuntimeError(f"Joint LSMR status {sol[1]}")
            step=unscale(sol[0])
            print(f"  LSMR iterations={sol[2]}, max physical flux increment={np.max(np.abs(step)):.6g}",flush=True)
            trial=np.clip(star+step,.001,2.)
            # If clipping changes the step, the unbounded quadratic prediction
            # is not trustworthy. Increase damping instead of accepting it.
            if np.max(np.abs(trial-star-step))>1e-8:
                damping*=10.
                continue
            predicted=float(r@r-np.linalg.norm(r+op@sol[0])**2)
            v=objective(rows,trial,alpha,L,anchor)
            decrease=cost-v
            ratio=decrease/predicted if predicted>0 else -np.inf
            print(f"  objective={v:.9f}, decrease={decrease:.6g}, predicted={predicted:.6g}, ratio={ratio:.4g}",flush=True)
            if decrease>=0 and ratio>.1:
                accepted=True
                break
            damping*=10.
        if not accepted:
            for d,q in zip(rows,oldq): d["q"]=q
            raise RuntimeError("Damped joint step failed; profile not reliable")
        hist.append(v)
        star,cost=trial,v
        # A tiny heavily damped step alone does not establish convergence.
        if decrease<tol and predicted<tol and damping<=1e-6:
            return star,cost,hist,True
        if ratio>.75:
            damping=max(1e-10,damping/5.)
        elif ratio<.25:
            damping*=2.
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
    a=p.parse_args(argv)
    alphas=sorted(set(a.alpha_grid))
    if len(alphas)<3 or not np.isfinite(alphas).all() or a.tol<=0 or a.iterations<1: p.error("Invalid profile settings")
    if len(set(a.orders))!=len(a.orders) or len(set(a.seeds))!=len(a.seeds): p.error("Duplicate orders or seeds")
    a.output.mkdir(parents=True,exist_ok=False)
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
        rows=[]; n_oot=0; n_transit=0
        for seed in a.seeds:
            run=a.sim/f"seed_{seed:04d}"; tag=f"seed_{seed:04d}"
            print(f"  loading OOT {tag}",flush=True)
            oot=load_oot(folder/f"oot_{tag}",wave); rows.extend(oot); n_oot+=len(oot)
            transit=folder/f"transit_{tag}"
            meta=json.loads((transit/"selection.json").read_text())
            if Path(meta["run"]).resolve()!=run.resolve() or int(meta["order"])!=order or not meta["sigma_exact"]: raise ValueError("Transit provenance mismatch")
            print(f"  loading transit {tag}",flush=True)
            ds,_,_=load_epoch(transit,run/f"{a.planet}.fits",wave,initial,wave,support)
            for d in ds:
                if a.control!="observed":
                    manifest=json.loads((run/"run_manifest.json").read_text())
                    if manifest.get("noise_model")!="constant" or manifest.get("observer_frame_stellar_input") is not False: raise ValueError("Unsupported synthetic control")
                    synthetic_control(d,float(manifest["constant_snr"]),a.control,a.noise_seed,seed,order)
                rows.append(native_row(d,wave,d["mask"])); n_transit+=1
        print(f"Order {order}: {n_oot} OOT + {n_transit} transit exposures, {len(wave)} stellar nodes",flush=True)
        results=[]
        # Independent starts at every alpha avoid warm-start profile hysteresis.
        q0=[d["q"].copy() for d in rows]
        for j,alpha in enumerate(alphas):
            for d,q in zip(rows,q0): d["q"]=q.copy()
            star,cost,hist,ok=solve(rows,initial,alpha,smooth,anchor,a.iterations,a.tol)
            results.append(dict(alpha=alpha,objective=cost,history=hist,converged=ok))
            np.savez_compressed(a.output/f"order_{order}_alpha_{j:03d}.npz",wavelength_nm=wave,flux=star,alpha=alpha)
            print("order",order,"alpha",alpha,"objective",cost,"converged",ok,flush=True)
        report["orders"][str(order)]=dict(n_oot=n_oot,n_transit=n_transit,n_pixels=sum(len(d["y"]) for d in rows),smooth=smooth,anchor=anchor,profile=results)
        (a.output/"joint_profile.json").write_text(json.dumps(report,indent=2))
    total=np.sum([[r["objective"] for r in v["profile"]] for v in report["orders"].values()],axis=0)
    rel=total-total.min()
    report["combined"]=dict(alpha_grid=alphas,objective=total.tolist(),delta_objective=rel.tolist(),grid_best=float(alphas[int(np.argmin(total))]),all_converged=all(r["converged"] for v in report["orders"].values() for r in v["profile"]))
    # Do not quote sub-grid estimates or intervals from a coarse profile.
    (a.output/"joint_profile.json").write_text(json.dumps(report,indent=2))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(layout="constrained")
    ax.plot(alphas,rel,"o-"); ax.axvline(0 if a.control.startswith("null") else 1,ls="--",color="k")
    ax.axhline(1,ls=":",color="gray"); ax.set(xlabel="Shared planetary amplitude",ylabel="Delta penalized objective")
    fig.savefig(a.output/"joint_profile.png",dpi=150); plt.close(fig)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
