"""Learn a shared stellar spectrum from original OOT fluxes, without a line list.

Method references: Bedell et al. (2019), wobble, https://arxiv.org/abs/1901.00503;
Gilbertson et al., SSOF, https://arxiv.org/abs/2408.17289.
This implementation uses the local ExoAtmoSim native-pixel forward model
and standard SciPy sparse linear least squares, not either upstream codebase.
The resolving power, stellar RV and wavelength shift are fixed in this first
version to limit blind deconvolution degeneracies.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.optimize import least_squares, lsq_linear
from scipy.sparse.linalg import lsmr

C = 299792.458


def interpolation_matrix(nodes, points):
    """Linear interpolation with no extrapolation."""
    nodes, points = np.asarray(nodes), np.asarray(points)
    if np.any(np.diff(nodes) <= 0) or points.min() < nodes[0] or points.max() > nodes[-1]:
        raise ValueError("Invalid interpolation grid or coverage")
    j = np.clip(np.searchsorted(nodes, points, side="right") - 1, 0, len(nodes)-2)
    f = (points-nodes[j])/(nodes[j+1]-nodes[j])
    rows = np.repeat(np.arange(len(points)), 2)
    return sparse.csr_matrix((np.column_stack((1-f, f)).ravel(),
                              (rows, np.column_stack((j, j+1)).ravel())),
                             shape=(len(points), len(nodes)))


def pixel_operator(x, edges, resolution, shift, sampling="integrated", centers=None):
    """Gaussian LSF then pixel averaging, matching the local trapezoid convention.

    The cumulative trapezoid integral is linearly interpolated at pixel edges.
    Padding makes the outer convolution boundary irrelevant to retained pixels.
    """
    dx = np.diff(x).mean()
    if not np.allclose(np.diff(x), dx, rtol=1e-5, atol=1e-12):
        raise ValueError("Optical-depth grid must be uniformly log spaced")
    if sampling not in ("integrated","center","prebroadened"):
        raise ValueError("Unknown sampling convention")
    if sampling != "integrated":
        if centers is None or np.asarray(centers).shape!=(len(edges)-1,):
            raise ValueError("Explicit centers required for sampled spectra")
        centers=np.asarray(centers)-shift/C
        if sampling=="prebroadened":
            # Legacy simulator has already broadened the stellar spectrum;
            # multiplication by sampled tellurics is its last operation.
            return interpolation_matrix(np.exp(x),np.exp(centers))
    width = 1/(2.35482*resolution*dx)
    radius = int(np.ceil(5*width))
    mapped = edges-shift/C
    if mapped[0] < x[0]+radius*dx or mapped[-1] > x[-1]-radius*dx:
        raise ValueError("Insufficient optical-depth/LSF padding")
    k = np.arange(-radius, radius+1)
    weights = np.exp(-.5*(k/width)**2)
    weights /= weights.sum()
    G = sparse.diags(weights, k, shape=(len(x), len(x)), format="csr")
    if sampling=="center":
        return (interpolation_matrix(np.exp(x),np.exp(centers))@G).tocsr()
    rows, cols, vals = [], [], []
    for i, (a,b) in enumerate(zip(mapped[:-1], mapped[1:])):
        j = np.arange(max(0,np.searchsorted(x,a)-1),
                      min(len(x)-1,np.searchsorted(x,b)))
        frac = np.maximum(0,np.minimum(b,x[j+1])-np.maximum(a,x[j]))/(2*(b-a))
        rows.extend(np.repeat(i,2*len(j)))
        cols.extend(np.column_stack((j,j+1)).ravel())
        vals.extend(np.repeat(frac,2))
    P = sparse.csr_matrix((vals,(rows,cols)),shape=(len(edges)-1,len(x)))
    return (P@G).tocsr()


def load_datasets(folders, validation=False, allow_unverified_oot=False):
    data = []
    for folder in folders:
        paths = sorted(Path(folder).glob("jax_*.npz"))
        if not paths:
            raise FileNotFoundError(f"No jax_*.npz in {folder}")
        seen = set()
        for path in paths:
            with np.load(path,allow_pickle=False) as f:
                d = {k:f[k] for k in ("x","tau","edges","y","sigma","train","hold",
                    "airmass","columns","free","stellar_rv","resolution","shift",
                    "design","continuum","scale","exposure")}
                for key in ("oot_verified","night","segment","source_id","object","setting","sampling","centers","wavelength_medium"):
                    if key in f: d[key]=f[key]
            if "oot_verified" in d and not bool(d["oot_verified"]):
                raise ValueError(f"{path}: not an OOT exposure")
            if "oot_verified" not in d and not allow_unverified_oot:
                raise ValueError(f"{path}: no OOT provenance; re-export or explicitly use --allow-unverified-oot")
            d["sampling"]=str(d.get("sampling","integrated"))
            d["wavelength_medium"]=str(d.get("wavelength_medium","vacuum"))
            if d["wavelength_medium"] not in ("air","vacuum"):
                raise ValueError(f"{path}: invalid wavelength medium")
            if d["sampling"] not in ("integrated","center","prebroadened"):
                raise ValueError(f"{path}: invalid sampling convention")
            if d["sampling"]!="integrated" and ("centers" not in d or not np.isfinite(d["centers"]).all()):
                raise ValueError(f"{path}: missing or nonfinite explicit centers")
            n = len(d["y"])
            for k in ("x","tau","edges","airmass","columns","stellar_rv","resolution",
                      "shift","design","continuum","scale"):
                if not np.isfinite(d[k]).all():
                    raise ValueError(f"{path}: nonfinite {k}")
            if (d["x"].ndim!=1 or len(d["x"])<3 or np.any(np.diff(d["x"])<=0)
                or d["edges"].shape!=(n+1,) or np.any(np.diff(d["edges"])<=0)
                or d["tau"].shape!=(len(d["columns"]),len(d["x"]))
                or np.any(d["tau"]<0) or np.any(d["columns"]<0)
                or d["free"].ndim!=1 or d["free"].dtype.kind not in "iu"
                or len(np.unique(d["free"]))!=len(d["free"])
                or np.any(d["free"]<0) or np.any(d["free"]>=len(d["columns"]))
                or d["design"].shape!=(n,len(d["continuum"]))
                or len(d["continuum"])<1 or float(d["scale"])<=0
                or float(d["airmass"])<1 or float(d["resolution"])<=0
                or abs(float(d["stellar_rv"]))>1000 or abs(float(d["shift"]))>20):
                raise ValueError(f"{path}: invalid model geometry/parameters")
            if any(d[k].shape!=(n,) for k in ("y","sigma","train","hold")):
                raise ValueError(f"{path}: invalid pixel shapes")
            for k in ("train","hold"):
                if d[k].dtype.kind!="b":
                    raise ValueError(f"{path}: {k} must be Boolean")
            mask=d["train"]|d["hold"]
            if (not d["train"].any() or not d["hold"].any()
                or np.any(d["train"]&d["hold"]) or not np.isfinite(d["y"][mask]).all()
                or not np.isfinite(d["sigma"][mask]).all() or np.any(d["sigma"][mask]<=0)):
                raise ValueError(f"{path}: invalid data or disjoint masks")
            exposure=int(d["exposure"])
            if exposure in seen:
                raise ValueError(f"{folder}: duplicate exposure {exposure}")
            seen.add(exposure)
            d.update(path=str(path.resolve()), sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                     validation=validation, exposure=exposure, folder=str(Path(folder).resolve()))
            data.append(d)
    return data


def prepare(data, dv, resolution=None):
    if not np.isfinite(dv) or dv<=0:
        raise ValueError("Invalid stellar grid spacing")
    rest=[d["x"]-np.log1p(float(d["stellar_rv"])/C) for d in data]
    lo=min(x[0] for x in rest); hi=max(x[-1] for x in rest)
    if (hi-lo)*C/dv > 100000:
        raise ValueError("Fit one common spectral segment at a time")
    grid=np.linspace(lo-dv/C,hi+dv/C,int(np.ceil((hi-lo)*C/dv))+3)
    for d,r in zip(data,rest):
        if resolution is not None:
            d["resolution"]=float(resolution)
        d["S"]=interpolation_matrix(np.exp(grid),np.exp(r))
        d["P"]=pixel_operator(d["x"],d["edges"],float(d["resolution"]),float(d["shift"]),d.get("sampling","integrated"),d.get("centers"))
        # Flat continuum initial state; never read the supplied stellar template.
        d["continuum"]=np.zeros_like(d["continuum"],dtype=float)
        d["columns"]=np.asarray(d["columns"],float).copy()
    return grid


def atmospheric(d, columns):
    return np.exp(-float(d["airmass"])*(columns@d["tau"]))


def prediction(d, star, columns=None, continuum=None):
    col=d["columns"] if columns is None else columns
    co=d["continuum"] if continuum is None else continuum
    return (d["P"]@(atmospheric(d,col)*(d["S"]@star)))*np.exp(d["design"]@co)*float(d["scale"])


def response(d):
    T=atmospheric(d,d["columns"])
    A=d["P"]@(d["S"].multiply(T[:,None]))
    factor=np.exp(d["design"]@d["continuum"])*float(d["scale"])
    return A.multiply(factor[:,None]).tocsr()


def fit_nuisance(d, star, fixed_columns=False):
    free=d["free"] if not fixed_columns else np.array([],int)
    n=len(free); m=len(d["continuum"]); ix=d["train"]
    s=d["S"]@star
    prior=np.r_[1.,np.full(m-1,.3)]
    def residual(q):
        col=d["columns"].copy(); col[free]=q[:n]
        p=(d["P"]@(atmospheric(d,col)*s))*np.exp(d["design"]@q[n:])*float(d["scale"])
        return np.r_[(p[ix]-d["y"][ix])/d["sigma"][ix], q[n:]/prior]
    lo=np.r_[np.zeros(n),-5.,np.full(m-1,-2.)]
    hi=np.r_[np.full(n,30.),5.,np.full(m-1,2.)]
    q=np.clip(np.r_[d["columns"][free],d["continuum"]],lo+1e-8,hi-1e-8)
    fit=least_squares(residual,q,bounds=(lo,hi),x_scale="jac",max_nfev=100)
    if not fit.success or not np.isfinite(fit.x).all():
        raise RuntimeError(f"Nuisance fit failed: {d['path']}: {fit.message}")
    d["columns"][free]=fit.x[:n]
    d["continuum"]=fit.x[n:]


def regularizer(n, smooth, anchor):
    # Second differences on uniform log grid; weak flat-continuum gauge anchor.
    D=sparse.diags([1.,-2.,1.],[0,1,2],shape=(n-2,n),format="csr")
    return sparse.vstack((smooth*D,anchor*sparse.eye(n)),format="csr")


def solve_star(data, star, smooth, anchor):
    n=len(star); blocks=[]; rhs=[]; information=np.zeros(n)
    for d in data:
        ix=d["train"]
        A=response(d)[ix].multiply(1/d["sigma"][ix,None]).tocsr()
        information+=np.asarray(A.power(2).sum(axis=0)).ravel()
        blocks.append(A); rhs.append(d["y"][ix]/d["sigma"][ix])
    blocks.append(regularizer(n,smooth,anchor)); rhs.append(np.r_[np.zeros(n-2),np.full(n,anchor)])
    A=sparse.vstack(blocks,format="csr"); b=np.concatenate(rhs)
    # The physical star is nonnegative. Upper bound avoids unsupported spikes.
    # Right preconditioning: solve for z = column_norm * star. Include
    # regularization rows in the norm so poorly observed nodes remain stable.
    # This is a change of coordinates, not a change to the objective or prior.
    norm=np.sqrt(np.asarray(A.power(2).sum(axis=0)).ravel())
    if not np.isfinite(norm).all() or np.any(norm<=0):
        raise ValueError("Invalid stellar design column norms")
    B=A.multiply(1./norm).tocsr()
    sol=lsmr(B,b,atol=1e-9,btol=1e-9,maxiter=max(10000,5*n))
    if sol[1] not in (0,1,2,4,5):
        raise RuntimeError(f"Preconditioned stellar LSMR failed: status {sol[1]}, iterations {sol[2]}, residual {sol[3]:.6g}, normal residual {sol[4]:.6g}, condition estimate {sol[6]:.6g}")
    s=sol[0]/norm
    if not np.isfinite(s).all():
        raise RuntimeError("Nonfinite stellar solution")
    if s.min()<.001 or s.max()>2.:
        fit=lsq_linear(B,b,bounds=(.001*norm,2.*norm),tol=1e-7,lsmr_tol=1e-9,
                       lsmr_maxiter=max(10000,5*n),max_iter=200)
        if not fit.success:
            raise RuntimeError("Bounded stellar solve failed: "+fit.message)
        s=fit.x/norm
    return s,information


def objective(data, star, smooth, anchor):
    total=smooth**2*np.sum(np.diff(star,n=2)**2)+anchor**2*np.sum((star-1)**2)
    for d in data:
        ix=d["train"]; r=(prediction(d,star)[ix]-d["y"][ix])/d["sigma"][ix]
        total+=np.sum(r*r)+np.sum((d["continuum"]/np.r_[1.,np.full(len(d["continuum"])-1,.3)])**2)
    return float(total)


def fit(data, grid, iterations=12, smooth=30., anchor=.3, fixed_columns=False):
    if iterations<1 or smooth<0 or anchor<=0:
        raise ValueError("Invalid optimization settings")
    training=[d for d in data if not d["validation"]]
    if len(training)<2:
        raise ValueError("Need at least two training exposures")
    star=np.ones(len(grid)); history=[]; baseline=objective(training,star,smooth,anchor)
    for i in range(iterations):
        for d in training:
            fit_nuisance(d,star,fixed_columns)
        star,info=solve_star(training,star,smooth,anchor)
        cost=objective(training,star,smooth,anchor)
        history.append(cost)
        print(f"Iteration {i+1}: objective {cost:.6g}",flush=True)
        if len(history)>1 and abs(history[-2]-cost)<=1e-5*max(cost,1.):
            break
    # Validation exposures calibrate only their nuisance parameters on train pixels.
    # Their fluxes never enter the common stellar reconstruction.
    for d in data:
        if d["validation"]:
            fit_nuisance(d,star,fixed_columns)
    return star,info,history,baseline


def save_results(out,data,grid,star,information,history,baseline,args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    out.mkdir(parents=True,exist_ok=False)
    wave=np.exp(grid)
    medium=data[0].get("wavelength_medium","vacuum")
    np.savetxt(out/"stellar_template.dat",np.c_[wave,star],header=f"{medium}_nm relative_stellar_flux")
    np.savez_compressed(out/"stellar.npz",wavelength_nm=wave,flux=star,
                        diagonal_information=information,wavelength_medium=medium,
                        sampling=data[0].get("sampling","integrated"))
    fig,ax=plt.subplots(2,1,figsize=(13,5),sharex=True,layout="constrained")
    ax[0].plot(wave,star,lw=.8); ax[0].set_ylabel("Relative stellar flux")
    ax[1].plot(wave,information,lw=.8); ax[1].axhline(args.min_information_fraction*information.max(),ls="--",color="0.5")
    ax[1].set(xlabel=f"Stellar-rest {medium} nm",ylabel="Diagonal information")
    fig.savefig(out/"stellar.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,4),layout="constrained")
    ax.semilogy(np.arange(1,len(history)+1),history,marker=".")
    ax.set(xlabel="Alternating iteration",ylabel="Penalized training objective")
    fig.savefig(out/"objective.png",dpi=130); plt.close(fig)
    rows=[]
    threshold=args.min_information_fraction*information.max()
    for i,d in enumerate(data):
        p=prediction(d,star); w=np.exp(d.get("centers",(d["edges"][1:]+d["edges"][:-1])/2))
        r=(d["y"]-p)/d["sigma"]
        # Fraction of each pixel's model response from star nodes with training support.
        A=response(d); support=np.asarray(A@(information>threshold)).ravel()
        denom=np.asarray(A.sum(axis=1)).ravel()
        covered=np.divide(support,denom,out=np.zeros_like(support),where=denom>0)>.99
        hold=d["hold"]&covered
        def rms(mask): return float(np.sqrt(np.mean(r[mask]**2))) if mask.any() else None
        rows.append(dict(id=i,path=d["path"],sha256=d["sha256"],exposure=d["exposure"],
            validation=d["validation"],night=str(d.get("night",d["folder"])),
            stellar_rv=float(d["stellar_rv"]),resolution=float(d["resolution"]),
            shift=float(d["shift"]),columns=d["columns"].tolist(),continuum=d["continuum"].tolist(),
            train_rms=rms(d["train"]&covered),hold_rms=rms(hold),
            train_rms_all=rms(d["train"]),hold_rms_all=rms(d["hold"]),
            hold_pixels=int(d["hold"].sum()),covered_hold_pixels=int(hold.sum())))
        np.savez_compressed(out/f"exposure_{i:04d}.npz",wavelength_nm=w,flux=d["y"],
            sigma=d["sigma"],prediction=p,train=d["train"],hold=d["hold"],covered=covered,
            transmission=np.asarray(d["P"]@atmospheric(d,d["columns"])))
        fig,ax=plt.subplots(2,1,figsize=(13,5),sharex=True,layout="constrained")
        good=d["train"]|d["hold"]
        ax[0].plot(w[good],d["y"][good],lw=.6,label="Data")
        ax[0].plot(w[good],p[good],lw=.7,label="Model")
        ax[0].legend(); ax[1].plot(w[good],r[good],lw=.6)
        ax[1].scatter(w[hold],r[hold],s=4,label="Covered holdout")
        ax[1].legend(); ax[1].set(xlabel=f"Observed {medium} nm",ylabel="Residual / sigma")
        fig.savefig(out/f"exposure_{i:04d}.png",dpi=130); plt.close(fig)
    def pooled(validation):
        a=[r for r in rows if r["validation"]==validation and r["hold_rms"] is not None]
        count=sum(r["covered_hold_pixels"] for r in a)
        full=[r for r in rows if r["validation"]==validation]
        total=sum(r["hold_pixels"] for r in full)
        return dict(rms=float(np.sqrt(sum(r["hold_rms"]**2*r["covered_hold_pixels"] for r in a)/count)) if count else None,
                    rms_all=float(np.sqrt(sum(r["hold_rms_all"]**2*r["hold_pixels"] for r in full)/total)) if total else None,
                    covered_pixels=count,total_hold_pixels=total)
    report=dict(settings={k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()},
        initial_objective=baseline,objective=history,iterations=len(history),
        objective_converged=len(history)>1 and abs(history[-2]-history[-1])<=1e-5*max(history[-1],1.),
        training_holdout=pooled(False),validation_holdout=pooled(True),
        supported_stellar_nodes=int((information>threshold).sum()),total_stellar_nodes=len(grid),
        wavelength_medium=medium,sampling=data[0].get("sampling","integrated"),
        training_stellar_rv_range=[min(r["stellar_rv"] for r in rows if not r["validation"]),max(r["stellar_rv"] for r in rows if not r["validation"])],results=rows,
        limitations="OOT input required; fixed RV, R and wavelength shifts; diagonal noise; regularized relative flux grid, not a posterior; smooth continuum is not uniquely separable from per-exposure continua; diagonal information is sensitivity, not uncertainty; input initial masks/columns can leak information; validation nuisance parameters fitted only on its train pixels; legacy prebroadened inputs cannot recover intrinsic unbroadened profiles.")
    (out/"fit.json").write_text(json.dumps(report,indent=2,default=str))
    print(json.dumps(rows,indent=2),flush=True)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("datasets",nargs="+",type=Path,help="One segment, OOT portable JAX datasets, e.g. one folder per night")
    p.add_argument("--validate",action="append",type=Path,default=[],help="Independent OOT exposure directory; repeatable")
    p.add_argument("--output",required=True,type=Path)
    p.add_argument("--dv",type=float,default=1.,help="Stellar grid spacing in km/s")
    p.add_argument("--resolution",type=float,help="Override fixed instrumental R for every exposure")
    p.add_argument("--iterations",type=int,default=12)
    p.add_argument("--smooth",type=float,default=30.)
    p.add_argument("--anchor",type=float,default=.3)
    p.add_argument("--fixed-columns",action="store_true",help="Keep supplied telluric columns fixed")
    p.add_argument("--min-information-fraction",type=float,default=.01,help="Relative diagonal-information cutoff for coverage diagnostics")
    p.add_argument("--allow-unverified-oot",action="store_true",help="Explicitly trust OOT selection of older exports with no OOT flag")
    a=p.parse_args(argv)
    if a.output.exists(): p.error("Output already exists")
    if a.resolution is not None and (not np.isfinite(a.resolution) or a.resolution<=0): p.error("Invalid R")
    if not np.isfinite([a.smooth,a.anchor]).all(): p.error("Invalid regularization")
    if not 0<=a.min_information_fraction<1: p.error("Invalid information cutoff")
    data=load_datasets(a.datasets,allow_unverified_oot=a.allow_unverified_oot)+load_datasets(a.validate,True,a.allow_unverified_oot)
    if len({d["sha256"] for d in data})!=len(data): p.error("Duplicate exposure file content")
    ids=[str(d["source_id"]) for d in data if "source_id" in d]
    if len(set(ids))!=len(ids): p.error("Duplicate physical exposure/segment across training or validation")
    for key in ("segment","object","setting","sampling","wavelength_medium"):
        if len({str(d[key]) for d in data if key in d})>1: p.error(f"Mixed {key}; fit one target/segment/forward convention at a time")
    if a.resolution is not None and data[0]["sampling"]=="prebroadened": p.error("R is already in the simulated stellar profile in prebroadened mode")
    grid=prepare(data,a.dv,a.resolution)
    star,information,history,baseline=fit(data,grid,a.iterations,a.smooth,a.anchor,a.fixed_columns)
    save_results(a.output,data,grid,star,information,history,baseline,a)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
