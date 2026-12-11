"""Native signed planetary null pilot. Reads only N2/N3 and empirical fits."""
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
from .observing.native_planet_information import planet_basis,refine


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--campaign",type=Path,required=True)
    p.add_argument("--master",type=Path,required=True)
    p.add_argument("--initial",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--planet-spacing",type=float,default=1.5)
    p.add_argument("--planet-smooth",type=float,default=1.)
    p.add_argument("--planet-anchor",type=float,default=.01)
    p.add_argument("--iterations",type=int,default=12)
    p.add_argument("--tol",type=float,default=None,help="Absolute predicted chi-square decrease tolerance")
    p.add_argument("--segment",type=int,default=18)
    p.add_argument("--oversampling",type=float,default=80.)
    a=p.parse_args()
    if min(a.planet_spacing,a.planet_smooth,a.planet_anchor)<=0: p.error("Positive prior settings required")
    meta=json.loads((a.initial/"summary.json").read_text())
    if meta["convergence_status"]!="stationarity_verified": raise ValueError("Initial solution not certified")
    variant=meta["variant"]
    tol=a.tol if a.tol is not None else (1e-12 if variant=="N2_joint_null" else .005)
    if not np.isfinite(tol) or tol<=0: p.error("Positive finite tolerance required")
    if variant not in ("N2_joint_null","N3_noisy_null"): raise ValueError("Null data only")
    f=np.load(a.initial/"joint_fit.npz",allow_pickle=False)
    centers=f["wavelength_nm"]; edges=f["edges_nm"]
    arrays={k:[] for k in ("y","sigma","valid","rv","vp","weight","am","seed","exposure")}
    master_hash=digest(a.master); R=None
    for seed in np.unique(f["exposure_seed"]):
        root=a.campaign/f"seed_{seed:04d}"
        w,y,s,g,m=load_segment(root,variant,a.segment)
        if m["master_sha256"]!=master_hash: raise ValueError("Master mismatch")
        rv=np.atleast_1d(np.genfromtxt(root/"rv_kms.csv",names=True,delimiter=","))
        cond=read_observing_conditions(root/"observing_conditions.ecsv")
        if not np.array_equal(rv["source_exposure"],m["source_exposures"]) or len(cond)!=len(y) or not np.allclose(rv["mid_jd_utc"],cond["midpoint_jd_utc"],rtol=0,atol=1e-8): raise ValueError("Geometry mismatch")
        vac=vacuum(w,m["wavelength_medium"])
        ix=np.flatnonzero((vac>=centers[0])&(vac<=centers[-1]))
        if not np.array_equal(vac[ix],centers) or not np.array_equal(vacuum(pixel_edges(w),m["wavelength_medium"])[ix[0]:ix[-1]+2],edges): raise ValueError("Detector mismatch")
        if R is None: R=float(m["resolution"])
        elif R!=float(m["resolution"]): raise ValueError("Resolution mismatch")
        for k,v in dict(y=y[:,ix],sigma=s[:,ix],valid=g[:,ix],rv=rv["rvstar_observer_kms"],vp=rv["rvplanet_observer_kms"],weight=rv["transit_weight"],am=np.asarray(cond["airmass"]),seed=np.full(len(y),seed),exposure=rv["source_exposure"]).items(): arrays[k].append(v)
    d={k:np.concatenate(v) for k,v in arrays.items()}
    J=Joint(edges,R,d["rv"],d["y"],d["sigma"],d["valid"],d["am"],a.master,meta["spacing_kms"],a.oversampling,meta["sigma_floor"])
    J.raw_sigma=d["sigma"]/J.norm
    if not np.array_equal(J.knots,f["knots"]) or not np.array_equal(d["seed"],f["exposure_seed"]) or not np.array_equal(d["exposure"],f["source_exposure"]) or not np.array_equal(J.g,f["valid"]) or not np.allclose(J.y,f["observed"],rtol=0,atol=1e-12): raise ValueError("Initial fit mismatch")
    knots,basis=planet_basis(J,d["vp"],d["weight"],a.planet_spacing)
    n=len(knots)-4; N=int(J.g.sum())
    L=penalty(J,meta["penalty"],N)
    D=sparse.diags([np.ones(n-2),-2*np.ones(n-2),np.ones(n-2)],[0,1,2],shape=(n-2,n))
    # Prior on coefficients in 1000 ppm units. Explicit diagnostic setting,
    # not selected on null outcome or injected truth.
    Rp=a.planet_smooth*(D.T@D)+a.planet_anchor*sparse.eye(n)
    Rjoint=sparse.block_diag((L.T@L,Rp)).toarray()
    a.output.mkdir(parents=True,exist_ok=False)
    c,depth,q,info,h,status=refine(J,f["coefficients"],np.zeros(n),f["log_columns"],basis,d["weight"],Rjoint,a.iterations,tol=tol)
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
        stellar_penalty=meta["penalty"],stellar_min=float(star.min()),stellar_max=float(star.max()),
        residual_rms_ppm=float(np.sqrt(np.mean(residual[J.g]**2))*1e6),
        chi2_per_valid=float(np.mean((residual[J.g]*J.w[J.g])**2)),
        planet_rms_ppm=float(np.sqrt(np.mean(spectrum**2))),planet_max_abs_ppm=float(np.max(np.abs(spectrum))),
        response_trace=float(np.trace(info["response"])),planet_coefficients=n,
        information_eigen_min=float(eigen.min()),information_eigen_max=float(eigen.max()),
        limitations="Local Gauss Newton with fixed diagnostic planet prior, no predictive planet tuning. Full padded rest grid includes weakly supported edges. Covariance conditional on model and priors; not calibrated posterior. No truth or planetary template used. Noisy and noiseless stellar settings differ.")
    np.savez_compressed(a.output/"planet_null.npz",planet_knots=knots,planet_coefficients_ppm=depth*1000,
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
    fig.savefig(a.output/"planet_null.png",dpi=150)
    plt.close(fig)
    if status=="stationarity_verified":
        from .native_spectral_quality import export_quality
        with np.load(a.output/"planet_null.npz",allow_pickle=False) as saved:
            export_quality(saved,a.output)


if __name__=="__main__": main()
