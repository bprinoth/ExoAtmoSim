"""Post-fit SIM08 validation. Never imported by the extraction driver."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline
from scipy.linalg import eigh
from scipy.ndimage import gaussian_filter1d
from astropy.io import fits
from .observational_extract import sha,metadata
from .observational_overnight import read,atomic
from .observing.native_orders import vacuum
from .observing.native_pixel_forward import interpolator,C
from .observational_truth_validation import whitened

def verify(plan,roots,k):
    truth=[]
    for obs,root in zip(map(Path,plan["observations"]),roots):
        m=read(root/"campaign_manifest.json")
        if m["master_sha256"]!=plan["master_sha256"] or float(m["resolution"])!=float(plan["config"]["resolution"]):
            raise ValueError("Generating provenance mismatch")
        if sha(root/"source_config")!=m["source_config_sha256"]: raise ValueError("Changed source config")
        t,am,vs,vp,w=metadata(obs,plan["config"])
        rv=np.atleast_1d(np.genfromtxt(root/"rv_kms.csv",delimiter=",",names=True))
        for actual,key,tol in ((t,"mid_jd_utc",1e-8),(vs,"rvstar_observer_kms",1e-4),(vp,"rvplanet_observer_kms",1e-4),(w,"transit_weight",1e-6)):
            np.testing.assert_allclose(actual,rv[key],rtol=0,atol=tol)
        for name in ("order","sigma","wave"):
            p=obs/f"{name}_{k}.fits"; original=root/"N5_noisy_planet"/f"{'noise' if name=='sigma' else name}_{k}.fits"
            if sha(p)!=plan["input_sha256"][str(p)]: raise ValueError("Changed observation")
            np.testing.assert_array_equal(fits.getdata(p),fits.getdata(original))
        p=root/"truth"/"planet_intrinsic.npz"
        with np.load(p,allow_pickle=False) as f:
            medium=str(f["wavelength_medium"].item())
            if medium!=m["planet_medium"]: raise ValueError("Truth medium mismatch")
            wave=vacuum(f["wavelength_nm"],medium); flux=f["flux"]
        truth.append((wave,flux,sha(p)))
    return truth

def score(folder,out,truth):
    meta=read(folder/"summary.json")
    if sha(folder/"measurement.npz")!=meta["fit_sha256"]: raise ValueError("Changed measurement")
    with np.load(folder/"measurement.npz",allow_pickle=False) as f:
        pk=f["planet_knots"]; mix=f["planet_mixing"]; d=f["planet_coefficients_ppm"]; R=f["response"]; cov=f["detector_noise_covariance"]*1e6
    x=np.linspace(pk[3],pk[-4],max(24000,40*len(d)))
    # Do not extrapolate truth. Partial padded domain means the response
    # comparison is conditional on a minimum-norm continuation.
    g=np.ones(len(x),bool)
    for w,_,_ in truth: g &= (x>=np.log(w.min()))&(x<=np.log(w.max()))
    if g.mean()<.95: raise ValueError("Insufficient truth coverage")
    yy=[(1-interpolator(w,f)(x[g]))*1e6 for w,f,_ in truth]
    for v in yy[1:]: np.testing.assert_allclose(v,yy[0],atol=1e-6,rtol=0)
    B=BSpline.design_matrix(x[g],pk,3)@mix
    # Fit differential shape around the known truth mean; outside coverage,
    # the minimum-norm solution tends to the mean, not zero absolute depth.
    mu=float(np.mean(yy[0])); coef=np.linalg.lstsq(B,yy[0]-mu,rcond=1e-10)[0]+mu
    # Comparison uses the exact saved reporting matrix including mean removal.
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,1,figsize=(13,7),layout="constrained")
    result=dict(segment=meta["segment"],optimizer=meta["status"],shared_bounds=meta["shared_bounds"],
        scoring_version="fixed_injected_grey_v2",truth_coverage=float(g.mean()),fit_sha256=meta["fit_sha256"],truth_sha256=[v[2] for v in truth],reports={},
        limitations="Conditional on known injected grey depth; no unbounded grey profiling. Local response; minimum-norm continuation about truth mean where padded domain uncovered. One realization, no null or injection certification. Nominal reporting scales.")
    for rr,a in zip((100000,50000),ax):
        with np.load(folder/f"report_R{rr}.npz",allow_pickle=False) as f:
            w=f["wavelength_nm"]; T=f["reporting_matrix"]; y=f["depth_ppm"]
        if not np.all((w>=max(t[0].min() for t in truth))&(w<=min(t[0].max() for t in truth))): raise ValueError("Report outside truth coverage")
        pred=T@R@coef
        Cn=T@cov@T.T; Cn=(Cn+Cn.T)/2
        # The free-throughput estimator has a nearly unidentifiable grey
        # direction. Unbounded GLS profiling of that direction can remove
        # the actual differential signal (the local grey derivative at a
        # nonzero fitted spectrum need not be exactly zero).
        # In simulation validation the injected grey level is KNOWN, so
        # condition on that level instead of fitting an arbitrary offset.
        e,U=eigh(Cn)
        if e[-1]<=0 or e[0]<-1e-8*e[-1]: raise ValueError("Invalid report covariance")
        keep=e>e[-1]*1e-8
        W=U[:,keep].T/np.sqrt(e[keep])[:,None]
        grey=T@R@np.ones(len(coef)); shape=T@R@(coef-mu)
        v=W@grey; s=W@shape; obs=W@(y-mu*grey)
        err=W@(y-pred); dof=int(keep.sum())
        if not np.isfinite(s).all() or s@s<=0: raise ValueError("No identifiable truth shape")
        amp=float(s@obs/(s@s)); ampse=float(1/np.linalg.norm(s))
        # Report sensitivity to a 1000 ppm change in assumed grey depth,
        # without projecting out the weak direction.
        grey_sensitivity=float(1000*(s@v)/(s@s))
        grey_norm=float(np.linalg.norm(v))
        rms=lambda x:float(np.sqrt(np.mean(x*x)))
        se=np.sqrt(np.maximum(np.diag(Cn),0))
        result["reports"][str(rr)]=dict(amplitude=amp,amplitude_sigma=ampse,whitened_chi2_per_mode=float(err@err/dof),
            rank=dof,grey_reference_ppm=mu,grey_whitened_norm_per_ppm=grey_norm,amplitude_change_per_1000ppm_grey=grey_sensitivity,residual_rms_ppm=rms(y-pred),noise_rms_ppm=rms(se))
        a.plot(w,y,label="Recovered",lw=.8); a.fill_between(w,y-se,y+se,alpha=.15)
        a.plot(w,pred,label="Response-matched truth",lw=1); a.set(ylabel="Differential ppm",title=f"Nominal R{rr}"); a.legend()
    ax[-1].set_xlabel("Vacuum rest wavelength nm")
    out.mkdir(parents=True,exist_ok=True); fig.savefig(out/"comparison.png",dpi=140); plt.close(fig)
    atomic(out/"summary.json",result); return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extraction",type=Path,required=True)
    p.add_argument("--truth-roots",type=Path,nargs="+",required=True,help="Generating seed directories, in observation order (not the blinded copies)")
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args(); root=a.extraction.resolve(); out=a.output.resolve(); roots=[x.resolve() for x in a.truth_roots]
    plan=read(root/"settings.json")
    if plan["kind"]!="simulation" or len(roots)!=len(plan["observations"]): p.error("Require matching simulated truth roots")
    for r in [root,*roots,*map(Path,plan["observations"])]:
        r=r.resolve()
        if r==out or r in out.parents or out in r.parents: p.error("Separate output")
    status=read(root/"campaign_status.json"); out.mkdir(parents=True,exist_ok=True)
    result={}
    for key,rec in status.items():
        if rec["status"]!="exported": continue
        k=int(key); folder=root/f"segment_{k:02d}"
        try:
            if sha(folder/"measurement.npz")!=rec["sha256"]: raise ValueError("Changed fit")
            result[key]=score(folder,out/f"segment_{k:02d}",verify(plan,roots,k))
        except Exception as exc: result[key]=dict(error=repr(exc))
        atomic(out/"summary.json",result); print(key,result[key],flush=True)

if __name__=="__main__": main()
