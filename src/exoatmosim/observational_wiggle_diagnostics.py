"""Read-only REAL04 wiggle/telluric diagnostic; training exposures only."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline,PchipInterpolator
from scipy.ndimage import gaussian_filter1d
from scipy.stats import spearmanr
from .observational_real04 import inputs
from .observational_extract import sha
from .observing.native_telluric import load_master
from .observing.native_pixel_forward import C

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--observations",type=Path,nargs=3,required=True)
    p.add_argument("--candidate",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    e,d,b,cfg,master,tr,va,te,score,prov=inputs(a.source.resolve(),[r.resolve() for r in a.observations])
    m=json.loads((a.candidate/"summary.json").read_text())
    if m["provenance"]!=prov or sha(a.candidate/"fit.npz")!=m["fit_sha256"]: raise ValueError("Checkpoint provenance mismatch")
    np.testing.assert_array_equal(m["train"],tr)
    with np.load(a.candidate/"fit.npz",allow_pickle=False) as f:
        sk,tk,z,q,coeff=[f[k] for k in ("stellar_knots","telluric_knots","z","q","physical_coefficients")]
    ns=len(sk)-4; nt=len(tk)-4
    if len(z)!=ns+2*nt: raise ValueError("Expected hybrid model")
    shifts=np.log1p(d["rv"][tr]/C)
    # Restrict to common observed coverage for all training exposures, with edge guard.
    ee=np.broadcast_to(e,(len(d["seed"]),e.shape[-1])) if e.ndim==1 else e
    guard=20/C
    lo=max(sk[3],np.max(tk[3]-shifts),np.max(np.log(ee[tr,0])-shifts))+guard
    hi=min(sk[-4],np.min(tk[-4]-shifts),np.min(np.log(ee[tr,-1])-shifts))-guard
    x=np.arange(lo,hi,.15/C)
    if len(x)<100: raise ValueError("Insufficient common coverage")
    s=BSpline(sk,coeff,3)(x)
    R=m["spec"]["R"]; sq=np.sqrt(8*np.log(2.))
    sb=gaussian_filter1d(s,C/(R*sq*.15))
    fine=(s-sb)/np.maximum(sb,1e-8)
    # Low stellar gradient/curvature subset is a diagnostic, not independent truth.
    slope=np.gradient(sb,.15); curvature=np.gradient(slope,.15)
    quiet=(abs(slope)<=np.quantile(abs(slope),.5))&(abs(curvature)<=np.quantile(abs(curvature),.5))
    w,dr,we,_,_,_=load_master(master,np.exp(lo+min(shifts))-.5,np.exp(hi+max(shifts))+.5)
    dry=PchipInterpolator(np.log(w),dr,extrapolate=False)
    wet=PchipInterpolator(np.log(w),we,extrapolate=False)
    md=BSpline(tk,z[ns:ns+nt],3,extrapolate=False)
    mw=BSpline(tk,z[ns+nt:],3,extrapolate=False)
    fitted=[]; reference=[]; intrinsic=[]
    for i,shift in zip(tr,shifts):
        u=x+shift
        td=d["am"][i]*np.exp(q[i,0])*np.maximum(dry(u),0)
        tw=d["am"][i]*np.exp(q[i,1])*np.maximum(wet(u),0)
        T=np.exp(-td*np.exp(md(u))-tw*np.exp(mw(u)))
        T0=np.exp(-td-tw)
        sig=C/(R*np.exp(q[i,-1])*sq*.15)
        intrinsic.append(T)
        fitted.append(gaussian_filter1d(T,sig))
        reference.append(gaussian_filter1d(T0,sig))
    T=np.asarray(fitted); T0=np.asarray(reference); Ti=np.asarray(intrinsic)
    night=d["seed"][tr]
    med=np.stack([np.median(T[night==n],axis=0) for n in np.unique(night)])
    worst=T.min(axis=0); best=T.max(axis=0)
    depth=1-best
    grad=np.sqrt(np.mean(np.gradient(T,.15,axis=1)**2,axis=0))
    curv=np.sqrt(np.mean(np.gradient(np.gradient(T,.15,axis=1),.15,axis=1)**2,axis=0))
    mismatch=np.sqrt(np.mean((T-T0)**2,axis=0))
    # Approximate high-frequency envelope at a 3 km/s scale.
    power=gaussian_filter1d(fine*fine,3/(sq*.15))
    masks={"all_clear_95":worst>.95,"some_clear_95":(best>.95)&(worst<=.95),
           "persistent_below_80":best<.8,"persistent_below_50":best<.5}
    interior=np.ones(len(x),bool); interior[:100]=False; interior[-100:]=False
    def stats(mask):
        mask=mask&interior
        return dict(samples=int(mask.sum()),velocity_extent_kms=float(mask.sum()*.15),
                    rms_percent=float(100*np.sqrt(np.mean(fine[mask]**2))) if mask.any() else None)
    def corr(v,mask):
        mask=mask&interior
        if mask.sum()<3 or np.ptp(v[mask])==0 or np.ptp(power[mask])==0: return None
        return float(spearmanr(v[mask],power[mask]).statistic)
    result=dict(candidate=str(a.candidate),fit_sha256=m["fit_sha256"],
        groups={k:dict(all=stats(v),quiet_star=stats(v&quiet)) for k,v in masks.items()},
        correlations={k:dict(all=corr(v,interior),quiet_star=corr(v,quiet)) for k,v in
            dict(persistent_depth=depth,telluric_gradient=grad,telluric_curvature=curv,hybrid_vs_library=mismatch).items()},
        limitations="Descriptive correlations, no independent pixel p-values; intrinsic minus Gaussian includes genuine stellar curvature; standalone broadened telluric transmission is a diagnostic not a detector product; fitted opacity not independent truth.")
    a.output.mkdir(parents=True,exist_ok=False)
    np.savez_compressed(a.output/"wiggle_arrays.npz",wavelength_nm=np.exp(x),stellar=s,stellar_broadened=sb,
        fractional_fine=fine,local_power=power,telluric_fitted=T,telluric_reference=T0,telluric_intrinsic=Ti,
        training_ids=tr,night=night,exposure=d["exposure"][tr],stellar_rv=d["rv"][tr],
        airmass=d["am"][tr],night_median=med,quiet_star=quiet,interior=interior,
        telluric_gradient=grad,telluric_curvature=curv,hybrid_vs_library=mismatch)
    (a.output/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for name,l,h in [("full",np.exp(lo),np.exp(hi)),("2261",2261.15,2261.85),("2268",2267.8,2268.8),("2274",2274.15,2274.85)]:
        fig,ax=plt.subplots(4,1,sharex=True,figsize=(14,9),layout="constrained")
        wave=np.exp(x)
        ax[0].plot(wave,s,label="Intrinsic"); ax[0].plot(wave,sb,label="Broadened"); ax[0].legend()
        ax[1].plot(wave,100*fine); ax[1].set_ylabel("Fine structure [%]")
        for n,t in enumerate(med): ax[2].plot(wave,t,label=f"Night {n}")
        ax[2].fill_between(wave,worst,best,alpha=.15); ax[2].legend(); ax[2].set_ylabel("Telluric transmission")
        ax[3].plot(wave,grad,label="Gradient"); ax[3].plot(wave,mismatch,label="Hybrid - library RMS"); ax[3].legend()
        ax[3].set(xlabel="Stellar reference-frame vacuum nm",xlim=(l,h))
        fig.savefig(a.output/f"{name}.png",dpi=150); plt.close(fig)
    print(json.dumps(result,indent=2),flush=True)

if __name__=="__main__": main()
