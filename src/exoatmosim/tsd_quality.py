"""Resolution-level differential spectral QC; never uses recovered amplitude."""
import numpy as np
from scipy.interpolate import BSpline
from scipy.linalg import eigh
from .observing.native_pixel_forward import C
from .observational_oot_diagnostics import atomic_json
from .observational_planet_tests import save

def export(knots,c,H,prior,R,V,out,night_information=None):
    n=len(c); x=np.linspace(knots[3],knots[-4],4*n)
    B=BSpline.design_matrix(x,knots,3).toarray()
    grid=np.array([knots[j+1:j+4].mean() for j in range(n)])
    # Differential Gaussian probes in coefficient space: approximate
    # localized resolved features, not exact continuous Gaussian profiles.
    gains=[]; sensitivities=[]
    for width in (3.,5.,10.):
        P=np.exp(-.5*((grid[:,None]-x[None,:])*C/(width/2.354820045))**2)
        P-=P.mean(axis=0)
        norm=np.sum(P*P,axis=0)
        gains.append(np.sum(P*(R@P),axis=0)/norm)
        sensitivities.append(np.sqrt(np.maximum(np.sum(P*(H@P),axis=0),0)))
    gains=np.array(gains); sensitivities=np.array(sensitivities)
    # Restrict inverse curvature to the mean-zero gauge, without treating
    # the constant transit depth as measured.
    from scipy.linalg import null_space
    U=null_space(np.ones((1,n)))
    M=U.T@(H+prior)@U
    e,W=eigh((M+M.T)/2)
    if e[0]<=0: raise ValueError("Nonpositive differential curvature")
    inv=(U@W/e)@(U@W).T
    local=np.sqrt(np.maximum(np.sum((B@inv)*B,axis=1),0))*1000
    sampling=np.sqrt(np.maximum(np.sum((B@V)*B,axis=1),0))*1000
    ref=np.median(local[np.isfinite(local)&(local>0)])
    flags=np.zeros(len(x),np.uint8)
    flags[~np.isfinite(local)|(local<=0)|(local>2*ref)]|=1
    flags[~np.isfinite(gains[1])|(abs(gains[1]-1)>.2)]|=2
    sref=np.median(sensitivities[1])
    flags[sensitivities[1]<.2*sref]|=4
    keep=flags==0
    wave=np.exp(x); depth=B@c*1000
    save(out/"spectral_quality.npz",wavelength_nm=wave,mask=keep,flags=flags,gains=gains,
         sensitivities=sensitivities,local_sigma_ppm=local,sampling_sigma_ppm=sampling)
    atomic_json(out/"spectral_quality.json",dict(retained_fraction=float(keep.mean()),reference_sigma_ppm=float(ref),
        flags={"1":"local uncertainty >2x median or invalid","2":"5 km/s differential probe gain outside 0.8-1.2","4":"5 km/s sensitivity below 20% median"},
        limitations="Provisional amplitude-independent output QC. Probe shapes in coefficient space. Conditional on frozen nuisance model and adopted noise. No calibrated detection significance or hard detector mask."))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(4,1,figsize=(14,10),sharex=True,layout="constrained")
    ax[0].plot(wave,depth,color=".6"); ax[0].plot(wave,np.where(keep,depth,np.nan)); ax[0].set_ylabel("Differential depth ppm")
    ax[1].plot(wave,np.where(keep,depth,np.nan)); ax[1].set_ylabel("Retained ppm")
    for j,width in enumerate((3,5,10)): ax[2].plot(wave,gains[j],label=f"{width} km/s")
    ax[2].axhline(1,color=".5"); ax[2].legend(); ax[2].set_ylabel("Differential gain")
    ax[3].plot(wave,local,label="Curvature"); ax[3].plot(wave,sampling,label="Sampling"); ax[3].set(yscale="log",ylabel="Uncertainty ppm",xlabel="Planet rest vacuum nm"); ax[3].legend()
    for a in ax:
        a.fill_between(wave,0,1,where=~keep,transform=a.get_xaxis_transform(),color=".7",alpha=.18)
    fig.savefig(out/"planet_features.png",dpi=150); plt.close(fig)
    if night_information:
        fig,ax=plt.subplots(figsize=(13,4),layout="constrained")
        for night,h in night_information.items(): ax.plot(np.exp(grid),np.maximum(np.diag(h),1e-30),label=str(night))
        ax.set(yscale="log",xlabel="Planet rest vacuum nm",ylabel="Projected information diagonal"); ax.legend()
        fig.savefig(out/"nightly_support.png",dpi=150); plt.close(fig)
