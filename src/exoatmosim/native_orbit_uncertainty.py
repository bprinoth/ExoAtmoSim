"""Checkpoint-based orbital spectral uncertainty, without atmospheric truth.

Profile weights are exploratory, not a marginalized likelihood. Covariances
are local Gauss-Newton curvature in coefficient coordinates, not calibrated
posterior uncertainties. Detector sampling covariance is exported separately.
"""
import json
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline
from scipy.linalg import cho_factor, cho_solve
from .observing.native_pixel_forward import C
from .observing.native_profile import penalty
from .observing.native_planet_information import assemble, information
from .native_spectral_quality import spectral_support, export_quality


def profile_weights(kp,objective):
    """Trapezoid quadrature for flat Kp measure, including irregular grids."""
    k=np.asarray(kp,float); o=np.asarray(objective,float)
    if k.ndim!=1 or o.shape!=k.shape or len(k)<3 or not np.isfinite(k).all() or not np.isfinite(o).all() or np.any(np.diff(k)<=0):
        raise ValueError("Require finite increasing grid and objectives")
    widths=np.r_[np.diff(k)[0]/2,(k[2:]-k[:-2])/2,np.diff(k)[-1]/2]
    w=widths*np.exp(-.5*(o-o.min()))
    return w/w.sum()


def mixture_moments(weights,means,covariances):
    w=np.asarray(weights,float); m=np.asarray(means,float); c=np.asarray(covariances,float)
    if m.ndim!=2 or w.shape!=(len(m),) or c.shape!=(len(m),m.shape[1],m.shape[1]) or not np.isfinite(w).all() or np.any(w<0) or not np.isclose(w.sum(),1):
        raise ValueError("Invalid mixture shapes or weights")
    mean=w@m
    centered=m-mean
    within=np.einsum("i,ijk->jk",w,c)
    between=(centered.T*w)@centered
    return mean,within,between


def load_profile_settings(a,root):
    settings=json.loads((root/"fit_settings.json").read_text())
    profile=json.loads((root/"orbital_profile.json").read_text())
    trials=profile["trials"]
    if len(trials)<3 or any(t["status"]!="stationarity_verified" for t in trials):
        raise ValueError("Require complete certified profile; cannot bridge failed trials")
    for key in ("variant","segment","window_nm","stellar_spacing_kms","stellar_penalty","planet_spacing_kms","planet_smooth","planet_anchor"):
        if settings[key]!=profile[key]: raise ValueError(f"Profile settings mismatch: {key}")
    for key in ("variant","segment","window_nm","seeds","planet_smooth","planet_anchor"):
        setattr(a,key,settings[key])
    a.stellar_spacing=settings["stellar_spacing_kms"]
    a.planet_spacing=settings["planet_spacing_kms"]
    a.stellar_penalty=settings["stellar_penalty"]
    a.tol=settings["tolerance"]
    a.iterations=settings["iterations"]
    a.single_prior=True
    a.kp_grid=sorted(t["kp_kms"] for t in trials)
    # Older profiles did not record oversampling; caller must supply original value.
    if "oversampling" in settings and a.oversampling!=settings["oversampling"]:
        raise ValueError("Oversampling mismatch")
    return a


def evaluate_checkpoints(J,d,knots,D,stellar_penalty,a,root):
    profile=json.loads((root/"orbital_profile.json").read_text())
    trials=sorted(profile["trials"],key=lambda t:t["kp_kms"])
    n=len(knots)-4; N=int(J.g.sum())
    if N!=profile["valid"]: raise ValueError("Valid detector count mismatch")
    with np.load(root/"orbital_geometry.npz",allow_pickle=False) as g:
        for key,value in dict(phase_sin=d["phase_sin"],offset_kms=d["offset"],transit_weight=d["weight"],seed=d["seed"],exposure=d["exposure"],planet_knots=knots).items():
            np.testing.assert_array_equal(g[key],value,err_msg=key)
    L=penalty(J,stellar_penalty,N)
    Rp=a.planet_smooth*(D.T@D)+a.planet_anchor*sparse.eye(n)
    R=sparse.block_diag((L.T@L,Rp)).toarray()
    grid=np.linspace(knots[3],knots[-4],3*n); wave=np.exp(grid)
    B=BSpline.design_matrix(grid,knots,3).toarray()
    means=[]; covs=[]; noises=[]; masks=[]; gains=[]; checks=[]
    def sigma(cov):
        return np.sqrt(np.maximum(np.einsum("ij,jk,ik->i",B,cov,B),0))
    for t in trials:
        kp=t["kp_kms"]; vp=d["offset"]+kp*d["phase_sin"]
        def basis(i):
            if d["weight"][i]==0: return sparse.csr_matrix((len(J.x),n))
            return sparse.csr_matrix(BSpline.design_matrix(J.x-np.log1p(vp[i]/C),knots,3,extrapolate=False))
        with np.load(root/f"trial_{kp:g}.npz",allow_pickle=False) as f:
            np.testing.assert_array_equal(f["planet_knots"],knots)
            u=np.log(f["stellar_coefficients"]); depth=f["planet_coefficients_ppm"]/1000
            q=f["log_columns"]
        if len(u)!=J.n or depth.shape!=(n,) or q.shape!=(len(vp),2):
            raise ValueError("Checkpoint dimensions mismatch")
        chi,q,H,g,noise=assemble(J,u,depth,q,basis,d["weight"])
        z=np.r_[u,depth]; objective=float(chi+z@R@z)
        grad=g+R@z; M=H+R
        scale=np.sqrt(np.maximum(np.diag(M),1e-12))
        step=cho_solve(cho_factor(M/scale[:,None]/scale[None,:]),grad/scale)/scale
        decrease=float(grad@step)
        if abs(objective-t["objective"])>max(1e-5,1e-9*abs(t["objective"])):
            raise ValueError(f"Checkpoint objective mismatch at {kp}: {objective} vs {t['objective']}")
        if not 0<=decrease< a.tol:
            raise ValueError(f"Checkpoint stationarity failed at {kp}: {decrease}")
        info=information(H,R,noise,J.n)
        m=depth*1000; cov=info["covariance"]*1e6; nc=info["detector_noise_covariance"]*1e6
        se=sigma(cov); ne=sigma(nc)
        qc,_=spectral_support(wave,knots,info["response"],se)
        folder=a.output/f"kp_{kp:g}"; folder.mkdir()
        # Retain original information convention: 1000 ppm coefficient units.
        product=dict(planet_knots=knots,planet_coefficients_ppm=m,planet_wavelength_nm=wave,
            planet_depth_ppm=B@m,local_sigma_ppm=se,detector_sigma_ppm=ne,
            stellar_coefficients=np.exp(u),stellar_knots=J.knots,log_columns=q,
            exposure_seed=d["seed"],source_exposure=d["exposure"],transit_weight=d["weight"],
            planet_precision=Rp.toarray(),valid=J.g,**info)
        np.savez_compressed(folder/"conditional.npz",**product,**qc)
        means.append(m); covs.append(cov); noises.append(nc); masks.append(qc["spectral_mask"]); gains.append(qc["broadband_response"])
        checks.append(dict(kp_kms=kp,objective=objective,undamped_decrease=decrease,retained_fraction=float(qc["spectral_mask"].mean())))
        print(json.dumps(checks[-1]),flush=True)
    k=np.array([t["kp_kms"] for t in trials]); o=np.array([t["objective"] for t in trials])
    w=profile_weights(k,o); means=np.array(means); covs=np.array(covs); noises=np.array(noises)
    mean,within,between=mixture_moments(w,means,covs)
    total=within+between
    # Mean conditional sampling covariance is not the marginal estimator noise:
    # trial fits reuse identical observations and their errors are correlated.
    mean_noise=np.einsum("i,ijk->jk",w,noises)
    best=int(np.argmin(o)); km=float(w@k); ks=float(np.sqrt(w@((k-km)**2)))
    support=w@np.asarray(masks,float)
    mask=support>=.95
    base=B@mean; best_spec=B@means[best]
    s0=sigma(within); so=sigma(between); st=sigma(total)
    np.savez_compressed(a.output/"profile_weighted_spectrum.npz",planet_knots=knots,planet_wavelength_nm=wave,
        kp_kms=k,profile_weights=w,objective=o,conditional_coefficients_ppm=means,
        mean_coefficients_ppm=mean,within_covariance_ppm2=within,orbital_covariance_ppm2=between,
        total_local_covariance_ppm2=total,mean_conditional_detector_covariance_ppm2=mean_noise,
        mean_depth_ppm=base,best_depth_ppm=best_spec,conditional_sigma_ppm=s0,
        orbital_sigma_ppm=so,total_local_sigma_ppm=st,weighted_support=support,spectral_mask=mask,
        conditional_masks=np.array(masks),conditional_broadband_response=np.array(gains))
    report=dict(best_grid_kp_kms=float(k[best]),profile_weighted_kp_kms=km,profile_weighted_kp_std_kms=ks,
        endpoint_weights=[float(w[0]),float(w[-1])],retained_fraction=float(mask.mean()),
        median_conditional_sigma_ppm=float(np.median(s0[mask])) if mask.any() else None,
        median_orbital_sigma_ppm=float(np.median(so[mask])) if mask.any() else None,
        median_total_sigma_ppm=float(np.median(st[mask])) if mask.any() else None,
        rms_mean_minus_best_ppm=float(np.sqrt(np.mean((base[mask]-best_spec[mask])**2))) if mask.any() else None,
        checks=checks,limitations="Exploratory flat-measure exp(-delta penalized objective/2) quadrature, not posterior; no nuisance determinant, prior calibration or coverage validation. Weighted support >=0.95 is provisional. Local curvature mixture only; mean conditional detector covariance is not marginal sampling covariance. No single effective response assumed.")
    (a.output/"summary.json").write_text(json.dumps(report,indent=2))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(4,1,figsize=(12,11),layout="constrained")
    ax[0].plot(k,w,"o-"); ax[0].set(xlabel="Kp [km/s]",ylabel="Grid mass",title="Exploratory profile weights (not posterior)")
    masked=lambda v:np.where(mask,v,np.nan)
    for i in range(len(k)):
        if w[i]>.01: ax[1].plot(wave,masked(B@means[i]),color=".55",alpha=.4,lw=.6)
    ax[1].plot(wave,masked(best_spec),label="Best grid spectrum",lw=.9)
    ax[1].plot(wave,masked(base),label="Profile-weighted spectrum",lw=1)
    ax[1].legend(); ax[1].set_ylabel("Depth [ppm]"); ax[1].margins(y=.08)
    ax[2].plot(wave,masked(base-best_spec)); ax[2].set_ylabel("Mean minus best [ppm]")
    for v,label in ((s0,"Conditional local"),(so,"Orbital spread"),(st,"Combined local")):
        ax[3].plot(wave,masked(v),label=label)
    ax[3].legend(); ax[3].set(xlabel="Planet rest vacuum wavelength [nm]",ylabel="Uncertainty [ppm]")
    for a0 in ax[1:]: a0.set_xlim(wave[0],wave[-1])
    fig.savefig(a.output/"orbital_spectral_uncertainty.png",dpi=180); plt.close(fig)
    export_quality(dict(planet_wavelength_nm=wave,planet_depth_ppm=best_spec,planet_knots=knots,
        local_sigma_ppm=sigma(covs[best]),detector_sigma_ppm=sigma(noises[best]),
        response=np.load(a.output/f"kp_{k[best]:g}"/"conditional.npz",allow_pickle=False)["response"]),a.output/"best_grid_quality")
    print(json.dumps(report,indent=2),flush=True)
