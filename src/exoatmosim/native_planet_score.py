"""NE4S: post-fit scoring only. Never imported by the blind estimator."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline
from scipy.ndimage import gaussian_filter1d
from .native_spectral_quality import spectral_support
from scipy.linalg import cho_factor, cho_solve, eigh
from .observing.native_orders import vacuum
from .observing.native_pixel_forward import interpolator, C


def rms(x):
    return float(np.sqrt(np.mean(np.asarray(x)**2)))


def whitened(residual,cov):
    eigen,U=eigh((cov+cov.T)/2)
    if eigen[-1]<=0 or eigen[0]<-1e-8*eigen[-1]:
        raise ValueError("Invalid noise covariance")
    rows=[]
    for cutoff in (1e-12,1e-10,1e-8,1e-6):
        keep=eigen>cutoff*eigen[-1]
        z=(U[:,keep].T@residual)/np.sqrt(eigen[keep])
        rows.append(dict(relative_cutoff=cutoff,rank=int(keep.sum()),
            chi2=float(z@z),chi2_per_mode=float(np.mean(z*z))))
    return rows


def score(campaign,fit,out):
    meta=json.loads((fit/"summary.json").read_text())
    if meta["status"]!="stationarity_verified" or meta["variant"] not in ("N4_planet","N5_noisy_planet"):
        raise ValueError("Require certified blind fit")
    if not (fit/"selection.json").exists(): raise ValueError("Missing frozen selection")
    path=fit/"planet_blind.npz"
    with np.load(path,allow_pickle=False) as f:
        knots=f["planet_knots"]; d=f["planet_coefficients_ppm"]
        A=f["response"]; cov=f["detector_noise_covariance"]*1e6
        leak=f["stellar_leakage"]
        seeds=np.unique(f["exposure_seed"])
        local_cov=f["covariance"]*1e6
    n=len(d)
    x=np.linspace(knots[3],knots[-4],max(24000,40*n))
    B=BSpline.design_matrix(x,knots,3).tocsr()
    truths=[]; resolutions=[]; broadened=[]
    for seed in seeds:
        root=campaign/f"seed_{seed:04d}"
        manifest=json.loads((root/"campaign_manifest.json").read_text())
        resolutions.append(float(manifest["resolution"]))
        with np.load(root/"truth"/"planet_intrinsic.npz",allow_pickle=False) as t:
            medium=str(t["wavelength_medium"].item())
            if medium!=manifest["planet_medium"]: raise ValueError("Truth medium mismatch")
            fn=interpolator(vacuum(t["wavelength_nm"],medium),t["flux"])
            truths.append((1-fn(x))*1e6)
            dx=x[1]-x[0]
            width=1/(resolutions[-1]*np.sqrt(8*np.log(2))*dx)
            pad=int(np.ceil(8*width))
            xp=x[0]+np.arange(-pad,len(x)+pad)*dx
            broadened.append(gaussian_filter1d((1-fn(xp))*1e6,width,truncate=8.)[pad:pad+len(x)])
    truth=truths[0]
    if len(set(resolutions))!=1: raise ValueError("Mixed resolving powers")
    instrument=broadened[0]
    for t in truths[1:]:
        np.testing.assert_allclose(t,truth,atol=1e-6,rtol=0)
    c=cho_solve(cho_factor((B.T@B).toarray()),B.T@truth)
    represented=B@c
    predicted=B@(A@c)
    recovered=B@d
    sigma=np.sqrt(np.maximum(np.asarray(B.multiply(B@cov).sum(axis=1)).ravel(),0))
    local_sigma=np.sqrt(np.maximum(np.asarray(B.multiply(B@local_cov).sum(axis=1)).ravel(),0))
    # Freeze the mask on the original output grid, then map nearest samples
    # to the dense scoring grid; no truth or recovered amplitudes enter QC.
    with np.load(path,allow_pickle=False) as f:
        w0=f["planet_wavelength_nm"]
        qc,ref=spectral_support(w0,knots,A,f["local_sigma_ppm"])
    w=np.exp(x)
    nearest=np.clip(np.searchsorted((w0[:-1]+w0[1:])/2,w),0,len(w0)-1)
    interior=qc["spectral_mask"][nearest]
    if not interior.any(): raise ValueError("No supported wavelengths for scoring")
    def metrics(g):
        # Remove each spectrum's mean independently only for shape diagnostics.
        center=lambda z:z[g]-np.mean(z[g])
        err=recovered[g]-predicted[g]
        good=sigma[g]>0
        return dict(samples=int(g.sum()),truth_mean_ppm=float(np.mean(truth[g])),
            recovered_mean_ppm=float(np.mean(recovered[g])),
            intrinsic_shape_rms_ppm=rms(center(truth)),
            predicted_shape_rms_ppm=rms(center(predicted)),
            recovered_shape_rms_ppm=rms(center(recovered)),
            basis_error_rms_ppm=rms((represented-truth)[g]),
            response_bias_rms_ppm=rms((predicted-represented)[g]),
            intrinsic_error_rms_ppm=rms((recovered-truth)[g]),
            response_residual_rms_ppm=rms(err),
            detector_sigma_rms_ppm=rms(sigma[g]),
            pointwise_normalized_rms=rms(err[good]/sigma[g][good]) if np.any(good) else None)
    # Test spectral structure relative to an unknown intrinsic constant depth.
    # GLS fits offset and template amplitude jointly in supported noise modes.
    e,U=eigh((cov+cov.T)/2)
    keep=e>e[-1]*1e-8
    W=U[:,keep].T/np.sqrt(e[keep])[:,None]
    X=W@np.column_stack((A@np.ones(n),A@(c-np.mean(c))))
    beta,_,rank,_=np.linalg.lstsq(X,W@d,rcond=None)
    shape=None
    if rank==2:
        V=np.linalg.inv(X.T@X)
        shape=dict(offset_ppm=float(beta[0]),amplitude=float(beta[1]),
            amplitude_sigma=float(np.sqrt(V[1,1])),rank=int(keep.sum()),
            note="Post-unblinding known-shape GLS diagnostic; conditional on fixed response and noise, not a blind detection significance.")
    report=dict(variant=meta["variant"],fit_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        seeds=seeds.tolist(),full=metrics(np.ones(len(x),bool)),interior=metrics(interior),
        covariance_modes=whitened(d-A@c,cov),known_shape_gls=shape,
        limitations="Uniform log-wavelength L2 basis projection; not detector-weighted projection. Frozen local linear response, no stellar leakage correction, nonlinear remainder or response uncertainty included. Noiseless supplied sigma describes hypothetical noise, not realized fluctuations. Adaptive mask is diagnostic only. Gaussian LSF-only truth is a visual reference, not the native detector prediction. Truth used exclusively after fit.")
    out.mkdir(parents=True,exist_ok=False)
    (out/"summary.json").write_text(json.dumps(report,indent=2))
    np.savez_compressed(out/"comparison.npz",wavelength_nm=np.exp(x),truth_ppm=truth,
        basis_ppm=represented,instrument_reference_ppm=instrument,response_prediction_ppm=predicted,recovered_ppm=recovered,
        detector_sigma_ppm=sigma,interior=interior,truth_coefficients_ppm=c,
        response_residual_coefficients_ppm=d-A@c)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    w=np.exp(x); g=interior
    masked=lambda z:np.where(g,z,np.nan)
    fig,ax=plt.subplots(4,1,figsize=(13,11),sharex=True,layout="constrained")
    ax[0].plot(w,masked(truth),label="Intrinsic injected truth",lw=.8,alpha=.7)
    ax[0].plot(w,masked(instrument),label="Gaussian LSF-only reference",lw=1,ls=":")
    ax[0].plot(w,masked(represented),label="Spline representation",lw=.8,ls="--")
    ax[0].plot(w,masked(predicted),label="Response prediction",lw=1)
    ax[0].legend(); ax[0].set_ylabel("Depth [ppm]")
    ax[1].plot(w,masked(recovered),label="Blind reconstruction",lw=.8)
    ax[1].plot(w,masked(predicted),label="Response prediction",lw=1)
    ax[1].plot(w,masked(truth),label="Intrinsic injected truth",lw=.7,alpha=.55)
    ax[1].plot(w,masked(instrument),label="LSF-only reference",lw=.8,ls=":")
    # Uncertainty shown separately so it cannot hide weak features.
    ax[1].legend(); ax[1].set_ylabel("Depth [ppm]")
    ax[2].plot(w,masked(recovered-predicted),lw=.8)
    ax[2].axhline(0,color="gray"); ax[2].set(ylabel="Response residual [ppm]")
    ax[3].plot(w,masked(sigma),label="Detector noise")
    ax[3].plot(w,masked(local_sigma),label="Local curvature")
    ax[3].legend(); ax[3].set(xlabel="Planet rest vacuum nm",ylabel="Uncertainty [ppm]")
    ax[0].margins(y=.08); ax[1].margins(y=.08)
    fig.savefig(out/"comparison.png",dpi=160); plt.close(fig)
    print(json.dumps(report,indent=2),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--campaign",type=Path,required=True)
    p.add_argument("--fit",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    score(a.campaign,a.fit,a.output)


if __name__=="__main__": main()
