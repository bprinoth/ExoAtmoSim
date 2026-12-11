"""NE4S: post-fit scoring only. Never imported by the blind estimator."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline
from scipy.linalg import cho_factor, cho_solve, eigh
from .observing.native_orders import vacuum
from .observing.native_pixel_forward import interpolator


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
    n=len(d)
    x=np.linspace(knots[3],knots[-4],max(24000,40*n))
    B=BSpline.design_matrix(x,knots,3).tocsr()
    truths=[]
    for seed in seeds:
        root=campaign/f"seed_{seed:04d}"
        manifest=json.loads((root/"campaign_manifest.json").read_text())
        with np.load(root/"truth"/"planet_intrinsic.npz",allow_pickle=False) as t:
            medium=str(t["wavelength_medium"].item())
            if medium!=manifest["planet_medium"]: raise ValueError("Truth medium mismatch")
            fn=interpolator(vacuum(t["wavelength_nm"],medium),t["flux"])
            truths.append((1-fn(x))*1e6)
    truth=truths[0]
    for t in truths[1:]:
        np.testing.assert_allclose(t,truth,atol=1e-6,rtol=0)
    c=cho_solve(cho_factor((B.T@B).toarray()),B.T@truth)
    represented=B@c
    predicted=B@(A@c)
    recovered=B@d
    sigma=np.sqrt(np.maximum(np.asarray(B.multiply(B@cov).sum(axis=1)).ravel(),0))
    interior=(x>=x[0]+.12*(x[-1]-x[0]))&(x<=x[-1]-.12*(x[-1]-x[0]))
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
        limitations="Uniform log-wavelength L2 basis projection; not detector-weighted projection. Frozen local linear response, no stellar leakage correction, nonlinear remainder or response uncertainty included. Noiseless supplied sigma describes hypothetical noise, not realized fluctuations. Interior trim is diagnostic only. Truth used exclusively after fit.")
    out.mkdir(parents=True,exist_ok=False)
    (out/"summary.json").write_text(json.dumps(report,indent=2))
    np.savez_compressed(out/"comparison.npz",wavelength_nm=np.exp(x),truth_ppm=truth,
        basis_ppm=represented,response_prediction_ppm=predicted,recovered_ppm=recovered,
        detector_sigma_ppm=sigma,interior=interior,truth_coefficients_ppm=c,
        response_residual_coefficients_ppm=d-A@c)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    w=np.exp(x); g=interior
    fig,ax=plt.subplots(3,1,figsize=(13,10),sharex=True,layout="constrained")
    ax[0].plot(w[g],truth[g],label="Intrinsic truth",lw=1)
    ax[0].plot(w[g],represented[g],label="Spline representation",lw=.8,ls="--")
    ax[0].plot(w[g],predicted[g],label="Response prediction",lw=1)
    ax[0].legend(); ax[0].set_ylabel("Depth [ppm]")
    ax[1].plot(w[g],recovered[g],label="Blind reconstruction",lw=.8)
    ax[1].plot(w[g],predicted[g],label="Response prediction",lw=1)
    ax[1].fill_between(w[g],predicted[g]-sigma[g],predicted[g]+sigma[g],alpha=.2,label="Detector ±1 sigma")
    ax[1].legend(); ax[1].set_ylabel("Depth [ppm]")
    ax[2].plot(w[g],(recovered-predicted)[g],lw=.8)
    ax[2].axhline(0,color="gray"); ax[2].set(xlabel="Planet rest vacuum nm",ylabel="Response residual [ppm]")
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
