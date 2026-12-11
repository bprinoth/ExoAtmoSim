"""Adaptive spectral output QC, independent of recovered line amplitudes.

No detector pixels or fit coefficients are changed. Thresholds are provisional
quality criteria, not detection significance or a calibrated resolution test.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline


def spectral_support(wavelength, knots, response, local_sigma,
                     gain_tolerance=.05, uncertainty_factor=2.):
    w=np.asarray(wavelength,float)
    sigma=np.asarray(local_sigma,float)
    A=np.asarray(response,float)
    if w.ndim!=1 or sigma.shape!=w.shape or not len(w) or not np.isfinite(w).all() or np.any(w<=0) or np.any(np.diff(w)<=0):
        raise ValueError("Invalid spectral grid or uncertainty shape")
    if not 0<gain_tolerance<1 or not np.isfinite(uncertainty_factor) or uncertainty_factor<1:
        raise ValueError("Invalid quality thresholds")
    n=len(knots)-4
    if A.shape!=(n,n) or not np.isfinite(A).all():
        raise ValueError("Invalid response matrix")
    # Clip only roundoff at the original log-grid endpoints.
    x=np.log(w)
    if x.min()<knots[3]-1e-12 or x.max()>knots[-4]+1e-12:
        raise ValueError("Grid outside spline support")
    B=BSpline.design_matrix(np.clip(x,knots[3],knots[-4]),knots,3)
    gain=np.asarray(B@(A@np.ones(n)))
    finite=np.isfinite(sigma)&(sigma>0)&np.isfinite(gain)
    good_gain=finite&(np.abs(gain-1)<=gain_tolerance)
    reference=float(np.median(sigma[good_gain])) if np.any(good_gain) else None
    ratio=np.full(w.shape,np.nan)
    if reference is not None:
        ratio=sigma/reference
    flags=np.zeros(len(w),dtype=np.uint8)
    flags[~finite]|=1
    flags[np.abs(gain-1)>gain_tolerance]|=2
    flags[~np.isfinite(ratio)|(ratio>uncertainty_factor)]|=4
    mask=flags==0
    return dict(spectral_mask=mask,spectral_mask_flags=flags,
                broadband_response=gain,relative_local_uncertainty=ratio),reference


def export_quality(f,output,gain_tolerance=.05,uncertainty_factor=2.):
    output=Path(output); output.mkdir(parents=True,exist_ok=True)
    w=f["planet_wavelength_nm"]; depth=f["planet_depth_ppm"]
    se=f["local_sigma_ppm"]; ne=f["detector_sigma_ppm"]
    qc,reference=spectral_support(w,f["planet_knots"],f["response"],se,
                                  gain_tolerance,uncertainty_factor)
    mask=qc["spectral_mask"]
    if not np.isfinite(depth[mask]).all():
        raise ValueError("Nonfinite retained spectrum")
    baseline=float(np.median(depth[mask])) if mask.any() else None
    report=dict(retained=int(mask.sum()),total=len(w),retained_fraction=float(mask.mean()),
        gain_tolerance=gain_tolerance,uncertainty_factor=uncertainty_factor,
        reference_local_sigma_ppm=reference,display_median_ppm=baseline,
        flags={"1":"invalid local uncertainty or response","2":"broadband response outside tolerance",
               "4":"relative local uncertainty above threshold or unavailable"},
        limitations="Conditional on fitted orbit and prior. Broadband response and relative uncertainty are provisional QC, not a narrow-line resolution or absolute detectability test. No fit or detector mask changed.")
    np.savez_compressed(output/"spectral_quality.npz",planet_wavelength_nm=w,**qc)
    (output/"spectral_quality.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(4,1,figsize=(12,10),sharex=True,layout="constrained")
    ax[0].plot(w,depth,color=".55",lw=.8,label="Full reconstruction")
    ax[0].plot(w,np.where(mask,depth,np.nan),color="C0",lw=1,label="Retained")
    ax[0].set_ylabel("Full depth [ppm]"); ax[0].legend(loc="best")
    if mask.any():
        kept=np.where(mask,depth,np.nan)
        ax[1].plot(w,kept,color="C0",lw=1)
        ax[1].margins(y=.08)
        ax[2].plot(w,kept-baseline,color="C0",lw=1)
        ax[2].axhline(0,color=".5",lw=.7)
        ax[2].margins(y=.08)
    else:
        for a in ax[1:3]:
            a.text(.5,.5,"No wavelengths pass QC",transform=a.transAxes,ha="center")
    ax[1].set_ylabel("Retained depth [ppm]")
    ax[2].set_ylabel("Relative depth [ppm]")
    if baseline is not None:
        ax[2].set_title(f"Display only: subtract retained median ({baseline:.1f} ppm)",fontsize=10)
    ax[3].plot(w,np.where(se>0,se,np.nan),label="Local curvature")
    ax[3].plot(w,np.where(ne>0,ne,np.nan),label="Detector noise")
    ax[3].set_yscale("log"); ax[3].legend(loc="best")
    ax[3].set(xlabel="Planet rest vacuum wavelength [nm]",ylabel="Uncertainty [ppm]")
    # Shade contiguous excluded runs; NaNs break lines across internal gaps.
    edges=np.r_[w[0],(w[:-1]+w[1:])/2,w[-1]]
    changes=np.diff(np.r_[False,~mask,False].astype(int))
    for lo,hi in zip(np.flatnonzero(changes==1),np.flatnonzero(changes==-1)):
        for a in ax:
            a.axvspan(edges[lo],edges[hi],color=".75",alpha=.22,zorder=0)
    ax[0].set_xlim(w[0],w[-1])
    fig.savefig(output/"planet_features.png",dpi=180)
    plt.close(fig)
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fit",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--gain-tolerance",type=float,default=.05)
    p.add_argument("--uncertainty-factor",type=float,default=2.)
    a=p.parse_args()
    with np.load(a.fit,allow_pickle=False) as f:
        report=export_quality(f,a.output,a.gain_tolerance,a.uncertainty_factor)
    print(json.dumps(report,indent=2))


if __name__=="__main__": main()
