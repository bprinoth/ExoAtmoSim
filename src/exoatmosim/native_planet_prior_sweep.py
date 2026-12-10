"""NE3S: frozen local information sweep; never reads injection truth or null depth.

Recover effective gradient noise and stellar coupling from the saved baseline
covariance using congruence transforms. Units: planet coefficients in 1000 ppm,
stellar coefficients in log flux. No selection on the realized null spectrum.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.interpolate import BSpline
from .native_planet_response import profile_metrics
from .observing.native_pixel_forward import C


def sym(A):
    return (A+A.T)*.5


def sweep_matrices(E,P0,N0,L0,P):
    M0=E+P0
    M=E+P
    fac=cho_factor(M)
    transfer=cho_solve(fac,M0)
    cov=cho_solve(fac,np.eye(len(E)))
    return cov,cho_solve(fac,E),sym(transfer@N0@transfer.T),transfer@L0


def variance(B,V):
    # Sparse basis has at most four entries per sample.
    return np.asarray(B.multiply(B@V).sum(axis=1)).ravel()


def analyze(path,out,smooths,anchors,widths,positions):
    with np.load(path,allow_pickle=False) as f:
        E=sym(f["information"]); P0=sym(f["planet_precision"])
        N0=sym(f["detector_noise_covariance"]); L0=f["stellar_leakage"]
        knots=f["planet_knots"]; A0=f["response"]
    n=len(knots)-4
    if E.shape!=(n,n) or P0.shape!=(n,n) or N0.shape!=(n,n) or L0.shape[0]!=n:
        raise ValueError("Invalid saved information dimensions")
    if not all(np.isfinite(v).all() for v in (E,P0,N0,L0,knots)):
        raise ValueError("Nonfinite saved information")
    x=np.linspace(knots[3],knots[-4],max(12000,n*20))
    B=BSpline.design_matrix(x,knots,3).tocsr()
    fac=cho_factor((B.T@B).toarray())
    centers=np.linspace(x[0]+.12*(x[-1]-x[0]),x[-1]-.12*(x[-1]-x[0]),positions)
    tests=[(width,center) for width in widths for center in centers]
    profiles=np.column_stack([600*np.exp(-4*np.log(2)*((x-center)*C/width)**2) for width,center in tests])
    coef=cho_solve(fac,B.T@profiles)
    ref=[profile_metrics((x-center)*C,profiles[:,i]) for i,(width,center) in enumerate(tests)]
    D=np.diff(np.eye(n),n=2,axis=0); DD=D.T@D
    _,check,nn,ll=sweep_matrices(E,P0,N0,L0,P0)
    np.testing.assert_allclose(check,A0,atol=1e-7,rtol=1e-6)
    np.testing.assert_allclose(nn,N0,atol=1e-7,rtol=1e-6)
    np.testing.assert_allclose(ll,L0,atol=1e-7,rtol=1e-6)
    # Interior metrics and full-grid metrics separately; no claim that
    # interior coordinates automatically imply good information.
    interior=(x>=centers[0])&(x<=centers[-1])
    Bsmall=BSpline.design_matrix(np.linspace(x[0],x[-1],3*n),knots,3).tocsr()
    rows=[]; lines=[]
    out.mkdir(parents=True,exist_ok=False)
    for sm in smooths:
        for an in anchors:
            P=sm*DD+an*np.eye(n)
            cov,A,noise,leak=sweep_matrices(E,P0,N0,L0,P)
            recovered=B@(A@coef)
            sig=1000*np.sqrt(np.maximum(variance(B,noise),0))
            post=1000*np.sqrt(np.maximum(variance(B,cov),0))
            # 1e-3 RMS independent stellar log-coefficient perturbations:
            # 1000 ppm stellar perturbation benchmark, not a noise model.
            ls=1000*1e-3*np.sqrt(np.maximum(variance(B,leak@leak.T),0))
            rec=dict(smooth=float(sm),anchor=float(an),response_trace=float(np.trace(A)),
                detector_rms_ppm=float(np.sqrt(np.mean(sig**2))),
                interior_detector_rms_ppm=float(np.sqrt(np.mean(sig[interior]**2))),
                interior_detector_p95_ppm=float(np.percentile(sig[interior],95)),
                interior_curvature_rms_ppm=float(np.sqrt(np.mean(post[interior]**2))),
                interior_stellar_leakage_rms_ppm=float(np.sqrt(np.mean(ls[interior]**2))),
                min_noise_variance=float(np.min(variance(Bsmall,noise))))
            for width in widths:
                rr=[]
                for i,(w,center) in enumerate(tests):
                    if w!=width: continue
                    m=profile_metrics((x-center)*C,recovered[:,i])
                    line=dict(smooth=float(sm),anchor=float(an),width=float(w),center_nm=float(np.exp(center)),
                        peak_fraction=m["peak_ppm"]/ref[i]["peak_ppm"],
                        width_ratio=m["fwhm_kms"]/w if m["fwhm_kms"] is not None else None,
                        area_fraction=m["area_ppm_kms"]/ref[i]["area_ppm_kms"],
                        peak_shift_kms=m["centroid_peak_kms"],
                        negative_area_fraction=-m["negative_area_ppm_kms"]/ref[i]["area_ppm_kms"])
                    rr.append(line); lines.append(line)
                vals=[r["width_ratio"] for r in rr if r["width_ratio"] is not None]
                rec[f"width_{width:g}"]=dict(median_peak_fraction=float(np.median([r["peak_fraction"] for r in rr])),
                    min_peak_fraction=float(min(r["peak_fraction"] for r in rr)),
                    median_width_ratio=float(np.median(vals)) if vals else None,
                    max_width_ratio=float(max(vals)) if vals else None,
                    median_area_fraction=float(np.median([r["area_fraction"] for r in rr])),
                    max_abs_peak_shift_kms=float(max(abs(r["peak_shift_kms"]) for r in rr)),
                    median_negative_area_fraction=float(np.median([r["negative_area_fraction"] for r in rr])))
            rows.append(rec)
            print(json.dumps(rec),flush=True)
    (out/"sweep.json").write_text(json.dumps(dict(candidates=rows,
        baseline_reproduction="verified",
        limitations="Frozen local matrices; no nonlinear refit, no predictive scoring, no prior selected. Supplied detector noise propagated even for noiseless observations as hypothetical noise. Stellar leakage assumes independent 0.001 log-coefficient perturbations solely as a sensitivity diagnostic. Interior range excludes outer 12 percent of each side; not an information mask."),indent=2))
    (out/"lines.json").write_text(json.dumps(lines,indent=2))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,2,figsize=(11,8),layout="constrained")
    key="width_3" if 3 in widths else f"width_{widths[0]:g}"
    for an in anchors:
        rr=sorted([r for r in rows if r["anchor"]==an],key=lambda r:r["smooth"])
        sm=[r["smooth"] for r in rr]
        ax[0,0].semilogx(sm,[r[key]["median_peak_fraction"] for r in rr],".-",label=f"anchor {an:g}")
        ax[0,1].semilogx(sm,[r[key]["median_width_ratio"] or np.nan for r in rr],".-")
        ax[1,0].loglog(sm,[r["interior_detector_rms_ppm"] for r in rr],".-")
        ax[1,1].loglog(sm,[r["interior_stellar_leakage_rms_ppm"] for r in rr],".-")
    ax[0,0].legend(fontsize=8); ax[0,0].set_ylabel("Median peak / input")
    ax[0,1].set_ylabel("Median FWHM / input")
    ax[1,0].set_ylabel("Detector noise RMS [ppm]")
    ax[1,1].set_ylabel("Stellar leakage RMS [ppm]")
    for a in ax.flat: a.set_xlabel("Planet smoothness")
    for a in ax[0]: a.axhline(1,color="gray",ls="--")
    fig.savefig(out/"prior_sweep.png",dpi=150)
    plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fit",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--smooths",type=float,nargs="+",default=[1,.1,.01,.001,.0001,.00001])
    p.add_argument("--anchors",type=float,nargs="+",default=[.01,.001,.0001,.00001])
    p.add_argument("--widths",type=float,nargs="+",default=[2,3,4,5,7,10])
    p.add_argument("--positions",type=int,default=21)
    a=p.parse_args()
    if min(a.smooths+a.anchors+a.widths)<=0 or a.positions<3: p.error("Invalid sweep settings")
    analyze(a.fit,a.output,a.smooths,a.anchors,a.widths,a.positions)


if __name__=="__main__": main()
