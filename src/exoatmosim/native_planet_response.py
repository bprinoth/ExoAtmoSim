"""Post-fit analytic line response diagnostics; no templates, no truth access.

Reports local linear response to Gaussian lines projected onto the fitted
planet basis. Separates basis approximation from estimator response.
These tests do not alter the inference or choose regularization.
"""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline
from scipy.integrate import trapezoid
from scipy.linalg import lstsq
from .observing.native_pixel_forward import C


def profile_metrics(v,y):
    """Signed absorption depth, peak position, main-lobe FWHM and net area."""
    k=int(np.argmax(y))
    peak=float(y[k])
    fwhm=None
    if peak>0:
        l=np.flatnonzero(y[:k]<peak/2)
        r=np.flatnonzero(y[k+1:]<peak/2)
        if len(l) and len(r):
            i=int(l[-1]); j=int(k+1+r[0])
            left=np.interp(peak/2,y[i:i+2],v[i:i+2])
            right=np.interp(peak/2,y[j-1:j+1][::-1],v[j-1:j+1][::-1])
            fwhm=float(right-left)
    return dict(peak_ppm=peak,centroid_peak_kms=float(v[k]),fwhm_kms=fwhm,
        area_ppm_kms=float(trapezoid(y,v)),negative_area_ppm_kms=float(trapezoid(np.minimum(y,0),v)))


def analyze(path,output,widths,amplitude,positions):
    f=np.load(path,allow_pickle=False)
    knots=f["planet_knots"]; R=f["response"]
    n=len(knots)-4
    if R.shape!=(n,n) or not np.isfinite(R).all(): raise ValueError("Invalid response")
    # Dense sampling is solely for diagnostics, not detector resampling.
    lo,hi=knots[3],knots[-4]
    x=np.linspace(lo,hi,max(12000,n*20))
    B=BSpline.design_matrix(x,knots,3).tocsr()
    # Factor once; fit all analytic profiles by uniform log-lambda L2.
    # B is well-conditioned on its own full spline domain.
    from scipy.linalg import cho_factor,cho_solve
    fac=cho_factor((B.T@B).toarray())
    centers=np.linspace(lo+.12*(hi-lo),hi-.12*(hi-lo),positions)
    records=[]; curves=[]
    for width in widths:
        for center in centers:
            v=(x-center)*C
            truth=amplitude*np.exp(-4*np.log(2)*(v/width)**2)
            coef=cho_solve(fac,B.T@truth)
            represented=B@coef
            recovered=B@(R@coef)
            # Width measured on main lobe; total area includes distant ringing.
            a=profile_metrics(v,truth); b=profile_metrics(v,represented); c=profile_metrics(v,recovered)
            rec=dict(center_nm=float(np.exp(center)),input_fwhm_kms=float(width),amplitude_ppm=float(amplitude),
                analytic=a,basis=b,recovered=c,
                basis_peak_fraction=b["peak_ppm"]/a["peak_ppm"],
                recovered_peak_fraction=c["peak_ppm"]/a["peak_ppm"],
                recovered_area_fraction=c["area_ppm_kms"]/a["area_ppm_kms"],
                basis_relative_l2=float(np.linalg.norm(represented-truth)/np.linalg.norm(truth)),
                response_relative_l2=float(np.linalg.norm(recovered-represented)/np.linalg.norm(represented)))
            records.append(rec)
            curves.append((v,truth,represented,recovered))
    output.mkdir(parents=True,exist_ok=False)
    (output/"line_response.json").write_text(json.dumps(records,indent=2))
    rows=[]
    for width in widths:
        rs=[r for r in records if r["input_fwhm_kms"]==width]
        vals=[r["recovered"]["fwhm_kms"] for r in rs if r["recovered"]["fwhm_kms"] is not None]
        rows.append(dict(input_fwhm_kms=float(width),positions=len(rs),
            median_recovered_fwhm_kms=float(np.median(vals)) if vals else None,
            measured_widths=len(vals),
            median_basis_peak_fraction=float(np.median([r["basis_peak_fraction"] for r in rs])),
            median_recovered_peak_fraction=float(np.median([r["recovered_peak_fraction"] for r in rs])),
            min_recovered_peak_fraction=float(min(r["recovered_peak_fraction"] for r in rs)),
            median_recovered_area_fraction=float(np.median([r["recovered_area_fraction"] for r in rs])),
            max_abs_peak_shift_kms=float(max(abs(r["recovered"]["centroid_peak_kms"]) for r in rs))))
    (output/"summary.json").write_text(json.dumps(dict(widths=rows,
        limitations="Local response to L2-projected analytic lines; not end-to-end injection. Interior grid positions only. FWHM main lobe; integrated signed area includes ringing. Prior and nuisance linearization fixed."),indent=2))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(len(widths),1,figsize=(10,2.4*len(widths)),squeeze=False,layout="constrained")
    for j,width in enumerate(widths):
        v,t,b,r=curves[j*positions+positions//2]
        g=np.abs(v)<=max(15,3*width)
        ax[j,0].plot(v[g],t[g],label="Analytic",lw=2)
        ax[j,0].plot(v[g],b[g],label="Spline representation",ls="--")
        ax[j,0].plot(v[g],r[g],label="Recovered response")
        ax[j,0].axhline(0,color="gray",lw=.5)
        ax[j,0].set(ylabel="Depth [ppm]",title=f"Input FWHM {width:g} km/s")
    ax[0,0].legend()
    ax[-1,0].set_xlabel("Velocity offset [km/s]")
    fig.savefig(output/"line_response.png",dpi=150)
    plt.close(fig)
    fig,ax=plt.subplots(2,1,figsize=(11,7),layout="constrained")
    for width in widths:
        rs=[r for r in records if r["input_fwhm_kms"]==width]
        w=[r["center_nm"] for r in rs]
        ax[0].plot(w,[r["recovered_peak_fraction"] for r in rs],".-",label=f"{width:g} km/s")
        ax[1].plot(w,[r["recovered"]["fwhm_kms"]/width if r["recovered"]["fwhm_kms"] is not None else np.nan for r in rs],".-")
    for a in ax: a.axhline(1,color="gray",ls="--")
    ax[0].legend(ncol=3); ax[0].set_ylabel("Recovered / analytic peak")
    ax[1].set(xlabel="Planet rest vacuum nm",ylabel="Recovered / input FWHM")
    fig.savefig(output/"response_across_window.png",dpi=150)
    plt.close(fig)
    print(json.dumps(rows,indent=2),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fit",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--widths",type=float,nargs="+",default=[2,3,4,5,7,10])
    p.add_argument("--amplitude",type=float,default=600.)
    p.add_argument("--positions",type=int,default=21)
    a=p.parse_args()
    if min(a.widths)<=0 or a.amplitude<=0 or a.positions<3: p.error("Invalid line test settings")
    analyze(a.fit,a.output,a.widths,a.amplitude,a.positions)


if __name__=="__main__": main()
