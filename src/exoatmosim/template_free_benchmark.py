"""Synthetic benchmark truth generation and post-fit resolution diagnostics.

Analytic Gaussian LSF in velocity, independent of the simulator's numerical
convolution. Never imported by the extraction optimizer. Truth is sealed
by the preparation workflow, not used for hyperparameter selection.
"""
import numpy as np
from scipy.optimize import least_squares
C=299792.458
F=2*np.sqrt(2*np.log(2))


def make_lines(bounds,resolution,kind,seed):
    lo,hi=np.log(bounds)*C
    rng=np.random.default_rng(seed)
    inst=C/resolution
    if kind=="isolated":
        centers=np.linspace(lo+.12*(hi-lo),hi-.12*(hi-lo),9)
        centers+=rng.uniform(-1.5,1.5,len(centers))
        widths=np.tile([.3,3.,8.],3)
        amplitudes=np.full(9,600.)
    elif kind=="forest":
        centers=rng.uniform(lo+.05*(hi-lo),hi-.05*(hi-lo),160)
        widths=rng.uniform(.4,7.,len(centers))
        amplitudes=rng.uniform(30.,400.,len(centers))
        # Deliberately overlapping line pairs, signed features and broad structure.
        centers[:6]=centers[6:12]+rng.uniform(.5,4.,6)
        amplitudes[::9]*=-1
        widths[-4:]=[15.,25.,40.,70.]
    else: raise ValueError("Unknown line benchmark")
    observed=np.hypot(widths,inst)
    # amplitudes define *post-LSF* peak depths. Area is conserved.
    return dict(centers_kms=centers,intrinsic_fwhm_kms=widths,
                observed_fwhm_kms=observed,peak_ppm=amplitudes,
                resolution=float(resolution),kind=kind)


def evaluate(wave,lines,intrinsic=False):
    x=C*np.log(wave)
    out=np.zeros_like(x)
    for c,wi,wo,a in zip(lines["centers_kms"],lines["intrinsic_fwhm_kms"],lines["observed_fwhm_kms"],lines["peak_ppm"]):
        width=wi if intrinsic else wo
        peak=a*wo/wi if intrinsic else a
        out+=peak*np.exp(-.5*((x-c)/(width/F))**2)
    return out


def measure_width(x,y,center,width):
    """Fit Gaussian + local affine baseline, using native grid nodes only."""
    use=np.abs(x-center)<=max(12.,4*width)
    v=x[use]-center; z=y[use]
    if len(v)<7: return None
    dv=np.median(np.diff(v))
    def model(p): return p[0]*np.exp(-.5*((v-p[1])/(p[2]/F))**2)+p[3]+p[4]*v
    p0=[float(z[np.argmin(np.abs(v))]-np.median(z)),0.,max(width,dv),float(np.median(z)),0.]
    fit=least_squares(lambda p:model(p)-z,p0,bounds=([-np.inf,-2*width,.1*dv,-np.inf,-np.inf],
                      [np.inf,2*width,6*width+dv,np.inf,np.inf]))
    return dict(fwhm_kms=float(fit.x[2]),peak_ppm=float(fit.x[0]),center_offset_kms=float(fit.x[1]),
                area_ppm_kms=float(fit.x[0]*fit.x[2]*np.sqrt(np.pi/(4*np.log(2)))),
                rms_ppm=float(np.sqrt(np.mean(fit.fun**2))),success=bool(fit.success),
                at_bound=bool(np.any(fit.active_mask)),
                samples=int(len(v)))


def resolution_report(grid,depth,expected,truth,lines,path,response=None):
    import json
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x=C*np.log(grid)
    records=[]
    fig,axes=plt.subplots(3,3,figsize=(14,10),layout="constrained")
    for i,(ax,c,w,a) in enumerate(zip(axes.flat,lines["centers_kms"],lines["observed_fwhm_kms"],lines["peak_ppm"])):
        margin=max(12.,4*w)
        if c-margin<x[0] or c+margin>x[-1]:
            ax.set_visible(False)
            continue
        use=np.abs(x-c)<=max(12.,4*w)
        dense=np.linspace(-max(12.,4*w),max(12.,4*w),400)
        ax.plot(dense,a*np.exp(-.5*(dense/(w/F))**2),color=".65",label="Injected post-LSF")
        ax.plot(x[use]-c,expected[use],"o-",ms=3,color=".2",label="Response prediction")
        ax.plot(x[use]-c,depth[use],"o-",ms=3,color="tab:purple",label="Independent recovery")
        ax.set(title=f"Line {i+1}: injected FWHM {w:.2f} km/s",xlabel="Velocity (km/s)",ylabel="Absorption (ppm)")
        records.append(dict(line=i,center_nm=float(np.exp(c/C)),injected_fwhm_kms=float(w),
            intrinsic_fwhm_kms=float(lines["intrinsic_fwhm_kms"][i]),
            injected_peak_ppm=float(a),injected_area_ppm_kms=float(a*w*np.sqrt(np.pi/(4*np.log(2)))),
            response_fit=measure_width(x,expected,c,w),recovered_fit=measure_width(x,depth,c,w),
            sampled_truth_fit=measure_width(x,truth,c,w),
            grid_samples_per_fwhm=float(w/np.median(np.diff(x)))))
    if not records: raise ValueError("No complete isolated line windows in fitted grid")
    next(ax for ax in axes.flat if ax.get_visible()).legend(fontsize=8)
    fig.savefig(path/"line_widths.png",dpi=160); plt.close(fig)
    (path/"line_widths.json").write_text(json.dumps(dict(resolution=float(lines["resolution"]),
        instrumental_fwhm_kms=float(C/lines["resolution"]),grid_dv_kms=float(np.median(np.diff(x))),
        records=records,limitations="Gaussian descriptive fits, not deconvolution; noisy widths may be unidentifiable."),indent=2))
