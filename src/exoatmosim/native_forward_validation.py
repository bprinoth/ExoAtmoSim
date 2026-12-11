"""Small analytic native-pixel validation and legacy stellar grid audit."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from .observing.native_pixel_forward import C,forward,pixel_edges


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sim",type=Path,required=True)
    p.add_argument("--seeds",type=int,nargs="+",default=[4,5])
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=False)
    audit=[]
    for seed in a.seeds:
        path=a.sim/f"seed_{seed:04d}"/"truth"/"stellar_prebroadened.npz"
        with np.load(path,allow_pickle=False) as f:
            w=f["wavelength_nm"]; R=float(f["resolution"])
        dv=C*np.diff(np.log(w))
        if np.any(dv<=0): raise ValueError("Invalid reference grid")
        audit.append(dict(seed=seed,path=str(path),n=len(w),resolution=R,
            dv_min=float(dv.min()),dv_median=float(np.median(dv)),dv_max=float(dv.max()),
            median_samples_per_fwhm=float(C/R/np.median(dv))))
    x0=np.log(2450.); R=100000.; F=np.sqrt(8*np.log(2))
    edges=np.exp(x0+np.arange(-30,30.1,.8)/C)
    centers=np.sqrt(edges[:-1]*edges[1:])
    def g(x,c,w): return np.exp(-.5*((C*(x-x0)-c)/(w/F))**2)
    s=lambda x:1-.5*g(x,0,2.)
    t=lambda x:-np.log(1-.4*g(x,0,2.))
    def term(w,wi):
        wo=np.hypot(wi,C/R)
        return wi/wo*g(np.log(w),0,wo)
    exact=np.array([quad(lambda w:1-.9*term(w,2.)+.2*term(w,np.sqrt(2)),lo,hi,epsabs=1e-12)[0]/(hi-lo) for lo,hi in zip(edges[:-1],edges[1:])])
    records=[]; arrays={}
    for os in (5,10,20,40,80):
        y=forward(edges,s,t,resolution=R,oversampling=os)
        err=(y-exact)*1e6
        records.append(dict(oversampling=os,rms_ppm=float(np.sqrt(np.mean(err**2))),max_ppm=float(np.max(np.abs(err)))))
        arrays[os]=y
    # Narrow optical-depth stress case, not an analytic truth calculation.
    tau=lambda x:3*g(x,1.,.35)+.5*g(x,-1.,.8)
    reference=forward(edges,s,tau,resolution=R,oversampling=320)
    stress=[]
    for os in (5,10,20,40,80,160):
        err=(forward(edges,s,tau,resolution=R,oversampling=os)-reference)*1e6
        stress.append(dict(oversampling=os,rms_ppm=float(np.sqrt(np.mean(err**2))),max_ppm=float(np.max(np.abs(err)))))
    report=dict(saved_reference_audit=audit,analytic_product=records,narrow_tau_stress=stress,
        limitations="Saved reference is already instrument broadened; audited only, never reconvolved. Stress reference is numerical at 320x, not exact. Original PHOENIX grid and full simulator integration not audited here.")
    (a.output/"summary.json").write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(3,1,figsize=(10,9),layout="constrained")
    v=C*np.log(centers/2450)
    ax[0].plot(v,exact,"k.-",label="Analytic product + LSF + pixel average")
    ax[0].plot(v,forward(edges,s)*forward(edges,lambda x:np.exp(-t(x))),"--",label="Incorrect separate convolution")
    ax[0].legend(); ax[0].set(xlabel="Velocity (km/s)",ylabel="Flux")
    for os,y in arrays.items(): ax[1].plot(v,(y-exact)*1e6,label=str(os))
    ax[1].legend(title="Oversampling"); ax[1].set(xlabel="Velocity (km/s)",ylabel="Error (ppm)")
    for r,label in ((records,"Analytic product"),(stress,"Narrow optical depth")):
        ax[2].loglog([z["oversampling"] for z in r],[max(z["rms_ppm"],1e-12) for z in r],"o-",label=label)
    ax[2].axhline(1,color=".5",ls=":"); ax[2].legend(); ax[2].set(xlabel="Oversampling",ylabel="RMS error (ppm)")
    fig.savefig(a.output/"native_forward_convergence.png",dpi=180); plt.close(fig)


if __name__=="__main__": main()
