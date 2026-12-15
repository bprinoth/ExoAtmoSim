"""RES01a,b,d-f conditional OOT screen. Frozen stellar model.
No planet, no truth, no change to detector masks. Select on validation only.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
from scipy.optimize import least_squares
from scipy.interpolate import PchipInterpolator
from numpy.polynomial.legendre import leggauss
from .tsd_planet import load_model
from .observing.native_predictive import partitions
from .observational_oot_diagnostics import atomic_json
from .observational_extract import sha
from .tsd_baseline import local,predict

def kernel(M,R,shape="gaussian"):
    sig=1/(R*np.sqrt(8*np.log(2))*M.dx)
    n=int(np.ceil(12*sig)); x=np.arange(-n,n+1)/sig
    if shape=="super": k=np.exp(-np.log(2)*(abs(x)/np.sqrt(2*np.log(2)))**4)
    elif shape=="asymmetric":
        k=np.exp(-.5*(x/np.where(x<0,.85,1.15))**2)
        # Recenter the discrete kernel to remove first-moment shift.
        k=np.interp(x+np.sum(x*k)/k.sum(),x,k,left=0,right=0)
    else: k=np.exp(-.5*x*x)
    return k/k.sum()

def configure(M,R,shape):
    k=kernel(M,R,shape); n=len(k)//2
    M.broaden=lambda f: fftconvolve(np.pad(f,n,mode="edge"),k,mode="valid")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--oot",type=Path,required=True); p.add_argument("--output",type=Path,required=True)
    p.add_argument("--spacing",type=float,default=3.); a=p.parse_args()
    M,c,theta,_,_,prov=load_model(a.oot,a.spacing)
    if hasattr(M,"h"): raise ValueError("Physical library only for this screen")
    out=a.output.resolve(); out.mkdir(parents=True,exist_ok=False)
    oot=np.flatnonzero(M.d["weight"]==0)
    tr,va,te,mask=partitions(M.d["seed"][oot],M.d["exposure"][oot],M.d["weight"][oot],M.y.shape[1])
    tr,va,te=oot[tr],oot[va],oot[te]
    score=np.zeros_like(M.d["valid"]); score[oot]=mask
    # Fixed training samples: beginning, middle, end per night.
    ids=[]
    for night in np.unique(M.d["seed"][tr]):
        ii=tr[M.d["seed"][tr]==night]; ids.extend(ii[[0,len(ii)//2,-1]])
    qs={int(i):M.local(i,c,theta[i])[0] for i in ids}
    oldx=M.x.copy(); olddx=M.dx; olddr=M.dr.copy(); oldwe=M.we.copy()
    oldnodes=M.nodes.copy(); oldweights=M.weights.copy(); oldbroaden=M.broaden
    reference={}
    numerical=[]
    for os in (320,160,80,40):
        M.x=np.linspace(oldx[0],oldx[-1],int(np.ceil((oldx[-1]-oldx[0])*1.3*M.R0*os))+1); M.dx=M.x[1]-M.x[0]
        M.dr=np.maximum(PchipInterpolator(M.lw,M.dry)(M.x),0); M.we=np.maximum(PchipInterpolator(M.lw,M.wet)(M.x),0)
        configure(M,M.R0,"gaussian")
        for nq in (32,16,8):
            M.nodes,M.weights=leggauss(nq)
            for i in ids:
                i=int(i); pred=predict(M,i,c,qs[i],0.)
                g=M.d["valid"][i,:len(pred)]
                if os==320 and nq==32: reference[i]=pred
                delta=(pred-reference[i])[g]
                numerical.append(dict(exposure=i,night=int(M.d["seed"][i]),oversampling=os,quadrature=nq,
                    rms_ppm=float(np.sqrt(np.mean(delta**2))*1e6),max_ppm=float(np.max(abs(delta))*1e6),
                    max_sigma=float(np.max(abs(delta*M.w[i,:len(pred)][g])))))
    atomic_json(out/"numerical.json",numerical)
    M.x=oldx; M.dx=olddx; M.dr=olddr; M.we=oldwe; M.nodes=oldnodes; M.weights=oldweights; M.broaden=oldbroaden
    def evaluate(ids,R,shape,full=False):
        rows=[]
        for i in ids:
            i=int(i); night=int(M.d["seed"][i])
            rr=R[night] if isinstance(R,dict) else R
            configure(M,rr,shape)
            q,_,err=local(M,i,c,theta[i],0.,None if full else ~score[i])
            pred=predict(M,i,c,q,0.); n=len(pred); g=M.d["valid"][i,:n].copy()
            if not full: g &=score[i,:n]
            r=(M.y[i,:n]-pred)*M.w[i,:n]
            rows.append(dict(exposure=i,night=night,R=float(rr),shape=shape,chi2=float(r[g]@r[g]),count=int(g.sum()),q=q.tolist(),gradient=err))
        by=[]
        for night in np.unique(M.d["seed"][ids]):
            rr=[r for r in rows if r["night"]==night]
            by.append(dict(night=int(night),chi2_per_pixel=sum(r["chi2"] for r in rr)/sum(r["count"] for r in rr)))
        return dict(balanced=float(np.mean([r["chi2_per_pixel"] for r in by])),by_night=by,rows=rows)
    # Fit night R on training only, using a fixed finite grid. No test tuning.
    grid=M.R0*np.array([.7,.85,1.,1.15,1.3])
    candidates=[]
    for shape in ("gaussian","super","asymmetric"):
        training=[]
        for R in grid:
            rec=evaluate(tr,float(R),shape,True); training.append(rec)
        nightR={int(n):float(grid[np.argmin([next(r["chi2_per_pixel"] for r in v["by_night"] if r["night"]==n) for v in training])]) for n in np.unique(M.d["seed"][tr])}
        v=evaluate(va,nightR,shape)
        candidates.append(dict(shape=shape,night_R=nightR,training=training,validation=v))
        atomic_json(out/"lsf_candidates.json",candidates); print(shape,nightR,v["balanced"],flush=True)
    nominal=evaluate(va,M.R0,"gaussian")
    selected=min(candidates,key=lambda v:v["validation"]["balanced"])
    use_nominal=nominal["balanced"]<=selected["validation"]["balanced"]
    R=M.R0 if use_nominal else selected["night_R"]; shape="gaussian" if use_nominal else selected["shape"]
    test=evaluate(te,R,shape); base=evaluate(te,M.R0,"gaussian")
    atomic_json(out/"summary.json",dict(**prov,nominal_validation=nominal,selected_shape=shape,selected_R=R,heldout_test=test,nominal_test=base,
        limitations="Frozen resolved stellar model; LSF changes affect telluric transmission only. Discrete R grid, fixed illustrative shape parameters, no joint refit or exposure-dependent R. Numerical reference OS320 GL32, not exact truth. Previous test exposures reused for development."))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,1,figsize=(12,7),layout="constrained")
    for nq in (8,16,32):
        ax[0].plot((40,80,160,320),[max(r["max_ppm"] for r in numerical if r["oversampling"]==o and r["quadrature"]==nq) for o in (40,80,160,320)],label=f"GL {nq}",marker="o")
    ax[0].set(xlabel="Oversampling",ylabel="Worst absolute error ppm",yscale="symlog"); ax[0].legend()
    for v in candidates: ax[1].plot(grid,[r["balanced"] for r in v["training"]],label=v["shape"],marker="o")
    ax[1].set(xlabel="Resolving power",ylabel="Training chi2/pixel"); ax[1].legend()
    fig.savefig(out/"resolution_screen.png",dpi=150); plt.close(fig)
    nights=np.unique(M.d["seed"][te])
    fig,ax=plt.subplots(len(nights),3,figsize=(16,4*len(nights)),squeeze=False,layout="constrained")
    for j,night in enumerate(nights):
        for col,rec in enumerate((base,test)):
            rr=[r for r in rec["rows"] if r["night"]==night]
            for t,r in enumerate(rr):
                i=r["exposure"]; q=np.array(r["q"]); configure(M,r["R"],r["shape"])
                z=M.geometry[i]; z=z+(q[-2]+q[-1]*z/M.half)/299792.458
                wave=np.exp((z[:-1]+z[1:])/2+M.mid); pred=predict(M,i,c,q,0.)
                g=M.d["valid"][i,:len(pred)]&score[i,:len(pred)]
                res=(M.y[i,:len(pred)]-pred)*M.w[i,:len(pred)]
                im=ax[j,col+1].scatter(wave[g],np.full(g.sum(),t),c=res[g],s=2,vmin=-5,vmax=5,cmap="RdBu_r",rasterized=True)
                if t==len(rr)//2:
                    ax[j,0].plot(wave,pred,label="Nominal" if col==0 else "Selected",lw=.8)
                    if col==0: ax[j,0].plot(wave,M.y[i,:len(pred)],label="Observed",lw=.7)
            fig.colorbar(im,ax=ax[j,col+1]); ax[j,col+1].set_title("Nominal" if col==0 else "Selected")
        ax[j,0].legend()
        for a1 in ax[j]: a1.set_xlabel("Observer vacuum nm")
    fig.savefig(out/"heldout_atlas.png",dpi=150); plt.close(fig)
if __name__=="__main__": main()
