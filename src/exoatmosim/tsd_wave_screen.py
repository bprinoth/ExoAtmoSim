"""Conditional wavelength calibration screen; no planet or resampling.
Use the original physical OOT checkpoint. All nights retained.
"""
import argparse,json,fcntl
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline
from scipy.optimize import least_squares
from scipy.signal import find_peaks
from numpy.polynomial.legendre import legval
from .tsd_planet import load_model
from .observing.native_predictive import partitions
from .observing.native_pixel_forward import C
from .observational_extract import sha
from .observational_oot_diagnostics import atomic_json

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--oot",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--spacing",type=float,default=3.)
    p.add_argument("--resume",action="store_true")
    a=p.parse_args()
    root=a.oot.resolve(); out=a.output.resolve()
    if root==out or root in out.parents or out in root.parents: raise ValueError("Separate output required")
    M,c,theta,_,_,prov=load_model(root,a.spacing)
    if hasattr(M,"h") or hasattr(M,"lower_water"): raise ValueError("Use original two-column physical checkpoint")
    oot=np.flatnonzero(M.d["weight"]==0)
    tr,va,te,score=partitions(M.d["seed"],M.d["exposure"],M.d["weight"],M.y.shape[1])
    out.mkdir(parents=True,exist_ok=a.resume)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    settings=dict(version=1,**prov,oot=str(root),spacing=a.spacing,validation=va.tolist(),test=te.tolist(),
        extra_bounds_kms=.5,limitations="Conditional fixed stellar spectrum; repeated development holdouts; local polynomial calibration, fixed Gaussian LSF and combined dry/wet opacity. Local line shifts are first-order conditional estimates, not absolute wavelength standards.")
    sf=out/"settings.json"
    if sf.exists():
        if json.loads(sf.read_text())!=settings: raise ValueError("Resume settings changed")
    else: atomic_json(sf,settings)
    # Use common support for all candidates, including extra polynomial terms.
    for i in oot:
        z=M.geometry[i]; x=z+M.mid-np.log1p(M.d["rv"][i]/C)
        g=(x[:-1]-6/C>=M.k[3])&(x[1:]+6/C<=M.k[-4])
        M.d["valid"][i,:len(g)] &=g
    original=[z.copy() for z in M.geometry]
    def edges(i,v):
        z=original[i]; u=z/M.half
        return z+legval(u,v[len(M.lo)-2:])/C
    # Keep throughput defined on original model wavelength coordinates.
    def prediction(i,v,components=False,shift=0.):
        z=edges(i,v)
        if np.any(np.diff(z)<=0): raise ValueError("Nonmonotonic corrected edges")
        x=(z[1:]+z[:-1])[:,None]/2+np.diff(z)[:,None]/2*M.nodes
        wt=M.weights[None,:]*np.exp(x-x[:,:1]); wt/=wt.sum(axis=1,keepdims=True)
        xx=x.ravel()+M.mid
        S=BSpline(M.k,c,3)(np.clip(xx-np.log1p(M.d["rv"][i]/C),M.k[3],M.k[-4]))
        T=M.transmission(i,v[:len(M.lo)-2])
        t=np.interp(xx+shift/C,M.x,T)
        A=np.exp(v[2]+v[3:M.nq]@M.polynomial(xx))
        def avg(f): return np.sum(wt*f.reshape(x.shape),axis=1)
        f=avg(S*t*A)
        if components: return f,avg(t),np.exp((z[1:]+z[:-1])/2+M.mid)
        return f
    def fit(i,degree):
        n=len(original[i])-1; valid=M.d["valid"][i,:n]; cal=valid&~score[i,:n]; hold=valid&score[i,:n]
        if min(cal.sum(),hold.sum())<10: raise ValueError("Insufficient pixels")
        lo=np.r_[M.lo,np.full(degree-1,-.5)]; hi=np.r_[M.hi,np.full(degree-1,.5)]
        v0=np.r_[theta[i],np.zeros(degree-1)]
        def fun(v): return ((prediction(i,v)-M.y[i,:n])*M.w[i,:n])[cal]
        def jac(v):
            cols=[]
            for j,h in enumerate(np.r_[np.full(len(M.lo)-2,1e-4),np.full(degree+1,.002)]):
                l=v.copy(); u=v.copy(); l[j]=max(lo[j],l[j]-h); u[j]=min(hi[j],u[j]+h)
                cols.append((fun(u)-fun(l))/(u[j]-l[j]))
            return np.column_stack(cols)
        ans=least_squares(fun,np.clip(v0,lo,hi),jac=jac,bounds=(lo,hi),x_scale="jac",ftol=1e-12,xtol=1e-12,gtol=1e-10,max_nfev=300)
        v=ans.x; r=fun(v); J=jac(v); grad=J.T@r
        # Explicit active-face refinement if needed; same final projected gate.
        lower=(v-lo<1e-5)&(grad>0); upper=(hi-v<1e-5)&(grad<0)
        active=lower|upper
        if active.any() and (~active).any():
            fixed=v.copy(); fixed[lower]=lo[lower]; fixed[upper]=hi[upper]
            def unpack(u):
                t=fixed.copy(); t[~active]=u; return t
            face=least_squares(lambda u:fun(unpack(u)),fixed[~active],jac=lambda u:jac(unpack(u))[:,~active],bounds=(lo[~active],hi[~active]),x_scale="jac",ftol=1e-12,xtol=1e-12,gtol=1e-10,max_nfev=300)
            vv=unpack(face.x); rr=fun(vv)
            if face.success and rr@rr<=r@r: v,r,ans=vv,rr,face
        J=jac(v); grad=J.T@r
        grad[((v<=lo+1e-7)&(grad>0))|((v>=hi-1e-7)&(grad<0))]=0
        err=float(np.max(abs(grad)/np.maximum(np.linalg.norm(J,axis=0),1e-12)))
        if not ans.success or not np.isfinite(err) or err>=.05: raise RuntimeError(f"Exposure {i} degree {degree} convergence {err:g}")
        pred,T,wave=prediction(i,v,True); resid=(M.y[i,:n]-pred)*M.w[i,:n]
        return dict(i=int(i),night=int(M.d["seed"][i]),q=v.tolist(),gradient=err,chi2=float(resid[hold]@resid[hold]),count=int(hold.sum()),bound_count=int(np.sum((v<=lo+1e-7)|(v>=hi-1e-7))))
    def evaluate(ids,degree,label):
        folder=out/f"{label}_degree{degree}"; folder.mkdir(exist_ok=True)
        rows=[]
        for i in ids:
            f=folder/f"exposure_{i:04d}.json"
            if f.exists(): r=json.loads(f.read_text())
            else:
                r=fit(int(i),degree); atomic_json(f,r)
            rows.append(r)
        by=[]
        for night in np.unique(M.d["seed"][ids]):
            rr=[r for r in rows if r["night"]==night]
            by.append(dict(night=int(night),chi2_per_pixel=sum(r["chi2"] for r in rr)/sum(r["count"] for r in rr)))
        result=dict(degree=degree,balanced=float(np.mean([r["chi2_per_pixel"] for r in by])),by_night=by,rows=rows)
        atomic_json(folder/"summary.json",result)
        print(json.dumps({k:v for k,v in result.items() if k!="rows"}),flush=True)
        return result
    candidates=[]
    for degree in (1,2,3):
        try: candidates.append(evaluate(va,degree,"validation"))
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
            atomic_json(out/f"degree{degree}_failure.json",dict(error=str(exc)))
            print(f"Degree {degree} failed: {exc}",flush=True)
            if degree==1: raise
    selected=min(candidates,key=lambda r:r["balanced"])
    baseline=evaluate(te,1,"test"); chosen=evaluate(te,selected["degree"],"test")
    # Local telluric-only shift tangent on held-out pixels. Fit alongside
    # line-depth and continuum directions, conditional on global calibration.
    lines=[]
    for r in baseline["rows"]:
        i=r["i"]; v=np.array(r["q"]); pred,T,wave=prediction(i,v,True)
        n=len(pred); good=M.d["valid"][i,:n]&score[i,:n]
        d=(prediction(i,v,shift=.02)-prediction(i,v,shift=-.02))/.04
        residual=M.y[i,:n]-pred
        peaks,_=find_peaks(1-T,prominence=.05,distance=4)
        for j in peaks:
            g=good&(abs(np.log(wave/wave[j])*C)<=5.)
            if g.sum()<4: continue
            A=np.column_stack((d[g],1-T[g],np.ones(g.sum())))*M.w[i,:n][g,None]
            if np.linalg.matrix_rank(A)<3: continue
            cov=np.linalg.inv(A.T@A); coef=np.linalg.lstsq(A,residual[g]*M.w[i,:n][g],rcond=None)[0]
            lines.append(dict(night=r["night"],exposure=i,wavelength_nm=float(wave[j]),shift_kms=float(coef[0]),sigma_kms=float(np.sqrt(cov[0,0])),depth=float(1-T[j]),pixels=int(g.sum())))
    atomic_json(out/"local_shifts.json",lines)
    atomic_json(out/"summary.json",dict(**settings,validation_candidates=[{k:v for k,v in r.items() if k!="rows"} for r in candidates],selected_degree=selected["degree"],baseline_test={k:v for k,v in baseline.items() if k!="rows"},selected_test={k:v for k,v in chosen.items() if k!="rows"},local_shift_count=len(lines)))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    nights=np.unique(M.d["seed"][te])
    fig,ax=plt.subplots(len(nights),1,figsize=(14,3*len(nights)),squeeze=False,layout="constrained")
    for a1,night in zip(ax[:,0],nights):
        rr=[r for r in lines if r["night"]==night and r["sigma_kms"]<.5]
        if rr: a1.errorbar([r["wavelength_nm"] for r in rr],[1000*r["shift_kms"] for r in rr],yerr=[1000*r["sigma_kms"] for r in rr],fmt=".",alpha=.25)
        a1.axhline(0,color="k",lw=.6); a1.set(title=f"Night {night}",ylabel="Local shift m/s")
    ax[-1,0].set_xlabel("Observer vacuum nm"); fig.savefig(out/"local_shifts.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(len(nights),4,figsize=(20,4*len(nights)),squeeze=False,layout="constrained")
    for j,night in enumerate(nights):
        for k,rec in enumerate((baseline,chosen)):
            rr=[r for r in rec["rows"] if r["night"]==night]
            for t,r in enumerate(rr):
                i=r["i"]; pred,T,wave=prediction(i,np.array(r["q"]),True); n=len(pred); g=M.d["valid"][i,:n]
                resid=(M.y[i,:n]-pred)*M.w[i,:n]
                im=ax[j,2+k].scatter(wave[g],np.full(g.sum(),t),c=resid[g],s=2,vmin=-5,vmax=5,cmap="RdBu_r",rasterized=True)
                if t==len(rr)//2:
                    ax[j,0].plot(wave[g],pred[g],label=f"Degree {rec['degree']}")
                    ax[j,1].plot(wave,T,label=f"Degree {rec['degree']}")
                    if k==0: ax[j,0].plot(wave[g],M.y[i,:n][g],label="Data",alpha=.7)
            fig.colorbar(im,ax=ax[j,2+k]); ax[j,2+k].set_title(f"Night {night}, degree {rec['degree']}")
        ax[j,0].legend(); ax[j,1].legend()
        for a1 in ax[j]: a1.set_xlabel("Observer vacuum nm")
    fig.savefig(out/"detector_atlas.png",dpi=150); plt.close(fig)
    lock.close()
if __name__=="__main__": main()
