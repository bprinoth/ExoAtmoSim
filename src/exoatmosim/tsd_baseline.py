"""OOT-only resolved-product correction screen. No planet or truth input.
Frozen OOT stellar model; fit a single global gradient coefficient using
training exposures, select on validation, evaluate test once. Local nuisance
parameters are reprofiled on calibration pixels for held-out exposures.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline
from scipy.optimize import least_squares
from .tsd_planet import load_model,geometry
from .observing.native_pixel_forward import C
from .observing.native_predictive import partitions
from .observational_extract import sha
from .observational_oot_diagnostics import atomic_json
from .observational_planet_tests import save

def nodes(M,i,c,q,alpha):
    z,x,wt=geometry(M,i,q); xx=x.ravel()
    xr=xx-np.log1p(M.d["rv"][i]/C)
    inside=(xr>=M.k[3])&(xr<=M.k[-4])
    xr=np.clip(xr,M.k[3],M.k[-4])
    spl=BSpline(M.k,c,3); S=spl(xr)
    T=M.transmission(i,q)
    t=np.interp(xx,M.x,T)
    ds=spl.derivative()(xr)*inside
    dt=np.interp(xx,M.x,np.gradient(T,M.dx,edge_order=2))
    a=np.exp(q[2]+q[3:M.nq]@M.polynomial(xx))
    cross=ds*dt/(M.R0**2*8*np.log(2))
    return z,x,wt,(a*S*t).reshape(x.shape),(a*cross).reshape(x.shape)

def predict(M,i,c,q,alpha):
    _,_,wt,f,g=nodes(M,i,c,q,alpha)
    return np.sum(wt*(f+alpha*g),axis=1)

def jacobian(M,i,c,q,alpha):
    cols=[]
    for j,h in enumerate(np.r_[np.full(M.nq,1e-4),.002,.002]):
        l=q.copy(); u=q.copy(); l[j]-=h; u[j]+=h
        cols.append((predict(M,i,c,u,alpha)-predict(M,i,c,l,alpha))/(2*h))
    return np.column_stack(cols)

def local(M,i,c,q,alpha,mask=None):
    n=len(M.geometry[i])-1; g=M.d["valid"][i,:n].copy()
    if mask is not None: g &= mask[:n]
    if g.sum()<10: raise ValueError("Insufficient calibration pixels")
    w=M.w[i,:n][g]; y=M.y[i,:n][g]
    def fun(v): return (predict(M,i,c,v,alpha)[g]-y)*w
    def jac(v): return jacobian(M,i,c,v,alpha)[g]*w[:,None]
    ans=least_squares(fun,np.clip(q,M.lo,M.hi),jac=jac,bounds=(M.lo,M.hi),x_scale="jac",ftol=1e-10,xtol=1e-10,gtol=1e-8,max_nfev=100)
    v=ans.x; r=fun(v); J=jac(v); grad=J.T@r
    grad[((v<=M.lo+1e-7)&(grad>0))|((v>=M.hi-1e-7)&(grad<0))]=0
    err=float(np.max(abs(grad)/np.maximum(np.linalg.norm(J,axis=0),1e-12)))
    if not ans.success or not np.isfinite(err) or err>=.05: raise RuntimeError(f"Exposure {i} local convergence failed: {err:g}")
    return v,float(r@r),err

def score(M,c,theta,ids,alpha,mask):
    rows=[]
    for i in ids:
        i=int(i); n=len(M.geometry[i])-1
        g=M.d["valid"][i,:n]&mask[i,:n]
        q,_,err=local(M,i,c,theta[i],alpha,~mask[i])
        z,x,wt,f,gg=nodes(M,i,c,q,alpha)
        base=np.sum(wt*f,axis=1); correction=np.sum(wt*gg,axis=1)*alpha
        pred=base+correction; residual=(M.y[i,:n]-pred)*M.w[i,:n]
        rows.append(dict(i=i,night=int(M.d["seed"][i]),wave=np.exp((z[:-1]+z[1:])/2+M.mid),g=g,
            y=M.y[i,:n].copy(),base=base,correction=correction,pred=pred,residual=residual,q=q,
            chi2=float(residual[g]@residual[g]),count=int(g.sum()),gradient=err,
            negative_prediction_pixels=int(np.sum(pred[M.d["valid"][i,:n]]<=0))))
    by=[]
    for night in sorted(set(r["night"] for r in rows)):
        rr=[r for r in rows if r["night"]==night]
        by.append(dict(night=night,chi2_per_pixel=sum(r["chi2"] for r in rr)/sum(r["count"] for r in rr)))
    return dict(alpha=float(alpha),balanced=float(np.mean([r["chi2_per_pixel"] for r in by])),by_night=by,
        negative_prediction_pixels=sum(r["negative_prediction_pixels"] for r in rows)),rows

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--oot",type=Path,required=True); p.add_argument("--output",type=Path,required=True)
    p.add_argument("--stellar-spacing",type=float,default=3.); a=p.parse_args()
    root=a.oot.resolve(); out=a.output.resolve()
    if root==out or root in out.parents or out in root.parents: raise ValueError("Separate output required")
    M,c,theta,_,_,prov=load_model(root,a.stellar_spacing)
    oot=np.flatnonzero(M.d["weight"]==0)
    train,val,test,mask=partitions(M.d["seed"][oot],M.d["exposure"][oot],M.d["weight"][oot],M.y.shape[1])
    tr,va,te=oot[train],oot[val],oot[test]
    fullmask=np.zeros_like(M.d["valid"]); fullmask[oot]=mask
    # Training-only linear estimate with free local nuisance tangent removed.
    # This is a one-step screened coefficient, not a joint nonlinear optimum.
    h=s=0.; records=[]
    for i in tr:
        q,_,_=M.local(i,c,theta[i])
        n=len(M.geometry[i])-1; g=M.d["valid"][i,:n]; w=M.w[i,:n][g]
        _,_,wt,f,gg=nodes(M,i,c,q,0.)
        col=np.sum(wt*gg,axis=1)[g]*w
        residual=(M.y[i,:n][g]-np.sum(wt*f,axis=1)[g])*w
        V=M.fast_prediction(i,c,q,True)[1][g]*w[:,None]
        V=V[:,(q>M.lo+1e-7)&(q<M.hi-1e-7)]
        if V.shape[1]:
            U,sv,_=np.linalg.svd(V,full_matrices=False); Q=U[:,sv>max(1e-12,sv[0]*1e-10)]
            col-=Q@(Q.T@col); residual-=Q@(Q.T@residual)
        h+=col@col; s+=col@residual
    if not np.isfinite(h+s) or h<=0: raise ValueError("No gradient correction information")
    fitted=float(np.clip(s/h,-2.,2.))
    out.mkdir(parents=True,exist_ok=False)
    candidates=[]
    for alpha in sorted(set([0.,1.,fitted])):
        rec,_=score(M,c,theta,va,alpha,fullmask); candidates.append(rec)
        print("validation",json.dumps(rec),flush=True)
    eligible=[r for r in candidates if r["negative_prediction_pixels"]==0]
    if not eligible: raise RuntimeError("No positive candidate")
    selected=min(eligible,key=lambda r:r["balanced"])
    baseline,rb=score(M,c,theta,te,0.,fullmask)
    if selected["alpha"]==0.: result,rs=baseline,rb
    else: result,rs=score(M,c,theta,te,selected["alpha"],fullmask)
    passed=bool(selected["alpha"]!=0 and result["negative_prediction_pixels"]==0 and result["balanced"]<baseline["balanced"] and all(r["chi2_per_pixel"]<=b["chi2_per_pixel"] for r,b in zip(result["by_night"],baseline["by_night"])))
    report=dict(**prov,oot=str(root),stellar_spacing=a.stellar_spacing,train_ids=tr.tolist(),validation_ids=va.tolist(),test_ids=te.tolist(),
        training_alpha_unbounded=float(s/h),training_alpha=fitted,training_alpha_conditional_sigma=float(1/np.sqrt(h)),
        validation=candidates,selected=selected,heldout_baseline=baseline,heldout_corrected=result,passed=passed,
        limitations="One-step projected training estimate, frozen stellar model, no planet or truth. Validation and test nuisance fit on disjoint calibration pixels. Test exposures previously used in earlier planetary null diagnostics, not a pristine external dataset. No nonlinear joint correction certification, no correlated-noise propagation. Reject nonpositive predictions; no clipping or masking of residual outliers.")
    atomic_json(out/"summary.json",report)
    save(out/"heldout_residuals.npz",ids=te,baseline=np.stack([r["residual"] for r in rb]),corrected=np.stack([r["residual"] for r in rs]),score_mask=np.stack([r["g"] for r in rs]),q_baseline=np.stack([r["q"] for r in rb]),q_corrected=np.stack([r["q"] for r in rs]))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    nights=sorted(set(r["night"] for r in rs))
    fig,ax=plt.subplots(len(nights),3,figsize=(17,4*len(nights)),squeeze=False,layout="constrained")
    for j,night in enumerate(nights):
        old=[r for r in rb if r["night"]==night]; new=[r for r in rs if r["night"]==night]; r=new[len(new)//2]
        ax[j,0].plot(r["wave"],r["y"],label="Observed",lw=.8); ax[j,0].plot(r["wave"],r["base"],label="Resolved product",lw=.8); ax[j,0].plot(r["wave"],r["pred"],ls="--",label="Corrected",lw=.8); ax[j,0].legend()
        for col,rr in ((1,old),(2,new)):
            for t,r in enumerate(rr):
                g=r["g"]; im=ax[j,col].scatter(r["wave"][g],np.full(g.sum(),t),c=r["residual"][g],s=2,vmin=-5,vmax=5,cmap="RdBu_r",rasterized=True)
            ax[j,col].set(title="Baseline" if col==1 else "Selected correction",ylabel="Test exposure"); fig.colorbar(im,ax=ax[j,col],label="Residual / sigma")
        for a1 in ax[j]: a1.set_xlabel("Observer vacuum nm")
    fig.savefig(out/"heldout_atlas.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(len(nights),2,figsize=(14,4*len(nights)),squeeze=False,layout="constrained")
    for j,night in enumerate(nights):
        for col,rr in ((0,rb),(1,rs)):
            rr=[r for r in rr if r["night"]==night]
            for t,r in enumerate(rr):
                g=r["g"]; im=ax[j,col].scatter(r["wave"][g]/(1+M.d["rv"][r["i"]]/C),np.full(g.sum(),t),c=r["residual"][g],s=2,vmin=-5,vmax=5,cmap="RdBu_r",rasterized=True)
            ax[j,col].set(xlabel="Stellar rest vacuum nm",ylabel="Test exposure",title="Baseline" if col==0 else "Selected correction"); fig.colorbar(im,ax=ax[j,col])
    fig.savefig(out/"stellar_residual_maps.png",dpi=150); plt.close(fig)
    print(json.dumps(report,indent=2))
if __name__=="__main__": main()
