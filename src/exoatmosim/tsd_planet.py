"""Conditional resolution-level planetary tests. TSD-inspired, not intrinsic.
Shared OOT spectra fixed; local nuisance tangents projected. Independent
analytic resolved injection profiles, not a physical pre-LSF injection test.
"""
import argparse,json,fcntl
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline
from .observational_tsd import Resolved
from .observational_extract import load,sha
from .observational_resolution import inputs
from .observing.native_linear import stellar_knots
from .observing.native_pixel_forward import C
from .observing.native_predictive import partitions
from .observational_planet_tests import save,solve,fake_geometry
from .observational_oot_diagnostics import atomic_json
from .tsd_quality import export

def load_model(root,spacing):
    meta=json.loads((root/"settings.json").read_text())
    folder=root/f"spacing_{spacing:g}"; cp=folder/"accepted.npz"
    rec=json.loads((folder/"result.json").read_text())
    if rec["status"]!="alternating_stable" or sha(cp)!=rec["checkpoint_sha256"]:
        raise ValueError("Require completed stable OOT checkpoint")
    source=Path(meta["source"])
    if meta.get("source_kind")=="observation_manifest":
        manifest=source
        norm=meta["normalization"]
    else:
        _,_,_,_,norm,_,_,_,_,_,_,prov=inputs(source)
        for k,v in prov.items():
            if meta[k]!=v: raise ValueError("OOT provenance mismatch")
        settings=json.loads((source/"settings.json").read_text())
        manifest=Path(settings["source"])/"extraction_manifest.json"
    if sha(manifest)!=meta["manifest_sha256"]: raise ValueError("Manifest changed")
    plan=json.loads(manifest.read_text()); cfg=plan["config"]; master=Path(plan["master"])
    if sha(master)!=plan["master_sha256"]: raise ValueError("Master changed")
    for p,digest in plan["input_sha256"].items():
        if sha(Path(p))!=digest: raise ValueError("Input changed")
    edges,d=load([Path(p) for p in plan["observations"]],cfg,meta["segment"])
    oot=np.flatnonzero(d["weight"]==0); it=np.flatnonzero(d["weight"]>0)
    train,val,test,_=partitions(d["seed"][oot],d["exposure"][oot],d["weight"][oot],d["y"].shape[1])
    np.testing.assert_array_equal(train,meta["train"])
    np.testing.assert_array_equal(val,meta["validation"])
    spec=dict(R=cfg["resolution"],degree=2,shifts=[0.]*len(plan["observations"]),tell_shift=0.)
    M=Resolved(edges,d,norm,spec,master,cfg["oversampling"],spacing)
    if meta.get("vertical_water",False): M.configure_vertical(master)
    with np.load(cp,allow_pickle=False) as f:
        # Keep the OOT-trained stellar spline exactly, even if the full
        # campaign grid has a slightly different wavelength extent.
        M.k=f["knots"].copy(); M.n=len(M.k)-4; c=f["c"].copy(); q=f["q"].copy()
        if len(f["h"]):
            M.tk=f["telluric_knots"].copy(); M.h=f["h"].copy()
            # Outside learned atmospheric support use the physical library.
            x=M.x; inside=(x>=M.tk[3])&(x<=M.tk[-4])
            B=BSpline.design_matrix(np.clip(x,M.tk[3],M.tk[-4]),M.tk,3).tocsr()
            M.TB=B.multiply(inside[:,None]).tocsr()
    # Do not silently extrapolate stellar flux into unobserved wavelengths.
    # Require the entire native pixel to lie within the OOT spline domain
    # for every allowed wavelength offset/stretch.
    original=d["valid"].copy(); pad=5/C
    for i,z in enumerate(M.geometry):
        x=z+M.mid-np.log1p(d["rv"][i]/C)
        good=(x[:-1]-pad>=M.k[3])&(x[1:]+pad<=M.k[-4])
        d["valid"][i,:len(good)] &= good
    # The spline evaluator needs valid coordinates even for rejected pixels.
    # Constant extension is for computation only, never scored there.
    M.clamp_star=True
    M.fast=True
    theta=np.zeros((len(d["seed"]),len(M.lo)))
    for night in np.unique(d["seed"]):
        ii=train[d["seed"][oot[train]]==night]
        theta[d["seed"]==night]=np.median(q[ii],axis=0)
    return M,c,theta,oot[np.sort(np.r_[val,test])],it,dict(oot_fit_sha256=sha(cp),
        manifest_sha256=sha(manifest),excluded_stellar_exterior_pixels=int(np.sum(original&~d["valid"])))

def geometry(M,i,q):
    z=M.geometry[i]; z=z+(q[-2]+q[-1]*z/M.half)/C
    x=(z[1:]+z[:-1])[:,None]/2+np.diff(z)[:,None]/2*M.nodes
    wt=M.weights[None,:]*np.exp(x-x[:,:1]); wt/=wt.sum(axis=1,keepdims=True)
    return z,x+M.mid,wt

def attach_baseline(M,root,spacing,prov,correction):
    """Freeze an OOT-accepted correction; verify input provenance and split."""
    report=json.loads((correction/"summary.json").read_text())
    for key,val in prov.items():
        if report[key]!=val: raise ValueError(f"Baseline provenance mismatch {key}")
    if Path(report["oot"]).resolve()!=root.resolve() or report["stellar_spacing"]!=spacing:
        raise ValueError("Baseline stellar model mismatch")
    if report["passed"] is not True: raise ValueError("Require successful OOT predictive gate")
    oot=np.flatnonzero(M.d["weight"]==0)
    train,val,test,_=partitions(M.d["seed"][oot],M.d["exposure"][oot],M.d["weight"][oot],M.y.shape[1])
    for key,ids in (("train_ids",train),("validation_ids",val),("test_ids",test)):
        np.testing.assert_array_equal(report[key],oot[ids])
    alpha=float(report["selected"]["alpha"])
    if not np.isfinite(alpha) or alpha==0 or abs(alpha)>2: raise ValueError("Invalid selected alpha")
    M.baseline_alpha=alpha
    return dict(baseline_source=str(correction.resolve()),baseline_summary_sha256=sha(correction/"summary.json"),baseline_alpha=alpha)

def row(M,i,c,theta,v,w,k,inject=None,return_operator=False):
    n=len(M.geometry[i])-1; g=M.d["valid"][i,:n]; ww=M.w[i,:n][g]
    alpha=getattr(M,"baseline_alpha",0.)
    if alpha:
        from . import tsd_baseline as correction
        def fit(q): return correction.local(M,i,c,q,alpha)
        def tangent(q): return correction.jacobian(M,i,c,q,alpha)
    else:
        def fit(q): return M.local(i,c,q)
        def tangent(q): return M.fast_prediction(i,c,q,True)[1]
    q,_,_=fit(theta)
    z,x,wt=geometry(M,i,q)
    def nodes(q):
        if alpha:
            z,x,wt,f,gg=correction.nodes(M,i,c,q,alpha)
            return x,wt,f+alpha*gg
        z,x,wt=geometry(M,i,q); xx=x.ravel()
        S=BSpline(M.k,c,3)(np.clip(xx-np.log1p(M.d["rv"][i]/C),M.k[3],M.k[-4]))
        T=np.interp(xx,M.x,M.transmission(i,q))
        a=np.exp(q[2]+q[3:M.nq]@M.polynomial(xx))
        return x,wt,(S*T*a).reshape(x.shape)
    x,wt,f=nodes(q)
    if inject is not None:
        # Analytic continuous Gaussian absorption, independent of spline.
        delta=np.sum(wt*f*(-1e-3*w*inject(x-np.log1p(v/C))),axis=1)
        original=M.y[i,:n].copy(); M.y[i,:n]+=delta
        try: q,_,_=fit(q)
        finally: M.y[i,:n]=original
        y=original+delta
    else: y=M.y[i,:n]
    x,wt,f=nodes(q); pred=np.sum(wt*f,axis=1)
    B=BSpline.design_matrix(x.ravel()-np.log1p(v/C),k,3).tocsr()
    W=sparse.csr_matrix(((wt*f*(-1e-3*w)).ravel(),(np.repeat(np.arange(n),len(M.nodes)),np.arange(x.size))),shape=(n,x.size))
    A=(W@B)[g].multiply(ww[:,None]).tocsr()
    if alpha and (not np.isfinite(f[g]).all() or np.any(f[g]<=0)):
        raise ValueError(f"Nonpositive corrected subpixel baseline in exposure {i}")
    V=tangent(q)[g]*ww[:,None]
    active=(q<=M.lo+1e-7)|(q>=M.hi-1e-7)
    V=V[:,~active]
    if V.shape[1]:
        U,s,_=np.linalg.svd(V,full_matrices=False); Q=U[:,s>max(1e-12,s[0]*1e-10)]
    else: Q=np.empty((g.sum(),0))
    r=(pred[g]-y[g])*ww; X=A.T@Q
    H=(A.T@A).toarray()-X@X.T
    score=-A.T@(r-Q@(Q.T@r))
    wave=np.exp((z[1:]+z[:-1])/2+M.mid)
    details=dict(wave=wave,y=y,pred=pred,g=g,residual=(y-pred)*M.w[i,:n],
        night=int(M.d["seed"][i]),v=float(v),chi2=float(r@r/len(r)),active=int(active.sum()))
    if return_operator: details.update(A=A,Q=Q)
    return H,np.asarray(score).ravel(),q,details

def run(M,c,theta,ids,v,w,k,out,inject=None):
    out.mkdir(exist_ok=True); n=len(k)-4; H=np.zeros((n,n)); s=np.zeros(n); nights={}; rows=[]
    for i,vi,wi in zip(ids,v,w):
        i=int(i); h,b,q,p=row(M,i,c,theta[i],vi,wi,k,inject)
        H+=h; s+=b
        if p["night"] not in nights: nights[p["night"]]=[np.zeros_like(H),np.zeros_like(s)]
        nights[p["night"]][0]+=h; nights[p["night"]][1]+=b; rows.append(p)
        print(out.name,i,p["chi2"],flush=True)
    prior=np.eye(n)*.01
    cc,R,V=solve(H,s,prior)
    save(out/"measurement.npz",knots=k,coefficients=cc,H=H,score=s,prior=prior,response=R,sampling_covariance=V)
    export(k,cc,H,prior,R,V,out,{n:h for n,(h,b) in nights.items()})
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x=np.linspace(k[3],k[-4],4*len(cc)); B=BSpline.design_matrix(x,k,3)
    fig,ax=plt.subplots(figsize=(14,5),layout="constrained")
    ax.plot(np.exp(x),B@cc*1000,label="Joint")
    for night,(h,b) in nights.items():
        cn,_,_=solve(h,b,prior); ax.plot(np.exp(x),B@cn*1000,label=f"N{night}",alpha=.7)
    ax.legend(); ax.set(xlabel="Planet rest vacuum nm",ylabel="Relative depth ppm"); fig.savefig(out/"night_spectra.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(len(nights),2,figsize=(14,3*len(nights)),squeeze=False,layout="constrained")
    for j,night in enumerate(nights):
        rr=[p for p in rows if p["night"]==night]; p=rr[len(rr)//2]; g=p["g"]
        ax[j,0].plot(p["wave"][g],p["y"][g],label="Data"); ax[j,0].plot(p["wave"][g],p["pred"][g],label="No planet"); ax[j,0].legend()
        for t,p in enumerate(rr):
            g=p["g"]; im=ax[j,1].scatter(p["wave"][g]/(1+p["v"]/C),np.full(g.sum(),t),c=p["residual"][g],s=2,vmin=-5,vmax=5,cmap="RdBu_r")
        fig.colorbar(im,ax=ax[j,1]); ax[j,1].set_xlabel("Trial planet rest vacuum nm")
    fig.savefig(out/"detector_atlas.png",dpi=150); plt.close(fig)
    rec=dict(exposures=len(ids),coefficient_rms_ppm=float(np.sqrt(np.mean(cc**2))*1000),effective_dimension=float(np.trace(R)),
        active_exposures=sum(p["active"]>0 for p in rows),measurement_sha256=sha(out/"measurement.npz"))
    atomic_json(out/"summary.json",rec)
    return cc,R,rec

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument("--oot",type=Path,required=True); p.add_argument("--output",type=Path,required=True)
    p.add_argument("--stellar-spacing",type=float,default=3.); p.add_argument("--planet-spacing",type=float,default=3.)
    p.add_argument("--baseline-correction",type=Path,help="Accepted OOT gradient correction directory")
    p.add_argument("--amplitude",type=float,default=300.); p.add_argument("--actual",action="store_true"); a=p.parse_args()
    if min(a.stellar_spacing,a.planet_spacing,a.amplitude)<=0: raise ValueError("Positive settings required")
    root=a.oot.resolve(); out=a.output.resolve()
    if root==out or root in out.parents or out in root.parents: raise ValueError("Separate output required")
    M,c,theta,oot,it,prov=load_model(root,a.stellar_spacing)
    if a.baseline_correction:
        correction=a.baseline_correction.resolve()
        if correction==out or correction in out.parents or out in correction.parents: raise ValueError("Separate correction output required")
        prov.update(attach_baseline(M,root,a.stellar_spacing,prov,correction))
    v,w=fake_geometry(M.d,oot); vr,wr=fake_geometry(M.d,oot,reverse=True)
    k=stellar_knots(M.x,np.r_[v,vr,M.d["vp"][it]],a.planet_spacing)
    out.mkdir(); lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    atomic_json(out/"settings.json",dict(**prov,stellar_spacing=a.stellar_spacing,planet_spacing=a.planet_spacing,
        amplitude=a.amplitude,limitations="Conditional fixed OOT spectra; independent detector weights; approximate resolved product; analytic resolved injection, not independent full physical simulation; repeated OOT holdouts. No retrieval certification."))
    cc,R,_=run(M,c,theta,oot,v,w,k,out/"null_forward")
    run(M,c,theta,oot,vr,wr,k,out/"null_reverse")
    centers=np.linspace(k[3],k[-4],7)[1:-1]
    def injection(x):
        return a.amplitude/1000*sum(np.exp(-.5*((x-z)*C/(width/2.354820045))**2) for z,width in zip(centers,(3,5,8,4,10)))
    ci,_,_=run(M,c,theta,oot,v,w,k,out/"injection",injection)
    x=np.linspace(k[3],k[-4],8*len(cc)); B=BSpline.design_matrix(x,k,3)
    truth=np.linalg.lstsq(B.toarray(),injection(x),rcond=None)[0]; truth-=truth.mean()
    predicted=R@truth; recovered=ci-cc
    atomic_json(out/"injection_summary.json",dict(response_adjusted_rms_ppm=float(np.sqrt(np.mean((B@(recovered-predicted))**2))*1000),
        gain=float(predicted@recovered/(predicted@predicted))))
    if a.actual: run(M,c,theta,it,M.d["vp"][it],M.d["weight"][it],k,out/"actual")
    lock.close()

if __name__=="__main__": main()
