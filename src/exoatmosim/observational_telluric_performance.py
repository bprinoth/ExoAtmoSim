"""PERF01: compare local solvers and quadrature at a saved REAL04d point.

Read-only input checkpoints. No full extraction, no library, no planet.
All solver comparisons use the same projected Jacobian and bounds.
"""
import argparse,json,time,copy
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize,lsq_linear
from scipy.sparse.linalg import LinearOperator
from scipy.interpolate import BSpline
from .observational_telluric_followup import ProfiledModel,inputs,candidates
from .observational_empirical_tellurics import precision,profile,validate,plots,write
from .observational_extract import sha
from .observing.native_linear import detector_response
from .observing.native_pixel_forward import C

def kkt(x,g,lo,hi):
    p=g.copy()
    p[(x<=lo+1e-8)&(g>0)]=0
    p[(x>=hi-1e-8)&(g<0)]=0
    return float(np.max(abs(p)))

def dense_box(H,g,lo,hi):
    # L-BFGS-B supplies an initial active set. Polish with exact free-block
    # Cholesky solves and feasible line searches. Never add hidden jitter.
    def fun(x): return float(.5*x@H@x+g@x),H@x+g
    ans=minimize(fun,np.zeros(len(g)),jac=True,method="L-BFGS-B",
        bounds=list(zip(lo,hi)),options=dict(gtol=1e-9,ftol=1e-15,maxiter=3000,maxcor=20))
    x=ans.x.copy(); history=[]
    for j in range(100):
        v=H@x+g; err=kkt(x,v,lo,hi)
        history.append(err)
        if err<1e-6: break
        active=((x<=lo+1e-8)&(v>=0))|((x>=hi-1e-8)&(v<=0))
        free=np.flatnonzero(~active)
        if not len(free): break
        try:
            step=np.zeros_like(x)
            step[free]=cho_solve(cho_factor(H[np.ix_(free,free)]),-v[free])
        except np.linalg.LinAlgError: break
        # Projected line search permits new bounds and releases bad active sets.
        old=fun(x)[0]
        accepted=False
        for a in 2.**-np.arange(30):
            trial=np.clip(x+a*step,lo,hi)
            if fun(trial)[0]<old:
                x=trial; accepted=True; break
        if not accepted: break
    return x,history,str(ans.message)

def resample(M,edges,R,os):
    # Same intrinsic spline knots and coefficients, only quadrature changes.
    N=copy.copy(M)
    n=int(np.ceil((M.x[-1]-M.x[0])*R*os))+1
    N.x=np.linspace(M.x[0],M.x[-1],n)
    e=np.broadcast_to(edges,(len(M.y),M.y.shape[1]+1)) if edges.ndim==1 else edges
    unique,inv=np.unique(np.nan_to_num(e,nan=0.),axis=0,return_inverse=True)
    N.K=[]; N.inv=inv
    for row in unique:
        K=detector_response(row[row>0],R,os,model_grid=N.x)[1]
        N.K.append(sparse.vstack((K,sparse.csr_matrix((M.y.shape[1]-K.shape[0],n))),format="csr"))
    N.T=sparse.csr_matrix(BSpline.design_matrix(N.x,M.tk,3))
    # Lazy per-exposure stellar design for the sampling test, avoiding a
    # second full high-resolution campaign in memory.
    class Basis:
        def __getitem__(self,i):
            return sparse.csr_matrix(BSpline.design_matrix(N.x-np.log1p(M.d["rv"][i]/C),M.sk,3))
    N.B=Basis()
    return N

def spectral_atlas(M,z,q,train,val,score,edges,R,out):
    """Early visual diagnostics from frozen checkpoint, not a new fit."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.ndimage import gaussian_filter1d
    u,t=M.blocks(z)
    S=BSpline(M.sk,np.exp(u),3)
    T=BSpline(M.tk,t,3)
    # Compare intrinsic and Gaussian-smoothed individual flux/transmission
    # only as a display diagnostic, never multiply these smoothed spectra.
    fig,ax=plt.subplots(2,1,figsize=(15,8),layout="constrained")
    for a,k,fn,label in ((ax[0],M.sk,S,"Stellar relative flux"),(ax[1],M.tk,lambda x:np.exp(-T(x)),"Unit-column terrestrial transmission")):
        x=np.linspace(k[3],k[-4],max(2000,16*(len(k)-4)))
        y=fn(x); sig=1/(R*np.sqrt(8*np.log(2)))/(x[1]-x[0])
        a.plot(np.exp(x),y,lw=.7,alpha=.7,label="Intrinsic empirical")
        a.plot(np.exp(x),gaussian_filter1d(y,sig,mode="nearest"),lw=1,label="Gaussian LSF only (display)")
        a.set(xlabel="Rest vacuum nm" if a is ax[0] else "Observer vacuum nm",ylabel=label)
        a.legend()
    fig.suptitle("Saved checkpoint — uncertified; padded edges may be unsupported")
    fig.savefig(out/"extracted_spectra.png",dpi=180); plt.close(fig)
    v,Z,qv=validate(M,z,q,val,score,False)
    plots(M,z,q,train,Z,out,"Checkpoint only; not a certified extraction")
    write(out/"checkpoint_validation.json",v)
    # One representative held-out exposure per night, fit nuisance only on
    # calibration pixels. Show native data, complete prediction and the
    # separately convolved components; their product is not the prediction.
    nights=np.unique(M.d["seed"][val])
    fig,axes=plt.subplots(len(nights),3,figsize=(20,4*len(nights)),squeeze=False,layout="constrained")
    for row,night in zip(axes,nights):
        choices=np.flatnonzero(M.d["seed"][val]==night)
        j=choices[len(choices)//2]; i=int(val[j]); qi=qv[j]
        e=edges if edges.ndim==1 else edges[i]
        wave=np.sqrt(e[:-1]*e[1:]); good=M.g[i]; held=good&score[i]
        K=M.detector(i); star=M.B[i]@np.exp(u); tell=np.exp(-M.am[i]*(M.T@t))
        pred=M.predict(i,z,qi)
        row[0].plot(wave[good],M.y[i,good],lw=.7,label="Observed")
        row[0].plot(wave[good],pred[good],lw=.8,label="Joint prediction")
        row[0].set(title=f"Night {night}, exposure {M.d['exposure'][i]}",ylabel="Normalized detector flux")
        row[1].plot(wave[good],(K@star)[good],lw=.8,label="Star only")
        row[1].plot(wave[good],(K@tell)[good],lw=.8,label="Tellurics only")
        row[1].set(title="Separate detector responses (not multiplied)")
        row[2].plot(wave[good],((M.y[i]-pred)*M.w[i])[good],lw=.6,alpha=.5,label="All residuals")
        row[2].scatter(wave[held],Z[j,held],s=3,label="Held-out pixels")
        row[2].axhline(0,color="k",lw=.5); row[2].set(ylabel="Standardized residual")
        for a in row: a.set_xlabel("Native detector vacuum nm"); a.legend(fontsize=8)
    fig.savefig(out/"detector_spectral_atlas.png",dpi=160); plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gauge",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--skip-legacy",action="store_true",help="Skip costly original iterative solve")
    a=p.parse_args()
    root=a.gauge.resolve(); out=a.output.resolve()
    if out==root or root in out.parents: raise ValueError("Separate output required")
    if out.exists() and any(out.iterdir()): raise ValueError("Output directory is not empty; choose a fresh directory")
    out.mkdir(parents=True,exist_ok=True)
    s=json.loads((root/"settings.json").read_text())
    source=Path(s["source"]); emp=Path(s["empirical"])
    if sha(source/"extraction_manifest.json")!=s["manifest_sha256"] or sha(emp/"settings.json")!=s["empirical_settings_sha256"]: raise ValueError("Source settings changed")
    plan,edges,d,train,val,score,norm=inputs(source,emp,s["segment"])
    r,state=next((r,f) for r,f in candidates(emp) if r["name"]==s["candidate"])
    if sha(state)!=s["checkpoint_sha256"]: raise ValueError("Source fit changed")
    cp=root/"fixed_airmass"/"accepted.npz"
    digest=sha(cp)
    with np.load(cp,allow_pickle=False) as f:
        z=f["z"]; q=f["q"]; iteration=int(f["iteration"]); history=json.loads(str(f["history"]))
    if sha(cp)!=digest: raise ValueError("Checkpoint changed during read; stop running gauge fit first")
    reference=json.loads((root/"reference_convention.json").read_text())
    refs=reference.get("refs",reference)
    for key in ("stellar_index","telluric_zero_index","telluric_scale_index"):
        if key not in refs: raise ValueError(f"Missing reference convention field: {key}")
    spec=r["spec"]; cfg=plan["config"]; R=cfg["resolution"]; os=cfg["oversampling"]
    timing={}
    def start(name): print("START",name,flush=True); return time.perf_counter()
    def end(name,t): timing[name]=time.perf_counter()-t; print("END",name,timing[name],flush=True)
    t=start("model_build"); M=ProfiledModel(edges,d,R,os,spec["stellar_spacing"],spec["telluric_spacing"],norm); end("model_build",t)
    with np.load(state,allow_pickle=False) as f:
        np.testing.assert_array_equal(M.sk,f["stellar_knots"]); np.testing.assert_array_equal(M.tk,f["telluric_knots"])
    t=start("checkpoint_plots")
    spectral_atlas(M,z,q,train,val,score,edges,R,out)
    end("checkpoint_plots",t)
    t=start("precision"); L,ds,dt=precision(M,train,spec["stellar_penalty"],spec["telluric_penalty"]); L=L[:-1].tocsr(); end("precision",t)
    fixed=[refs["stellar_index"],M.ns+refs["telluric_zero_index"]]
    np.testing.assert_allclose(z[fixed],0.,atol=1e-14)
    free=np.setdiff1d(np.arange(len(z)),fixed); Lf=L[:,free].tocsr()
    t=start("nuisance_and_jacobian"); cost,q,A,Q,res=profile(M,train,z,q,False,L); A=A[:,free].tocsr(); end("nuisance_and_jacobian",t)
    def proj(v): return v-Q@(Q.T@v)
    rr=np.r_[proj(res),L@z]
    t=start("curvature_assembly")
    V=A.T@Q
    H=(A.T@A+Lf.T@Lf).toarray()
    for j in range(0,V.shape[1],32):
        block=V[:,j:j+32].toarray(); H-=block@block.T
    H=(H+H.T)/2
    g=np.asarray(A.T@proj(res)+Lf.T@(L@z)).ravel()
    scale=np.sqrt(np.maximum(np.diag(H),1e-8))
    H/=scale[:,None]; H/=scale[None,:]; g/=scale
    end("curvature_assembly",t)
    lo=(np.r_[np.full(M.ns,np.log(1e-4)),np.zeros(M.nt)][free]-z[free])*scale
    hi=(np.r_[np.full(M.ns,np.log(20.)),np.full(M.nt,20.)][free]-z[free])*scale
    m=A.shape[0]; l=Lf.shape[0]; n=len(free)
    op=LinearOperator((m+l,n),matvec=lambda v:np.r_[proj(A@(v/scale)),Lf@(v/scale)],
        rmatvec=lambda v:np.asarray(A.T@proj(v[:m])+Lf.T@v[m:]).ravel()/scale,dtype=float)
    rng=np.random.default_rng(42); probes=[]
    for _ in range(4):
        v=rng.normal(size=n)
        exact=op.rmatvec(op@v)
        probes.append(float(np.linalg.norm(H@v-exact)/max(np.linalg.norm(exact),1e-30)))
    if max(probes)>1e-8: raise RuntimeError("Curvature mismatch")
    results=[]; steps={}
    def evaluate(name,x,extra):
        v=op@x; grad=op.rmatvec(rr+v)
        pred=float(-2*(rr@v)-v@v)
        trial=z.copy(); trial[free]+=x/scale
        # Same nonlinear objective and fresh nuisance profiling.
        t=start(name+"_nonlinear_trial")
        new,qn,*_=profile(M,train,trial,q,False,L,False)
        end(name+"_nonlinear_trial",t)
        rec=dict(name=name,predicted_decrease=pred,actual_decrease=cost-new,
            kkt=kkt(x,grad,lo,hi),max_step=float(np.max(abs(x/scale))),
            bound_violation=float(max(0.,np.max(lo-x),np.max(x-hi))),**extra)
        rec["meets_local_certificate"]=bool(rec["kkt"]<1e-4 and -1e-9<=pred<.005 and rec["bound_violation"]<1e-8 and kkt(np.zeros(n),op.rmatvec(rr),lo,hi)<np.sqrt(.005))
        results.append(rec); steps[name]=x.copy()
        print(json.dumps(rec),flush=True); write(out/"solver_results.json",results)
    t=start("dense_box"); x,h,msg=dense_box(H,g,lo,hi); end("dense_box",t)
    evaluate("dense_box",x,dict(polish_kkt=h,message=msg))
    if not a.skip_legacy:
        t=start("legacy_iterative")
        ans=lsq_linear(op,-rr,bounds=(lo,hi),method="trf",tol=1e-10,lsmr_tol=1e-10,max_iter=150,lsmr_maxiter=max(2000,3*n))
        end("legacy_iterative",t); evaluate("legacy_iterative",ans.x,dict(status=int(ans.status),message=str(ans.message)))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,2,figsize=(13,8),layout="constrained")
    names=[v["name"] for v in results]
    ax[0,0].bar(names,[timing[v] for v in names]); ax[0,0].set_ylabel("Solver wall seconds")
    ax[0,1].bar(names,[max(v["kkt"],1e-16) for v in results]); ax[0,1].axhline(1e-4,ls="--",color="k"); ax[0,1].set(yscale="log",ylabel="Detector-operator KKT")
    ax[1,0].bar(names,[v["predicted_decrease"] for v in results]); ax[1,0].axhline(.005,ls="--",color="k"); ax[1,0].set_ylabel("Predicted objective decrease")
    ax[1,1].bar(names,[v["actual_decrease"] for v in results]); ax[1,1].set_ylabel("Actual objective decrease")
    fig.savefig(out/"solver_comparison.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(2,1,figsize=(13,7),layout="constrained")
    for name,x in steps.items():
        step=np.zeros(len(z)); step[free]=x/scale
        ax[0].plot(np.exp(np.array([M.sk[k+1:k+4].mean() for k in range(M.ns)])),step[:M.ns],label=name)
        ax[1].plot(np.exp(np.array([M.tk[k+1:k+4].mean() for k in range(M.nt)])),step[M.ns:],label=name)
    ax[0].set(ylabel="Log stellar coefficient step",xlabel="Rest vacuum nm"); ax[1].set(ylabel="Optical depth step",xlabel="Observer vacuum nm")
    for aa in ax: aa.legend()
    fig.savefig(out/"solver_steps.png",dpi=150); plt.close(fig)
    # Oversampling test with identical knots, frozen spectra and nuisance
    # parameters. Compare all training exposures and two directional derivatives.
    ids=train
    direction=[]
    for a0,b0 in ((0,M.ns),(M.ns,len(z))):
        vec=np.zeros(len(z)); vec[a0:b0]=rng.normal(size=b0-a0); vec[fixed]=0.
        direction.append(vec/max(np.max(abs(vec)),1e-30))
    eps=1e-5
    def preds(N):
        base=np.stack([N.predict(i,z,q[i]) for i in ids])
        deriv=[np.stack([(N.predict(i,z+eps*w,q[i])-N.predict(i,z-eps*w,q[i]))/(2*eps) for i in ids]) for w in direction]
        return base,deriv
    t=start("reference_predictions"); ref,der=preds(M); end("reference_predictions",t)
    sampling=[]; valid=M.g[ids]
    fig,ax=plt.subplots(2,1,figsize=(14,8),layout="constrained")
    for factor in (8,16,32):
        t=start("OS"+str(factor)+"_build"); N=resample(M,edges,R,factor); end("OS"+str(factor)+"_build",t)
        t=start("OS"+str(factor)+"_predictions"); pred,dv=preds(N); end("OS"+str(factor)+"_predictions",t)
        error=(pred-ref)*1e6
        rec=dict(oversampling=factor,grid_points=len(N.x),rms_ppm=float(np.sqrt(np.mean(error[valid]**2))),
            max_abs_ppm=float(np.max(abs(error[valid]))),weighted_rms=float(np.sqrt(np.mean(((pred-ref)*M.w[ids])[valid]**2))),
            derivative_relative_l2=[float(np.linalg.norm((a-b)[valid])/max(np.linalg.norm(b[valid]),1e-30)) for a,b in zip(dv,der)])
        sampling.append(rec); print(json.dumps(rec),flush=True); write(out/"sampling.json",sampling)
        i=len(ids)//2
        e=edges if edges.ndim==1 else edges[ids[i]]
        wave=np.sqrt(e[:-1]*e[1:]); mask=valid[i]
        ax[0].plot(wave[mask],error[i,mask],lw=.7,label=f"OS{factor}")
        ax[1].plot(wave[mask],(dv[1]-der[1])[i,mask],lw=.7,label=f"OS{factor}")
        del N
    ax[0].set(ylabel="Prediction difference [ppm]",xlabel="Detector vacuum nm")
    ax[1].set(ylabel="Telluric directional derivative difference",xlabel="Detector vacuum nm")
    for aa in ax: aa.legend()
    fig.savefig(out/"sampling_wavelength_errors.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(12,5),layout="constrained")
    ax[0].plot([r["oversampling"] for r in sampling],[max(r["rms_ppm"],1e-15) for r in sampling],"o-",label="RMS")
    ax[0].plot([r["oversampling"] for r in sampling],[max(r["max_abs_ppm"],1e-15) for r in sampling],"o-",label="Maximum")
    ax[0].set(yscale="log",xlabel="Oversampling",ylabel="Difference from reference [ppm]"); ax[0].legend()
    ax[1].plot([r["oversampling"] for r in sampling],[timing["OS"+str(r["oversampling"])+"_predictions"] for r in sampling],"o-")
    ax[1].set(xlabel="Oversampling",ylabel="Prediction + derivative wall seconds")
    fig.savefig(out/"sampling_tradeoff.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(figsize=(12,max(5,.32*len(timing))),layout="constrained")
    ax.barh(list(timing),list(timing.values())); ax.invert_yaxis(); ax.set_xlabel("Wall seconds")
    fig.savefig(out/"runtime_breakdown.png",dpi=150); plt.close(fig)
    write(out/"summary.json",dict(checkpoint_sha256=digest,iteration=iteration,objective=cost,reference_oversampling=os,
        curvature_probe_errors=probes,timing_seconds=timing,solvers=results,sampling=sampling,
        limitations="Local fixed-airmass benchmark only. No global optimum or new scientific certification. OS80 is a numerical reference, not exact truth. Directional derivative probes are not exhaustive. No extraction modified."))

if __name__=="__main__": main()
