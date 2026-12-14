"""REAL04: library-free OOT joint stellar/terrestrial inference.

Positive optical depths, scalar throughput, fixed or variable single column.
No telluric master access, no template initialization, no planet fit.
Sparse projected Gauss-Newton with bound-constrained local quadratic steps.
Experimental: not a production extraction or calibrated posterior.
"""
import argparse,json,fcntl,gc
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline
from scipy.optimize import least_squares,lsq_linear
from scipy.sparse.linalg import LinearOperator,lsmr
from .observing.native_linear import detector_response,stellar_knots
from .observing.native_pixel_forward import C
from .observing.native_predictive import partitions

def write(path,obj):
    tmp=path.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj,indent=2,allow_nan=False))
    tmp.replace(path)

class Model:
    def __init__(self,edges,d,R,os,ss,ts,norm):
        self.d=d; self.norm=norm; self.am=d["am"]
        # Explicit log-column regularization breaks the arbitrary shared
        # optical-depth/column scale and discourages column-bound solutions.
        # This is a modelling prior, not an external PWV measurement.
        self.column_prior_sigma=1.0
        self.g=d["valid"].copy(); self.y=np.where(self.g,d["y"]/norm,0.)
        self.w=np.where(self.g,1/np.maximum(np.where(self.g,d["sigma"]/norm,1.),1e-6),0.)
        e=np.broadcast_to(edges,(len(self.y),self.y.shape[1]+1)) if edges.ndim==1 else edges
        unique,inv=np.unique(np.nan_to_num(e,nan=0.),axis=0,return_inverse=True)
        sig=1/(R*np.sqrt(8*np.log(2)))
        lo=np.log(np.min(e[np.isfinite(e)]))-9*sig
        hi=np.log(np.max(e[np.isfinite(e)]))+9*sig
        n=int(np.ceil((hi-lo)*R*os))+1
        if n>2_000_000: raise ValueError("Split detector segment")
        self.x=np.linspace(lo,hi,n)
        self.K=[]; self.inv=inv
        for row in unique:
            native=row[row>0]
            K=detector_response(native,R,os,model_grid=self.x)[1]
            self.K.append(sparse.vstack((K,sparse.csr_matrix((self.y.shape[1]-K.shape[0],n))),format="csr"))
        self.sk=stellar_knots(self.x,d["rv"],ss)
        self.tk=stellar_knots(self.x,np.zeros(1),ts)
        self.ns=len(self.sk)-4; self.nt=len(self.tk)-4
        self.T=sparse.csr_matrix(BSpline.design_matrix(self.x,self.tk,3))
        self.B=[sparse.csr_matrix(BSpline.design_matrix(self.x-np.log1p(v/C),self.sk,3)) for v in d["rv"]]
    def detector(self,i): return self.K[self.inv[i]]
    def blocks(self,z): return z[:self.ns],z[self.ns:]
    def predict(self,i,z,q):
        u,t=self.blocks(z)
        S=self.B[i]@np.exp(u); tau=self.T@t
        return self.detector(i)@(S*np.exp(q[0]-self.am[i]*np.exp(q[1])*tau))
    def row(self,i,z,q,variable,mask=None,design=True):
        u,t=self.blocks(z); c=np.exp(u)
        S=self.B[i]@c; tau=self.T@t
        g=self.g[i] if mask is None else self.g[i]&mask
        K=self.detector(i)[g]; w=self.w[i,g]; y=self.y[i,g]
        def terms(v):
            col=self.am[i]*np.exp(v[1] if variable else 0.)
            f=np.exp(v[0]-col*tau)
            p=K@(S*f)
            return col,f,p
        def residual(v):
            r=(terms(v)[2]-y)*w
            return np.r_[r,v[1]/self.column_prior_sigma] if variable else r
        def jac(v):
            col,f,p=terms(v)
            a=p*w
            if not variable: return a[:,None]
            return np.vstack((np.column_stack((a,-col*(K@(S*f*tau))*w)),
                              [0.,1/self.column_prior_sigma]))
        v=q.copy() if variable else q[:1].copy()
        lo=np.array([-10.,-3.])[:len(v)]; hi=-lo
        ans=least_squares(residual,v,jac=jac,bounds=(lo,hi),x_scale=1.,
            ftol=1e-11,xtol=1e-11,gtol=1e-9,max_nfev=100)
        if not ans.success: raise RuntimeError("Exposure nuisance solve failed: "+str(i))
        v=ans.x; q=np.r_[v,0.] if not variable else v
        r=ans.fun
        if not design: return q,r,None,None
        col,f,p=terms(v)
        As=(K@self.B[i].multiply(f[:,None]).tocsr()).multiply(c[None,:])
        At=K@self.T.multiply((-col*S*f)[:,None]).tocsr()
        A=sparse.hstack((As,At),format="csr").multiply(w[:,None]).tocsr()
        if variable:
            A=sparse.vstack((A,sparse.csr_matrix((1,A.shape[1]))),format="csr")
        V=jac(v)[:,(v>lo+1e-7)&(v<hi-1e-7)]
        if V.shape[1]:
            U,s,_=np.linalg.svd(V,full_matrices=False)
            Q=U[:,s>max(1e-12,s[0]*1e-10)]
        else: Q=np.empty((len(r),0))
        return q,r,A,Q

def second(n):
    return sparse.diags([np.ones(n-2),-2*np.ones(n-2),np.ones(n-2)],[0,1,2],shape=(n-2,n),format="csr")

def precision(M,ids,ls,lt):
    N=int(M.g[ids].sum())
    # Fixed flat-reference coverage, no fitted spectra or line-list masks.
    ds=np.zeros(M.ns); dt=np.zeros(M.nt)
    for i in ids:
        K=M.detector(i)[M.g[i]]; w=M.w[i,M.g[i],None]
        ds+=np.asarray((K@M.B[i]).multiply(w).power(2).sum(axis=0)).ravel()
        dt+=np.asarray((K@M.T).multiply(w*M.am[i]).power(2).sum(axis=0)).ravel()
    def block(n,lam,d):
        if not np.any(d>0): raise ValueError("No spectral support")
        ref=np.median(d[d>0])
        weak=np.clip(1-d/max(.01*ref,1e-30),0,1)
        return sparse.vstack((np.sqrt(N*lam/(n-2))*second(n),
            sparse.diags(np.sqrt(.1*ref*weak+N*1e-8/n))),format="csr")
    L=sparse.block_diag((block(M.ns,ls,ds),block(M.nt,lt,dt)),format="csr")
    # Stellar scale convention, plus explicit weak optical-depth ridge above.
    # Grey optical depth is degenerate with scalar throughput; ridge selects
    # a convention, not a measured absolute terrestrial continuum.
    gauge=sparse.csr_matrix(np.r_[np.full(M.ns,np.sqrt(N)/M.ns),np.zeros(M.nt)][None,:])
    return sparse.vstack((L,gauge),format="csr"),ds,dt

def profile(M,ids,z,q,variable,L,design=True):
    q=q.copy(); cost=float(np.sum((L@z)**2)); As=[]; Qs=[]; rs=[]
    for i in ids:
        q[i],r,A,Q=M.row(i,z,q[i],variable,design=design)
        cost+=float(r@r)
        if design: As.append(A); Qs.append(sparse.csr_matrix(Q)); rs.append(r)
    if not design: return cost,q,None,None,None
    return cost,q,sparse.vstack(As,format="csr"),sparse.block_diag(Qs,format="csr"),np.concatenate(rs)

def optimize(M,ids,z,q,variable,L,iterations):
    # Positive tau spline coefficients; use bounded least-squares rather than
    # rejecting every step that crosses an active tau=0 boundary.
    lo=np.r_[np.full(M.ns,np.log(1e-4)),np.zeros(M.nt)]
    hi=np.r_[np.full(M.ns,np.log(20.)),np.full(M.nt,20.)]
    history=[]; status="iteration_limit"; damping=1e-3
    for j in range(iterations+1):
        cost,q,A,Q,r=profile(M,ids,z,q,variable,L)
        def proj(v): return v-Q@(Q.T@v)
        rr=np.r_[proj(r),L@z]
        grad=np.asarray(A.T@proj(r)+L.T@(L@z)).ravel()
        diag=np.asarray(A.power(2).sum(axis=0)+L.power(2).sum(axis=0)).ravel()
        scale=np.sqrt(np.maximum(diag,1e-8))
        # Projected KKT residual: outward gradient at active bounds is allowed.
        pg=grad.copy()
        pg[(z<=lo+1e-8)&(grad>0)]=0
        pg[(z>=hi-1e-8)&(grad<0)]=0
        def solve(damp,trust):
            m=A.shape[0]; l=L.shape[0]; n=len(z)
            def mv(v):
                s=v/scale
                return np.r_[proj(A@s),L@s,np.sqrt(damp)*v]
            def rm(v):
                return np.asarray(A.T@proj(v[:m])+L.T@v[m:m+l]).ravel()/scale+np.sqrt(damp)*v[m+l:]
            op=LinearOperator((m+l+n,n),matvec=mv,rmatvec=rm,dtype=float)
            lower=np.maximum(lo-z,-trust)*scale
            upper=np.minimum(hi-z,trust)*scale
            ans=lsq_linear(op,-np.r_[rr,np.zeros(n)],bounds=(lower,upper),method="trf",
                tol=1e-10,lsmr_tol=1e-10,max_iter=150,lsmr_maxiter=max(2000,3*n))
            step=ans.x/scale
            v=op@ans.x
            pred=float(-2*(np.r_[rr,np.zeros(n)]@v)-v@v)
            return step,pred,ans
        rec=dict(iteration=j,objective=cost,projected_gradient_inf=float(np.max(abs(pg/scale))),
            tau_max=float(z[M.ns:].max()),stellar_min=float(np.exp(z[:M.ns]).min()),
            stellar_max=float(np.exp(z[:M.ns]).max()))
        # Undamped bounded quadratic certificate at small projected gradient.
        if rec["projected_gradient_inf"]<np.sqrt(.005):
            step,pred,ans=solve(0.,np.inf)
            rec.update(undamped_decrease=pred,certificate_solver_status=int(ans.status))
            if ans.success and -1e-9<=pred<.005:
                status="stationarity_verified"; history.append(rec); break
        history.append(rec); print(json.dumps(rec),flush=True)
        if j==iterations: break
        accepted=False
        for _ in range(12):
            step,pred,ans=solve(damping,1.)
            if not ans.success or pred<=0:
                damping*=10; continue
            trial=z+step
            # Floating-point boundary cleanup only, not a new mask or bound.
            trial=np.minimum(np.maximum(trial,lo),hi)
            new,qn,*_=profile(M,ids,trial,q,variable,L,False)
            actual=cost-new
            if actual>0 and actual/pred>.1:
                z,q=trial,qn; accepted=True
                rec.update(actual_decrease=actual,predicted_decrease=pred,damping=damping)
                damping=max(1e-10,damping/5 if actual/pred>.75 else damping)
                break
            damping*=10
        if not accepted: status="no_descent_step"; break
    return z,q,history,status

def validate(M,z,q,ids,score,variable):
    rows=[]; residual=[]; fitted=[]
    for i in ids:
        qi,*_=M.row(i,z,q[i],variable,mask=~score[i],design=False)
        g=M.g[i]&score[i]
        r=np.where(g,(M.y[i]-M.predict(i,z,qi))*M.w[i],np.nan)
        rows.append(dict(night=int(M.d["seed"][i]),exposure=int(M.d["exposure"][i]),chi2=float(np.nansum(r*r)),valid=int(g.sum())))
        residual.append(r); fitted.append(qi)
    nights=[]
    for n in np.unique(M.d["seed"][ids]):
        rr=[v for v in rows if v["night"]==n]
        nights.append(dict(night=int(n),chi2_per_valid=sum(v["chi2"] for v in rr)/sum(v["valid"] for v in rr)))
    return dict(chi2_per_valid=sum(v["chi2"] for v in rows)/sum(v["valid"] for v in rows),
        balanced=float(np.mean([v["chi2_per_valid"] for v in nights])),nights=nights),np.stack(residual),np.asarray(fitted)

def plots(M,z,q,ids,Z,out,status):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    u,t=M.blocks(z)
    x=np.linspace(M.sk[3],M.sk[-4],3*M.ns)
    fig,ax=plt.subplots(4,1,figsize=(13,10),layout="constrained")
    fig.suptitle("Library-free OOT | "+status)
    ax[0].plot(np.exp(x),BSpline(M.sk,np.exp(u),3)(x))
    ax[0].set(xlabel="Stellar rest vacuum nm",ylabel="Relative stellar flux")
    ax[1].plot(np.exp(M.x),np.exp(-(M.T@t)))
    ax[1].set(xlabel="Observer vacuum nm",ylabel="Reference transmission")
    for n in np.unique(M.d["seed"][ids]):
        ii=ids[M.d["seed"][ids]==n]
        ax[2].plot(M.d["exposure"][ii],np.exp(q[ii,0]),".",label=f"Night {n}")
        ax[3].plot(M.d["exposure"][ii],np.exp(q[ii,1]),".",label=f"Night {n}")
    ax[2].set(ylabel="Throughput"); ax[3].set(ylabel="Column scale",xlabel="Exposure index")
    ax[2].legend(); ax[3].legend(); fig.savefig(out/"components.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(figsize=(13,5),layout="constrained")
    im=ax.imshow(Z,aspect="auto",interpolation="nearest",vmin=-5,vmax=5,cmap="RdBu_r")
    ax.set(xlabel="Native pixel",ylabel="Validation exposure (night order)")
    fig.colorbar(im,ax=ax,label="Held-out standardized residual")
    fig.savefig(out/"validation_residuals.png",dpi=150); plt.close(fig)

def synthetic():
    # Entirely invented absorption features. No library or external inputs.
    rng=np.random.default_rng(42)
    edges=np.linspace(2300.,2300.3,101)
    rv=np.repeat([-12.,0.,14.],4); n=len(rv)
    d=dict(y=np.ones((n,100)),sigma=np.full((n,100),.003),valid=np.ones((n,100),bool),
        rv=rv,am=np.tile([1.1,1.4,1.8,2.1],3),seed=np.repeat(np.arange(3),4),exposure=np.tile(np.arange(4),3))
    M=Model(edges,d,100000.,12,2.,2.,1.)
    xs=np.array([M.sk[k+1:k+4].mean() for k in range(M.ns)])
    xt=np.array([M.tk[k+1:k+4].mean() for k in range(M.nt)])
    u=-.35*np.exp(-.5*((xs-np.log(2300.15))/(3/C))**2); u-=u.mean()
    t=.7*np.exp(-.5*((xt-np.log(2300.10))/(2/C))**2)+.4*np.exp(-.5*((xt-np.log(2300.23))/(2/C))**2)
    truth=np.r_[u,t]; q=np.column_stack((rng.uniform(-.3,.3,n),np.zeros(n)))
    M.y=np.stack([M.predict(i,truth,q[i]) for i in range(n)])
    qi,r,A,Q=M.row(0,truth,np.zeros(2),False)
    np.testing.assert_allclose(qi,q[0],atol=1e-7)
    assert np.linalg.norm(r)<1e-6
    v=rng.normal(size=len(truth)); h=1e-6
    finite=(M.predict(0,truth+h*v,qi)-M.predict(0,truth-h*v,qi))/(2*h)*M.w[0]
    np.testing.assert_allclose(A@v,finite,rtol=1e-5,atol=1e-5)
    L,_,_=precision(M,np.arange(n),.1,.1)
    z0=np.r_[np.zeros(M.ns),np.full(M.nt,.05)]
    initial_cost=profile(M,np.arange(n),z0,np.zeros_like(q),False,L,False)[0]
    z,qfit,hist,status=optimize(M,np.arange(n),z0,np.zeros_like(q),False,L,40)
    final_cost=profile(M,np.arange(n),z,qfit,False,L,False)[0]
    assert final_cost<.05*initial_cost
    print(json.dumps(dict(synthetic="PASS_objective_reduction_and_Jacobian",status=status,initial=initial_cost,final=final_cost,
        caveat="This is a numerical smoke test, not proof of unique spectral recovery.")),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--self-test",action="store_true")
    p.add_argument("--source",type=Path); p.add_argument("--output",type=Path)
    p.add_argument("--segment",type=int,default=16)
    p.add_argument("--iterations",type=int,default=80)
    p.add_argument("--resume",action="store_true")
    a=p.parse_args()
    if a.self_test: synthetic(); return
    if not a.source or not a.output or a.iterations<1: p.error("Require source, output and positive iterations")
    from .observational_extract import load,sha
    source=a.source.resolve(); out=a.output.resolve()
    if out==source or source in out.parents: raise ValueError("Separate output required")
    manifest=source/"extraction_manifest.json"
    plan=json.loads(manifest.read_text()); cfg=plan["config"]
    roots=[Path(v) for v in plan["observations"]]
    # Intentionally do not open or hash the master, or read any previous
    # stellar/telluric fit. Source manifest supplies only data geometry.
    for r in roots:
        for name in ["observing_conditions.ecsv" if (r/"observing_conditions.ecsv").exists() else "obs_times"]+[f"{s}_{a.segment}.fits" for s in ("order","sigma","wave")]:
            f=r/name
            if sha(f)!=plan["input_sha256"][str(f)]: raise ValueError(f"Input changed: {f}")
    edges,d=load(roots,cfg,a.segment)
    oot=np.flatnonzero(d["weight"]==0)
    if edges.ndim==2: edges=edges[oot]
    d={k:v[oot] for k,v in d.items()}
    train,val,test,score=partitions(d["seed"],d["exposure"],d["weight"],d["y"].shape[1])
    norm=float(np.median(d["y"][train][d["valid"][train]]))
    if not np.isfinite(norm) or norm<=0: raise ValueError("Invalid training normalization")
    out.mkdir(parents=True,exist_ok=a.resume)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    settings=dict(source=str(source),manifest_sha256=sha(manifest),segment=a.segment,iterations=a.iterations,
        train=train.tolist(),validation=val.tolist(),reserved_test=test.tolist(),normalization=norm,
        version=2,column_log_prior_sigma=1.0,limitations="Single shared empirical optical depth. Grey opacity and column normalization are convention/prior dependent (unit Gaussian log-column prior for variable model). Fixed Gaussian LSF and scalar throughput. Reused validation partition; no calibrated covariance or planetary inference. No library read.")
    if (out/"settings.json").exists():
        if json.loads((out/"settings.json").read_text())!=settings: raise ValueError("Resume settings changed")
    else: write(out/"settings.json",settings)
    records=[]
    # Coarse-first independent initialization per basis. Strong to weak
    # telluric smoothing; variable-column candidates are separate models.
    for ss,ts in ((2.,2.),(1.5,1.5),(1.,1.5)):
        M=Model(edges,d,cfg["resolution"],cfg["oversampling"],ss,ts,norm)
        for variable in (False,True):
            z=np.r_[np.zeros(M.ns),np.full(M.nt,.05)]
            q=np.zeros((len(d["seed"]),2))
            for lt in (10.,1.,.1):
                spec=dict(stellar_spacing=ss,telluric_spacing=ts,stellar_penalty=10.,telluric_penalty=lt,variable_column=variable)
                dest=out/f"s{ss:g}_t{ts:g}_v{int(variable)}_l{lt:g}"; dest.mkdir(exist_ok=True)
                result=dest/"result.json"; state=dest/"fit.npz"
                if a.resume and result.exists():
                    rec=json.loads(result.read_text())
                    if rec["spec"]!=spec: raise ValueError("Candidate settings changed")
                    if rec["status"]=="stationarity_verified":
                        if sha(state)!=rec["fit_sha256"]: raise ValueError("Fit changed")
                        with np.load(state,allow_pickle=False) as f: z,q=f["z"],f["q"]
                    records.append(rec); continue
                rec=dict(spec=spec,name=dest.name,status="failed")
                try:
                    L,ds,dt=precision(M,train,10.,lt)
                    zz,qq,h,status=optimize(M,train,z.copy(),q.copy(),variable,L,a.iterations)
                    write(dest/"history.json",h)
                    v,Z,qv=validate(M,zz,qq,val,score,variable)
                    np.savez_compressed(state,z=zz,q=qq,stellar_knots=M.sk,telluric_knots=M.tk,
                        raw_stellar_support=ds,raw_telluric_support=dt,validation_residual=Z,validation_q=qv)
                    plots(M,zz,qq,train,Z,dest,status)
                    rec.update(status=status,validation=v,fit_sha256=sha(state),terminal=h[-1],
                        training_column_bound_count=int(np.sum(np.abs(qq[train,1])>=3-1e-7)),
                        training_throughput_bound_count=int(np.sum(np.abs(qq[train,0])>=10-1e-7)))
                    if status=="stationarity_verified" and (rec["training_column_bound_count"] or rec["training_throughput_bound_count"]):
                        status="nuisance_boundary"; rec["status"]=status
                    if status=="stationarity_verified": z,q=zz,qq
                except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc: rec["error"]=str(exc)
                write(result,rec); records.append(rec); write(out/"progress.json",records)
                print(json.dumps(rec),flush=True)
        del M; gc.collect()
    good=[r for r in records if r["status"]=="stationarity_verified"]
    selected=min(good,key=lambda r:r["validation"]["balanced"]) if good else None
    write(out/"summary.json",dict(selected=selected,candidates=records,limitations=settings["limitations"]))
    if good:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig,ax=plt.subplots(figsize=(12,max(4,.4*len(good))),layout="constrained")
        ax.barh([r["name"] for r in good],[r["validation"]["balanced"] for r in good])
        ax.invert_yaxis(); ax.set_xlabel("Mean night-specific held-out chi-square per pixel")
        fig.savefig(out/"model_comparison.png",dpi=150); plt.close(fig)
    lock.close()

if __name__=="__main__": main()
