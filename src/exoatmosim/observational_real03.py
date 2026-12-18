"""REAL03 guarded OOT experiments. No planet, no observed-pixel interpolation.

Alternating shared wavelength updates are conditional block steps, not a
joint stationarity certificate. All model selection is exploratory.
"""
import argparse,json,os,sys,subprocess,time,fcntl,traceback
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline
from scipy.optimize import lsq_linear,least_squares
from scipy.ndimage import gaussian_filter1d
from .observational_overnight import guarded_loader,atomic,read
from .observational_extract import sha
from .observational_joint_calibration import Model,regularization,optimize,validation,atlas,detector_response,dense_box,kkt,pixel_average,edge_derivative
from .observational_resolution import smooth_basis
from .observational_calibration_screen import SQ
from .observing.native_predictive import partitions
from .observing.native_pixel_forward import C

class Real03(Model):
    def __init__(self,*args,width,**kwargs):
        super().__init__(*args,**kwargs)
        self.separable_opacity=True
        self.high=np.zeros((len(np.unique(self.d["seed"])),2))
        self.mix=smooth_basis(type("Basis",(),{"n":self.ns,"knots":self.sk})(),width)
        self.B=[(b@self.mix).tocsr() for b in self.B]
    def centered_edges(self,i,cal):
        e=self.edges[i]; x=np.log(e[np.isfinite(e)])-self.mid
        u=x/self.half
        h=self.high[int(self.d["seed"][i])]
        return x+(cal[0]+cal[1]*u+h[0]*(3*u*u-1)/2+h[1]*(5*u*u*u-3*u)/2)/C
    def native(self,i,cal):
        x=self.centered_edges(i,cal)
        if np.any(np.diff(x)<=0): raise ValueError("Nonmonotonic wavelength solution")
        return np.exp(x+self.mid)

    def row(self,i,z,q,variable=True,mask=None,design=True):
        n=int(np.isfinite(self.edges[i]).sum()-1)
        good=self.g[i,:n].copy()
        if mask is not None: good &= mask[:n]
        if good.sum()<10: raise ValueError("Insufficient calibration pixels")
        w=self.w[i,:n][good]; y=self.y[i,:n][good]
        S=self.B[i]@np.exp(z[:self.ns])
        mults=None
        if self.mode=="hybrid": mults=(np.exp(self.T@z[self.ns:self.ns+self.nt0]),np.exp(self.T@z[self.ns+self.nt0:]))
        free=np.arange(len(q)) if self.mode!="empirical" else np.delete(np.arange(len(q)),1)
        if getattr(self,"fixed_resolution",False): free=free[free!=len(q)-1]
        lo=self.ql[free]; hi=self.qh[free]
        fixed=q.copy()
        if getattr(self,"fixed_resolution",False): fixed[-1]=0.
        if self.mode=="empirical": fixed[1]=0.
        def unpack(v):
            a=fixed.copy(); a[free]=v; return a
        def residual(v):
            a=unpack(v); r=(self.prediction(i,z,a,S,mults)[good]-y)*w
            if self.mode=="empirical": r=np.r_[r,a[0]] # proper unit-sigma log-column prior
            return r
        def jac(v):
            a=unpack(v)
            _,dr,we,_,f=self.terms(i,z,a,S,mults); p=S*f
            le=self.centered_edges(i,a[self.nq:]); R=self.R0*np.exp(a[-1])
            cols=[]
            # Exact linear response to throughput and empirical column.
            # Physical PCHIP column derivatives use a fourth-order stencil
            # in intrinsic flux, before integration (no pixel subtraction).
            for j in free:
                if j<2:
                    if self.mode=="empirical": dp=-p*dr
                    elif getattr(self,"separable_opacity",False): dp=-p*(dr if j==0 else we)
                    else:
                        h=1e-3
                        def flux(offset):
                            b=a.copy(); b[j]+=offset
                            return S*self.terms(i,z,b,S,mults)[-1]
                        dp=(flux(-2*h)-8*flux(-h)+8*flux(h)-flux(2*h))/(12*h)
                    col=self.stable_integrate(dp,le,R)
                elif j<self.nq:
                    col=self.stable_integrate(p*self.poly[j-2],le,R)
                elif j<self.nq+2:
                    spl=self.flux_spline(p,R)
                    pred=pixel_average(spl,le)
                    nominal=np.log(self.edges[i][np.isfinite(self.edges[i])])-self.mid
                    velocity=np.ones_like(le) if j==self.nq else nominal/self.half
                    col=edge_derivative(spl,le,velocity/C,pred)
                else:
                    col=pixel_average(self.flux_spline(p,R,derivative=True),le)
                col=col[good]*w
                if self.mode=="empirical": col=np.r_[col,float(j==0)]
                cols.append(col)
            return np.column_stack(cols)
        ans=least_squares(residual,np.clip(fixed[free],lo,hi),jac=jac,bounds=(lo,hi),x_scale="jac",
            ftol=1e-12,xtol=1e-12,gtol=1e-9,max_nfev=150)
        v=ans.x.copy()
        # Polish the small bounded nuisance problem in scaled coordinates.
        # Acceptance uses the actual nonlinear objective, not the quadratic.
        for polish in range(25):
            r=residual(v); V=jac(v)
            scale=np.maximum(np.linalg.norm(V,axis=0),1e-12)
            W=V/scale; grad=W.T@r
            lower=(lo-v)*scale; upper=(hi-v)*scale
            err=kkt(v,grad,lo,hi)
            if err<=1e-4: break
            step,_,_=dense_box(W.T@W,grad,lower,upper)
            accepted=False
            for alpha in 2.**-np.arange(20):
                trial=np.clip(v+alpha*step/scale,lo,hi)
                rt=residual(trial)
                # Difference of squares avoids loss of tiny objective decreases.
                if (rt-r)@(rt+r)<0:
                    v=trial; accepted=True; break
            if not accepted: break
        q=unpack(v); r=residual(v); V=jac(v)
        scale=np.maximum(np.linalg.norm(V,axis=0),1e-12)
        err=kkt(v,(V.T@r)/scale,lo,hi)
        if not np.isfinite(err) or err>1e-4:
            raise RuntimeError(f"Exposure {i} nuisance fit uncertified after polish: {err:g}; {ans.message}; gradient={(V.T@r/scale).tolist()}; parameters={q.tolist()}")
        if not design: return q,r,None,None
        S,dr,we,a,f=self.terms(i,z,q,S,mults); p=S*f
        e=self.native(i,q[self.nq:]); R=self.R0*np.exp(q[-1])
        K=detector_response(e,R,self.os,model_grid=self.x)[1][good]
        # Verify actual current prediction and a joint directional derivative.
        delta=K@p-self.stable_integrate(p,self.centered_edges(i,q[self.nq:]),R)[good]
        if not np.isfinite(delta).all() or np.max(abs(delta))>5e-6 or np.sqrt(np.mean(delta**2))>1e-6: raise RuntimeError(f"Exposure {i} sparse/fast prediction mismatch")
        As=(K@self.B[i].multiply(f[:,None]).tocsr()).multiply(np.exp(z[:self.ns])[None,:])
        blocks=[As]
        if self.mode=="hybrid":
            blocks.extend([K@self.T.multiply((-p*t)[:,None]).tocsr() for t in (dr,we)])
        elif self.mode=="empirical":
            blocks.append(K@self.T.multiply((-p*self.am[i]*np.exp(q[0]))[:,None]).tocsr())
        A=sparse.hstack(blocks,format="csr").multiply(w[:,None]).tocsr()
        if self.mode=="empirical": A=sparse.vstack((A,sparse.csr_matrix((1,A.shape[1]))),format="csr")
        if i==self.check_id:
            probe=np.random.default_rng(42).normal(size=len(z)); probe/=max(np.max(abs(probe)),1.)
            h=1e-5
            fd=(self.prediction(i,z+h*probe,q)[good]-self.prediction(i,z-h*probe,q)[good])*w/(2*h)
            if self.mode=="empirical": fd=np.r_[fd,0.]
            exact=A@probe
            mismatch=np.linalg.norm(fd-exact)/max(np.linalg.norm(fd),1e-30)
            if not np.isfinite(mismatch) or mismatch>1e-5: raise RuntimeError(f"Shared derivative mismatch {mismatch:g}")
        V=V[:,(v>lo+1e-7)&(v<hi-1e-7)]
        if V.shape[1]:
            U,s,_=np.linalg.svd(V,full_matrices=False); Q=U[:,s>max(1e-12,s[0]*1e-10)]
        else: Q=np.empty((len(r),0))
        return q,r,A,Q

def high_update(M,z,q,train,degree):
    """Fit shared coefficients on training pixels only, holding local state fixed."""
    rows=[]
    for n in range(len(M.high)):
        ids=train[M.d["seed"][train]==n]
        # Cache the convolved intrinsic product per exposure. Shared edge
        # updates then change only pixel integration, not the intrinsic flux.
        from .observing.native_stable_integral import pixel_average
        cache=[]
        for i in ids:
            S,dr,we,a,f=M.terms(i,z,q[i])
            spl=M.flux_spline(S*f,M.R0*np.exp(q[i,-1]))
            nn=int(np.isfinite(M.edges[i]).sum()-1)
            g=M.g[i,:nn]
            cache.append((i,spl,g,M.y[i,:nn][g],M.w[i,:nn][g]))
        old=M.high[n].copy()
        def residual(v):
            M.high[n]=np.pad(v,(0,2-degree))
            return np.concatenate([(pixel_average(spl,M.centered_edges(i,q[i,M.nq:]))[g]-y)*w for i,spl,g,y,w in cache])
        x0=old[:degree]; r0=residual(x0)
        ans=least_squares(residual,x0,bounds=(-.8,.8),jac="3-point",diff_step=1e-3,
                          max_nfev=40,ftol=1e-9,xtol=1e-9,gtol=1e-8)
        r=residual(ans.x)
        accepted=bool(ans.success and r@r<=r0@r0+1e-7)
        M.high[n]=np.pad(ans.x,(0,2-degree)) if accepted else old
        rows.append(dict(night=n,old=old.tolist(),new=M.high[n].tolist(),accepted=accepted,
                         objective_before=float(r0@r0),objective_after=float(r@r),
                         optimality=float(ans.optimality),at_bound=bool(np.any(abs(ans.x)>.7999))))
    return rows

def worker(source,overnight,out,mode,width,sigma,degree,iterations,cycles):
    guarded,plan=guarded_loader(source)
    base=overnight/"01_stellar_throughput"
    rec=read(base/"summary.json")["selected"]
    state=base/rec["name"]/"fit.npz"
    if not rec["eligible"] or sha(state)!=rec["fit_sha256"]: raise ValueError("Uncertified REAL02 source")
    settings=read(base/"settings.json")
    with np.load(state,allow_pickle=False) as f: knots,c,q0=f["knots"],f["c"],f["q"]
    with np.load(source/"selection_16"/"selected_training.npz",allow_pickle=False) as f: norm=float(f["normalization"])
    edges,d=guarded([Path(p) for p in plan["observations"]],plan["config"],16)
    train,val,test,score=partitions(d["seed"],d["exposure"],d["weight"],d["y"].shape[1])
    for key,v in (("train",train),("validation",val),("reserved_test",test)):
        np.testing.assert_array_equal(settings[key],v)
    spec=rec["spec"]
    M=Real03(edges,d,knots,c,norm,spec,Path(plan["master"]),80,mode,spec["spacing"],3.,width=width)
    out.mkdir(parents=True,exist_ok=True)
    meta=dict(mode=mode,width=width,sigma=sigma,degree=degree,iterations=iterations,cycles=cycles,
              source_sha256=sha(state),guard_sha256=sha(source/"oot_selection_policy.json"),
              train=train.tolist(),validation=val.tolist(),reserved_test=test.tolist())
    if (out/"settings.json").exists() and read(out/"settings.json")!=meta: raise ValueError("Changed candidate settings")
    atomic(out/"settings.json",meta)
    x=np.linspace(M.sk[3],M.sk[-4],8*M.ns)
    B=BSpline.design_matrix(x,M.sk,3)@M.mix
    y=BSpline(knots,c,3)(np.clip(x,knots[3],knots[-4]))
    ans=lsq_linear(B,y,bounds=(1e-4,20.),tol=1e-11,lsmr_tol=1e-11,max_iter=200)
    if not ans.success:
        if width!=3: raise RuntimeError("Stellar initialization failed")
        # Do not invert the smoothing operator to reproduce unsupported wiggles.
        # A bounded projection into the unmixed basis gives a smooth initial model.
        ans=lsq_linear(BSpline.design_matrix(x,M.sk,3),y,bounds=(1e-4,20.),tol=1e-10,lsmr_tol=1e-10,max_iter=400)
        if not ans.success: raise RuntimeError("Fallback stellar initialization failed")
        print("Using bounded unmixed initialization for width 3",flush=True)
    z=np.r_[np.log(ans.x),np.zeros(M.nt)]
    q=np.zeros((len(d["seed"]),M.nq+3)); q[train,:M.nq]=q0[train]
    if degree:
        folder=overnight/"03_nonlinear"/f"degree_{degree+1}"/"night_coefficients.json"
        if folder.exists():
            h=read(folder)
            if set(h)==set(map(str,range(len(M.high)))):
                M.high=np.array([h[str(n)] for n in range(len(M.high))],float)
    L,relative=regularization(M,train,spec["lam"],spec["anchor"],sigma,10.)
    rounds=cycles if degree else 1
    history=[]
    for j in range(rounds):
        dest=out/f"block_{j:02d}"; dest.mkdir(exist_ok=True)
        finished=dest/"finished.json"; fit=dest/"fit.npz"
        if finished.exists():
            r=read(finished)
            if sha(fit)!=r["fit_sha256"]: raise ValueError("Changed checkpoint")
            with np.load(fit,allow_pickle=False) as f: z,q,M.high=f["z"],f["q"],f["high"]
            history.append(r); continue
        initial=dest/"high_initial.json"
        if initial.exists(): M.high=np.asarray(read(initial))
        else: atomic(initial,M.high.tolist())
        z,q,h,status=optimize(M,train,z,q,L,dest,iterations,True)
        updates=[]
        # The final fit is always performed with the final shared calibration.
        if degree and j<rounds-1: updates=high_update(M,z,q,train,degree)
        np.savez_compressed(fit,z=z,q=q,high=M.high)
        r=dict(block=j,status=status,terminal=h[-1],updates=updates,fit_sha256=sha(fit))
        atomic(finished,r); history.append(r); atomic(out/"progress.json",history)
    v,rows,spectra=validation(M,z,q,val,score,train)
    atomic(out/"validation_exposures.json",rows)
    physical=M.mix@np.exp(z[:M.ns])
    s=BSpline(M.sk,physical,3)(x)
    broad=gaussian_filter1d(s,1/(M.R0*SQ)/(x[1]-x[0]))
    inner=(x>x[0]+10/C)&(x<x[-1]-10/C)
    # Atlas expects physical coefficients and an unmodified spline basis.
    zp=z.copy(); zp[:M.ns]=np.log(physical)
    M.B=[sparse.csr_matrix(BSpline.design_matrix(M.x-np.log1p(rv/C),M.sk,3)) for rv in d["rv"]]
    atlas(M,zp,q,train,rows,spectra,relative,out,history[-1]["status"])
    np.savez_compressed(out/"fit.npz",z=z,q=q,high=M.high,stellar_knots=M.sk,telluric_knots=M.tk,
                        physical_coefficients=physical,relative_support=relative)
    bounds=int(np.sum((z<=M.zlo+1e-8)|(z>=M.zhi-1e-8)))
    result=dict(**{k:v for k,v in meta.items() if k!="validation"},validation_ids=meta["validation"],validation=v,status=history[-1]["status"],history=history,
                fine_rms=float(np.sqrt(np.mean((s[inner]-broad[inner])**2))),
                high=M.high.tolist(),shared_bound_count=bounds,
                training_local_bound_counts=np.sum((q[train]<=M.ql+1e-7)|(q[train]>=M.qh-1e-7),axis=0).tolist(),
                validation_atmosphere_bounds=sum(r["atmosphere_bounds"] for r in rows),
                validation_calibration_bounds=sum(r["calibration_bounds"] for r in rows),
                opacity_means=[] if mode=="physical" else [float(np.mean(z[M.ns:M.ns+M.nt0])),float(np.mean(z[M.ns+M.nt0:]))],
                fit_sha256=sha(out/"fit.npz"),
                limitations="Separable dry/wet opacity with soft mean-zero prior, not exact equality. Shared wavelength block updates conditional on local state; final certificate conditional on shared coefficients. Reused OOT validation; no planetary preservation test.")
    atomic(out/"summary.json",result)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("source","overnight","output"): p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--hours",type=float,default=12)
    p.add_argument("--iterations",type=int,default=60)
    p.add_argument("--cycles",type=int,default=3)
    p.add_argument("--candidate",nargs=4,metavar=("MODE","WIDTH","SIGMA","DEGREE"))
    a=p.parse_args()
    source,overnight,out=[v.resolve() for v in (a.source,a.overnight,a.output)]
    for v in (source,overnight):
        if out==v or out in v.parents or v in out.parents: p.error("Separate outputs required")
    if min(a.hours,a.iterations,a.cycles)<=0: p.error("Positive budget required")
    if a.candidate:
        mode,width,sigma,degree=a.candidate
        worker(source,overnight,out,mode,float(width),float(sigma),int(degree),a.iterations,a.cycles); return
    out.mkdir(parents=True,exist_ok=True)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    grid=[("hybrid_centered","hybrid",0,1,0),
          ("hybrid_cubic","hybrid",0,1,2),
          ("physical_nominal","physical",0,1,0),
          ("physical_cubic","physical",0,1,2),
          ("hybrid_width1","hybrid",1,1,2),
          ("hybrid_width2","hybrid",2,1,2),
          ("hybrid_width3","hybrid",3,1,2),
          ("hybrid_tight","hybrid",0,.3,2),
          ("hybrid_intermediate","hybrid",0,.6,2)]
    meta=dict(source=str(source),overnight=str(overnight),iterations=a.iterations,cycles=a.cycles,
              grid=[list(v) for v in grid],driver_sha256=sha(Path(__file__)))
    if (out/"settings.json").exists() and read(out/"settings.json")!=meta:
        previous=read(out/"settings.json")
        # Explicit migration for the original REAL03 driver: summary-only fix
        # for completed candidates; initialization fallback for failed width 3.
        expected=dict(meta,driver_sha256="a40776f84f954996e7161b41eaf48c6b9bc6b5ea4a62943807dc195b9e92b0bf")
        if previous!=expected: raise ValueError("Changed campaign settings")
        atomic(out/"settings_before_summary_fix.json",previous)
    atomic(out/"settings.json",meta)
    path=out/"campaign_status.json"; records=read(path) if path.exists() else {}
    deadline=time.monotonic()+3600*a.hours
    env=dict(os.environ)
    for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMBA_NUM_THREADS","MKL_NUM_THREADS"): env[k]="1"
    for name,mode,width,sigma,degree in grid:
        dest=out/name
        if records.get(name,{}).get("status")=="completed":
            if sha(dest/"summary.json")!=records[name]["summary_sha256"]: raise ValueError("Completed result changed")
            continue
        remaining=deadline-time.monotonic()
        if remaining<=0: break
        cmd=[sys.executable,"-u","-m",__spec__.name,"--source",str(source),"--overnight",str(overnight),
             "--output",str(dest),"--iterations",str(a.iterations),"--cycles",str(a.cycles),
             "--candidate",mode,str(width),str(sigma),str(degree)]
        records[name]=dict(status="running"); atomic(path,records)
        print("Starting",name,flush=True)
        with (out/(name+".log")).open("a") as log:
            try:
                r=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,env=env,timeout=remaining)
                records[name]=dict(status="completed" if r.returncode==0 and (dest/"summary.json").exists() else "failed",returncode=r.returncode)
                if records[name]["status"]=="completed": records[name]["summary_sha256"]=sha(dest/"summary.json")
            except subprocess.TimeoutExpired: records[name]=dict(status="budget_exhausted")
        atomic(path,records)
        if records[name]["status"]=="budget_exhausted": break
    print(json.dumps(records,indent=2),flush=True)
    lock.close()

if __name__=="__main__": main()
