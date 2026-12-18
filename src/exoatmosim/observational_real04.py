"""REAL04: direct Excalibuhr OOT experiment, fixed detector-level blaze.

No prior VIPER spectral fit is used. Conditional block stationarity only.
"""
import argparse,json,os,sys,subprocess,time,fcntl
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline
from scipy.optimize import least_squares
from scipy.ndimage import gaussian_filter1d
from astropy.io import fits
from .observational_real03 import Real03
from .observational_joint_calibration import regularization,optimize,validation,atlas,detector_response,dense_box,kkt,pixel_average,edge_derivative
from .observational_extract import load,sha,metadata
from .observational_overnight import read,atomic
from .observing.native_predictive import partitions
from .observing.native_pixel_forward import C
from .observational_calibration_screen import SQ

class BlazeModel(Real03):
    def __init__(self,*args,blaze,**kwargs):
        super().__init__(*args,**kwargs)
        self.blaze=np.asarray(blaze)
        if self.blaze.shape!=self.y.shape or np.any(self.blaze<=0) or not np.isfinite(self.blaze).all():
            raise ValueError("Invalid blaze")
    def prediction(self,i,z,q,S=None,mults=None):
        p=super().prediction(i,z,q,S,mults)
        return p*self.blaze[i,:len(p)]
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
                col=col[good]*self.blaze[i,:n][good]*w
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
        K=detector_response(e,R,self.os,model_grid=self.x)[1][good].multiply(self.blaze[i,:n][good,None]).tocsr()
        # Verify actual current prediction and a joint directional derivative.
        delta=K@p-self.prediction(i,z,q,S,mults)[good]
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
            return np.concatenate([(pixel_average(spl,M.centered_edges(i,q[i,M.nq:]))[g]*M.blaze[i,:len(g)][g]-y)*w for i,spl,g,y,w in cache])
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


def inputs(source,roots):
    plan=read(source/"extraction_manifest.json")
    cfg=plan["config"]; master=Path(plan["master"])
    if sha(master)!=plan["master_sha256"]: raise ValueError("Changed telluric master")
    policy=read(source/"oot_selection_policy.json")
    report=read(source/"selection_16"/"selection.json")
    old=[Path(p) for p in plan["observations"]]
    if [r.name for r in roots]!=[r.name for r in old]: raise ValueError("Night order mismatch")
    provenance={}
    blaze=[]
    for r,ref in zip(roots,old):
        m=read(r/"manifest.json")
        if m["reduction"]!="excalibuhr" or m["blaze_state"]!="uncorrected" or Path(m["reference"])!=ref.resolve():
            raise ValueError("Unexpected input provenance")
        if sha(ref/"observing_conditions.ecsv")!=m["reference_metadata_sha256"]: raise ValueError("Reference metadata changed")
        for name,digest in m["output_sha256"].items():
            if sha(r/name)!=digest: raise ValueError(f"Changed input {r/name}")
        for path,digest in m["source_sha256"].items():
            if sha(Path(path))!=digest: raise ValueError(f"Changed raw input {path}")
        rr=m["orders"][16]
        if (rr["detector_index"],rr["array_order_index"])!=(2,2) or not 2259<rr["wavelength_min_nm"]<2263 or not 2273<rr["wavelength_max_nm"]<2277:
            raise ValueError("Segment 16 identity mismatch")
        b=np.asarray(fits.getdata(r/"blaze_16.fits"),float)
        blaze.append(b/np.median(b))
        provenance[str(r)]=sha(r/"manifest.json")
    edges,d=load(roots,cfg,16)
    keep=np.zeros(len(d["seed"]),bool)
    for n,p in enumerate(policy["nights"]):
        ids=np.flatnonzero(d["seed"]==n)
        selected=np.asarray(p["retained_exposures"],int)
        if len(ids)!=p["total"] or len(np.unique(selected))!=p["guarded_oot"] or np.any(selected<0) or np.any(selected>=len(ids)): raise ValueError("Guard identity mismatch")
        keep[ids[selected]]=True
    if not np.all(d["weight"][keep]==0): raise ValueError("Transit in guarded sample")
    if edges.ndim==2: edges=edges[keep]
    d={k:v[keep] for k,v in d.items()}
    train,val,test,score=partitions(d["seed"],d["exposure"],d["weight"],d["y"].shape[1])
    for key,v in (("train_ids",train),("validation_ids",val),("test_ids",test),("exposure_seed",d["seed"]),("source_exposure",d["exposure"])):
        np.testing.assert_array_equal(report[key],v)
    provenance.update(guard=sha(source/"oot_selection_policy.json"),partition=sha(source/"selection_16"/"selection.json"),configuration=sha(source/"extraction_manifest.json"))
    return edges,d,np.asarray(blaze)[d["seed"]],cfg,master,train,val,test,score,provenance

def worker(source,roots,out,explicit,degree,width,sigma,iterations,cycles):
    edges,d,b,cfg,master,train,val,test,score,prov=inputs(source,roots)
    if not explicit: b=np.ones_like(b)
    norm=float(np.median(d["y"][train][d["valid"][train]]))
    if not np.isfinite(norm) or norm<=0: raise ValueError("Invalid normalization")
    # Independent flat reference; Screen only needs a valid spline domain.
    lo=float(np.log(np.nanmin(edges)))-.01; hi=float(np.log(np.nanmax(edges)))+.01
    knots=np.r_[np.repeat(lo,4),np.repeat(hi,4)]; c=np.ones(4)
    spec=dict(R=float(cfg["resolution"]),degree=degree,shifts=[0.]*len(roots),tell_shift=0.,spacing=1.5,lam=100.,anchor=.1)
    M=BlazeModel(edges,d,knots,c,norm,spec,master,80,"hybrid",1.5,3.,width=width,blaze=b)
    out.mkdir(parents=True,exist_ok=True)
    meta=dict(explicit_blaze=bool(explicit),throughput_degree=degree,width=width,hybrid_sigma=sigma,
              iterations=iterations,cycles=cycles,normalization=norm,provenance=prov,
              train=train.tolist(),validation_ids=val.tolist(),reserved_test=test.tolist(),spec=spec)
    if (out/"settings.json").exists() and read(out/"settings.json")!=meta: raise ValueError("Changed settings")
    atomic(out/"settings.json",meta)
    z=np.zeros(M.ns+M.nt); q=np.zeros((len(d["seed"]),M.nq+3))
    for i in train:
        g=M.g[i]; q[i,2]=np.log(max(float(np.median(M.y[i,g]/b[i,g])),1e-4))
    L,relative=regularization(M,train,spec["lam"],spec["anchor"],sigma,10.)
    history=[]
    for j in range(cycles):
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
        updates=high_update(M,z,q,train,2) if j<cycles-1 else []
        tmp=fit.with_suffix(".tmp")
        with tmp.open("wb") as f: np.savez_compressed(f,z=z,q=q,high=M.high)
        tmp.replace(fit)
        r=dict(block=j,status=status,terminal=h[-1],updates=updates,fit_sha256=sha(fit))
        atomic(finished,r); history.append(r); atomic(out/"progress.json",history)
    v,rows,spectra=validation(M,z,q,val,score,train)
    atomic(out/"validation_exposures.json",rows)
    physical=M.mix@np.exp(z[:M.ns])
    x=np.linspace(M.sk[3],M.sk[-4],8*M.ns); s=BSpline(M.sk,physical,3)(x)
    broad=gaussian_filter1d(s,1/(M.R0*SQ)/(x[1]-x[0]))
    inner=(x>x[0]+10/C)&(x<x[-1]-10/C)
    zp=z.copy(); zp[:M.ns]=np.log(physical)
    M.B=[sparse.csr_matrix(BSpline.design_matrix(M.x-np.log1p(rv/C),M.sk,3)) for rv in d["rv"]]
    atlas(M,zp,q,train,rows,spectra,relative,out,history[-1]["status"])
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(12,4),layout="constrained")
    for n in np.unique(d["seed"]):
        i=int(train[d["seed"][train]==n][0]); ax.plot(b[i],label=f"Night {n}")
    ax.set(xlabel="Native detector pixel",ylabel="Applied normalized blaze"); ax.legend()
    fig.savefig(out/"applied_blaze.png",dpi=150); plt.close(fig)
    np.savez_compressed(out/"fit.npz",z=z,q=q,high=M.high,stellar_knots=M.sk,telluric_knots=M.tk,
                        physical_coefficients=physical,relative_support=relative,blaze=b)
    result=dict(**meta,validation=v,status=history[-1]["status"],history=history,
                fine_rms=float(np.sqrt(np.mean((s[inner]-broad[inner])**2))),high=M.high.tolist(),
                shared_bound_count=int(np.sum((z<=M.zlo+1e-8)|(z>=M.zhi-1e-8))),
                training_local_bound_counts=np.sum((q[train]<=M.ql+1e-7)|(q[train]>=M.qh-1e-7),axis=0).tolist(),
                validation_atmosphere_bounds=sum(r["atmosphere_bounds"] for r in rows),
                validation_calibration_bounds=sum(r["calibration_bounds"] for r in rows),
                fit_sha256=sha(out/"fit.npz"),limitations="Fixed detector-level blaze, no calibration uncertainty propagation. Conditional stationarity; reused OOT validation. No planet.")
    atomic(out/"summary.json",result)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--observations",type=Path,nargs=3,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--hours",type=float,default=12)
    p.add_argument("--iterations",type=int,default=60)
    p.add_argument("--cycles",type=int,default=3)
    p.add_argument("--candidate",nargs=4)
    p.add_argument("--preflight",action="store_true")
    a=p.parse_args()
    source=a.source.resolve(); roots=[r.resolve() for r in a.observations]; out=a.output.resolve()
    for r in [source,*roots]:
        if out==r or out in r.parents or r in out.parents: p.error("Separate outputs required")
    if min(a.hours,a.iterations,a.cycles)<=0: p.error("Positive budget required")
    if a.preflight:
        e,d,b,c,m,tr,va,te,sc,pr=inputs(source,roots)
        print("Verified guarded OOT",len(tr),len(va),len(te),"shape",d["y"].shape,flush=True)
        return
    if a.candidate:
        explicit,degree,width,sigma=a.candidate
        worker(source,roots,out,int(explicit),int(degree),float(width),float(sigma),a.iterations,a.cycles); return
    out.mkdir(parents=True,exist_ok=True)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    grid=[("E00_implicit_quadratic",0,2,0,.3),("E01_blaze_scalar",1,0,0,.3),
          ("E02_blaze_linear",1,1,0,.3),("E03_blaze_quadratic",1,2,0,.3),
          ("E04_blaze_width1",1,0,1,.3),("E05_blaze_width2",1,0,2,.3),
          ("E06_blaze_width3",1,0,3,.3),("E07_blaze_intermediate",1,0,0,.6)]
    meta=dict(source=str(source),observations=list(map(str,roots)),iterations=a.iterations,cycles=a.cycles,
              grid=[list(v) for v in grid],driver_sha256=sha(Path(__file__)))
    if (out/"settings.json").exists() and read(out/"settings.json")!=meta: raise ValueError("Changed campaign settings")
    atomic(out/"settings.json",meta)
    path=out/"campaign_status.json"; records=read(path) if path.exists() else {}
    deadline=time.monotonic()+3600*a.hours
    env=dict(os.environ)
    for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMBA_NUM_THREADS","MKL_NUM_THREADS"): env[k]="1"
    for name,*args in grid:
        dest=out/name
        if records.get(name,{}).get("status")=="completed":
            if sha(dest/"summary.json")!=records[name]["summary_sha256"]: raise ValueError("Changed result")
            continue
        remaining=deadline-time.monotonic()
        if remaining<=0: break
        cmd=[sys.executable,"-u","-m",__spec__.name,"--source",str(source),"--observations",*map(str,roots),
             "--output",str(dest),"--iterations",str(a.iterations),"--cycles",str(a.cycles),"--candidate",*map(str,args)]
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
