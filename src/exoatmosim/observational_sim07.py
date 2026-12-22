"""SIM07 controlled regression, segment 16 only. Truth scoring is separate.
Uses original native extract reference and staged REAL06 physical extensions.
"""
import argparse,json,time,sys,subprocess,fcntl
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline
from scipy.optimize import least_squares
from scipy.linalg import cho_factor,cho_solve,eigh
from scipy.ndimage import gaussian_filter1d
from .observational_real06 import PlanetModel,base_model,save_npz,joint_optimize
from .observational_joint_calibration import detector_response,dense_box,kkt,pixel_average,edge_derivative
from .observational_extract import load,sha,make_joint
from .observational_overnight import atomic,read
from .observing.native_profile import penalty
from .observing.native_pixel_forward import C

# throughput, wavelength, hybrid, variable R, stellar spacing/mix, planet spacing/mix
GRID={
 "S01_bridge":(False,False,False,False,1.5,0.,1.5,0.),
 "S02_throughput":(True,False,False,False,1.5,0.,1.5,0.),
 "S03_wavelength":(True,True,False,False,1.5,0.,1.5,0.),
 "S04_hybrid":(True,True,True,False,1.5,0.,1.5,0.),
 "S05_lsf":(True,True,True,True,1.5,0.,1.5,0.),
 "S06_planet_coarse":(True,True,True,True,1.5,0.,3.,3.),
 "S07_star_coarse":(True,True,True,True,3.,3.,3.,3.),
}

class Model(PlanetModel):
    def __init__(self,*args,flags,**kwargs):
        super().__init__(*args,**kwargs)
        throughput,wavelength,hybrid,lsf,*_=flags
        self.fixed_indices=np.asarray(([2] if not throughput else [])+([3,4] if not wavelength else [])+([5] if not lsf else []),int)
        self.fixed_resolution=not lsf
        self.fit_throughput=throughput
        if not hybrid:
            self.mode="physical"; self.nt=0
            self.zlo=np.r_[self.zlo[:self.ns],self.zlo[-self.np:]]
            self.zhi=np.r_[self.zhi[:self.ns],self.zhi[-self.np:]]
        # Match combined-opacity interpolation in the original extractor
        # for physical bridge; hybrid explicitly uses separable components.
        self.separable_opacity=hybrid
        self.marginal_count=0; self.marginal_max=0.
    def row(self,i,z,q,variable=True,mask=None,design=True):
        n=int(np.isfinite(self.edges[i]).sum()-1)
        good=self.g[i,:n].copy()
        if mask is not None: good &= mask[:n]
        if good.sum()<10: raise ValueError("Insufficient calibration pixels")
        w=self.w[i,:n][good]; y=self.y[i,:n][good]
        S=self.B[i]@np.exp(z[:self.ns])
        P=self.planet_basis(i)
        factor=1-1e-3*self.d["weight"][i]*(P@z[self.ns+self.nt:])
        S=S*factor
        mults=None
        if self.mode=="hybrid": mults=(np.exp(self.T@z[self.ns:self.ns+self.nt0]),np.exp(self.T@z[self.ns+self.nt0:self.ns+self.nt]))
        free=np.arange(len(q)) if self.mode!="empirical" else np.delete(np.arange(len(q)),1)
        if getattr(self,"fixed_resolution",False): free=free[free!=len(q)-1]
        free=free[~np.isin(free,self.fixed_indices)]
        lo=self.ql[free]; hi=self.qh[free]
        fixed=q.copy(); fixed[self.fixed_indices]=0.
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
        if np.isfinite(err) and 1e-4<err<=1e-3:
            W=V/scale; grad=W.T@r
            step,_,_=dense_box(W.T@W,grad,(lo-v)*scale,(hi-v)*scale)
            decrease=float(-2*grad@step-np.sum((W@step)**2))
            certificate=kkt(step,W.T@(r+W@step),(lo-v)*scale,(hi-v)*scale)
            if certificate<=1e-4 and -1e-10<=decrease<=1e-7:
                self.marginal_count+=1
                self.marginal_max=max(self.marginal_max,decrease)
                err=0.
        if not np.isfinite(err) or err>1e-4:
            raise RuntimeError(f"Exposure {i} nuisance fit uncertified after polish: {err:g}; {ans.message}; gradient={(V.T@r/scale).tolist()}; parameters={q.tolist()}")
        if not design: return q,r,None,None
        S,dr,we,a,f=self.terms(i,z,q,S,mults); p=S*f
        e=self.native(i,q[self.nq:]); R=self.R0*np.exp(q[-1])
        K=detector_response(e,R,self.os,model_grid=self.x)[1][good].multiply(self.blaze[i,:n][good,None]).tocsr()
        # Verify actual current prediction and a joint directional derivative.
        delta=K@p-self.prediction(i,z,q,S,mults)[good]
        if not np.isfinite(delta).all() or np.max(abs(delta))>5e-6 or np.sqrt(np.mean(delta**2))>1e-6: raise RuntimeError(f"Exposure {i} sparse/fast prediction mismatch")
        As=(K@self.B[i].multiply((f*factor)[:,None]).tocsr()).multiply(np.exp(z[:self.ns])[None,:])
        blocks=[As]
        if self.mode=="hybrid":
            blocks.extend([K@self.T.multiply((-p*t)[:,None]).tocsr() for t in (dr,we)])
        elif self.mode=="empirical":
            blocks.append(K@self.T.multiply((-p*self.am[i]*np.exp(q[0]))[:,None]).tocsr())
        star=self.B[i]@np.exp(z[:self.ns])
        blocks.append(K@P.multiply((-1e-3*self.d["weight"][i]*star*f)[:,None]).tocsr())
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


def precision(M,ids,cfg,lam):
    N=int(M.g[ids].sum())
    def second(n): return sparse.diags([np.ones(n-2),-2*np.ones(n-2),np.ones(n-2)],[0,1,2],shape=(n-2,n))
    L=sparse.vstack((np.sqrt(N*lam/(M.ns-2))*second(M.ns),sparse.eye(M.ns)*np.sqrt(N*1e-10/M.ns)),format="csr")
    if M.fit_throughput:
        L=sparse.vstack((L,sparse.csr_matrix(np.full((1,M.ns),np.sqrt(N)/M.ns))),format="csr")
    if M.nt:
        Lt=sparse.vstack((sparse.eye(M.nt0)/.3,second(M.nt0)*4/.3,sparse.csr_matrix(np.full((1,M.nt0),100./M.nt0))),format="csr")
        L=sparse.block_diag((L,Lt,Lt),format="csr")
    P=sparse.vstack((np.sqrt(cfg["planet_smooth"])*second(M.np),np.sqrt(cfg["planet_anchor"])*sparse.eye(M.np)),format="csr")
    return sparse.block_diag((L,P),format="csr")

def assemble(M,ids,z,q,L,noise=False):
    # Stream per-exposure projected normal equations rather than retaining
    # the entire campaign Jacobian. Detector variance uses supplied sigma.
    n=len(z); H=np.zeros((n,n)); G=np.zeros_like(H) if noise else None
    grad=np.zeros(n); cost=float(np.sum((L@z)**2)); q=q.copy()
    for i in ids:
        q[i],r,A,Q=M.row(i,z,q[i],True,design=True)
        V=np.asarray(A.T@Q)
        H+=(A.T@A).toarray()-V@V.T
        grad+=np.asarray(A.T@r).ravel()-V@(Q.T@r)
        cost+=float(r@r)
        if noise:
            ratio=(M.d["sigma"][i,M.g[i]]/M.norm*M.w[i,M.g[i]])**2
            W=np.asarray(A.T@(ratio[:,None]*Q))
            G+=(A.T@A.multiply(ratio[:,None])).toarray()-W@V.T-V@W.T+V@(Q.T@(ratio[:,None]*Q))@V.T
    return cost,q,(H+H.T)/2,grad,None if G is None else (G+G.T)/2

def objective(M,ids,z,q,L):
    q=q.copy(); cost=float(np.sum((L@z)**2))
    for i in ids:
        q[i],r,_,_=M.row(i,z,q[i],True,design=False); cost+=float(r@r)
    return cost,q

def optimize(M,ids,z,q,L,out,iterations):
    cp=out/"accepted.npz"; h=[]; start=0; damping=1e-4
    if cp.exists():
        with np.load(cp,allow_pickle=False) as f:
            z,q=f["z"],f["q"]; start=int(f["iteration"]); h=json.loads(str(f["history"])); damping=float(f["damping"])
    R=(L.T@L).toarray(); ns=M.ns+M.nt
    M.check_id=int(next(i for i in ids if M.d["weight"][i]>0))
    def save(j):
        save_npz(cp,z=z,q=q,iteration=j,history=json.dumps(h),damping=damping)
        atomic(out/"history.json",h)
        plot_checkpoint(M,z,out)
    status="iteration_limit"
    for j in range(start,iterations+1):
        tic=time.monotonic(); print("profile",j,flush=True)
        cost,q,H,g,_=assemble(M,ids,z,q,L)
        H+=R; g+=R@z
        scale=np.sqrt(np.maximum(np.diag(H),1e-8))
        H/=scale[:,None]; H/=scale[None,:]; g/=scale
        lo=(M.zlo-z)*scale; hi=(M.zhi-z)*scale
        rec=dict(iteration=j,objective=cost,gradient=kkt(np.zeros(len(z)),g,lo,hi))
        h.append(rec)
        step,_,_=dense_box(H,g,lo,hi)
        decrease=float(-2*g@step-step@H@step)
        cert=kkt(step,H@step+g,lo,hi)
        rec.update(undamped_decrease=decrease,quadratic_kkt=cert)
        if cert<=1e-4 and -1e-10<=decrease<.005 and rec["gradient"]<np.sqrt(.005):
            status="stationarity_verified"; save(j); break
        if j==iterations: save(j); break
        # First iteration: conditional planet-only step (same objective).
        # Subsequent iterations: full joint solve, different units for trust.
        for attempt in range(10):
            radius=np.r_[np.ones(ns),np.full(M.np,10.)]*scale
            low=np.maximum(lo,-radius); high=np.minimum(hi,radius)
            if j==0 and attempt==0: low[:ns]=0.; high[:ns]=0.
            D=H.copy(); D.flat[::len(z)+1]+=damping
            v,_,_=dense_box(D,g,low,high)
            predicted=float(-2*g@v-v@H@v)
            if kkt(v,D@v+g,low,high)>1e-4 or predicted<=0: damping*=10; continue
            trial=np.clip(z+v/scale,M.zlo,M.zhi)
            try: new,qn=objective(M,ids,trial,q,L)
            except RuntimeError: damping*=10; continue
            if cost-new>0 and (cost-new)/predicted>.1:
                z,q=trial,qn
                rec.update(actual_decrease=cost-new,predicted_decrease=predicted,seconds=time.monotonic()-tic)
                damping=max(1e-10,damping/5)
                save(j+1); break
            damping*=10
        else: status="no_descent_step"; save(j); break
        print(json.dumps(rec),flush=True)
    return z,q,h,status

def plot_checkpoint(M,z,out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x=np.linspace(M.sk[3],M.sk[-4],4*M.ns); p=np.linspace(M.pk[3],M.pk[-4],4*M.np)
    s=BSpline(M.sk,M.mix@np.exp(z[:M.ns]),3)(x)
    y=BSpline(M.pk,M.pm@z[M.ns+M.nt:],3)(p)*1000
    fig,ax=plt.subplots(2,1,figsize=(13,6),layout="constrained")
    ax[0].plot(np.exp(x),s); ax[0].set_ylabel("Stellar flux")
    ax[1].plot(np.exp(p),y); ax[1].set(xlabel="Rest vacuum nm",ylabel="Planet ppm (checkpoint)")
    fig.savefig(out/"checkpoint.png",dpi=110); plt.close(fig)

def fit(plan,case,out):
    cfg=plan["config"]; edges,d=load([Path(p) for p in plan["observations"]],cfg,16)
    flags=GRID[case]; throughput,wavelength,hybrid,lsf,ss,sw,ps,pw=flags
    ids=np.arange(len(d["weight"])); oot=ids[d["weight"]==0]
    norm=float(np.median(d["y"][oot][d["valid"][oot]]))
    args,_=base_model(edges,d,np.ones_like(d["y"]),cfg,Path(plan["master"]),norm,ss,sw)
    M=Model(*args,width=sw,blaze=np.ones_like(d["y"]),planet_spacing=ps,planet_width=pw,flags=flags)
    # Initialize from original OOT-only reference, never planet truth or
    # full-transit reconstructed stellar spectrum.
    ref=Path(plan["reference"])/"segment_16"
    with np.load(ref/"oot_initialization.npz",allow_pickle=False) as f:
        sk=f["stellar_knots"]; c=f["stellar_coefficients"]; q0=f["log_columns"]
    oldnorm=read(ref/"fit_settings.json")["normalization"]
    x=np.linspace(M.sk[3],M.sk[-4],8*M.ns)
    y=BSpline(sk,c,3)(np.clip(x,sk[3],sk[-4]))*oldnorm/norm
    from scipy.optimize import lsq_linear
    B=BSpline.design_matrix(x,M.sk,3)@M.mix
    ans=lsq_linear(B,y,bounds=(1e-4,20.),tol=1e-10,max_iter=150)
    if not ans.success: raise RuntimeError("OOT transfer failed")
    z=np.r_[np.log(ans.x),np.zeros(M.nt+M.np)]
    q=np.zeros((len(ids),M.nq+3)); q[:,:2]=q0[:,:2]
    if throughput and q0.shape[1]>2: q[:,2]=q0[:,2]
    q=np.clip(q,M.ql,M.qh); q[:,M.fixed_indices]=0.
    lam=read(ref/"fit_settings.json")["stellar_penalty"]
    L=precision(M,ids,cfg,lam)
    out.mkdir(parents=True,exist_ok=True)
    z,q,h,status=optimize(M,ids,z,q,L,out,plan["iterations"])
    cost,q,H,g,G=assemble(M,ids,z,q,L,noise=True)
    R=(L.T@L).toarray()
    from .observing.native_planet_information import information
    info=information(H,R,G,M.ns+M.nt)
    pred=np.stack([M.prediction(i,z,q[i]) for i in ids])
    resid=(pred-M.y)*M.w
    save_npz(out/"measurement.npz",planet_knots=M.pk,planet_mixing=M.pm.toarray(),
        planet_coefficients_ppm=z[M.ns+M.nt:]*1000,shared=z,local=q,stellar_knots=M.sk,
        stellar_coefficients=M.mix@np.exp(z[:M.ns]),telluric_knots=M.tk,
        residual_sigma=resid,valid=M.g,**info)
    atomic(out/"summary.json",dict(case=case,status=status,history=h,flags=flags,
        detector_chi2=float(np.mean(resid[M.g]**2)),response_trace=float(np.trace(info["response"])),
        marginal_nuisance_calls=M.marginal_count,marginal_max_predicted_decrease=M.marginal_max,
        fit_sha256=sha(out/"measurement.npz"),limitations="Local response, active shared bounds not projected; no empirical injection response yet. All exposures used; no independent holdout."))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(12,6))
    im=ax.imshow(np.where(M.g,resid,np.nan),aspect="auto",vmin=-5,vmax=5,cmap="RdBu_r")
    fig.colorbar(im,ax=ax); fig.savefig(out/"residuals.png",dpi=130); plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reference",type=Path,required=True,help="Successful REG01 intrinsic extraction root")
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--cases",nargs="+",choices=list(GRID),default=list(GRID))
    p.add_argument("--hours",type=float,default=8.)
    p.add_argument("--case-hours",type=float,default=2.)
    p.add_argument("--iterations",type=int,default=20)
    p.add_argument("--worker",choices=list(GRID))
    a=p.parse_args(); ref=a.reference.resolve(); out=a.output.resolve()
    if out==ref or ref in out.parents or out in ref.parents: p.error("Separate output")
    m=read(ref/"extraction_manifest.json")
    if m["config"].get("fit_throughput",False): p.error("Require original fixed-throughput reference")
    for path,digest in m["input_sha256"].items():
        if sha(Path(path))!=digest: raise ValueError("Changed source "+path)
    if sha(Path(m["master"]))!=m["master_sha256"]: raise ValueError("Changed master")
    if read(ref/"segment_16"/"summary.json")["status"]!="stationarity_verified": raise ValueError("Uncertified reference")
    plan=dict(config=m["config"],observations=m["observations"],master=m["master"],reference=str(ref),iterations=a.iterations,
        reference_manifest_sha256=sha(ref/"extraction_manifest.json"),oot_sha256=sha(ref/"segment_16"/"oot_initialization.npz"),
        code_sha256=sha(Path(__file__)))
    if a.worker:
        if read(out/"settings.json")!=plan: raise ValueError("Settings changed")
        fit(plan,a.worker,out/a.worker); return
    out.mkdir(parents=True,exist_ok=True)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    if (out/"settings.json").exists() and read(out/"settings.json")!=plan: raise ValueError("Settings changed")
    atomic(out/"settings.json",plan)
    path=out/"campaign_status.json"; status=read(path) if path.exists() else {}
    deadline=time.monotonic()+3600*a.hours
    for case in a.cases:
        if status.get(case,{}).get("status")=="exported":
            if sha(out/case/"measurement.npz")!=status[case]["sha256"]: raise ValueError("Changed fit")
            continue
        remain=deadline-time.monotonic()
        if remain<=0: break
        print("Starting",case,flush=True)
        status[case]=dict(status="running"); atomic(path,status)
        with (out/(case+".log")).open("a") as f:
            try:
                r=subprocess.run([sys.executable,"-u","-m",__spec__.name,*sys.argv[1:],"--worker",case],stdout=f,stderr=subprocess.STDOUT,timeout=min(remain,3600*a.case_hours))
                if r.returncode==0:
                    s=read(out/case/"summary.json")
                    status[case]=dict(status="exported",optimizer=s["status"],sha256=s["fit_sha256"])
                else: status[case]=dict(status="failed",returncode=r.returncode)
            except subprocess.TimeoutExpired: status[case]=dict(status="timeout")
        atomic(path,status); print(json.dumps(status[case]),flush=True)
    lock.close()

if __name__=="__main__": main()
