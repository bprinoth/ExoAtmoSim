"""Exploratory REAL06: resolution-constrained intrinsic joint planet fit.

Signed differential depths; Gaussian variable LSF, fixed reference stellar RV.
No truth inputs. Native pixels, fixed detector blaze, hybrid opacity.
"""
import argparse,json,os,sys,subprocess,time,fcntl
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import least_squares
from scipy.ndimage import gaussian_filter1d
from astropy.io import fits
from .observational_real04 import BlazeModel,high_update
from .observational_joint_calibration import regularization,optimize,validation,detector_response,dense_box,kkt,pixel_average,edge_derivative,atomic_json
from .observational_extract import load,sha
from .observational_overnight import read,atomic
from .observational_resolution import smooth_basis
from .observing.native_linear import stellar_knots
from .observing.native_pixel_forward import C
from .observing.native_predictive import partitions
from .observational_calibration_screen import SQ
from .observational_empirical_tellurics import profile

class LazyStellar:
    # Construct only the current exposure's sparse basis. Hundreds of
    # oversampled matrices would otherwise exhaust laptop memory.
    def __init__(self,M):
        self.M=M; self.i=None; self.value=None
    def __getitem__(self,i):
        if i!=self.i:
            M=self.M
            self.value=(BSpline.design_matrix(M.x-np.log1p(M.d["rv"][i]/C),M.sk,3)@M.mix).tocsr()
            self.i=i
        return self.value

class CompactBlaze(BlazeModel):
    def __init__(self,edges,d,knots,c,norm,spec,master,os,mode,spacing,ts,*,width,blaze):
        from .observational_calibration_screen import Screen,CAL_LO,CAL_HI
        from scipy.interpolate import PchipInterpolator
        if mode!="hybrid": raise ValueError("Hybrid only")
        Screen.__init__(self,edges,d,knots,c,norm,spec,master,os)
        self.mode=mode; self.g=d["valid"].copy(); self.am=d["am"]
        self.sk=stellar_knots(self.x,d["rv"],spacing); self.ns=len(self.sk)-4
        self.tk=stellar_knots(self.x,np.zeros(1),ts); self.nt0=len(self.tk)-4; self.nt=2*self.nt0
        self.T=sparse.csr_matrix(BSpline.design_matrix(self.x,self.tk,3))
        self.mix=smooth_basis(type("Basis",(),{"n":self.ns,"knots":self.sk})(),width)
        self.B=LazyStellar(self)
        self.poly=np.vstack((np.ones(len(self.x)),self.poly))
        self.base_d=PchipInterpolator(self.lw,self.dry,extrapolate=False)(self.x)
        self.base_w=PchipInterpolator(self.lw,self.wet,extrapolate=False)(self.x)
        self.ql=np.r_[self.loq,CAL_LO]; self.qh=np.r_[self.hiq,CAL_HI]
        self.zlo=np.r_[np.full(self.ns,np.log(1e-4)),np.full(self.nt,-3.)]
        self.zhi=np.r_[np.full(self.ns,np.log(20.)),np.full(self.nt,3.)]
        self.separable_opacity=True
        self.high=np.zeros((len(np.unique(d["seed"])),2))
        self.blaze=np.asarray(blaze)
        if self.blaze.shape!=self.y.shape or np.any(self.blaze<=0) or not np.isfinite(self.blaze).all(): raise ValueError("Invalid blaze")

class PlanetModel(CompactBlaze):
    def __init__(self,*args,planet_spacing,planet_width,**kwargs):
        super().__init__(*args,**kwargs)
        inside=self.d["weight"]>0
        if not inside.any(): raise ValueError("No transit")
        self.pk=stellar_knots(self.x,self.d["vp"][inside],planet_spacing)
        self.np=len(self.pk)-4
        self.pm=smooth_basis(type("Basis",(),{"n":self.np,"knots":self.pk})(),planet_width)
        self.zlo=np.r_[self.zlo,np.full(self.np,-100.)]
        self.zhi=np.r_[self.zhi,np.full(self.np,100.)]
    def planet_basis(self,i):
        if self.d["weight"][i]==0: return sparse.csr_matrix((len(self.x),self.np))
        return (BSpline.design_matrix(self.x-np.log1p(self.d["vp"][i]/C),self.pk,3)@self.pm).tocsr()
    def terms(self,i,z,q,S=None,mults=None):
        if S is None:
            S=(self.B[i]@np.exp(z[:self.ns]))*(1-1e-3*self.d["weight"][i]*(self.planet_basis(i)@z[self.ns+self.nt:]))
        return super().terms(i,z[:self.ns+self.nt],q,S,mults)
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


def get_inputs(plan,k):
    roots=[Path(v) for v in plan["observations"]]
    cfg=plan["config"]; edges,d=load(roots,cfg,k)
    if np.any(d["native_pixel_count"]!=d["y"].shape[1]): raise ValueError("Padded grids not supported in this pilot")
    bs=[]
    for r in roots:
        p=r/f"blaze_{k}.fits"
        if plan["kind"]=="real":
            m=read(r/"manifest.json")
            if m.get("reduction")!="excalibuhr" or m.get("blaze_state")!="uncorrected": raise ValueError("Require uncorrected Excalibuhr")
            b=np.asarray(fits.getdata(p),float)
            if b.shape!=(d["y"].shape[1],) or not np.isfinite(b).all() or np.any(b<=0): raise ValueError("Invalid blaze")
            bs.append(b/np.median(b))
        else:
            if p.exists(): raise ValueError("Simulation mode assumes unit blaze; unexpected blaze file")
            bs.append(np.ones(d["y"].shape[1]))
    return edges,d,np.asarray(bs)[d["seed"]]

def base_model(edges,d,b,cfg,master,norm,spacing,width):
    lo=float(np.log(np.nanmin(edges)))-.01; hi=float(np.log(np.nanmax(edges)))+.01
    spec=dict(R=float(cfg["resolution"]),degree=0,shifts=[0.]*len(np.unique(d["seed"])),tell_shift=0.,spacing=spacing,lam=100.,anchor=.1)
    args=(edges,d,np.r_[np.repeat(lo,4),np.repeat(hi,4)],np.ones(4),norm,spec,master,80,"hybrid",spacing,3.)
    return args,spec

def save_npz(path,**kw):
    tmp=path.with_suffix(".tmp")
    with tmp.open("wb") as f: np.savez_compressed(f,**kw)
    tmp.replace(path)

def fit_segment(plan,k,out):
    edges,d,b=get_inputs(plan,k)
    cfg=plan["config"]; master=Path(plan["master"])
    oot=np.flatnonzero(d["weight"]==0); inside=np.flatnonzero(d["weight"]>0)
    # Guard both sides of any transit, regardless of observation window.
    from .observational_extract import metadata
    guarded=[]
    for n,r in enumerate(plan["observations"]):
        t,*_=metadata(Path(r),cfg); ix=np.flatnonzero(d["seed"]==n)
        it=np.flatnonzero(d["weight"][ix]>0)
        if len(it): good=(t<t[it[0]]-30/1440)|(t>t[it[-1]]+30/1440)
        else: good=np.ones(len(t),bool)
        guarded.extend(ix[good&(d["weight"][ix]==0)])
    guarded=np.asarray(guarded,int)
    if any(np.sum(d["seed"][guarded]==n)<10 for n in np.unique(d["seed"])): raise ValueError("Insufficient guarded OOT")
    # Keep every transit exposure; train-only OOT selects stellar reference.
    tr,va,te,sc=partitions(d["seed"][guarded],d["exposure"][guarded],d["weight"][guarded],d["y"].shape[1])
    train=guarded[tr]; val=guarded[va]
    norm=float(np.median(d["y"][train][d["valid"][train]]))
    if not np.isfinite(norm) or norm<=0: raise ValueError("Invalid normalization")
    args,spec=base_model(edges,d,b,cfg,master,norm,plan["stellar_spacing"],plan["stellar_width"])
    out.mkdir(parents=True,exist_ok=True)
    M=CompactBlaze(*args,width=plan["stellar_width"],blaze=b)
    z=np.zeros(M.ns+M.nt); q=np.zeros((len(d["seed"]),M.nq+3))
    for i in range(len(q)):
        g=M.g[i]; q[i,2]=np.log(max(float(np.median(M.y[i,g]/b[i,g])),1e-4))
    L,relative=regularization(M,train,100.,.1,.3,10.)
    o=out/"oot"; o.mkdir(exist_ok=True)
    final=o/"fit.npz"
    if final.exists():
        with np.load(final,allow_pickle=False) as f: z,q,M.high=f["z"],f["q"],f["high"]
        osummary=read(o/"summary.json")
    else:
        z,q,h,status=optimize(M,train,z,q,L,o,plan["oot_iterations"],True)
        score=np.zeros_like(M.g); score[guarded]=sc
        v,rows,spectra=validation(M,z,q,val,score,train)
        osummary=dict(status=status,validation=v,history=h)
        atomic(o/"summary.json",osummary)
        save_npz(final,z=z,q=q,high=M.high)
    # Same shared model, now free star + telluric + signed planet.
    P=PlanetModel(*args,width=plan["stellar_width"],blaze=b,planet_spacing=plan["planet_spacing"],planet_width=plan["planet_width"])
    P.high=M.high.copy()
    # Existing optimizer expects ns+nt; use the same algorithm with generalized
    # state-length validation in a local wrapper defined below.
    oot_z=z.copy()
    del M
    z=np.r_[z,np.zeros(P.np)]
    D=sparse.diags([np.ones(P.np-2),-2*np.ones(P.np-2),np.ones(P.np-2)],[0,1,2],shape=(P.np-2,P.np))
    # Strong but explicit grey convention: mean depth is not measured with
    # free per-exposure throughput. Use a soft gauge; export full response.
    Rp=sparse.vstack((np.sqrt(.01)*D,np.sqrt(.01)*sparse.eye(P.np),
                      sparse.csr_matrix(np.full((1,P.np),100./P.np))),format="csr")
    Lp=sparse.block_diag((L,Rp),format="csr")
    ids=np.sort(np.r_[train,inside])
    j=out/"joint"; j.mkdir(exist_ok=True)
    z,q,h,status=joint_optimize(P,ids,z,q,Lp,j,plan["joint_iterations"],True)
    P.check_id=int(inside[0])
    cost,q,A,Q,r=profile(P,ids,z,q,True,Lp)
    H=(A.T@A).toarray(); V=A.T@Q
    for start in range(0,V.shape[1],32):
        v=V[:,start:start+32].toarray(); H-=v@v.T
    H=(H+H.T)/2; R=(Lp.T@Lp).toarray()
    from .observing.native_planet_information import information
    # Noise floor is checked; if active, nominal covariance is not actual noise.
    floor_active=int(np.sum(P.g[ids]&(d["sigma"][ids]/norm<1e-6)))
    # Full dense Schur, detector-noise approximation equals curvature if floor inactive.
    if floor_active: print("WARNING: active sigma floor; covariance uses effective weights",flush=True)
    info=information(H,R,H,P.ns+P.nt)
    del A,Q,V,H
    depth=z[P.ns+P.nt:]
    x=np.arange(P.pk[3],P.pk[-4],.5/C)
    # Report only common in-transit detector coverage with 20 km/s guard.
    ee=P.edges[inside]; shifts=np.log1p(d["vp"][inside]/C)
    lo=max(x[0],np.max(np.log(ee[:,0])-shifts)+20/C)
    hi=min(x[-1],np.min(np.log(ee[:,-1])-shifts)-20/C)
    keep=(x>=lo)&(x<=hi)
    if not keep.any(): raise ValueError("No common planet coverage")
    B=(BSpline.design_matrix(x,P.pk,3)@P.pm).toarray()
    # Reporting transform from latent coefficients, not claimed effective LSF.
    sx=np.linspace(P.sk[3],P.sk[-4],8*P.ns)
    star=BSpline(P.sk,P.mix@np.exp(z[:P.ns]),3)(sx)
    oot_star=BSpline(P.sk,P.mix@np.exp(oot_z[:P.ns]),3)(sx)
    star_interior=(sx>sx[0]+20/C)&(sx<sx[-1]-20/C)
    oot_broad=gaussian_filter1d(oot_star,1/(P.R0*SQ)/(sx[1]-sx[0]))
    sb=gaussian_filter1d(star,1/(P.R0*SQ)/(sx[1]-sx[0]))
    pred=np.full_like(P.y,np.nan)
    for i in ids: pred[i]=P.prediction(i,z,q[i])
    resid=(P.y-pred)*P.w
    save_npz(out/"measurement.npz",planet_knots=P.pk,planet_mixing=P.pm.toarray(),
             planet_coefficients_ppm=depth*1000,planet_precision=R[P.ns+P.nt:,P.ns+P.nt:],
             stellar_knots=P.sk,stellar_coefficients=P.mix@np.exp(z[:P.ns]),telluric_knots=P.tk,
             stellar_wavelength_nm=np.exp(sx),stellar_flux=star,oot_stellar_flux=oot_star,
             shared=z,local=q,high=P.high,seed=d["seed"],exposure=d["exposure"],transit_weight=d["weight"],fit_ids=ids,
             residual_sigma=resid,valid=P.g,**info)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(3,1,figsize=(14,9),layout="constrained")
    ax[0].plot(np.exp(sx),oot_star,label="OOT intrinsic",alpha=.7); ax[0].plot(np.exp(sx),star,label="Joint intrinsic"); ax[0].plot(np.exp(sx),sb,label="Gaussian broadened"); ax[0].legend()
    ax[1].plot(np.exp(sx),1e3*(star-sb)); ax[1].set_ylabel("Difference [ppt]")
    for Rtarget in (100000,50000):
        # Additional Gaussian display convolution; not an exact target response.
        # For R100k use no additional blur; R50k nominal additional width in quadrature.
        sig=C*np.sqrt(max(0.,1/Rtarget**2-1/100000**2))/SQ/.5
        T=gaussian_filter1d(B,sig,axis=0) if sig>0 else B
        T=T[keep][::4]
        y=T@depth*1000; cov=T@info["detector_noise_covariance"]@T.T*1e6
        resp=T@info["response"]
        w=np.exp(x[keep][::4]); se=np.sqrt(np.maximum(np.diag(cov),0))
        save_npz(out/f"report_R{Rtarget}.npz",wavelength_nm=w,depth_ppm=y,covariance_ppm2=cov,
                 response_to_latent=resp,reporting_matrix=T,planet_knots=P.pk,planet_mixing=P.pm.toarray())
        ax[2].plot(w,y,label=f"Nominal R{Rtarget}"); ax[2].fill_between(w,y-se,y+se,alpha=.12)
    ax[2].set(xlabel="Planet reference vacuum nm",ylabel="Differential depth [ppm]"); ax[2].legend()
    fig.savefig(out/"spectra.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(len(np.unique(d["seed"])),1,figsize=(13,9),squeeze=False,layout="constrained")
    for n,a in zip(np.unique(d["seed"]),ax[:,0]):
        ii=inside[d["seed"][inside]==n]; im=a.imshow(np.where(P.g[ii],resid[ii],np.nan),aspect="auto",vmin=-5,vmax=5,cmap="RdBu_r")
        a.set(title=f"Night {n}",ylabel="Transit exposure"); fig.colorbar(im,ax=a,label="Residual / sigma")
    ax[-1,0].set_xlabel("Native detector pixel")
    fig.savefig(out/"transit_residuals.png",dpi=150); plt.close(fig)
    summary=dict(segment=k,status=status,oot=osummary,history=h,chi2_per_pixel=float(np.mean(resid[ids][P.g[ids]]**2)),
                 oot_fine_rms=float(np.sqrt(np.mean(((oot_star-oot_broad)[star_interior]/np.maximum(oot_broad[star_interior],1e-8))**2))),
                 joint_fine_rms=float(np.sqrt(np.mean(((star-sb)[star_interior]/np.maximum(sb[star_interior],1e-8))**2))),
                 shared_bounds=int(np.sum((z<=P.zlo+1e-8)|(z>=P.zhi-1e-8))),
                 response_trace=float(np.trace(info["response"])),planet_coefficients=P.np,noise_floor_active=floor_active,
                 transit_exposures=int(len(inside)),training_oot=int(len(train)),fit_sha256=sha(out/"measurement.npz"),
                 limitations="Exploratory. Fixed reference RV, Gaussian LSF, fixed high-order calibration (zero), fixed orbit and blaze. Local Gauss-Newton response conditional on priors and active nuisance treatment; floor-active covariance approximate; no null/truth certification. Grey transit depth not identified. Nominal reporting labels not measured resolution.")
    atomic(out/"summary.json",summary)
    return summary

# Reuse the audited optimizer without changing other modules. Only the expected
# state size changes; the model's stellar/telluric block definitions stay intact.
def joint_optimize(M,ids,z,q,L,out,iterations,resume):
    from .observational_empirical_tellurics import profile
    cp=out/"accepted.npz"; h=[]; j0=0; damping=1e-3
    if resume and cp.exists():
        with np.load(cp,allow_pickle=False) as f:
            z,q=f["z"],f["q"]; j0=int(f["iteration"]); h=json.loads(str(f["history"])); damping=float(f["damping"])
    def save(j):
        tmp=cp.with_suffix(".tmp")
        with tmp.open("wb") as f: np.savez_compressed(f,z=z,q=q,iteration=j,history=json.dumps(h),damping=damping)
        tmp.replace(cp); atomic_json(out/"history.json",h)
    if z.shape!=(len(M.zlo),) or q.shape!=(len(M.y),M.nq+3) or not np.isfinite(z).all() or not np.isfinite(q).all(): raise ValueError("Invalid checkpoint shape or values")
    if np.any(z<M.zlo-1e-12) or np.any(z>M.zhi+1e-12): raise ValueError("Checkpoint outside shared coefficient bounds")
    z=np.clip(z,M.zlo,M.zhi)
    if not cp.exists(): save(0)
    M.check_id=int(next((i for i in ids if M.d["weight"][i]>0),ids[0])); status="iteration_limit"
    for j in range(j0,iterations+1):
        tic=time.perf_counter(); print(json.dumps(dict(stage="profile",iteration=j)),flush=True)
        cost,q,A,Q,r=profile(M,ids,z,q,True,L)
        def proj(v): return v-Q@(Q.T@v)
        rr=np.r_[proj(r),L@z]
        H=(A.T@A+L.T@L).toarray(); V=A.T@Q
        for k in range(0,V.shape[1],32):
            B=V[:,k:k+32].toarray(); H-=B@B.T
        H=(H+H.T)/2; scale=np.sqrt(np.maximum(np.diag(H),1e-8))
        H/=scale[:,None]; H/=scale[None,:]
        def forward(v):
            s=v/scale; return np.r_[proj(A@s),L@s]
        def adjoint(v):
            m=A.shape[0]; return np.asarray(A.T@proj(v[:m])+L.T@v[m:]).ravel()/scale
        g=adjoint(rr); lower=(M.zlo-z)*scale; upper=(M.zhi-z)*scale
        probe=np.random.default_rng(42).normal(size=len(z)); exact=adjoint(forward(probe))
        mismatch=float(np.linalg.norm(H@probe-exact)/max(np.linalg.norm(exact),1e-30))
        if not np.isfinite(mismatch) or mismatch>1e-8: raise RuntimeError("Projected curvature mismatch")
        def quad(damp,trust):
            D=H.copy(); D.flat[::len(z)+1]+=damp
            low=np.maximum(lower,-trust*scale); high=np.minimum(upper,trust*scale)
            v,_,_=dense_box(D,g,low,high); f=forward(v)
            return v,float(-2*(rr@f)-f@f),kkt(v,adjoint(rr+f)+damp*v,low,high)
        rec=dict(iteration=j,objective=cost,projected_gradient_inf=kkt(np.zeros(len(z)),g,lower,upper),curvature_probe_error=mismatch)
        h.append(rec); save(j)
        if rec["projected_gradient_inf"]<np.sqrt(.005):
            v,pred,err=quad(0.,np.inf); rec.update(undamped_decrease=pred,quadratic_kkt_inf=err)
            if err<1e-4 and -1e-10<=pred<.005: status="stationarity_verified"; save(j); break
        if j==iterations: break
        accepted=False
        for attempt in range(12):
            v,pred,err=quad(damping,1.)
            if err>=1e-4 or pred<=0: damping*=10; continue
            trial=np.clip(z+v/scale,M.zlo,M.zhi)
            try: new,qn,*_=profile(M,ids,trial,q,True,L,False)
            except RuntimeError: damping*=10; continue
            actual=cost-new
            if actual>0 and actual/pred>.1:
                z,q=trial,qn; accepted=True
                rec.update(actual_decrease=actual,predicted_decrease=pred,wall_seconds=time.perf_counter()-tic)
                damping=max(1e-10,damping/5 if actual/pred>.75 else damping); save(j+1); break
            damping*=10
        print(json.dumps(rec),flush=True)
        if not accepted: status="no_certified_descent_step"; break
    return z,q,h,status


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config",type=Path,required=True)
    p.add_argument("--master",type=Path,required=True)
    p.add_argument("--observations",type=Path,nargs="+",required=True)
    p.add_argument("--kind",choices=["real","simulation"],required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--segments",type=int,nargs="+",default=list(range(21)))
    p.add_argument("--stellar-spacing",type=float,default=3.)
    p.add_argument("--stellar-width",type=float,default=3.)
    p.add_argument("--planet-spacing",type=float,default=3.)
    p.add_argument("--planet-width",type=float,default=3.)
    p.add_argument("--oot-iterations",type=int,default=30)
    p.add_argument("--joint-iterations",type=int,default=30)
    p.add_argument("--hours",type=float,default=12)
    p.add_argument("--segment-hours",type=float,default=None,help="Optional per-segment timeout; continue with next segment")
    p.add_argument("--resume-import-fix",action="store_true",help="Explicitly permit driver-only checkpoint migration after missing import fix")
    p.add_argument("--worker",type=int)
    a=p.parse_args()
    out=a.output.resolve()
    roots=[r.resolve() for r in a.observations]
    if any(out==r or out in r.parents or r in out.parents for r in roots): p.error("Separate outputs")
    if (a.segment_hours is not None and a.segment_hours<=0) or min(a.stellar_spacing,a.planet_spacing,a.hours,a.oot_iterations,a.joint_iterations)<=0 or min(a.stellar_width,a.planet_width)<0: p.error("Invalid settings")
    if any(k not in range(21) for k in a.segments): p.error("Invalid segments")
    if a.worker is not None:
        plan=read(out/"settings.json")
        for path,digest in plan["input_sha256"].items():
            if sha(Path(path))!=digest: raise ValueError(f"Changed input {path}")
        if sha(Path(plan["master"]))!=plan["master_sha256"]: raise ValueError("Changed master")
        fit_segment(plan,a.worker,out/f"segment_{a.worker:02d}")
        return
    cfg=read(a.config)
    if len(set(roots))!=len(roots): p.error("Repeated observation roots")
    if cfg.get("time_convention")!="midpoint_jd_utc" or cfg.get("berv_convention")!="add_to_observed": p.error("Invalid time convention")
    if cfg.get("orbital_model")!="rvtrace_v1": p.error("Require explicit rvtrace_v1 geometry")
    hashes={}
    for r in roots:
        names=["observing_conditions.ecsv"]+[f"{s}_{k}.fits" for k in a.segments for s in ("order","sigma","wave")+(("blaze",) if a.kind=="real" else ())]
        if a.kind=="real": names+=["manifest.json"]
        for n in names: hashes[str(r/n)]=sha(r/n)
    plan=dict(config=cfg,master=str(a.master.resolve()),master_sha256=sha(a.master),observations=list(map(str,roots)),kind=a.kind,
              segments=a.segments,stellar_spacing=a.stellar_spacing,stellar_width=a.stellar_width,planet_spacing=a.planet_spacing,
              planet_width=a.planet_width,oot_iterations=a.oot_iterations,joint_iterations=a.joint_iterations,input_sha256=hashes,
              driver_sha256=sha(Path(__file__)))
    out.mkdir(parents=True,exist_ok=True)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    path=out/"settings.json"
    if path.exists() and read(path)!=plan:
        previous=read(path)
        comparable=dict(previous); comparable["driver_sha256"]=plan["driver_sha256"]
        if comparable==plan and a.resume_import_fix:
            backup=out/"settings.before_import_fix.json"
            if backup.exists(): raise ValueError("Migration backup already exists")
            atomic(backup,previous)
            print("Explicit driver-only migration; preserving checkpoints",flush=True)
        else:
            raise ValueError("Changed settings")
    atomic(path,plan)
    statuspath=out/"campaign_status.json"; status=read(statuspath) if statuspath.exists() else {}
    deadline=time.monotonic()+3600*a.hours
    for k in a.segments:
        key=str(k); dest=out/f"segment_{k:02d}"
        if status.get(key,{}).get("status")=="completed":
            if sha(dest/"measurement.npz")!=status[key]["hash"]: raise ValueError("Changed result")
            continue
        remaining=deadline-time.monotonic()
        if remaining<=0: break
        cmd=[sys.executable,"-u","-m",__spec__.name,*sys.argv[1:],"--worker",str(k)]
        status[key]=dict(status="running"); atomic(statuspath,status)
        print("Starting segment",k,flush=True)
        with (out/f"segment_{k:02d}.log").open("a") as log:
            try:
                r=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,timeout=min(remaining,3600*a.segment_hours) if a.segment_hours is not None else remaining)
                status[key]=dict(status="completed" if r.returncode==0 and (dest/"summary.json").exists() else "failed",returncode=r.returncode)
                if status[key]["status"]=="completed": status[key]["hash"]=sha(dest/"measurement.npz")
            except subprocess.TimeoutExpired: status[key]=dict(status="budget_exhausted" if time.monotonic()>=deadline else "segment_timeout")
        atomic(statuspath,status)
        if status[key]["status"]=="budget_exhausted": break
    print(json.dumps(status,indent=2),flush=True)
    lock.close()

if __name__=="__main__": main()
