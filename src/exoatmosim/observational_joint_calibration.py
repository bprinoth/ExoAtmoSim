"""REAL01e: joint OOT star, terrestrial spectra and exposure calibration.

Same native detector data, disjoint validation pixels. No planet.
Physical and hybrid use the combined PCHIP reference optical depth. Hybrid
splits it by the interpolated dry/wet fractions before applying corrections.
Empirical uses one nonnegative optical-depth spline with a varying column.
"""
import argparse,json,fcntl,time,gc
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline,PchipInterpolator
from scipy.optimize import least_squares,lsq_linear
from scipy.ndimage import gaussian_filter1d
from .observational_calibration_screen import Screen,CAL_LO,CAL_HI,SQ
from .observational_extract import load,sha
from .observational_oot_diagnostics import atomic_json
from .observational_physical_selection import transfer
from .observing.native_linear import stellar_knots,detector_response
from .observing.native_predictive import partitions
from .observing.native_pixel_forward import C
from .observational_telluric_performance import dense_box,kkt

def second(n):
    return sparse.diags([np.ones(n-2),-2*np.ones(n-2),np.ones(n-2)],[0,1,2],shape=(n-2,n),format="csr")

class Model(Screen):
    def __init__(self,edges,d,knots,c,norm,spec,master,os,mode,spacing,ts):
        # Screen supplies the verified fast quadrature and calibration convention.
        super().__init__(edges,d,knots,c,norm,spec,master,os)
        self.mode=mode; self.g=d["valid"].copy(); self.am=d["am"]
        self.sk=stellar_knots(self.x,d["rv"],spacing); self.ns=len(self.sk)-4
        self.tk=stellar_knots(self.x,np.zeros(1),ts); self.nt0=len(self.tk)-4
        self.nt=0 if mode=="physical" else self.nt0*(2 if mode=="hybrid" else 1)
        self.T=sparse.csr_matrix(BSpline.design_matrix(self.x,self.tk,3))
        self.B=[sparse.csr_matrix(BSpline.design_matrix(self.x-np.log1p(v/C),self.sk,3)) for v in d["rv"]]
        self.poly=np.vstack((np.ones(len(self.x)),self.poly))
        self.base_d=PchipInterpolator(self.lw,self.dry,extrapolate=False)(self.x)
        self.base_w=PchipInterpolator(self.lw,self.wet,extrapolate=False)(self.x)
        self.qn=5+self.degree+1 # 2 columns + throughput terms + 3 calibration = 6+degree
        self.ql=np.r_[self.loq,CAL_LO]; self.qh=np.r_[self.hiq,CAL_HI]
        if mode=="empirical":
            # q0 is the single column; q1 unused and fixed exactly to zero.
            self.ql[0]=-3; self.qh[0]=3
        self.zlo=np.r_[np.full(self.ns,np.log(1e-4)),np.full(self.nt,0. if mode=="empirical" else -3.)]
        self.zhi=np.r_[np.full(self.ns,np.log(20.)),np.full(self.nt,20. if mode=="empirical" else 3.)]
    def terms(self,i,z,q,S=None,mults=None):
        u=z[:self.ns]; S=self.B[i]@np.exp(u) if S is None else S
        if self.mode=="empirical":
            tau=self.am[i]*np.exp(q[0])*(self.T@z[self.ns:])
            dry=tau; wet=np.zeros_like(tau)
        else:
            d=np.exp(q[0]); w=np.exp(q[1])
            base=np.maximum(PchipInterpolator(self.lw,self.am[i]*(d*self.dry+w*self.wet),extrapolate=False)(self.x),0.)
            den=d*self.base_d+w*self.base_w
            frac=np.divide(d*self.base_d,den,out=np.zeros_like(den),where=den>0)
            dry=base*frac; wet=base-dry
            if self.mode=="hybrid":
                if mults is None: mults=(np.exp(self.T@z[self.ns:self.ns+self.nt0]),np.exp(self.T@z[self.ns+self.nt0:]))
                dry=dry*mults[0]; wet=wet*mults[1]
        a=np.exp(q[2:self.nq]@self.poly)
        f=a*np.exp(-dry-wet)
        return S,dry,wet,a,f
    def prediction(self,i,z,q,S=None,mults=None):
        S,dr,we,a,f=self.terms(i,z,q,S,mults)
        e=self.native(i,q[self.nq:]); R=self.R0*np.exp(q[-1])
        return self.integrate(S*f,e,R)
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
        lo=self.ql[free]; hi=self.qh[free]
        fixed=q.copy()
        if self.mode=="empirical": fixed[1]=0.
        def unpack(v):
            a=fixed.copy(); a[free]=v; return a
        def residual(v):
            a=unpack(v); r=(self.prediction(i,z,a,S,mults)[good]-y)*w
            if self.mode=="empirical": r=np.r_[r,a[0]] # proper unit-sigma log-column prior
            return r
        steps=np.full(len(q),1e-4); steps[self.nq:self.nq+2]=.002
        def jac(v):
            cols=[]
            for j,h in enumerate(steps[free]):
                a=v.copy(); b=v.copy(); a[j]=min(v[j]+h,hi[j]); b[j]=max(v[j]-h,lo[j])
                cols.append((residual(a)-residual(b))/(a[j]-b[j]))
            return np.column_stack(cols)
        ans=least_squares(residual,np.clip(fixed[free],lo,hi),jac=jac,bounds=(lo,hi),x_scale="jac",
            ftol=1e-12,xtol=1e-12,gtol=1e-9,max_nfev=150)
        v=ans.x; q=unpack(v); r=ans.fun; V=ans.jac
        scale=np.maximum(np.linalg.norm(V,axis=0),1e-12)
        err=kkt(v,(V.T@r)/scale,lo,hi)
        if not ans.success or err>1e-4: raise RuntimeError(f"Exposure {i} nuisance fit uncertified: {err:g}; {ans.message}")
        if not design: return q,r,None,None
        S,dr,we,a,f=self.terms(i,z,q,S,mults); p=S*f
        e=self.native(i,q[self.nq:]); R=self.R0*np.exp(q[-1])
        K=detector_response(e,R,self.os,model_grid=self.x)[1][good]
        # Verify actual current prediction and a joint directional derivative.
        delta=K@p-self.integrate(p,e,R)[good]
        if np.max(abs(delta))>5e-6 or np.sqrt(np.mean(delta**2))>1e-6: raise RuntimeError(f"Exposure {i} sparse/fast prediction mismatch")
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
            if mismatch>1e-5: raise RuntimeError(f"Shared derivative mismatch {mismatch:g}")
        V=V[:,(v>lo+1e-7)&(v<hi-1e-7)]
        if V.shape[1]:
            U,s,_=np.linalg.svd(V,full_matrices=False); Q=U[:,s>max(1e-12,s[0]*1e-10)]
        else: Q=np.empty((len(r),0))
        return q,r,A,Q

def regularization(M,ids,lam,anchor,hybrid_sigma,empirical_penalty):
    N=int(M.g[ids].sum()); raw=np.zeros(M.ns)
    # Geometric support independent of fitted spectra. Nominal wavelengths
    # and flat unit transmission used for all three atmosphere models.
    for i in ids:
        e=M.native(i,np.zeros(3)); K=detector_response(e,M.R0,M.os,model_grid=M.x)[1]
        g=M.g[i,:K.shape[0]]
        A=(K[g]@M.B[i]).multiply(M.w[i,:K.shape[0]][g,None])
        raw+=np.asarray(A.power(2).sum(axis=0)).ravel()
    ref=float(np.median(raw[raw>0])); covered=np.flatnonzero(raw>=.01*ref)
    weak=np.clip(1-raw/(.01*ref),0,1); weak[covered[0]:covered[-1]+1]=0
    Ls=sparse.vstack((np.sqrt(N*lam/(M.ns-2))*second(M.ns),
        sparse.eye(M.ns)*np.sqrt(N*1e-10/M.ns),
        sparse.csr_matrix(np.full((1,M.ns),np.sqrt(N)/M.ns)),
        sparse.diags(np.sqrt(anchor*ref*weak))),format="csr")
    if M.mode=="physical": return Ls,raw/ref
    if M.mode=="hybrid":
        L=sparse.vstack((sparse.eye(M.nt0)/hybrid_sigma,second(M.nt0)*4/hybrid_sigma),format="csr")
        return sparse.block_diag((Ls,L,L),format="csr"),raw/ref
    # Nonnegative empirical tau with weak proper amplitude prior; column
    # and grey continuum conventions are prior dependent.
    Lt=sparse.vstack((np.sqrt(N*empirical_penalty/(M.nt0-2))*second(M.nt0),
        sparse.eye(M.nt0)*.1),format="csr")
    return sparse.block_diag((Ls,Lt),format="csr"),raw/ref

def optimize(M,ids,z,q,L,out,iterations,resume):
    from .observational_empirical_tellurics import profile
    cp=out/"accepted.npz"; h=[]; j0=0; damping=1e-3
    if resume and cp.exists():
        with np.load(cp,allow_pickle=False) as f:
            z,q=f["z"],f["q"]; j0=int(f["iteration"]); h=json.loads(str(f["history"])); damping=float(f["damping"])
    def save(j):
        tmp=cp.with_suffix(".tmp")
        with tmp.open("wb") as f: np.savez_compressed(f,z=z,q=q,iteration=j,history=json.dumps(h),damping=damping)
        tmp.replace(cp); atomic_json(out/"history.json",h)
    M.check_id=int(ids[0]); status="iteration_limit"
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
        if mismatch>1e-8: raise RuntimeError("Projected curvature mismatch")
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
