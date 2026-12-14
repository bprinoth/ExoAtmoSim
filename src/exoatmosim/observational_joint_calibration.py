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
from scipy.signal import fftconvolve
from scipy.interpolate import CubicSpline
from .observational_calibration_screen import Screen,CAL_LO,CAL_HI,SQ
from .observational_extract import load,sha
from .observational_oot_diagnostics import atomic_json
from .observing.native_linear import stellar_knots,detector_response
from .observing.native_predictive import partitions
from .observing.native_pixel_forward import C
from .observational_telluric_performance import dense_box,kkt
from .observing.native_stable_integral import pixel_average,edge_derivative

def second(n):
    return sparse.diags([np.ones(n-2),-2*np.ones(n-2),np.ones(n-2)],[0,1,2],shape=(n-2,n),format="csr")

class Model(Screen):
    def __init__(self,edges,d,knots,c,norm,spec,master,os,mode,spacing,ts):
        # Screen supplies the verified fast quadrature and calibration convention.
        super().__init__(edges,d,knots,c,norm,spec,master,os,load_library=mode!="empirical")
        self.mode=mode; self.g=d["valid"].copy(); self.am=d["am"]
        self.sk=stellar_knots(self.x,d["rv"],spacing); self.ns=len(self.sk)-4
        self.tk=stellar_knots(self.x,np.zeros(1),ts); self.nt0=len(self.tk)-4
        self.nt=0 if mode=="physical" else self.nt0*(2 if mode=="hybrid" else 1)
        self.T=sparse.csr_matrix(BSpline.design_matrix(self.x,self.tk,3))
        self.B=[sparse.csr_matrix(BSpline.design_matrix(self.x-np.log1p(v/C),self.sk,3)) for v in d["rv"]]
        self.poly=np.vstack((np.ones(len(self.x)),self.poly))
        if mode!="empirical":
            self.base_d=PchipInterpolator(self.lw,self.dry,extrapolate=False)(self.x)
            self.base_w=PchipInterpolator(self.lw,self.wet,extrapolate=False)(self.x)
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
            if getattr(self,"separable_opacity",False):
                dry=self.am[i]*d*np.maximum(self.base_d,0.)
                wet=self.am[i]*w*np.maximum(self.base_w,0.)
            else:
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
    def centered_edges(self,i,cal):
        nominal=self.edges[i]; nominal=nominal[np.isfinite(nominal)]
        x=np.log(nominal)-self.mid
        return x+(cal[0]+cal[1]*x/self.half)/C
    def flux_spline(self,f,R,derivative=False):
        sig=1/(R*SQ); radius=int(np.ceil(9*sig/self.dx))
        u=np.arange(-radius,radius+1)*self.dx/sig
        kernel=np.exp(-.5*u*u); kernel/=kernel.sum()
        if derivative: kernel=kernel*(np.sum(kernel*u*u)-u*u)
        smooth=fftconvolve(f,kernel,mode="same")
        x=self.x-self.mid
        return CubicSpline(x,smooth*np.exp(x))
    def stable_integrate(self,f,le,R):
        sig=1/(R*SQ)
        if le[0]-9*sig<self.x[0]-self.mid or le[-1]+9*sig>self.x[-1]-self.mid:
            raise ValueError("Insufficient convolution padding")
        return pixel_average(self.flux_spline(f,R),le)
    def prediction(self,i,z,q,S=None,mults=None):
        S,dr,we,a,f=self.terms(i,z,q,S,mults)
        le=self.centered_edges(i,q[self.nq:]); R=self.R0*np.exp(q[-1])
        return self.stable_integrate(S*f,le,R)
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
                    nominal=self.centered_edges(i,np.zeros(3))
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
        if getattr(M,"separable_opacity",False):
            # Proper reference-centering prior, not an extra observation.
            # The constant correction is exactly exchangeable with log column
            # in the separable forward model. The amplitude prior plus this
            # explicit mean prior selects a reference scale in the interior.
            L=sparse.vstack((L,sparse.csr_matrix(np.full((1,M.nt0),1./(.01*M.nt0)))),format="csr")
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
    if z.shape!=(M.ns+M.nt,) or q.shape!=(len(M.y),M.nq+3) or not np.isfinite(z).all() or not np.isfinite(q).all(): raise ValueError("Invalid checkpoint shape or values")
    if np.any(z<M.zlo-1e-12) or np.any(z>M.zhi+1e-12): raise ValueError("Checkpoint outside shared coefficient bounds")
    z=np.clip(z,M.zlo,M.zhi)
    if not cp.exists(): save(0)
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

def validation(M,z,q,ids,score,train):
    rows=[]; spectra=[]
    for i in ids:
        i=int(i); n=int(np.isfinite(M.edges[i]).sum()-1)
        good=M.g[i,:n]; hold=good&score[i,:n]; cal=good&~score[i,:n]
        if min(hold.sum(),cal.sum())<10: raise ValueError("Insufficient calibration or scoring pixels")
        prior=np.median(q[train[M.d["seed"][train]==M.d["seed"][i]]],axis=0)
        qi,*_=M.row(i,z,prior,mask=~score[i],design=False)
        pred=M.prediction(i,z,qi); y=M.y[i,:n]; w=M.w[i,:n]
        S,dr,we,a,f=M.terms(i,z,qi)
        e=M.native(i,qi[M.nq:]); R=M.R0*np.exp(qi[-1])
        tell=M.integrate(np.exp(-dr-we),e,R)
        star=M.integrate(S,e,R)
        throughput=M.integrate(a,e,R)
        res=(y-pred)*w
        rows.append(dict(exposure=int(M.d["exposure"][i]),night=int(M.d["seed"][i]),id=i,q=qi.tolist(),
            score_chi2=float(res[hold]@res[hold]),score_count=int(hold.sum()),score_squared_flux=float(np.sum((y-pred)[hold]**2)),
            calibration_bounds=int(np.sum((qi[M.nq:]<=CAL_LO+1e-7)|(qi[M.nq:]>=CAL_HI-1e-7))),
            atmosphere_bounds=int(np.sum(((qi[:2]<=M.ql[:2]+1e-7)|(qi[:2]>=M.qh[:2]-1e-7))[:1 if M.mode=="empirical" else 2]))))
        spectra.append(dict(wavelength=(e[1:]+e[:-1])/2,y=y,pred=pred,z=res,hold=hold,good=good,T=tell,S=star,A=throughput))
    def agg(rr):
        n=sum(r["score_count"] for r in rr)
        return dict(chi2_per_valid=sum(r["score_chi2"] for r in rr)/n,valid=n,
            rms_ppm=1e6*np.sqrt(sum(r["score_squared_flux"] for r in rr)/n))
    by=[dict(night=int(n),**agg([r for r in rows if r["night"]==n])) for n in np.unique(M.d["seed"][ids])]
    return dict(pooled=agg(rows),by_night=by,balanced=float(np.mean([r["chi2_per_valid"] for r in by]))),rows,spectra

def atlas(M,z,q,train,rows,spectra,relative,out,status):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x=np.linspace(M.sk[3],M.sk[-4],8*M.ns); w=np.exp(x)
    B=BSpline.design_matrix(x,M.sk,3); s=B@np.exp(z[:M.ns])
    sb=gaussian_filter1d(s,1/(M.R0*SQ)/(x[1]-x[0]))
    fig,ax=plt.subplots(4,1,figsize=(14,11),layout="constrained")
    ax[0].plot(w,s,label="Intrinsic"); ax[0].plot(w,sb,label="Nominal LSF"); ax[0].set(ylim=(0,2),ylabel="Stellar flux"); ax[0].legend()
    ax[1].plot(w,s-sb); ax[1].set_ylabel("Intrinsic minus broadened")
    ax[2].plot(w,np.maximum(B@relative,1e-4)); ax[2].set(yscale="log",ylabel="Relative geometric support")
    if M.mode=="hybrid":
        ax[3].plot(np.exp(M.x),np.exp(M.T@z[M.ns:M.ns+M.nt0]),label="Dry multiplier")
        ax[3].plot(np.exp(M.x),np.exp(M.T@z[M.ns+M.nt0:]),label="Wet multiplier"); ax[3].legend(); ax[3].set_ylabel("Opacity multiplier")
    elif M.mode=="empirical":
        ax[3].plot(np.exp(M.x),M.T@z[M.ns:]); ax[3].set_ylabel("Empirical reference optical depth")
    else:
        ax[3].plot(np.exp(M.x),M.base_d,label="Dry library"); ax[3].plot(np.exp(M.x),M.base_w,label="Wet library"); ax[3].legend(); ax[3].set_ylabel("Reference optical depth")
    for a in ax[:3]: a.set_xlabel("Stellar rest vacuum nm")
    ax[3].set_xlabel("Observer vacuum nm"); fig.suptitle(M.mode+" | "+status)
    fig.savefig(out/"stellar_and_telluric_spectra.png",dpi=150); plt.close(fig)
    # Actual intrinsic absorption components, with physical/hybrid comparisons
    # at identical atmospheric columns and airmass. Separate convolution is
    # for display only; predictions always convolve the product.
    fig,ax=plt.subplots(4,1,figsize=(14,11),layout="constrained",sharex=True)
    wave=np.exp(M.x)
    nights=np.unique(M.d["seed"])
    for n in nights:
        ii=train[M.d["seed"][train]==n]; i=int(ii[len(ii)//2]); qi=np.median(q[ii],axis=0)
        _,dr,we,_,_=M.terms(i,z,qi)
        sig=1/(M.R0*np.exp(qi[-1])*SQ)/M.dx
        ax[0].plot(wave,dr,lw=.7,label=f"N{n} fitted column 1")
        ax[1].plot(wave,we,lw=.7,label=f"N{n} fitted column 2")
        if M.mode!="empirical":
            zref=z.copy()
            if M.mode=="hybrid": zref[M.ns:]=0.
            _,dref,wref,_,_=M.terms(i,zref,qi)
            ax[0].plot(wave,dref,lw=.6,ls="--",alpha=.7,label=f"N{n} library")
            ax[1].plot(wave,wref,lw=.6,ls="--",alpha=.7,label=f"N{n} library")
            ax[3].plot(wave,gaussian_filter1d(np.exp(-dref-wref),sig),lw=.6,ls="--",label=f"N{n} library")
        ax[2].plot(wave,np.exp(-dr-we),lw=.7,label=f"N{n}")
        ax[3].plot(wave,gaussian_filter1d(np.exp(-dr-we),sig),lw=.8,label=f"N{n} fitted")
    ax[0].set_ylabel("Column 1 optical depth")
    ax[1].set_ylabel("Column 2 optical depth (unused if empirical)")
    ax[2].set_ylabel("Intrinsic transmission")
    ax[3].set(xlabel="Observer vacuum nm",ylabel="LSF-broadened transmission")
    for a in ax: a.legend(ncol=3,fontsize=8)
    fig.suptitle("Fitted optical-depth components | representative training conditions")
    fig.savefig(out/"telluric_components.png",dpi=150); plt.close(fig)
    nights=np.unique(M.d["seed"])
    for label,lo,hi in [("full",w[0],w[-1]),("2261.5",2261.15,2261.85),("2268.3",2267.8,2268.8),("2274.5",2274.15,2274.85)]:
        fig,ax=plt.subplots(5,1,figsize=(15,12),sharex=True,layout="constrained")
        ax[0].plot(w,s,lw=.7,label="Intrinsic"); ax[0].plot(w,sb,lw=1,label="Broadened"); ax[0].set(ylim=(0,2),ylabel="Stellar flux"); ax[0].legend()
        ax[1].plot(w,s-sb,lw=.7); ax[1].set_ylabel("Intrinsic − broadened")
        for n in nights:
            jj=[j for j,r in enumerate(rows) if r["night"]==n]; j=jj[len(jj)//2]; rr=rows[j]; v=spectra[j]
            wd=v["wavelength"]/(1+M.d["rv"][rr["id"]]/C); g=v["good"]; h=v["hold"]
            ax[2].plot(wd,v["T"],label=f"N{n}",lw=.7)
            line,=ax[3].plot(wd,np.where(g,v["y"],np.nan),label=f"N{n} observed",lw=.7)
            ax[3].plot(wd,np.where(g,v["pred"],np.nan),color=line.get_color(),ls="--",lw=.8)
            ax[4].plot(wd[h],v["z"][h],".",ms=2,label=f"N{n}")
        ax[2].set_ylabel("Pixel telluric transmission"); ax[2].legend()
        ax[3].set_ylabel("Normalized detector flux"); ax[3].legend(ncol=3)
        ax[4].axhline(0,color="k",lw=.5); ax[4].set(xlabel="Stellar rest vacuum nm",ylabel="Held-out residual / sigma",xlim=(lo,hi)); ax[4].legend()
        fig.suptitle(M.mode+" | "+status+" | validation")
        fig.savefig(out/f"spectral_atlas_{label}.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(len(nights),1,figsize=(14,3*len(nights)),squeeze=False,layout="constrained")
    for a,n in zip(ax[:,0],nights):
        for j,k in enumerate([k for k,r in enumerate(rows) if r["night"]==n]):
            v=spectra[k]; h=v["hold"]
            im=a.scatter(v["wavelength"][h],np.full(h.sum(),j),c=v["z"][h],s=2,vmin=-5,vmax=5,cmap="RdBu_r",rasterized=True)
        a.set(title=f"Night {n}",xlabel="Corrected observer vacuum nm",ylabel="Validation exposure")
        fig.colorbar(im,ax=a,label="Residual / sigma")
    fig.savefig(out/"heldout_residual_map.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(7,len(nights),figsize=(15,15),squeeze=False,layout="constrained")
    for j,n in enumerate(nights):
        tr=train[M.d["seed"][train]==n]; rr=[r for r in rows if r["night"]==n]
        for qq,e,style in [(q[tr],M.d["exposure"][tr],".-"),(np.array([r["q"] for r in rr]),np.array([r["exposure"] for r in rr]),"x")]:
            vals=[np.exp(qq[:,0]),np.exp(qq[:,1]),np.exp(qq[:,2]),qq[:,M.nq],qq[:,M.nq+1],M.R0*np.exp(qq[:,-1])]
            for k,(v,label) in enumerate(zip(vals,("Column 1","Column 2 (unused if empirical)","Scalar throughput","Offset km/s","Stretch km/s","Resolving power"))):
                ax[k,j].plot(e,v,style,ms=3); ax[k,j].set_ylabel(label)
        vr=np.array([r["q"] for r in rr]); ix=slice(None,None,max(1,len(M.x)//2000)); pol=M.poly[:,ix]
        shapes=np.exp(vr[:,2:M.nq]@pol); a,b,c=np.percentile(shapes,[5,50,95],axis=0)
        ax[6,j].plot(np.exp(M.x[ix]),b); ax[6,j].fill_between(np.exp(M.x[ix]),a,c,alpha=.15)
        ax[6,j].set(xlabel="Observer vacuum nm",ylabel="Throughput")
        ax[0,j].set_title(f"Night {n}")
    fig.suptitle("Training (dots) and validation calibration (crosses)")
    fig.savefig(out/"atmosphere_and_calibration.png",dpi=150); plt.close(fig)

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True,help="REAL01c model selection directory")
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--models",nargs="+",choices=["physical","hybrid","empirical"],default=["physical","hybrid","empirical"])
    p.add_argument("--iterations",type=int,default=40)
    p.add_argument("--telluric-spacing",type=float,default=3.)
    p.add_argument("--hybrid-sigma",type=float,default=1.)
    p.add_argument("--empirical-penalty",type=float,default=10.)
    p.add_argument("--stellar-spacing",type=float)
    p.add_argument("--stellar-penalty",type=float)
    p.add_argument("--resume",action="store_true"); a=p.parse_args(argv)
    if a.iterations<1 or min(a.telluric_spacing,a.hybrid_sigma,a.empirical_penalty)<=0: raise ValueError("Invalid settings")
    source=a.source.resolve(); out=a.output.resolve()
    if source==out or source in out.parents or out in source.parents: raise ValueError("Separate output required")
    settings=json.loads((source/"settings.json").read_text())
    sel=json.loads((source/"summary.json").read_text())["selected"]
    if not sel["eligible"] or sel["status"]!="stationarity_verified": raise ValueError("Require certified REAL01c winner")
    state=source/sel["name"]/"fit.npz"
    if sha(state)!=sel["fit_sha256"]: raise ValueError("Selected fit changed")
    old=Path(settings["source"]); manifest=old/"extraction_manifest.json"
    if sha(manifest)!=settings["manifest_sha256"]: raise ValueError("Manifest changed")
    plan=json.loads(manifest.read_text()); cfg=plan["config"]; master=Path(plan["master"])
    if any(v!="empirical" for v in a.models) and sha(master)!=plan["master_sha256"]: raise ValueError("Master changed")
    for path,digest in plan["input_sha256"].items():
        if sha(Path(path))!=digest: raise ValueError(f"Input changed: {path}")
    k=settings["segment"]; warm=old/f"selection_{k:02d}"/"selected_training.npz"
    if sha(warm)!=settings["warm_sha256"]: raise ValueError("Training normalization changed")
    with np.load(warm,allow_pickle=False) as f: norm=float(f["normalization"])
    with np.load(state,allow_pickle=False) as f: knots,c,q0=f["knots"],f["c"],f["q"]
    edges,d=load([Path(v) for v in plan["observations"]],cfg,k)
    oot=np.flatnonzero(d["weight"]==0)
    if edges.ndim==2: edges=edges[oot]
    d={k:v[oot] for k,v in d.items()}
    train,val,test,score=partitions(d["seed"],d["exposure"],d["weight"],d["y"].shape[1])
    for key,v in (("train",train),("validation",val),("reserved_test",test)): np.testing.assert_array_equal(settings[key],v)
    spec=sel["spec"]; spacing=a.stellar_spacing or spec["spacing"]; lam=a.stellar_penalty or spec["lam"]
    if min(spacing,lam)<=0: raise ValueError("Invalid stellar settings")
    out.mkdir(parents=True,exist_ok=a.resume)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    meta=dict(version=4,source=str(source),source_summary_sha256=sha(source/"summary.json"),manifest_sha256=sha(manifest),fit_sha256=sha(state),
        models=a.models,iterations=a.iterations,stellar_spacing=spacing,stellar_penalty=lam,telluric_spacing=a.telluric_spacing,hybrid_sigma=a.hybrid_sigma,
        empirical_penalty=a.empirical_penalty,anchor=spec["anchor"],train=train.tolist(),validation=val.tolist(),reserved_test=test.tolist(),
        calibration_bounds=[CAL_LO.tolist(),CAL_HI.tolist()],limitations="Same OOT partition; reused validation, no planet. Empirical single component, independent flat spectral initialization. Hybrid multiplicative wet/dry corrections cannot add absent lines. Gaussian LSF and calibration priors/bounds are exploratory. Stellar support uses nominal geometric coverage, not fitted flux. Fixed regularization grid per run.")
    if (out/"settings.json").exists():
        if json.loads((out/"settings.json").read_text())!=meta: raise ValueError("Resume settings changed")
    else: atomic_json(out/"settings.json",meta)
    records=[]; parent=None
    for mode in a.models:
        dest=out/mode; dest.mkdir(exist_ok=True)
        rp=dest/"result.json"; sp=dest/"fit.npz"
        if rp.exists():
            rec=json.loads(rp.read_text())
            if sha(sp)!=rec["fit_sha256"]: raise ValueError("Completed fit changed")
            records.append(rec)
            if mode=="physical" and rec["status"]=="stationarity_verified":
                with np.load(sp,allow_pickle=False) as f: parent=(f["stellar_knots"],f["z"],f["q"])
            continue
        M=Model(edges,d,knots,c,norm,spec,master,cfg["oversampling"],mode,spacing,a.telluric_spacing)
        if mode=="empirical":
            z=np.r_[np.zeros(M.ns),np.full(M.nt,.05)]; q=np.zeros((len(d["seed"]),M.nq+3))
            # Only data-derived scalar throughput initializations.
            for i in train:
                med=float(np.median(M.y[i,M.g[i]]))
                q[i,2]=np.log(max(med,1e-4))
        elif mode=="hybrid" and parent is not None:
            np.testing.assert_array_equal(M.sk,parent[0])
            z=np.r_[parent[1][:M.ns],np.zeros(M.nt)]; q=parent[2].copy()
        else:
            x=np.linspace(M.sk[3],M.sk[-4],8*M.ns)
            B=BSpline.design_matrix(x,M.sk,3); y=BSpline(knots,c,3)(np.clip(x,knots[3],knots[-4]))
            ans=lsq_linear(B,y,bounds=(1e-4,20.),tol=1e-12,lsmr_tol=1e-12,max_iter=200)
            if not ans.success: raise RuntimeError("Warm stellar reprojection failed")
            z=np.r_[np.log(ans.x),np.zeros(M.nt)]
            q=np.zeros((len(d["seed"]),M.nq+3)); q[train,:M.nq]=q0[train]
        L,relative=regularization(M,train,lam,spec["anchor"],a.hybrid_sigma,a.empirical_penalty)
        print("Starting",mode,"stellar/telluric coefficients",M.ns,M.nt,flush=True)
        try:
            z,q,h,status=optimize(M,train,z,q,L,dest,a.iterations,a.resume)
            np.savez_compressed(sp,z=z,q=q,stellar_knots=M.sk,telluric_knots=M.tk,relative_support=relative)
            v,rows,spectra=validation(M,z,q,val,score,train)
            atomic_json(dest/"validation_exposures.json",rows)
            atlas(M,z,q,train,rows,spectra,relative,dest,status)
            active=np.sum((z[:M.ns]<=M.zlo[:M.ns]+1e-8)|(z[:M.ns]>=M.zhi[:M.ns]-1e-8))
            calbounds=np.sum((q[train,M.nq:]<=CAL_LO+1e-7)|(q[train,M.nq:]>=CAL_HI-1e-7),axis=0)
            qbounds=np.sum((q[train,:M.nq]<=M.ql[:M.nq]+1e-7)|(q[train,:M.nq]>=M.qh[:M.nq]-1e-7),axis=0)
            opacity_lower=int(np.sum(z[M.ns:]<=M.zlo[M.ns:]+1e-8))
            opacity_upper=int(np.sum(z[M.ns:]>=M.zhi[M.ns:]-1e-8))
            vcal=sum(r["calibration_bounds"] for r in rows)
            vatm=sum(r["atmosphere_bounds"] for r in rows)
            rec=dict(mode=mode,status=status,validation=v,terminal=h[-1],stellar_bound_count=int(active),
                calibration_bound_counts=calbounds.tolist(),training_nuisance_bound_counts=qbounds.tolist(),
                validation_calibration_bound_count=vcal,validation_atmosphere_bound_count=vatm,
                opacity_lower_bound_count=opacity_lower,opacity_upper_bound_count=opacity_upper,
                fit_sha256=sha(sp),eligible=status=="stationarity_verified" and active==0 and not calbounds.any() and vcal==0 and opacity_upper==0)
            atomic_json(rp,rec); records.append(rec); atomic_json(out/"progress.json",records); print(json.dumps(rec),flush=True)
            if mode=="physical" and status=="stationarity_verified": parent=(M.sk.copy(),z.copy(),q.copy())
        except (RuntimeError,ValueError,np.linalg.LinAlgError) as exc:
            atomic_json(dest/"failure.json",dict(mode=mode,error=str(exc)))
            print("Candidate failed",mode,repr(exc),flush=True)
            records.append(dict(mode=mode,status="failed",error=str(exc),eligible=False)); atomic_json(out/"progress.json",records)
        del M; gc.collect()
    good=[r for r in records if r.get("eligible")]
    atomic_json(out/"summary.json",dict(candidates=records,selected=min(good,key=lambda r:r["validation"]["balanced"]) if good else None,limitations=meta["limitations"]))
    scored=[r for r in records if "validation" in r]
    if scored:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig,ax=plt.subplots(2,1,figsize=(11,8),layout="constrained")
        ax[0].bar([r["mode"] for r in scored],[r["validation"]["balanced"] for r in scored]); ax[0].set_ylabel("Night-balanced held-out chi-square / pixel")
        for r in scored: ax[1].plot([n["night"] for n in r["validation"]["by_night"]],[n["chi2_per_valid"] for n in r["validation"]["by_night"]],".-",label=r["mode"]+" "+r["status"])
        ax[1].set(xlabel="Night",ylabel="Held-out chi-square / pixel"); ax[1].legend()
        fig.savefig(out/"model_comparison.png",dpi=150); plt.close(fig)
    lock.close()

if __name__=="__main__": main()
