"""Accelerated S06 kernels. Same objective, quadrature and stationarity checks."""
import time,threading,json
from concurrent.futures import ThreadPoolExecutor
from collections import OrderedDict
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline,CubicSpline
from scipy.signal import fftconvolve
from scipy.special import ndtr
from scipy.optimize import least_squares
from scipy.linalg import cho_factor,cho_solve
from .observational_sim07 import Model,dense_box,kkt,pixel_average,edge_derivative
from .observing.native_pixel_forward import C
from .observing.native_linear import detector_response
from .observational_calibration_screen import SQ

def fast_detector(edges,R,x):
    e=np.asarray(edges,float)
    if e.ndim!=1 or len(e)<2 or not np.isfinite(e).all() or np.any(e<=0) or np.any(np.diff(e)<=0) or not np.isfinite(R) or R<=0:
        raise ValueError("Invalid detector edges/resolution")
    le=np.log(e); sig=1/(R*SQ)
    if x[0]>le[0]-9*sig+1e-14 or x[-1]<le[-1]+9*sig-1e-14:
        raise ValueError("Model grid does not cover detector")
    lo=np.searchsorted(x,le[:-1]-8*sig); hi=np.searchsorted(x,le[1:]+8*sig,side="right")
    counts=hi-lo; indptr=np.r_[0,np.cumsum(counts)]
    cols=np.empty(indptr[-1],dtype=np.int32); vals=np.empty(indptr[-1]); dx=x[1]-x[0]
    for i in range(0,len(counts),64):
        j=min(i+64,len(counts)); n=counts[i:j]
        ix=lo[i:j,None]+np.arange(int(n.max()))[None,:]; good=ix<hi[i:j,None]
        u=x[np.minimum(ix,len(x)-1)]
        a=le[i:j,None]; b=le[i+1:j+1,None]
        lower=(a-u-sig**2)/sig; upper=(b-u-sig**2)/sig
        prob=np.where(lower>0,ndtr(-lower)-ndtr(-upper),ndtr(upper)-ndtr(lower))
        w=dx*np.exp(u-a+sig**2/2)*prob/np.expm1(b-a)
        w=np.where(good,w,0.); w/=w.sum(axis=1,keepdims=True)
        cols[indptr[i]:indptr[j]]=ix[good]; vals[indptr[i]:indptr[j]]=w[good]
    return sparse.csr_matrix((vals,cols,indptr),shape=(len(e)-1,len(x)))

class CachedBasis:
    def __init__(self,M): self.M=M
    def __getitem__(self,i):
        M=self.M
        return M.cached("star",i,lambda:(BSpline.design_matrix(M.x-np.log1p(M.d["rv"][i]/C),M.sk,3)@M.mix).tocsr())

class FastModel(Model):
    def __init__(self,*args,workers=4,cache_mb=512,**kwargs):
        super().__init__(*args,**kwargs)
        if self.mode!="hybrid" or self.nq!=3: raise ValueError("Fast kernel supports hybrid scalar throughput only")
        self.workers=int(workers); self.cache_bytes=int(cache_mb*1024**2)
        self._cache=OrderedDict(); self._cache_size=0; self._cache_lock=threading.Lock()
        self._counter_lock=threading.Lock(); self._local=threading.local()
        self.B=CachedBasis(self)
        self._pool=ThreadPoolExecutor(max_workers=self.workers)
        self.timings=[]
    def cached(self,kind,i,builder):
        key=(kind,int(i))
        with self._cache_lock:
            hit=self._cache.get(key)
            if hit is not None:
                self._cache.move_to_end(key); return hit[0]
        val=builder()
        size=val.data.nbytes+val.indices.nbytes+val.indptr.nbytes
        with self._cache_lock:
            if key in self._cache: return self._cache[key][0]
            if size<=self.cache_bytes:
                while self._cache and self._cache_size+size>self.cache_bytes:
                    _,(_,n)=self._cache.popitem(last=False); self._cache_size-=n
                self._cache[key]=(val,size); self._cache_size+=size
        return val
    def planet_basis(self,i):
        return self.cached("planet",i,lambda:super(FastModel,self).planet_basis(i))
    def batch_columns(self,p,dr,we,le,R):
        sig=1/(R*SQ); radius=int(np.ceil(9*sig/self.dx))
        u=np.arange(-radius,radius+1)*self.dx/sig
        kernel=np.exp(-.5*u*u); kernel/=kernel.sum()
        deriv=kernel*(np.sum(kernel*u*u)-u*u)
        f=np.stack((-p*dr,-p*we,p))
        kernels=np.stack((kernel,kernel,deriv))
        sm=fftconvolve(f,kernels,mode="same",axes=-1)
        x=self.x-self.mid
        # Use the exact existing stable pixel averaging implementation.
        # CubicSpline vector output is handled one column at a time below.
        return np.stack([pixel_average(CubicSpline(x,sm[j]*np.exp(x)),le) for j in range(3)])
    def rows(self,ids,z,q,design):
        mults=(np.exp(self.T@z[self.ns:self.ns+self.nt0]),np.exp(self.T@z[self.ns+self.nt0:self.ns+self.nt]))
        def call(i):
            self._local.mults=mults
            return self.row(int(i),z,q[i],True,design=design)
        ids=np.asarray(ids,int)
        for start in range(0,len(ids),self.workers*2):
            batch=ids[start:start+self.workers*2]
            for i,res in zip(batch,self._pool.map(call,batch)):
                yield i,res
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
        mults=self._local.mults
        free=np.arange(len(q)) if self.mode!="empirical" else np.delete(np.arange(len(q)),1)
        if getattr(self,"fixed_resolution",False): free=free[free!=len(q)-1]
        free=free[~np.isin(free,self.fixed_indices)]
        lo=self.ql[free]; hi=self.qh[free]
        fixed=q.copy(); fixed[self.fixed_indices]=0.
        if getattr(self,"fixed_resolution",False): fixed[-1]=0.
        if self.mode=="empirical": fixed[1]=0.
        def unpack(v):
            a=fixed.copy(); a[free]=v; return a
        cache_v=None; cache=None
        def evaluate(v):
            nonlocal cache_v,cache
            if cache_v is not None and np.array_equal(v,cache_v): return cache
            a=unpack(v)
            _,dr,we,_,f=self.terms(i,z,a,S,mults); p=S*f
            le=self.centered_edges(i,a[self.nq:]); R=self.R0*np.exp(a[-1])
            sig=1/(R*SQ)
            if le[0]-9*sig<self.x[0]-self.mid or le[-1]+9*sig>self.x[-1]-self.mid:
                raise ValueError("Insufficient convolution padding")
            spl=self.flux_spline(p,R)
            pred=pixel_average(spl,le)
            r=(pred[good]*self.blaze[i,:n][good]-y)*w
            cache_v=v.copy(); cache=(r,dr,we,p,le,R,spl,pred)
            return cache
        def residual(v):
            return evaluate(v)[0]
        jac_v=None; jac_value=None
        def jac(v):
            nonlocal jac_v,jac_value
            if jac_v is not None and np.array_equal(v,jac_v): return jac_value
            _,dr,we,p,le,R,spl,pred=evaluate(v)
            batch=self.batch_columns(p,dr,we,le,R)
            nominal=np.log(self.edges[i][np.isfinite(self.edges[i])])-self.mid
            cols=[batch[0],batch[1],pred,
                  edge_derivative(spl,le,np.ones_like(le)/C,pred),
                  edge_derivative(spl,le,nominal/self.half/C,pred),batch[2]]
            jac_v=v.copy(); jac_value=np.column_stack([cols[j][good] for j in free])*self.blaze[i,:n][good,None]*w[:,None]
            return jac_value
        v=np.clip(fixed[free],lo,hi)
        # A small warm-start GN solve usually suffices after the first outer
        # step. Retain the original least-squares fallback and certificate.
        for _ in range(4):
            r=residual(v); V=jac(v)
            scale=np.maximum(np.linalg.norm(V,axis=0),1e-12)
            W=V/scale; grad=W.T@r
            if kkt(v,grad,lo,hi)<=1e-4: break
            step,_,_=fast_box(W.T@W,grad,(lo-v)*scale,(hi-v)*scale)
            for alpha in (1.,.5,.25,.125):
                trial=np.clip(v+alpha*step/scale,lo,hi); rt=residual(trial)
                if (rt-r)@(rt+r)<0:
                    v=trial; break
            else: break
        r=residual(v); V=jac(v)
        ans_message="warm GN"
        if kkt(v,(V.T@r)/np.maximum(np.linalg.norm(V,axis=0),1e-12),lo,hi)>1e-4:
            ans=least_squares(residual,v,jac=jac,bounds=(lo,hi),x_scale="jac",
                ftol=1e-12,xtol=1e-12,gtol=1e-9,max_nfev=150)
            v=ans.x.copy(); ans_message=str(ans.message)
        # Polish the small bounded nuisance problem in scaled coordinates.
        # Acceptance uses the actual nonlinear objective, not the quadratic.
        for polish in range(25):
            r=residual(v); V=jac(v)
            scale=np.maximum(np.linalg.norm(V,axis=0),1e-12)
            W=V/scale; grad=W.T@r
            lower=(lo-v)*scale; upper=(hi-v)*scale
            err=kkt(v,grad,lo,hi)
            if err<=1e-4: break
            step,_,_=fast_box(W.T@W,grad,lower,upper)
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
            step,_,_=fast_box(W.T@W,grad,(lo-v)*scale,(hi-v)*scale)
            decrease=float(-2*grad@step-np.sum((W@step)**2))
            certificate=kkt(step,W.T@(r+W@step),(lo-v)*scale,(hi-v)*scale)
            if certificate<=1e-4 and -1e-10<=decrease<=1e-7:
                with self._counter_lock:
                    self.marginal_count+=1
                    self.marginal_max=max(self.marginal_max,decrease)
                err=0.
        if not np.isfinite(err) or err>1e-4:
            raise RuntimeError(f"Exposure {i} nuisance fit uncertified after polish: {err:g}; {ans_message}; gradient={(V.T@r/scale).tolist()}; parameters={q.tolist()}")
        if not design: return q,r,None,None
        S,dr,we,a,f=self.terms(i,z,q,S,mults); p=S*f
        e=self.native(i,q[self.nq:]); R=self.R0*np.exp(q[-1])
        K=fast_detector(e,R,self.x)[good].multiply(self.blaze[i,:n][good,None]).tocsr()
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


    def close(self): self._pool.shutdown(wait=True)

def assemble(M,ids,z,q,L,noise=False):
    need_noise=bool(noise and np.any(M.g[ids]&(M.d["sigma"][ids]/M.norm<1e-6)))
    n=len(z); H=np.zeros((n,n)); G=np.zeros_like(H) if need_noise else None
    grad=np.zeros(n); cost=float(np.sum((L@z)**2)); q=q.copy()
    Vlist=[]; Wlist=[]; Jlist=[]; tic=time.monotonic()
    def flush():
        if not Vlist: return
        V=np.concatenate(Vlist,axis=1)
        H[:]-=V@V.T
        if need_noise:
            W=np.concatenate(Wlist,axis=1); J=np.concatenate(Jlist,axis=1)
            cross=W@V.T; G[:]+=-cross-cross.T+J@V.T
        Vlist.clear(); Wlist.clear(); Jlist.clear()
    for i,(qi,r,A,Q) in M.rows(ids,z,q,True):
        q[i]=qi; V=np.asarray(A.T@Q)
        S=(A.T@A).tocoo(); np.add.at(H,(S.row,S.col),S.data)
        grad+=np.asarray(A.T@r).ravel()-V@(Q.T@r)
        cost+=float(r@r); Vlist.append(V)
        if need_noise:
            ratio=(M.d["sigma"][i,M.g[i]]/M.norm*M.w[i,M.g[i]])**2
            S=(A.T@A.multiply(ratio[:,None])).tocoo(); np.add.at(G,(S.row,S.col),S.data)
            Wlist.append(np.asarray(A.T@(ratio[:,None]*Q)))
            Jlist.append(V@(Q.T@(ratio[:,None]*Q)))
        if len(Vlist)>=16: flush()
    flush()
    M.timings.append(dict(stage="assemble",noise=noise,exposures=len(ids),seconds=time.monotonic()-tic))
    print(json.dumps(M.timings[-1]),flush=True)
    H=(H+H.T)/2
    # If the numerical sigma floor is inactive, true whitened noise is
    # identity, so the projected detector-noise normal matrix equals H.
    if noise: G=(G+G.T)/2 if need_noise else H.copy()
    return cost,q,H,grad,G

def objective(M,ids,z,q,L):
    q=q.copy(); cost=float(np.sum((L@z)**2)); tic=time.monotonic()
    for i,(qi,r,_,_) in M.rows(ids,z,q,False):
        q[i]=qi; cost+=float(r@r)
    M.timings.append(dict(stage="objective",exposures=len(ids),seconds=time.monotonic()-tic))
    print(json.dumps(M.timings[-1]),flush=True)
    return cost,q

def check_kernels(M,z,q,i):
    S,dr,we,a,f=M.terms(i,z,q[i]); p=S*f
    le=M.centered_edges(i,q[i,M.nq:]); R=M.R0*np.exp(q[i,-1])
    K0=detector_response(M.native(i,q[i,M.nq:]),R,M.os,model_grid=M.x)[1]
    K=fast_detector(M.native(i,q[i,M.nq:]),R,M.x)
    delta=K-K0
    kerr=float(np.max(np.abs(delta.data))) if delta.nnz else 0.
    fast=M.batch_columns(p,dr,we,le,R)
    slow=np.stack((M.stable_integrate(-p*dr,le,R),M.stable_integrate(-p*we,le,R),pixel_average(M.flux_spline(p,R,derivative=True),le)))
    ferr=float(np.max(abs(fast-slow)))
    if kerr>1e-12 or ferr>1e-8: raise RuntimeError(f"Fast kernel mismatch {kerr:g}, {ferr:g}")
    return dict(detector_kernel_max_abs=kerr,batched_derivative_max_abs=ferr)

def fast_box(H,g,lo,hi):
    """Exact free-block solution when feasible; original solver fallback.
    The caller still verifies the same undamped quadratic KKT certificate.
    """
    fixed=lo==hi; free=np.flatnonzero(~fixed)
    x=np.clip(np.zeros(len(g)),lo,hi); x[fixed]=lo[fixed]
    try:
        if len(free):
            rhs=-(g+H@x)[free]
            x[free]+=cho_solve(cho_factor(H[np.ix_(free,free)]),rhs)
        if np.all(x>=lo-1e-10) and np.all(x<=hi+1e-10):
            x=np.clip(x,lo,hi); err=kkt(x,H@x+g,lo,hi)
            if err<=1e-6: return x,[err],"direct free-block Cholesky"
    except np.linalg.LinAlgError:
        pass
    # For a bounded optimum, initialize at the clipped unconstrained
    # solution and polish on the active set before falling back.
    x=np.clip(x,lo,hi)
    for j in range(12):
        v=H@x+g; err=kkt(x,v,lo,hi)
        if err<=1e-6: return x,[err],"active-set Cholesky"
        active=fixed|((x<=lo+1e-8)&(v>=0))|((x>=hi-1e-8)&(v<=0))
        free=np.flatnonzero(~active)
        if not len(free): break
        try:
            step=np.zeros(len(g)); step[free]=cho_solve(cho_factor(H[np.ix_(free,free)]),-v[free])
        except np.linalg.LinAlgError: break
        for alpha in 2.**-np.arange(20):
            trial=np.clip(x+alpha*step,lo,hi); d=trial-x
            if v@d+.5*d@H@d<0:
                x=trial; break
        else: break
    return dense_box(H,g,lo,hi)
