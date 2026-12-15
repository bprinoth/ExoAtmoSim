"""TSD01: instrumental-resolution OOT decomposition, inspired by
Piskunov, Rains & Boldt-Christmas, Transmission Spectroscopy Decomposition
(arXiv:2509.12737). Not a reproduction of their algorithm.

Multiply separately resolved components, integrate native pixels only.
No deconvolution, no planet, no intrinsic stellar warm start.
"""
import argparse,json,fcntl
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline,PchipInterpolator
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares,lsq_linear
from numpy.polynomial.legendre import leggauss
from .observational_resolution import inputs
from .observational_calibration_screen import Screen,CAL_LO,CAL_HI,SQ
from .observing.native_linear import stellar_knots
from .observing.native_pixel_forward import C
from .observational_oot_diagnostics import atomic_json
from .observational_planet_tests import save
from .observational_extract import sha
from .observational_telluric_performance import dense_box,kkt

class Resolved(Screen):
    def __init__(self,edges,d,norm,spec,master,os,spacing):
        edges=np.broadcast_to(edges,(len(d["seed"]),edges.shape[-1])) if edges.ndim==1 else edges
        x=np.log(np.array([np.nanmin(edges),np.nanmax(edges)]))
        # Flat placeholder only; never load previous intrinsic coefficients.
        k=stellar_knots(x,d["rv"],spacing)
        super().__init__(edges,d,k,np.ones(len(k)-4),norm,spec,master,os)
        self.k=stellar_knots(self.x,d["rv"],spacing); self.n=len(self.k)-4
        self.dr=np.maximum(PchipInterpolator(self.lw,self.dry)(self.x),0)
        self.we=np.maximum(PchipInterpolator(self.lw,self.wet)(self.x),0)
        self.sig=1/(self.R0*SQ*self.dx)
        self.lo=np.r_[self.loq,CAL_LO[:2]]; self.hi=np.r_[self.hiq,CAL_HI[:2]]
        self.nodes,self.weights=leggauss(8)
        self.geometry=[]
        for e in self.edges:
            z=np.log(e[np.isfinite(e)])-self.mid
            self.geometry.append(z)
    def transmission(self,i,q):
        td=self.d["am"][i]*np.exp(q[0])*self.dr
        tw=self.d["am"][i]*np.exp(q[1])*self.we
        return gaussian_filter1d(np.exp(-td-tw),self.sig,mode="nearest",truncate=9.)
    def design(self,i,q,components=False):
        z=self.geometry[i]; z=z+(q[-2]+q[-1]*z/self.half)/C
        # Gauss-Legendre integration in log wavelength with linear-lambda
        # Jacobian. No LSF convolution of the effective stellar spectrum.
        x=(z[1:]+z[:-1])[:,None]/2+np.diff(z)[:,None]/2*self.nodes
        wt=self.weights[None,:]*np.exp(x-x[:,:1]); wt/=wt.sum(axis=1,keepdims=True)
        xx=x.ravel()+self.mid
        T=self.transmission(i,q)
        t=np.interp(xx,self.x,T)
        a=np.exp(q[2]+q[3:self.nq]@self.polynomial(xx))
        B=sparse.csr_matrix(BSpline.design_matrix(xx-np.log1p(self.d["rv"][i]/C),self.k,3))
        m=len(z)-1
        W=sparse.csr_matrix(((wt.ravel()*t*a),(np.repeat(np.arange(m),len(self.nodes)),np.arange(xx.size))),shape=(m,xx.size))
        D=(W@B).tocsr()
        if components:
            return D,np.sum(wt*t.reshape(x.shape),axis=1),np.sum(wt*a.reshape(x.shape),axis=1),np.exp((z[1:]+z[:-1])/2+self.mid)
        return D
    def local(self,i,c,q,mask=None):
        n=len(self.geometry[i])-1; g=self.d["valid"][i,:n].copy()
        if mask is not None: g &= mask[:n]
        if g.sum()<10: raise ValueError("Insufficient calibration pixels")
        w=self.w[i,:n][g]; y=self.y[i,:n][g]
        def fun(v): return (self.design(i,v)[g]@c-y)*w
        def jac(v):
            cols=[]
            for j,h in enumerate(np.r_[np.full(self.nq,1e-4),.002,.002]):
                l=v.copy(); u=v.copy()
                l[j]=max(self.lo[j],l[j]-h); u[j]=min(self.hi[j],u[j]+h)
                cols.append((fun(u)-fun(l))/(u[j]-l[j]))
            return np.column_stack(cols)
        ans=least_squares(fun,np.clip(q,self.lo,self.hi),jac=jac,bounds=(self.lo,self.hi),x_scale="jac",
            ftol=1e-10,xtol=1e-10,gtol=1e-8,max_nfev=100)
        v=ans.x; r=fun(v); J=jac(v); grad=J.T@r
        grad[((v<=self.lo+1e-7)&(grad>0))|((v>=self.hi-1e-7)&(grad<0))]=0
        err=float(np.max(abs(grad)/np.maximum(np.linalg.norm(J,axis=0),1e-12)))
        if not ans.success or not np.isfinite(err) or err>=.05:
            raise RuntimeError(f"Exposure {i} local diagnostic convergence failed: {err:g}")
        return v,float(r@r),err
    def configure_support(self,ids):
        # Fixed, nominal geometry only; never use flux or planet truth.
        raw=np.zeros(self.n)
        for i in ids:
            z=self.geometry[i]; xx=((z[1:]+z[:-1])[:,None]/2+np.diff(z)[:,None]/2*self.nodes).ravel()+self.mid
            B=BSpline.design_matrix(xx-np.log1p(self.d["rv"][i]/C),self.k,3)
            n=len(z)-1; good=self.d["valid"][i,:n]
            B=B[np.repeat(good,len(self.nodes))]
            raw+=np.asarray(B.power(2).sum(axis=0)).ravel()
        ref=np.median(raw[raw>0]); strong=np.flatnonzero(raw>=.01*ref)
        if len(strong)<4: raise ValueError("Insufficient geometric support")
        self.first,self.last=int(strong[0]),int(strong[-1])
        # Exterior coefficients tied to nearest supported endpoint, not
        # independently fitted. Interior low support is retained.
        j=np.clip(np.arange(self.n),self.first,self.last)-self.first
        self.extension=sparse.csr_matrix((np.ones(self.n),(np.arange(self.n),j)),shape=(self.n,self.last-self.first+1))
        self.geometric_support=raw/ref
    def shared(self,ids,q):
        A=[]; b=[]
        for i in ids:
            n=len(self.geometry[i])-1; g=self.d["valid"][i,:n]; w=self.w[i,:n][g]
            A.append(self.design(i,q[i])[g].multiply(w[:,None]))
            b.append(self.y[i,:n][g]*w)
        A=sparse.vstack(A,format="csr"); b=np.concatenate(b)
        # Solve the reduced bounded quadratic in column-scaled coordinates.
        # Exact constant extension avoids artificial unsupported edge spikes.
        A=(A@self.extension).tocsr()
        support=np.asarray(A.power(2).sum(axis=0)).ravel()
        ridge=1e-6
        H=(A.T@A).toarray(); H.flat[::len(H)+1]+=ridge**2
        scale=np.sqrt(np.diag(H)); H/=scale[:,None]; H/=scale[None,:]
        ref=np.ones(len(scale)); g=(A.T@(A@ref-b))/scale
        step,_,_=dense_box(H,g,(1e-4-ref)*scale,(20.-ref)*scale)
        c=ref+step/scale
        grad=(A.T@(A@c-b)+ridge**2*(c-1))/scale
        err=kkt(c,grad,np.full(len(c),1e-4),np.full(len(c),20.))
        if not np.isfinite(err) or err>=1e-4: raise RuntimeError(f"Shared bounded KKT failed: {err:g}")
        return self.extension@c,self.geometric_support,err

def plots(M,c,rows,out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x=np.linspace(M.k[3],M.k[-4],8*M.n); S=BSpline(M.k,c,3)(x)
    support=BSpline(M.k,M.geometric_support,3)(x)
    fig,ax=plt.subplots(figsize=(13,4),layout="constrained")
    ax.plot(np.exp(x),S,lw=.8,color=".65",label="Including boundary extension"); ax.plot(np.exp(x),np.where(support>=.01,S,np.nan),lw=.8,label="Geometric support >= 1% reference"); ax.legend(); ax.set(xlabel="Stellar rest vacuum nm",ylabel="Effective stellar flux",title="Instrumental-resolution representation (no deconvolution)")
    fig.savefig(out/"effective_star.png",dpi=150); plt.close(fig)
    nights=np.unique(M.d["seed"])
    for label,lo,hi in [("full",0,np.inf),("2261.5",2261.15,2261.85),("2268.3",2267.8,2268.8),("2274.5",2274.15,2274.85)]:
        fig,ax=plt.subplots(4,1,figsize=(14,10),sharex=True,layout="constrained")
        ax[0].plot(np.exp(x),S,lw=.8); ax[0].set_ylabel("Effective star")
        for night in nights:
            rr=[r for r in rows if r["night"]==night]; r=rr[len(rr)//2]
            i=r["id"]; q=np.array(r["q"]); D,T,A,wave=M.design(i,q,True); pred=D@c
            w=wave/(1+M.d["rv"][i]/C); n=len(w); g=M.d["valid"][i,:n]
            ax[1].plot(w,T,lw=.7,label=f"N{night}")
            line,=ax[2].plot(w,np.where(g,M.y[i,:n],np.nan),lw=.7,label=f"N{night} data")
            ax[2].plot(w,pred,ls="--",color=line.get_color(),lw=.8)
            ax[3].plot(w[g],((M.y[i,:n]-pred)*M.w[i,:n])[g],lw=.6)
        ax[1].set_ylabel("Resolved transmission"); ax[1].legend()
        ax[2].set_ylabel("Detector flux"); ax[2].legend()
        ax[3].set(xlabel="Stellar rest vacuum nm",ylabel="Residual / sigma")
        if np.isfinite(hi): ax[3].set_xlim(lo,hi)
        fig.savefig(out/f"atlas_{label}.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(len(nights),1,figsize=(14,3*len(nights)),squeeze=False,layout="constrained")
    for a,night in zip(ax[:,0],nights):
        for j,r in enumerate([r for r in rows if r["night"]==night]):
            i=r["id"]; D,T,A,wave=M.design(i,np.array(r["q"]),True); n=len(wave); g=M.d["valid"][i,:n]
            im=a.scatter(wave[g],np.full(g.sum(),j),c=((M.y[i,:n]-D@c)*M.w[i,:n])[g],s=2,vmin=-5,vmax=5,cmap="RdBu_r",rasterized=True)
        a.set(title=f"Night {night}",xlabel="Observer vacuum nm",ylabel="Validation exposure")
        fig.colorbar(im,ax=a,label="Residual / sigma")
    fig.savefig(out/"residual_map.png",dpi=150); plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--spacings",nargs="+",type=float,default=[2.,3.])
    p.add_argument("--iterations",type=int,default=30)
    p.add_argument("--resume",action="store_true"); a=p.parse_args()
    if a.iterations<1 or not np.isfinite(a.spacings).all() or min(a.spacings)<=0 or len(set(a.spacings))!=len(a.spacings): raise ValueError("Invalid settings")
    source=a.source.resolve(); out=a.output.resolve()
    if source==out or source in out.parents or out in source.parents: raise ValueError("Separate output required")
    edges,d,cfg,master,norm,spec,_,train,val,test,score,prov=inputs(source)
    out.mkdir(parents=True,exist_ok=a.resume)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    meta=dict(version=2,**prov,spacings=a.spacings,iterations=a.iterations,train=train.tolist(),validation=val.tolist(),
        limitations="TSD-inspired approximate resolved product; physical Gaussian-broadened transmission, independently interpolated dry/wet optical depth. Flat initialization, no intrinsic reconstruction. Fixed R, no planet. Reused validation partition. Alternating diagnostic convergence, not production certification. Fixed nominal geometric exterior extension; shared scaled KKT 1e-4. Independent pixel weights. Eight-point pixel quadrature.")
    sf=out/"settings.json"
    if sf.exists():
        if json.loads(sf.read_text())!=meta: raise ValueError("Resume settings changed")
    else: atomic_json(sf,meta)
    records=[]
    for spacing in a.spacings:
        folder=out/f"spacing_{spacing:g}"; folder.mkdir(exist_ok=True)
        rp=folder/"result.json"; cp=folder/"accepted.npz"
        if rp.exists():
            rec=json.loads(rp.read_text())
            if sha(cp)!=rec["checkpoint_sha256"]: raise ValueError("Completed checkpoint changed")
            records.append(rec); continue
        try:
            M=Resolved(edges,d,norm,spec,master,cfg["oversampling"],spacing)
            M.configure_support(train)
            c=np.ones(M.n); q=np.zeros((len(d["seed"]),M.nq+2)); history=[]; start=0
            for i in train: q[i,2]=np.log(max(np.median(M.y[i,d["valid"][i]]),1e-4))
            if cp.exists():
                with np.load(cp,allow_pickle=False) as f:
                    c,q=f["c"],f["q"]; start=int(f["iteration"]); history=json.loads(str(f["history"]))
            status="iteration_limit"
            for j in range(start,a.iterations):
                old=c.copy(); errs=[]
                for i in train:
                    q[i],_,err=M.local(i,c,q[i]); errs.append(err)
                c,support,err=M.shared(train,q)
                # Gauge normalization with exact throughput compensation.
                scale=np.exp(np.mean(np.log(c[support>1e-2*np.median(support[support>0])])))
                trial=c/scale; tq=q[train,2]+np.log(scale)
                if np.all((trial>=1e-4)&(trial<=20)) and np.all((tq>=M.lo[2])&(tq<=M.hi[2])):
                    c=trial; q[train,2]=tq
                cost=0.
                for i in train:
                    n=len(M.geometry[i])-1; g=d["valid"][i,:n]
                    r=(M.design(i,q[i])[g]@c-M.y[i,:n][g])*M.w[i,:n][g]; cost+=r@r
                change=float(np.max(abs(c-old)))
                rec=dict(iteration=j+1,objective=float(cost),max_coefficient_change=change,local_gradient_max=max(errs),shared_gradient=err)
                history.append(rec); save(cp,c=c,q=q,knots=M.k,support=support,iteration=j+1,history=json.dumps(history))
                atomic_json(folder/"history.json",history); print(json.dumps(dict(spacing=spacing,**rec)),flush=True)
                if len(history)>1 and abs(history[-2]["objective"]-cost)<.005 and change<1e-5:
                    status="alternating_stable"; break
            rows=[]
            for i in val:
                i=int(i); initial=np.median(q[train[d["seed"][train]==d["seed"][i]]],axis=0)
                v,_,err=M.local(i,c,initial,~score[i]); n=len(M.geometry[i])-1
                hold=d["valid"][i,:n]&score[i,:n]
                r=(M.design(i,v)[hold]@c-M.y[i,:n][hold])*M.w[i,:n][hold]
                rows.append(dict(id=i,night=int(d["seed"][i]),q=v.tolist(),count=int(hold.sum()),chi2=float(r@r),gradient=err))
            by=[]
            for night in np.unique(d["seed"][val]):
                rr=[r for r in rows if r["night"]==night]
                by.append(dict(night=int(night),chi2_per_pixel=sum(r["chi2"] for r in rr)/sum(r["count"] for r in rr)))
            plots(M,c,rows,folder); atomic_json(folder/"validation_exposures.json",rows)
            rec=dict(spacing=spacing,status=status,coefficients=M.n,balanced=float(np.mean([r["chi2_per_pixel"] for r in by])),
                by_night=by,coefficient_bounds=int(np.sum((c<=1e-4+1e-7)|(c>=20-1e-7))),
                training_nuisance_bounds=int(np.sum((q[train]<=M.lo+1e-7)|(q[train]>=M.hi-1e-7))),geometric_support_first=M.first,geometric_support_last=M.last,independent_stellar_coefficients=M.last-M.first+1,checkpoint_sha256=sha(cp))
            atomic_json(rp,rec)
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
            rec=dict(spacing=spacing,status="failed",error=str(exc)); atomic_json(folder/"failure.json",rec)
        records.append(rec); atomic_json(out/"progress.json",records); print(json.dumps(rec),flush=True)
    atomic_json(out/"summary.json",dict(candidates=records,limitations=meta["limitations"]))
    lock.close()

if __name__=="__main__": main()
