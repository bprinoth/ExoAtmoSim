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
from scipy.signal import fftconvolve
from time import perf_counter
from scipy.optimize import least_squares,lsq_linear
from numpy.polynomial.legendre import leggauss,legval
from .observational_resolution import inputs
from .observational_calibration_screen import Screen,CAL_LO,CAL_HI,SQ
from .observing.native_linear import stellar_knots
from .observing.native_pixel_forward import C
from .observational_oot_diagnostics import atomic_json
from .observational_planet_tests import save
from .observational_extract import sha,load
from .observing.native_predictive import partitions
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
    def configure_atmosphere(self,spacing,sigma):
        self.tk=stellar_knots(self.x,np.zeros(1),spacing)
        self.h=np.zeros(len(self.tk)-4); self.hybrid_sigma=sigma
        self.TB=BSpline.design_matrix(self.x,self.tk,3).tocsr()
        n=len(self.h)
        D=sparse.diags([np.ones(n-2),-2*np.ones(n-2),np.ones(n-2)],[0,1,2],shape=(n-2,n))
        self.L=sparse.vstack((sparse.eye(n)/sigma,4*D/sigma,sparse.csr_matrix(np.full((1,n),100./n))),format="csr")
    def configure_wave(self,degree,bound=.5):
        if degree not in (1,2,3): raise ValueError("Invalid wavelength degree")
        if not np.isfinite(bound) or not 0<bound<=1.: raise ValueError("Invalid higher-order wavelength bound")
        self.wave_degree=degree
        self.lo=np.r_[self.lo,np.full(degree-1,-bound)]
        self.hi=np.r_[self.hi,np.full(degree-1,bound)]
    def corrected_edges(self,i,q):
        z=self.geometry[i]; degree=getattr(self,"wave_degree",1)
        if degree==1: return z+(q[-2]+q[-1]*z/self.half)/C
        zz=z+legval(z/self.half,q[-degree-1:])/C
        if np.any(np.diff(zz)<=0): raise ValueError("Nonmonotonic corrected wavelength edges")
        return zz
    def configure_vertical(self,master):
        from .telluric_correction.optical_depth import read_library
        w,names,tau,meta=read_library(master,np.exp(self.x[0])-.5,np.exp(self.x[-1])+.5)
        if not {"H2O_group1","H2O_group2"}<=set(names): raise ValueError("Require two water groups")
        # Partition the existing interpolated total, preserving the original
        # model exactly when both group scalings agree.
        a,b=[np.maximum(PchipInterpolator(np.log(w),tau[names.index(n)],extrapolate=False)(self.x),0) for n in ("H2O_group1","H2O_group2")]
        frac=np.divide(a,a+b,out=np.zeros_like(a),where=a+b>0)
        self.lower_water=self.we*frac
        self.upper_water=self.we-self.lower_water
        # Append the upper water parameter before the wavelength parameters.
        self.lo=np.insert(self.lo,-2,self.lo[1]); self.hi=np.insert(self.hi,-2,self.hi[1])
    def opacity_terms(self,i,q):
        am=self.d["am"][i]
        td=am*np.exp(q[0])*self.dr
        if hasattr(self,"lower_water"):
            return td,am*np.exp(q[1])*self.lower_water,am*np.exp(q[-getattr(self,"wave_degree",1)-2])*self.upper_water
        return td,am*np.exp(q[1])*self.we
    def transmission(self,i,q):
        T=self.broaden(np.exp(-sum(self.opacity_terms(i,q))))
        if hasattr(self,"h"):
            T=np.exp(np.log(np.clip(T,1e-300,1.))*np.exp(self.TB@self.h))
        return T
    def broaden(self,f):
        if not getattr(self,"fast",False):
            return gaussian_filter1d(f,self.sig,mode="nearest",truncate=9.)
        radius=int(9*self.sig+.5)
        if not hasattr(self,"kernel"):
            u=np.arange(-radius,radius+1)/self.sig
            self.kernel=np.exp(-.5*u*u); self.kernel/=self.kernel.sum()
        return fftconvolve(np.pad(f,radius,mode="edge"),self.kernel,mode="valid")
    def fast_prediction(self,i,c,q,jac=False):
        z=self.corrected_edges(i,q)
        x=(z[1:]+z[:-1])[:,None]/2+np.diff(z)[:,None]/2*self.nodes
        wt=self.weights[None,:]*np.exp(x-x[:,:1]); wt/=wt.sum(axis=1,keepdims=True)
        xx=x.ravel()+self.mid
        terms=self.opacity_terms(i,q)
        raw=np.exp(-sum(terms)); base=self.broaden(raw)
        mult=np.exp(self.TB@self.h) if hasattr(self,"h") else np.ones_like(base)
        T=np.exp(np.log(np.clip(base,1e-300,1.))*mult)
        pol=self.polynomial(xx)
        a=np.exp(q[2]+q[3:self.nq]@pol)
        spl=BSpline(self.k,c,3); xr=xx-np.log1p(self.d["rv"][i]/C)
        if getattr(self,"clamp_star",False): xr=np.clip(xr,self.k[3],self.k[-4])
        S=spl(xr); t=np.interp(xx,self.x,T)
        p=S*t*a
        def avg(v): return np.sum(wt*v.reshape(x.shape),axis=1)
        pred=avg(p)
        if not jac: return pred
        cols=[]
        for tau in terms[:2]:
            dt=T*mult*self.broaden(-raw*tau)/np.maximum(base,1e-300)
            cols.append(avg(S*a*np.interp(xx,self.x,dt)))
        cols.extend([avg(p)]+[avg(p*v) for v in pol])
        if len(terms)==3:
            dt=T*mult*self.broaden(-raw*terms[2])/np.maximum(base,1e-300)
            cols.append(avg(S*a*np.interp(xx,self.x,dt)))
        # Only the wavelength derivatives use finite differences, retaining
        # exact interpolation and pixel normalization at shifted edges.
        for j in range(-getattr(self,"wave_degree",1)-1,0):
            h=.002; l=q.copy(); u=q.copy(); l[j]-=h; u[j]+=h
            cols.append((self.fast_prediction(i,c,u)-self.fast_prediction(i,c,l))/(2*h))
        return pred,np.column_stack(cols)
    def performance(self,ids,c,q):
        rows=[]
        for i in ids:
            self.fast=False; start=perf_counter(); old=self.design(i,q[i])@c; t0=perf_counter()-start
            self.fast=True; start=perf_counter(); new,J=self.fast_prediction(i,c,q[i],True); t1=perf_counter()-start
            ref=[]
            self.fast=False; start=perf_counter()
            for j,h in enumerate(np.r_[np.full(len(self.lo)-getattr(self,"wave_degree",1)-1,1e-4),np.full(getattr(self,"wave_degree",1)+1,.002)]):
                l=q[i].copy(); u=l.copy(); l[j]-=h; u[j]+=h
                ref.append(((self.design(i,u)-self.design(i,l))@c)/(2*h))
            t2=perf_counter()-start; ref=np.column_stack(ref)
            delta=new-old; errors=np.linalg.norm(J-ref,axis=0)/np.maximum(np.linalg.norm(ref,axis=0),1e-12)
            rows.append(dict(exposure=int(i),max_ppm=float(np.max(abs(delta))*1e6),rms_ppm=float(np.sqrt(np.mean(delta**2))*1e6),
                derivative_relative_errors=errors.tolist(),old_prediction_seconds=t0,old_jacobian_seconds=t2,fast_prediction_and_jacobian_seconds=t1))
        self.fast=True
        if any(r["max_ppm"]>1 or max(r["derivative_relative_errors"])>1e-3 for r in rows):
            raise RuntimeError("Fast operator failed equivalence check")
        return rows
    def design(self,i,q,components=False,correction_design=None):
        z=self.corrected_edges(i,q)
        # Gauss-Legendre integration in log wavelength with linear-lambda
        # Jacobian. No LSF convolution of the effective stellar spectrum.
        x=(z[1:]+z[:-1])[:,None]/2+np.diff(z)[:,None]/2*self.nodes
        wt=self.weights[None,:]*np.exp(x-x[:,:1]); wt/=wt.sum(axis=1,keepdims=True)
        xx=x.ravel()+self.mid
        T=self.transmission(i,q)
        t=np.interp(xx,self.x,T)
        a=np.exp(q[2]+q[3:self.nq]@self.polynomial(xx))
        xr=xx-np.log1p(self.d["rv"][i]/C)
        if getattr(self,"clamp_star",False): xr=np.clip(xr,self.k[3],self.k[-4])
        B=sparse.csr_matrix(BSpline.design_matrix(xr,self.k,3))
        m=len(z)-1
        W=sparse.csr_matrix(((wt.ravel()*t*a),(np.repeat(np.arange(m),len(self.nodes)),np.arange(xx.size))),shape=(m,xx.size))
        D=(W@B).tocsr()
        if correction_design is not None:
            # Differentiate the interpolated corrected transmission itself,
            # rather than interpolating a product of derivatives at nodes.
            J=self.TB.multiply((T*np.log(np.clip(T,1e-300,1.)))[:,None]).tocsr()
            j=np.clip(np.searchsorted(self.x,xx)-1,0,len(self.x)-2)
            f=(xx-self.x[j])/(self.x[j+1]-self.x[j])
            JT=J[j].multiply((1-f)[:,None])+J[j+1].multiply(f[:,None])
            U=sparse.csr_matrix(((wt.ravel()*a*(B@correction_design)),(np.repeat(np.arange(m),len(self.nodes)),np.arange(xx.size))),shape=(m,xx.size))
            return D,(U@JT).tocsr()
        if components:
            return D,np.sum(wt*t.reshape(x.shape),axis=1),np.sum(wt*a.reshape(x.shape),axis=1),np.exp((z[1:]+z[:-1])/2+self.mid)
        return D
    def local(self,i,c,q,mask=None):
        if getattr(self,"night_share",0):
            return self.local_shared_wave(i,c,q,mask)
        return self.local_unshared(i,c,q,mask)
    def local_shared_wave(self,i,c,q,mask=None):
        # Higher-order coefficients are fixed at training-derived nightly values.
        n=len(self.geometry[i])-1; g=self.d["valid"][i,:n].copy()
        if mask is not None: g &= mask[:n]
        if g.sum()<10: raise ValueError("Insufficient calibration pixels")
        w=self.w[i,:n][g]; y=self.y[i,:n][g]
        k=len(q)-self.night_share
        fixed=q.copy()
        def unpack(v): return np.r_[v,fixed[k:]]
        def fun(v): return (self.fast_prediction(i,c,unpack(v))[g]-y)*w
        def jac(v): return self.fast_prediction(i,c,unpack(v),True)[1][g,:k]*w[:,None]
        lo,hi=self.lo[:k],self.hi[:k]
        ans=least_squares(fun,np.clip(q[:k],lo,hi),jac=jac,bounds=(lo,hi),x_scale="jac",
            ftol=1e-12,xtol=1e-12,gtol=1e-10,max_nfev=300)
        v=ans.x; r=fun(v); J=jac(v); grad=J.T@r
        lower=(v-lo<1e-5)&(grad>0); upper=(hi-v<1e-5)&(grad<0)
        active=lower|upper
        if active.any() and (~active).any():
            f=v.copy(); f[lower]=lo[lower]; f[upper]=hi[upper]
            def face_unpack(u):
                t=f.copy(); t[~active]=u; return t
            face=least_squares(lambda u:fun(face_unpack(u)),f[~active],
                jac=lambda u:jac(face_unpack(u))[:,~active],bounds=(lo[~active],hi[~active]),
                x_scale="jac",ftol=1e-12,xtol=1e-12,gtol=1e-10,max_nfev=300)
            vv=face_unpack(face.x); rr=fun(vv)
            if face.success and rr@rr<=r@r: v,r,ans=vv,rr,face
        J=jac(v); grad=J.T@r
        grad[((v<=lo+1e-7)&(grad>0))|((v>=hi-1e-7)&(grad<0))]=0
        err=float(np.max(abs(grad)/np.maximum(np.linalg.norm(J,axis=0),1e-12)))
        if not ans.success or not np.isfinite(err) or err>=.05:
            raise RuntimeError(f"Exposure {i} shared-wave local convergence failed: {err:g}")
        return unpack(v),float(r@r),err
    def nightly_wave_step(self,ids,c,q):
        # Optimize shared night parameters conditional on current star and
        # local nuisance values, using a small stacked residual problem.
        k=len(self.lo)-self.night_share
        maxchange=0.; maxerr=0.
        for night in np.unique(self.d["seed"][ids]):
            ii=ids[self.d["seed"][ids]==night]
            old=q[ii[0],k:].copy()
            def fun(v):
                rows=[]
                for i in ii:
                    n=len(self.geometry[i])-1; g=self.d["valid"][i,:n]
                    p=self.fast_prediction(i,c,np.r_[q[i,:k],v])
                    rows.append((p[g]-self.y[i,:n][g])*self.w[i,:n][g])
                return np.concatenate(rows)
            def jac(v):
                rows=[]
                for i in ii:
                    n=len(self.geometry[i])-1; g=self.d["valid"][i,:n]
                    J=self.fast_prediction(i,c,np.r_[q[i,:k],v],True)[1]
                    rows.append(J[g,k:]*self.w[i,:n][g,None])
                return np.vstack(rows)
            lo,hi=self.lo[k:],self.hi[k:]
            ans=least_squares(fun,old,jac=jac,bounds=(lo,hi),x_scale="jac",
                ftol=1e-12,xtol=1e-12,gtol=1e-10,max_nfev=300)
            v=ans.x; r=fun(v); J=jac(v); grad=J.T@r
            grad[((v<=lo+1e-7)&(grad>0))|((v>=hi-1e-7)&(grad<0))]=0
            err=float(np.max(abs(grad)/np.maximum(np.linalg.norm(J,axis=0),1e-12)))
            if not ans.success or not np.isfinite(err) or err>=.05:
                raise RuntimeError(f"Night {night} shared wavelength convergence failed: {err:g}")
            before=fun(old)
            if r@r>before@before: raise RuntimeError("Nightly wavelength objective increased")
            q[ii,k:]=v
            maxchange=max(maxchange,float(np.max(abs(v-old)))); maxerr=max(maxerr,err)
        return maxchange,maxerr
    def local_unshared(self,i,c,q,mask=None):
        n=len(self.geometry[i])-1; g=self.d["valid"][i,:n].copy()
        if mask is not None: g &= mask[:n]
        if g.sum()<10: raise ValueError("Insufficient calibration pixels")
        w=self.w[i,:n][g]; y=self.y[i,:n][g]
        def fun(v): return ((self.fast_prediction(i,c,v) if getattr(self,"fast",False) else self.design(i,v)@c)[g]-y)*w
        def jac(v):
            if getattr(self,"fast",False): return self.fast_prediction(i,c,v,True)[1][g]*w[:,None]
            cols=[]
            for j,h in enumerate(np.r_[np.full(len(self.lo)-getattr(self,"wave_degree",1)-1,1e-4),np.full(getattr(self,"wave_degree",1)+1,.002)]):
                l=v.copy(); u=v.copy()
                l[j]=max(self.lo[j],l[j]-h); u[j]=min(self.hi[j],u[j]+h)
                cols.append((fun(u)-fun(l))/(u[j]-l[j]))
            return np.column_stack(cols)
        ans=least_squares(fun,np.clip(q,self.lo,self.hi),jac=jac,bounds=(self.lo,self.hi),x_scale="jac",
            ftol=1e-10,xtol=1e-10,gtol=1e-8,max_nfev=100)
        v=ans.x; r=fun(v); J=jac(v); grad=J.T@r
        grad[((v<=self.lo+1e-7)&(grad>0))|((v>=self.hi-1e-7)&(grad<0))]=0
        err=float(np.max(abs(grad)/np.maximum(np.linalg.norm(J,axis=0),1e-12)))
        if (not ans.success or not np.isfinite(err) or err>=.05) and (hasattr(self,"lower_water") or getattr(self,"wave_degree",1)>1):
            # Retry from the best current point with tighter termination
            # and more evaluations. Keep the original acceptance criterion.
            print(json.dumps(dict(local_retry=int(i),night=int(self.d["seed"][i]),
                source_exposure=int(self.d["exposure"][i]),gradient=err,
                optimizer_status=int(ans.status),nfev=int(ans.nfev),
                objective=float(r@r),parameters=v.tolist())),flush=True)
            retry=least_squares(fun,v,jac=jac,bounds=(self.lo,self.hi),x_scale="jac",
                ftol=1e-13,xtol=1e-13,gtol=1e-10,max_nfev=500)
            vv=retry.x; rr=fun(vv); JJ=jac(vv); gg=JJ.T@rr
            gg[((vv<=self.lo+1e-7)&(gg>0))|((vv>=self.hi-1e-7)&(gg<0))]=0
            ee=float(np.max(abs(gg)/np.maximum(np.linalg.norm(JJ,axis=0),1e-12)))
            sv=np.linalg.svd(JJ/np.maximum(np.linalg.norm(JJ,axis=0),1e-12),compute_uv=False)
            print(json.dumps(dict(local_retry_result=int(i),gradient=ee,
                optimizer_status=int(retry.status),nfev=int(retry.nfev),objective=float(rr@rr),
                parameters=vv.tolist(),scaled_singular_values=sv.tolist(),
                scaled_projected_gradient=(gg/np.maximum(np.linalg.norm(JJ,axis=0),1e-12)).tolist())),flush=True)
            if float(rr@rr)<=float(r@r) and retry.success and np.isfinite(ee) and ee<.05:
                ans,v,r,err=retry,vv,rr,ee
        if (not ans.success or not np.isfinite(err) or err>=.05) and (hasattr(self,"lower_water") or getattr(self,"wave_degree",1)>1):
            # Explicitly test an active face, not a relaxed KKT tolerance.
            # Only snap nearby bounds with outward objective descent.
            J=jac(v); grad=J.T@r
            lower=(v-self.lo<=1e-5)&(grad>0)
            upper=(self.hi-v<=1e-5)&(grad<0)
            active=lower|upper
            if active.any():
                fixed=v.copy(); fixed[lower]=self.lo[lower]; fixed[upper]=self.hi[upper]
                free=~active
                def unpack(u):
                    t=fixed.copy(); t[free]=u; return t
                face=least_squares(lambda u:fun(unpack(u)),fixed[free],
                    jac=lambda u:jac(unpack(u))[:,free],
                    bounds=(self.lo[free],self.hi[free]),x_scale="jac",
                    ftol=1e-13,xtol=1e-13,gtol=1e-10,max_nfev=500) if free.any() else None
                vv=unpack(face.x) if face is not None else fixed
                rr=fun(vv); JJ=jac(vv); gg=JJ.T@rr
                gg[((vv<=self.lo+1e-7)&(gg>0))|((vv>=self.hi-1e-7)&(gg<0))]=0
                ee=float(np.max(abs(gg)/np.maximum(np.linalg.norm(JJ,axis=0),1e-12)))
                print(json.dumps(dict(local_active_face=int(i),active_indices=np.flatnonzero(active).tolist(),
                    objective_before=float(r@r),objective_after=float(rr@rr),gradient=ee,
                    parameters=vv.tolist())),flush=True)
                if (face is None or face.success) and float(rr@rr)<=float(r@r) and np.isfinite(ee) and ee<.05:
                    v,r,err=vv,rr,ee
                    return v,float(r@r),err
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
            B=B.tocsr()[np.repeat(good,len(self.nodes))]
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

    def joint_step(self,ids,c,q):
        # Profile exposure-local tangents, jointly update effective star and
        # resolved telluric correction. The stellar grey scale is a gauge.
        ns=self.extension.shape[1]; nh=len(self.h)
        z=np.r_[c[self.first:self.last+1],self.h]
        lo=np.r_[np.full(ns,1e-4),np.full(nh,-2.)]; hi=np.r_[np.full(ns,20.),np.full(nh,2.)]
        L=sparse.block_diag((sparse.csr_matrix((0,ns)),self.L),format="csr")
        H=(L.T@L).toarray(); grad=H@z
        cost=float(np.sum((L@z)**2))
        for i in ids:
            n=len(self.geometry[i])-1; good=self.d["valid"][i,:n]; w=self.w[i,:n][good]
            D,J=self.design(i,q[i],correction_design=c)
            A=sparse.hstack((D@self.extension,J),format="csr")[good].multiply(w[:,None]).tocsr()
            r=(D[good]@c-self.y[i,:n][good])*w
            V=self.fast_prediction(i,c,q[i],True)[1][good]*w[:,None]
            V=V[:,(q[i]>self.lo+1e-7)&(q[i]<self.hi-1e-7)]
            if V.shape[1]:
                U,sv,_=np.linalg.svd(V,full_matrices=False)
                Q=U[:,sv>max(1e-12,sv[0]*1e-10)]
            else: Q=np.empty((len(r),0))
            X=np.asarray(A.T@Q)
            H+=(A.T@A).toarray()-X@X.T
            grad+=A.T@r-X@(Q.T@r); cost+=r@r
        H=(H+H.T)/2
        scale=np.sqrt(np.maximum(np.diag(H),1e-8))
        H/=scale[:,None]; H/=scale[None,:]
        g=grad/scale
        err=kkt(z,g,lo,hi)
        if err<1e-4: return c,q,0.,0.,err,0.
        old=self.h.copy()
        for damp in (1e-6,1e-4,.01,1.,100.):
            step,_,_=dense_box(H+damp*np.eye(len(z)),g,(lo-z)*scale,(hi-z)*scale)
            for alpha in (1.,.5,.25,.125):
                trial=np.clip(z+alpha*step/scale,lo,hi)
                dz=(trial-z)*scale
                pred=float(-2*g@dz-dz@H@dz)
                if pred<=0: continue
                cc=self.extension@trial[:ns]; self.h=trial[ns:].copy(); qq=q.copy()
                objective=float(np.sum((self.L@self.h)**2))
                try:
                    for i in ids:
                        qq[i],v,_=self.local(i,cc,qq[i]); objective+=v
                except RuntimeError:
                    self.h=old.copy(); continue
                if cost-objective>0 and (cost-objective)/pred>.1:
                    return cc,qq,float(np.max(abs(cc-c))),float(np.max(abs(self.h-old))),err,pred
                self.h=old.copy()
        raise RuntimeError(f"No joint profiled descent; gradient {err:g}")

    def correction_step(self,ids,c,q):
        H=(self.L.T@self.L).toarray()
        g=np.asarray(H@self.h).ravel()
        cost=float(np.sum((self.L@self.h)**2))
        for i in ids:
            n=len(self.geometry[i])-1; good=self.d["valid"][i,:n]; w=self.w[i,:n][good]
            D,J=self.design(i,q[i],correction_design=c)
            r=(D[good]@c-self.y[i,:n][good])*w
            J=J[good].multiply(w[:,None]).tocsr()
            H+=(J.T@J).toarray(); g+=J.T@r; cost+=r@r
        scale=np.sqrt(np.maximum(np.diag(H),1e-12))
        H/=scale[:,None]; H/=scale[None,:]
        lo=(-2-self.h)*scale; hi=(2-self.h)*scale
        step,_,_=dense_box(H,g/scale,lo,hi)
        err=kkt(step,H@step+g/scale,lo,hi)
        if err>=1e-4 or not np.isfinite(err): raise RuntimeError(f"Correction quadratic KKT failed: {err:g}")
        old=self.h.copy()
        for alpha in 2.**-np.arange(20):
            self.h=np.clip(old+alpha*step/scale,-2,2)
            trial=float(np.sum((self.L@self.h)**2))
            for i in ids:
                n=len(self.geometry[i])-1; good=self.d["valid"][i,:n]
                r=(self.design(i,q[i])[good]@c-self.y[i,:n][good])*self.w[i,:n][good]
                trial+=r@r
            if trial<cost:
                return float(np.max(abs(self.h-old)))
        self.h=old
        if np.max(abs(step/scale))>1e-5: raise RuntimeError("No descent for resolved correction")
        return 0.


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
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument("--source",type=Path,help="Existing REAL01c provenance")
    g.add_argument("--manifest",type=Path,help="Existing observation extraction manifest; no previous fit required")
    p.add_argument("--segment",type=int,default=16)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--spacings",nargs="+",type=float,default=[2.,3.])
    p.add_argument("--iterations",type=int,default=30)
    p.add_argument("--hybrid-sigma",type=float,default=0.,help="Positive enables one shared resolved optical-depth correction; zero physical only")
    p.add_argument("--telluric-spacing",type=float,default=3.)
    p.add_argument("--vertical-water",action="store_true")
    p.add_argument("--wave-degree",type=int,choices=(1,2,3),default=1)
    p.add_argument("--night-share",type=int,choices=(0,2,3),default=0,help="Share last two or three wavelength coefficients per night")
    p.add_argument("--wave-bound",type=float,default=.5,help="Absolute higher-order Legendre coefficient bound in km/s (up to 1)")
    p.add_argument("--joint",action="store_true",help="Joint profiled star/correction updates; requires fast and hybrid")
    p.add_argument("--warm",type=Path,help="Prior TSD run directory, same inputs and spacing; initialize from saved checkpoint")
    p.add_argument("--fast",action="store_true",help="Verify then use FFT and analytical local derivatives")
    p.add_argument("--performance-only",action="store_true",help="Verify operator and report timings without fitting")
    p.add_argument("--resume",action="store_true"); a=p.parse_args()
    if a.night_share and (a.wave_degree!=3 or not a.fast or a.joint): raise ValueError("Night sharing requires cubic physical fast fit")
    if a.wave_degree>1 and a.hybrid_sigma>0: raise ValueError("Nonlinear wavelength experiments use physical opacity only")
    if a.joint and (not a.fast or a.hybrid_sigma<=0): raise ValueError("Joint requires fast hybrid")
    if not np.isfinite([a.hybrid_sigma,a.telluric_spacing]).all() or a.hybrid_sigma<0 or a.telluric_spacing<=0: raise ValueError("Invalid atmosphere settings")
    if a.iterations<1 or not np.isfinite(a.spacings).all() or min(a.spacings)<=0 or len(set(a.spacings))!=len(a.spacings): raise ValueError("Invalid settings")
    source=(a.source or a.manifest).resolve(); out=a.output.resolve()
    parent=source if a.source else source.parent
    if parent==out or parent in out.parents or out in parent.parents: raise ValueError("Separate output required")
    if a.source:
        edges,d,cfg,master,norm,spec,_,train,val,test,score,prov=inputs(source)
    else:
        plan=json.loads(source.read_text())
        if plan["orbit"]!="fixed": raise ValueError("Require fixed orbit")
        cfg=plan["config"]; master=Path(plan["master"])
        if sha(master)!=plan["master_sha256"]: raise ValueError("Master changed")
        if a.segment not in plan.get("segments",list(range(21))): raise ValueError("Segment not in manifest")
        for path,digest in plan["input_sha256"].items():
            if sha(Path(path))!=digest: raise ValueError(f"Input changed: {path}")
        edges,d=load([Path(v) for v in plan["observations"]],cfg,a.segment)
        oot=np.flatnonzero(d["weight"]==0)
        if edges.ndim==2: edges=edges[oot]
        d={k:v[oot] for k,v in d.items()}
        train,val,test,score=partitions(d["seed"],d["exposure"],d["weight"],d["y"].shape[1])
        norm=float(np.median(d["y"][train][d["valid"][train]]))
        if not np.isfinite(norm) or norm<=0: raise ValueError("Invalid training normalization")
        spec=dict(R=cfg["resolution"],degree=2,shifts=[0.]*len(plan["observations"]),tell_shift=0.)
        prov=dict(source=str(source),manifest_sha256=sha(source),segment=a.segment,normalization=norm,source_kind="observation_manifest")
        print(json.dumps(dict(segment=a.segment,oot_by_night=[int(np.sum(d["seed"]==n)) for n in np.unique(d["seed"])],training=len(train),validation=len(val),normalization=norm)),flush=True)
    warm_hashes={}
    if a.warm:
        ws=json.loads((a.warm/"settings.json").read_text())
        for k,v in prov.items():
            if ws.get(k)!=v: raise ValueError(f"Warm provenance differs: {k}")
        if ws["train"]!=train.tolist(): raise ValueError("Warm training differs")
        if a.warm.resolve()==out: raise ValueError("Separate warm directory required")
        for spacing in a.spacings:
            wd=a.warm/f"spacing_{spacing:g}"
            rr=json.loads((wd/"result.json").read_text()); digest=sha(wd/"accepted.npz")
            if digest!=rr["checkpoint_sha256"]: raise ValueError("Warm checkpoint changed")
            warm_hashes[str(spacing)]=digest
    out.mkdir(parents=True,exist_ok=a.resume)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    meta=dict(version=5,joint=a.joint,warm=str(a.warm.resolve()) if a.warm else None,warm_hashes=warm_hashes,fast=a.fast,performance_only=a.performance_only,hybrid_sigma=a.hybrid_sigma,telluric_spacing=a.telluric_spacing,**prov,spacings=a.spacings,iterations=a.iterations,train=train.tolist(),validation=val.tolist(),
        limitations="TSD-inspired approximate resolved product; physical Gaussian-broadened transmission, independently interpolated dry/wet optical depth. Flat initialization, no intrinsic reconstruction. Fixed R, no planet. Reused validation partition. Alternating diagnostic convergence, not production certification. Fixed nominal geometric exterior extension; shared scaled KKT 1e-4. Independent pixel weights. Eight-point pixel quadrature. Optional shared resolved optical-depth multiplier with amplitude, curvature and mean priors; not a molecular column or exact physical correction.")
    if a.vertical_water: meta["vertical_water"]=True
    if a.wave_degree>1: meta["wave_degree"]=a.wave_degree
    if a.wave_bound!=.5:
        if a.wave_degree==1 or not np.isfinite(a.wave_bound) or not 0<a.wave_bound<=1.: raise ValueError("Invalid higher-order wavelength bound")
        meta["wave_bound"]=a.wave_bound
    if a.night_share: meta["night_share"]=a.night_share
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
            if a.vertical_water: M.configure_vertical(master)
            if a.wave_degree>1: M.configure_wave(a.wave_degree,a.wave_bound)
            M.night_share=a.night_share
            M.configure_support(train)
            if a.hybrid_sigma>0: M.configure_atmosphere(a.telluric_spacing,a.hybrid_sigma)
            c=np.ones(M.n); q=np.zeros((len(d["seed"]),len(M.lo))); history=[]; start=0
            for i in train: q[i,2]=np.log(max(np.median(M.y[i,d["valid"][i]]),1e-4))
            if a.warm and not cp.exists():
                with np.load(a.warm/f"spacing_{spacing:g}"/"accepted.npz",allow_pickle=False) as f:
                    np.testing.assert_array_equal(f["knots"],M.k)
                    c,q=f["c"].copy(),f["q"].copy()
                    if a.vertical_water and not ws.get("vertical_water",False):
                        old_degree=ws.get("wave_degree",1)
                        q=np.insert(q,q.shape[1]-old_degree-1,q[:,1],axis=1)
                    if a.wave_degree>1 and q.shape[1]==len(M.lo)-(a.wave_degree-1): q=np.pad(q,((0,0),(0,a.wave_degree-1)))
                    if q.shape[1]!=len(M.lo): raise ValueError("Warm nuisance dimension mismatch")
                    if hasattr(M,"h") and "h" in f and len(f["h"]):
                        np.testing.assert_array_equal(f["telluric_knots"],M.tk); M.h=f["h"].copy()
            if cp.exists():
                with np.load(cp,allow_pickle=False) as f:
                    c,q=f["c"],f["q"]; start=int(f["iteration"]); history=json.loads(str(f["history"]))
                    if hasattr(M,"h"): M.h=f["h"].copy()
            if a.night_share:
                for night in np.unique(d["seed"][train]):
                    ii=train[d["seed"][train]==night]
                    if cp.exists(): np.testing.assert_allclose(q[ii,-a.night_share:],np.broadcast_to(q[ii[0],-a.night_share:],(len(ii),a.night_share)),rtol=0,atol=0)
                    else: q[ii,-a.night_share:]=np.median(q[ii,-a.night_share:],axis=0)
            if a.fast or a.performance_only:
                sample=[int(train[d["seed"][train]==night][0]) for night in np.unique(d["seed"][train])]
                checks=M.performance(sample,c,q); atomic_json(folder/"performance.json",checks); print(json.dumps(checks),flush=True)
                if a.performance_only:
                    records.append(dict(spacing=spacing,status="performance_verified",checks=checks)); continue
            status="iteration_limit"
            for j in range(start,a.iterations):
                old=c.copy(); errs=[]
                for i in train:
                    q[i],_,err=M.local(i,c,q[i]); errs.append(err)
                wavechange=0.; waveerr=0.
                if a.night_share: wavechange,waveerr=M.nightly_wave_step(train,c,q)
                if a.joint:
                    c,q,_,hchange,err,pred=M.joint_step(train,c,q); support=M.geometric_support
                else:
                    c,support,err=M.shared(train,q)
                # Gauge normalization with exact throughput compensation.
                scale=np.exp(np.mean(np.log(c[support>1e-2*np.median(support[support>0])])))
                trial=c/scale; tq=q[train,2]+np.log(scale)
                if np.all((trial>=1e-4)&(trial<=20)) and np.all((tq>=M.lo[2])&(tq<=M.hi[2])):
                    c=trial; q[train,2]=tq
                if not a.joint: hchange=M.correction_step(train,c,q) if hasattr(M,"h") else 0.
                cost=float(np.sum((M.L@M.h)**2)) if hasattr(M,"h") else 0.
                for i in train:
                    n=len(M.geometry[i])-1; g=d["valid"][i,:n]
                    r=(M.design(i,q[i])[g]@c-M.y[i,:n][g])*M.w[i,:n][g]; cost+=r@r
                change=float(np.max(abs(c-old)))
                rec=dict(iteration=j+1,objective=float(cost),max_coefficient_change=change,max_correction_change=hchange,local_gradient_max=max(errs),shared_gradient=err)
                if a.night_share: rec.update(max_nightly_wave_change=wavechange,nightly_wave_gradient=waveerr)
                history.append(rec); save(cp,c=c,q=q,knots=M.k,support=support,iteration=j+1,history=json.dumps(history),h=getattr(M,"h",np.empty(0)),telluric_knots=getattr(M,"tk",np.empty(0)))
                atomic_json(folder/"history.json",history); print(json.dumps(dict(spacing=spacing,**rec)),flush=True)
                if len(history)>1 and abs(history[-2]["objective"]-cost)<.005 and change<1e-5 and hchange<1e-5 and wavechange<1e-5 and (not a.joint or err<1e-4):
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
            plots(M,c,rows,folder);
            if a.vertical_water or a.wave_degree>1:
                # Conditional diagonal information, not a marginalized
                # uncertainty or a detector exclusion criterion.
                info=np.zeros(M.n); per=[]
                for night in np.unique(d["seed"][train]):
                    hdiag=np.zeros(M.n)
                    for i in train[d["seed"][train]==night]:
                        n=len(M.geometry[i])-1; g=d["valid"][i,:n]
                        A=M.design(i,q[i])[g].multiply(M.w[i,:n][g,None])
                        hdiag+=np.asarray(A.power(2).sum(axis=0)).ravel()
                    info+=hdiag; per.append(hdiag)
                ref=np.median(info[info>0]); relative=info/ref
                save(folder/"stellar_information.npz",knots=M.k,diagonal=info,nightly=np.asarray(per),relative=relative)
                import matplotlib.pyplot as plt
                x=np.linspace(M.k[3],M.k[-4],8*M.n)
                S=BSpline(M.k,c,3)(x); rel=BSpline(M.k,relative,3)(x)
                fig,ax=plt.subplots(2,1,figsize=(14,7),sharex=True,layout="constrained")
                ax[0].plot(np.exp(x),S,color=".65",label="Full")
                ax[0].plot(np.exp(x),np.where(rel>=.01,S,np.nan),label="Diagnostic support >=1% median")
                ax[0].legend(); ax[0].set_ylabel("Effective stellar flux")
                ax[1].plot(np.exp(x),rel); ax[1].axhline(.01,ls="--"); ax[1].set_yscale("log")
                ax[1].set(xlabel="Stellar rest vacuum nm",ylabel="Relative conditional information")
                fig.savefig(folder/"stellar_information.png",dpi=150); plt.close(fig)
                if a.vertical_water:
                    fig,ax=plt.subplots(1,1,figsize=(12,5),layout="constrained")
                    for night in np.unique(d["seed"][train]):
                        ii=train[d["seed"][train]==night]
                        ax.plot(d["exposure"][ii],np.exp(q[ii,1]),".-",label=f"N{night} lower")
                        ax.plot(d["exposure"][ii],np.exp(q[ii,-a.wave_degree-2]),".--",label=f"N{night} upper")
                    ax.set(xlabel="Exposure index",ylabel="Water group opacity multiplier"); ax.legend()
                    fig.savefig(folder/"vertical_water.png",dpi=150); plt.close(fig)
            if hasattr(M,"h"):
                import matplotlib.pyplot as plt
                fig,ax=plt.subplots(2,1,figsize=(14,7),sharex=True,layout="constrained")
                ax[0].plot(np.exp(M.x),np.exp(M.TB@M.h)); ax[0].set_ylabel("Resolved optical-depth multiplier")
                for night in np.unique(d["seed"][val]):
                    rr=[r for r in rows if r["night"]==night]; r=rr[len(rr)//2]; i=r["id"]; v=np.array(r["q"])
                    T=M.transmission(i,v); old=M.h.copy(); M.h[:]=0; base=M.transmission(i,v); M.h=old
                    ax[1].plot(np.exp(M.x),T,label=f"N{night} corrected"); ax[1].plot(np.exp(M.x),base,ls="--",label=f"N{night} library")
                ax[1].legend(); ax[1].set(xlabel="Observer vacuum nm",ylabel="Resolved transmission"); fig.savefig(folder/"telluric_correction.png",dpi=150); plt.close(fig)
            if a.wave_degree>1:
                import matplotlib.pyplot as plt
                fig,ax=plt.subplots(a.wave_degree+1,1,figsize=(12,10),layout="constrained")
                stats=[]
                for night in np.unique(d["seed"][train]):
                    ii=train[d["seed"][train]==night]; values=q[ii,-a.wave_degree-1:]*1000
                    stats.append(dict(night=int(night),exposures=len(ii),lower_bound_counts=np.sum(q[ii,-a.wave_degree-1:]<=M.lo[-a.wave_degree-1:]+1e-7,axis=0).tolist(),upper_bound_counts=np.sum(q[ii,-a.wave_degree-1:]>=M.hi[-a.wave_degree-1:]-1e-7,axis=0).tolist(),median_mps=np.median(values,axis=0).tolist(),p16_mps=np.percentile(values,16,axis=0).tolist(),p84_mps=np.percentile(values,84,axis=0).tolist()))
                    for j in range(a.wave_degree+1):
                        ax[j].plot(d["exposure"][ii],values[:,j],".-",label=f"N{night}")
                        ax[j].set(ylabel=f"P{j} coefficient m/s",xlabel="Source exposure index"); ax[j].legend()
                fig.savefig(folder/"wavelength_tracks.png",dpi=150); plt.close(fig)
                atomic_json(folder/"wavelength_tracks.json",stats)
                testrows=[]
                for i in test:
                    i=int(i); initial=np.median(q[train[d["seed"][train]==d["seed"][i]]],axis=0)
                    v,_,err=M.local(i,c,initial,~score[i]); n=len(M.geometry[i])-1
                    hold=d["valid"][i,:n]&score[i,:n]
                    r=(M.design(i,v)[hold]@c-M.y[i,:n][hold])*M.w[i,:n][hold]
                    testrows.append(dict(id=i,night=int(d["seed"][i]),q=v.tolist(),count=int(hold.sum()),chi2=float(r@r),gradient=err))
                testby=[]
                for night in np.unique(d["seed"][test]):
                    rr=[r for r in testrows if r["night"]==night]
                    testby.append(dict(night=int(night),chi2_per_pixel=sum(r["chi2"] for r in rr)/sum(r["count"] for r in rr)))
                atomic_json(folder/"heldout_test.json",dict(by_night=testby,balanced=float(np.mean([r["chi2_per_pixel"] for r in testby])),rows=testrows))
            atomic_json(folder/"validation_exposures.json",rows)
            rec=dict(spacing=spacing,status=status,hybrid_sigma=a.hybrid_sigma,correction_bound_count=int(np.sum(abs(getattr(M,"h",np.empty(0)))>=2-1e-7)),coefficients=M.n,balanced=float(np.mean([r["chi2_per_pixel"] for r in by])),
                by_night=by,coefficient_bounds=int(np.sum((c<=1e-4+1e-7)|(c>=20-1e-7))),
                training_nuisance_bounds=int(np.sum((q[train]<=M.lo+1e-7)|(q[train]>=M.hi-1e-7))),geometric_support_first=M.first,geometric_support_last=M.last,independent_stellar_coefficients=M.last-M.first+1,checkpoint_sha256=sha(cp))
            atomic_json(rp,rec)
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
            rec=dict(spacing=spacing,status="failed",error=str(exc)); atomic_json(folder/"failure.json",rec)
        records.append(rec); atomic_json(out/"progress.json",records); print(json.dumps(rec),flush=True)
    atomic_json(out/"summary.json",dict(candidates=records,limitations=meta["limitations"]))
    lock.close()

if __name__=="__main__": main()
