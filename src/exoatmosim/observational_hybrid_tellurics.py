"""REAL05 OOT physical/hybrid atmospheric inference, native detector pixels.

Two models: physical dry/wet columns and quadratic chromatic throughput;
then a shared smooth log opacity multiplier. Positive total optical depth.
No planetary fit. Library line positions fixed. OS unchanged from source.
Exploratory priors and bounds, not calibrated atmospheric measurements.
"""
import argparse,json,time,fcntl
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline,PchipInterpolator
from scipy.optimize import least_squares
from .observational_empirical_tellurics import Model,precision,second,profile,validate,write
from .observational_telluric_followup import inputs,candidates
from .observational_telluric_performance import dense_box,kkt
from .observational_telluric_gauge import checkpoint
from .observational_extract import sha
from .observing.native_telluric import load_master

class Hybrid(Model):
    def configure(self,master):
        w,dry,wet,self.ref,self.names,self.meta=load_master(master,float(np.exp(self.x[0])),float(np.exp(self.x[-1])))
        self.dry=PchipInterpolator(np.log(w),dry,extrapolate=False)(self.x)
        self.wet=PchipInterpolator(np.log(w),wet,extrapolate=False)(self.x)
        if not np.all(np.isfinite(self.dry+self.wet)) or min(self.dry.min(),self.wet.min())<0:
            raise ValueError("Invalid interpolated library")
        x=2*(self.x-self.x[0])/(self.x[-1]-self.x[0])-1
        self.poly=np.stack([np.ones_like(x),x,2*x*x-1])
        # log dry, log wet relative to reference PWV, log throughput and
        # two chromatic terms. Expanded dry range is diagnostic, not a prior.
        self.ql=np.r_[np.log([.001,.001]),-10.,-2.,-2.]
        self.qh=np.r_[np.log([10.,30.]),10.,2.,2.]
        self.prior=np.array([0.,0.,0.,1.,1.]) # sigma=1 for chromatic terms
    def components(self,i,z,q):
        u,g=self.blocks(z)
        S=self.B[i]@np.exp(u); mult=np.exp(self.T@g)
        dry=self.am[i]*np.exp(q[0])*self.dry*mult
        wet=self.am[i]*np.exp(q[1])*self.wet*mult
        B=np.exp(q[2:]@self.poly)
        return S,dry,wet,B
    def predict(self,i,z,q):
        S,dry,wet,B=self.components(i,z,q)
        return self.detector(i)@(S*B*np.exp(-dry-wet))
    def row(self,i,z,q,variable,mask=None,design=True):
        u,g=self.blocks(z); c=np.exp(u); S=self.B[i]@c
        mult=np.exp(self.T@g); d=self.am[i]*self.dry*mult; t=self.am[i]*self.wet*mult
        good=self.g[i] if mask is None else self.g[i]&mask
        K=self.detector(i)[good]; w=self.w[i,good]; y=self.y[i,good]
        if good.sum()<10: raise ValueError("Insufficient calibration pixels")
        def terms(v):
            dry=np.exp(v[0])*d; wet=np.exp(v[1])*t
            f=np.exp(v[2:]@self.poly-dry-wet)
            return dry,wet,f,S*f
        def residual(v):
            *_,p=terms(v)
            return np.r_[(K@p-y)*w,v[3:]]
        def jac(v):
            dry,wet,f,p=terms(v)
            V=np.column_stack([-(K@(p*dry))*w,-(K@(p*wet))*w]+[(K@(p*b))*w for b in self.poly])
            return np.vstack((V,np.eye(5)[3:]))
        ans=least_squares(residual,q,jac=jac,bounds=(self.ql,self.qh),
            x_scale="jac",ftol=1e-12,xtol=1e-12,gtol=1e-9,max_nfev=200)
        v=ans.x; r=ans.fun; V=jac(v)
        diag=np.sqrt(np.maximum(np.sum(V*V,axis=0),1e-12))
        err=kkt(v,(V.T@r)/diag,self.ql,self.qh)
        if not ans.success or err>1e-4:
            raise RuntimeError(f"Exposure {i} nuisance fit uncertified: {err}, {ans.message}")
        if not design: return v,r,None,None
        dry,wet,f,p=terms(v)
        As=(K@self.B[i].multiply(f[:,None]).tocsr()).multiply(c[None,:])
        At=K@self.T.multiply((-p*(dry+wet))[:,None]).tocsr()
        A=sparse.hstack((As,At),format="csr").multiply(w[:,None]).tocsr()
        A=sparse.vstack((A,sparse.csr_matrix((2,A.shape[1]))),format="csr")
        V=V[:,(v>self.ql+1e-8)&(v<self.qh-1e-8)]
        if V.shape[1]:
            U,s,_=np.linalg.svd(V,full_matrices=False)
            Q=U[:,s>max(1e-12,s[0]*1e-10)]
        else: Q=np.empty((len(r),0))
        return v,r,A,Q

def regularization(M,ids,ls,dt):
    # Reuse stellar coverage and smoothing exactly; replace empirical tau
    # penalty with an explicit log-opacity amplitude/smoothness penalty.
    L,ds,_=precision(M,ids,ls,1.)
    Ls=L[:2*M.ns-2,:M.ns].tocsr()
    # independent unit-sigma log opacity coefficients, plus second differences
    # sigma .25; no normalization by detector count for these explicit priors.
    Lt=sparse.vstack((sparse.eye(M.nt),4*second(M.nt)),format="csr")
    return sparse.block_diag((Ls,Lt),format="csr"),ds

def optimize(M,ids,z,q,L,free,iterations,out,resume):
    lo=np.r_[np.full(M.ns,np.log(1e-4)),np.full(M.nt,-3.)][free]
    hi=np.r_[np.full(M.ns,np.log(20.)),np.full(M.nt,3.)][free]
    Lf=L[:,free].tocsr(); h=[]; j0=0; damping=1e-3
    cp=out/"accepted.npz"
    if resume and cp.exists():
        with np.load(cp,allow_pickle=False) as f:
            zz=f["z"]; qq=f["q"]
            fixed=np.setdiff1d(np.arange(len(z)),free)
            np.testing.assert_array_equal(zz[fixed],z[fixed])
            z,q=zz,qq; j0=int(f["iteration"]); h=json.loads(str(f["history"]))
            if h: damping=h[-1].get("next_damping",damping)
    else: checkpoint(cp,z,q,h,0)
    status="iteration_limit"
    for j in range(j0,iterations+1):
        tic=time.perf_counter(); print(json.dumps(dict(stage="profile",iteration=j)),flush=True)
        cost,q,A,Q,r=profile(M,ids,z,q,True,L); A=A[:,free].tocsr()
        def proj(v): return v-Q@(Q.T@v)
        rr=np.r_[proj(r),L@z]
        grad=np.asarray(A.T@proj(r)+Lf.T@(L@z)).ravel()
        V=A.T@Q
        H=(A.T@A+Lf.T@Lf).toarray()
        for k in range(0,V.shape[1],32):
            B=V[:,k:k+32].toarray(); H-=B@B.T
        H=(H+H.T)/2
        scale=np.sqrt(np.maximum(np.diag(H),1e-8)); H/=scale[:,None]; H/=scale[None,:]
        g=grad/scale; x=z[free]; lower=(lo-x)*scale; upper=(hi-x)*scale
        def forward(v):
            s=v/scale
            return np.r_[proj(A@s),Lf@s]
        def adjoint(v):
            m=A.shape[0]
            return np.asarray(A.T@proj(v[:m])+Lf.T@v[m:]).ravel()/scale
        rng=np.random.default_rng(42); probe=rng.normal(size=len(g))
        exact=adjoint(forward(probe))
        mismatch=float(np.linalg.norm(H@probe-exact)/max(np.linalg.norm(exact),1e-30))
        if mismatch>1e-8: raise RuntimeError("Projected curvature mismatch")
        rec=dict(iteration=j,objective=cost,projected_gradient_inf=kkt(np.zeros(len(g)),g,lower,upper),curvature_probe_error=mismatch)
        def quad(damp,trust):
            D=H.copy(); D.flat[::len(g)+1]+=damp
            low=np.maximum(lower,-trust*scale); high=np.minimum(upper,trust*scale)
            v,_,_=dense_box(D,g,low,high)
            f=forward(v)
            err=kkt(v,adjoint(rr+f)+damp*v,low,high)
            pred=float(-2*(rr@f)-f@f)
            return v,pred,err
        undamped=None
        if rec["projected_gradient_inf"]<np.sqrt(.005):
            undamped=quad(0.,np.inf); v,pred,err=undamped
            rec.update(undamped_decrease=pred,quadratic_kkt_inf=err)
            if err<1e-4 and -1e-9<=pred<.005:
                status="stationarity_verified"; h.append(rec); checkpoint(cp,z,q,h,j); print(json.dumps(rec),flush=True); break
        h.append(rec); print(json.dumps(rec),flush=True)
        if j==iterations: checkpoint(cp,z,q,h,j); break
        accepted=False
        for attempt in range(10):
            if attempt==0 and undamped is not None and undamped[2]<1e-4 and np.max(abs(undamped[0]/scale))<=1.:
                v,pred,err=undamped
            else: v,pred,err=quad(damping,1.)
            if err>1e-4 or pred<=0:
                damping*=10; continue
            trial=z.copy(); trial[free]=np.clip(x+v/scale,lo,hi)
            try: new,qn,*_=profile(M,ids,trial,q,True,L,False)
            except RuntimeError:
                damping*=10; continue
            actual=cost-new
            if actual>0 and actual/pred>.1:
                z,q=trial,qn; accepted=True
                rec.update(actual_decrease=actual,predicted_decrease=pred,wall_seconds=time.perf_counter()-tic)
                damping=max(1e-10,damping/5 if actual/pred>.75 else damping); rec["next_damping"]=damping
                checkpoint(cp,z,q,h,j+1); print(json.dumps(dict(stage="accepted",**rec)),flush=True); break
            damping*=10
        if not accepted:
            status="no_certified_descent_step"; checkpoint(cp,z,q,h,j); break
    return z,q,h,status

def atlas(M,z,q,ids,val,score,edges,out,status):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.ndimage import gaussian_filter1d
    u,g=M.blocks(z); x=np.linspace(M.sk[3],M.sk[-4],8*M.ns)
    S=BSpline(M.sk,np.exp(u),3)(x); wave=np.exp(M.x); mult=np.exp(M.T@g)
    v,Z,qv=validate(M,z,q,val,score,True)
    fig,ax=plt.subplots(4,1,figsize=(15,12),layout="constrained")
    ax[0].plot(np.exp(x),S,lw=.7); ax[0].set(xlabel="Rest vacuum nm",ylabel="Stellar relative flux")
    ax[1].plot(wave,M.dry,label="Dry library"); ax[1].plot(wave,M.wet,label="Wet library"); ax[1].set(ylabel="Reference optical depth"); ax[1].legend()
    ax[2].plot(wave,mult); ax[2].axhline(1,color="k",ls="--"); ax[2].set(ylabel="Shared opacity multiplier")
    # Use median TRAINING columns, not reference unity, in both curves.
    med=np.median(q[ids,:2],axis=0); tau=np.exp(med[0])*M.dry+np.exp(med[1])*M.wet
    sig=1/(100000*np.sqrt(8*np.log(2)))/(M.x[1]-M.x[0])
    for y,label in ((np.exp(-tau),"Library"),(np.exp(-tau*mult),"Hybrid")):
        ax[3].plot(wave,y,lw=.6,alpha=.45,label=label+" intrinsic")
        ax[3].plot(wave,gaussian_filter1d(y,sig),lw=1,label=label+" display LSF R100k")
    ax[3].set(xlabel="Observer vacuum nm",ylabel="Unit-airmass transmission"); ax[3].legend()
    fig.suptitle(status+" | OOT checkpoint; no planet"); fig.savefig(out/"extracted_spectra.png",dpi=160); plt.close(fig)
    nights=np.unique(M.d["seed"][ids])
    fig,ax=plt.subplots(3,1,figsize=(14,9),layout="constrained")
    for n in nights:
        ii=ids[M.d["seed"][ids]==n]; e=M.d["exposure"][ii]
        ax[0].plot(e,np.exp(q[ii,0]),".",label=f"Night {n}")
        ax[1].plot(e,np.exp(q[ii,1])*M.ref,".")
        for i in ii: ax[2].plot(wave,np.exp(q[i,2:]@M.poly),alpha=.12,lw=.7)
    ax[0].set(ylabel="Dry scale"); ax[0].legend(); ax[1].set(ylabel="Effective PWV [mm]",xlabel="Exposure index")
    ax[2].set(ylabel="Chromatic throughput",xlabel="Observer vacuum nm")
    fig.savefig(out/"atmospheric_columns_throughput.png",dpi=160); plt.close(fig)
    fig,ax=plt.subplots(len(nights),3,figsize=(19,4*len(nights)),squeeze=False,layout="constrained")
    for row,n in zip(ax,nights):
        choices=np.flatnonzero(M.d["seed"][val]==n); j=choices[len(choices)//2]; i=int(val[j]); qi=qv[j]
        e=edges if edges.ndim==1 else edges[i]; w=np.sqrt(e[:-1]*e[1:]); good=M.g[i]; held=good&score[i]
        pred=M.predict(i,z,qi); K=M.detector(i); S,dry,wet,B=M.components(i,z,qi)
        row[0].plot(w[good],M.y[i,good],lw=.7,label="Observed"); row[0].plot(w[good],pred[good],lw=.8,label="Joint prediction")
        row[0].set(title=f"Night {n}, exposure {M.d['exposure'][i]}",ylabel="Normalized flux")
        for y,label in ((S,"Star"),(np.exp(-dry-wet),"Telluric"),(B,"Throughput")): row[1].plot(w[good],(K@y)[good],lw=.8,label=label)
        row[1].set(title="Separate detector responses; not multiplied")
        row[2].scatter(w[held],Z[j,held],s=3,label="Held-out residual"); row[2].axhline(0,color="k",lw=.5)
        for a in row: a.legend(fontsize=8); a.set_xlabel("Native detector vacuum nm")
    fig.savefig(out/"detector_spectral_atlas.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(len(nights),1,figsize=(14,3*len(nights)),squeeze=False,layout="constrained")
    for a,n in zip(ax[:,0],nights):
        im=a.imshow(Z[M.d["seed"][val]==n],aspect="auto",interpolation="nearest",vmin=-5,vmax=5,cmap="RdBu_r")
        a.set(title=f"Night {n}: held-out residuals",xlabel="Native pixel",ylabel="Exposure"); fig.colorbar(im,ax=a)
    fig.savefig(out/"validation_residuals.png",dpi=150); plt.close(fig)
    return v,Z,qv

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True); p.add_argument("--empirical",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True); p.add_argument("--segment",type=int,default=16)
    p.add_argument("--iterations",type=int,default=40); p.add_argument("--resume",action="store_true")
    a=p.parse_args(); source=a.source.resolve(); emp=a.empirical.resolve(); out=a.output.resolve()
    if a.iterations<1 or any(out==r or r in out.parents for r in (source,emp)): raise ValueError("Separate output and positive iterations required")
    plan,edges,d,train,val,score,norm=inputs(source,emp,a.segment)
    master=Path(plan["master"])
    if sha(master)!=plan["master_sha256"]: raise ValueError("Master changed")
    rows=candidates(emp); cfg=plan["config"]
    out.mkdir(parents=True,exist_ok=a.resume)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    sf=out/"settings.json"
    settings=dict(source=str(source),empirical=str(emp),segment=a.segment,iterations=a.iterations,version=1,
        manifest_sha256=sha(source/"extraction_manifest.json"),empirical_settings_sha256=sha(emp/"settings.json"),master_sha256=plan["master_sha256"])
    if sf.exists():
        saved=json.loads(sf.read_text()); name=saved.pop("candidate"); digest=saved.pop("candidate_sha256")
        if saved!=settings: raise ValueError("Resume settings changed")
        r,state=next((r,f) for r,f in rows if r["name"]==name)
        if sha(state)!=digest: raise ValueError("Input candidate changed")
    else:
        r,state=min(rows,key=lambda rf:rf[0]["validation"]["balanced"])
        write(sf,dict(settings,candidate=r["name"],candidate_sha256=sha(state)))
    spec=r["spec"]
    # Reuse stellar basis but choose a smoother 3 km/s opacity multiplier.
    M=Hybrid(edges,d,cfg["resolution"],cfg["oversampling"],spec["stellar_spacing"],3.,norm); M.configure(master)
    with np.load(state,allow_pickle=False) as f:
        np.testing.assert_array_equal(M.sk,f["stellar_knots"]); u=f["z"][:M.ns].copy()
    L,ds=regularization(M,train,spec["stellar_penalty"],None)
    good=np.flatnonzero(ds>.1*np.median(ds[ds>0])); anchor=int(good[np.argmin(abs(u[good]-np.median(u[good])))])
    shift=u[anchor]; u-=shift
    z=np.r_[u,np.zeros(M.nt)]; q=np.zeros((len(d["seed"]),5)); q[:,2]=shift
    # Fixed stellar reference. Opacity correction has explicit proper prior
    # instead of claiming the library/column amplitude is data-identifiable.
    records=[]
    for hybrid in (False,True):
        name="REAL05b_hybrid" if hybrid else "REAL05a_library"
        dest=out/name; dest.mkdir(exist_ok=True)
        free=np.setdiff1d(np.arange(len(z) if hybrid else M.ns),[anchor])
        result=dest/"result.json"
        if a.resume and result.exists():
            rec=json.loads(result.read_text())
            if sha(dest/"fit.npz")!=rec["fit_sha256"]: raise ValueError("Output fit changed")
            with np.load(dest/"fit.npz",allow_pickle=False) as f: zz,qq=f["z"],f["q"]
        else:
            zz,qq,h,status=optimize(M,train,z.copy(),q.copy(),L,free,a.iterations,dest,a.resume)
            write(dest/"history.json",h)
            v,Z,qv=atlas(M,zz,qq,train,val,score,edges,dest,status)
            bounds=np.sum((qq[train]<=M.ql+1e-8)|(qq[train]>=M.qh-1e-8),axis=0).tolist()
            if status=="stationarity_verified" and any(bounds): status="nuisance_boundary"
            np.savez_compressed(dest/"fit.npz",z=zz,q=qq,stellar_knots=M.sk,telluric_knots=M.tk,validation_residual=Z,validation_q=qv)
            rec=dict(name=name,status=status,validation=v,terminal=h[-1],nuisance_bound_counts=bounds,fit_sha256=sha(dest/"fit.npz"))
            write(result,rec); print(json.dumps(rec),flush=True)
        records.append(rec); write(out/"progress.json",records)
        # Warm-start hybrid even if baseline not certified, explicitly label
        # its status; the hybrid must earn its own certificate.
        z,q=zz,qq
    write(out/"summary.json",dict(candidates=records,empirical_reference_validation=r["validation"],stellar_anchor=anchor,
        library_species=M.names,reference_pwv_mm=M.ref,oversampling=cfg["oversampling"],
        limitations="Shared multiplicative opacity correction cannot add absent lines. Dry bounds .001–10 exploratory. Wet bounds .001–30 relative reference. Chromatic throughput and stellar continuum partially degenerate. Reused validation partition, no planet, no calibrated covariance. OS unchanged." ))
    lock.close()

if __name__=="__main__": main()
