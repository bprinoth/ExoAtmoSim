"""Native pixel conditional planet tests; no molecular planet template.

Fixed OOT stellar reconstruction, physical atmospheric columns, quadratic
throughput, offset/stretch, fixed Gaussian LSF. Local nuisance projection
at the no-planet fit; this is a linear diagnostic, not nonlinear joint
planet extraction. All injection truth is used only to generate data and
evaluate the result, never as an extraction basis or fitting constraint.
"""
import argparse,json,fcntl,time
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline,PchipInterpolator
from scipy.linalg import eigh
from scipy.optimize import least_squares
from .observational_resolution import inputs
from .observational_extract import load,sha
from .observational_calibration_screen import Screen,CAL_LO,CAL_HI
from .observational_oot_diagnostics import atomic_json
from .observing.native_linear import stellar_knots,detector_response
from .observing.native_pixel_forward import C

class CorrectedScreen(Screen):
    """Frozen OOT-trained shared terrestrial correction, no IT training.

    Use exactly the combined-PCHIP partition and positive opacity
    multipliers of the joint-calibration training model.
    """
    def set_correction(self,knots,dry,wet):
        if self.x[0]<knots[3] or self.x[-1]>knots[-4]:
            # Joint-model telluric knots are built on the OOT union;
            # exterior extrapolation of a learned correction is not data.
            # Revert to library outside support, and report that fraction.
            pass
        self.correction_exterior_fraction=float(np.mean((self.x<knots[3])|(self.x>knots[-4])))
        self.hdry=BSpline(knots,dry,3,extrapolate=False)
        self.hwet=BSpline(knots,wet,3,extrapolate=False)
    def intrinsic(self,i,q,x,star=None):
        if star is None:
            xr=x-np.log1p(self.d["rv"][i]/C)
            star=self.star(np.clip(xr,self.knots[3],self.knots[-4]))
        d,w=np.exp(q[:2])
        dr=PchipInterpolator(self.lw,self.dry,extrapolate=False)(x)
        we=PchipInterpolator(self.lw,self.wet,extrapolate=False)(x)
        if getattr(self,"separable_opacity",False):
            dry=self.d["am"][i]*d*np.maximum(dr,0.)
            wet=self.d["am"][i]*w*np.maximum(we,0.)
        else:
            tau=np.maximum(PchipInterpolator(self.lw,self.d["am"][i]*(d*self.dry+w*self.wet),extrapolate=False)(x),0.)
            den=d*dr+w*we
            frac=np.divide(d*dr,den,out=np.zeros_like(den),where=den>0)
            dry=tau*frac; wet=tau-dry
        if hasattr(self,"hdry"):
            hd=self.hdry(x); hw=self.hwet(x)
            dry*=np.exp(np.where(np.isfinite(hd),hd,0.))
            wet*=np.exp(np.where(np.isfinite(hw),hw,0.))
        T=np.exp(-dry-wet)
        poly=self.poly if x is self.x else self.polynomial(x)
        return star*T*np.exp(q[2]+q[3:]@poly),T

def save(path,**kw):
    tmp=path.with_suffix(".tmp")
    with tmp.open("wb") as f: np.savez_compressed(f,**kw)
    tmp.replace(path)

def design(M,i,v,weight,knots,theta,y,fit=True):
    """Fit local nuisance on full native data, then project its free tangent.
    Planet coefficients are in units of 1000 ppm; positive means absorption.
    """
    n=int(np.isfinite(M.edges[i]).sum()-1)
    g=M.d["valid"][i,:n]; w=M.w[i,:n][g]; y=y[g]
    lo=np.r_[M.loq,CAL_LO[:2]]; hi=np.r_[M.hiq,CAL_HI[:2]]
    def unpack(a): return a[:M.nq],np.r_[a[M.nq:],0.]
    xr=M.x-np.log1p(M.d["rv"][i]/C)
    S=M.star(np.clip(xr,M.knots[3],M.knots[-4]))
    def prediction(a):
        q,cal=unpack(a)
        return M.predict(i,q,cal,S)
    def residual(a): return (prediction(a)[g]-y)*w
    def jac(a):
        cols=[]
        for j,h in enumerate(np.r_[np.full(M.nq,1e-4),.002,.002]):
            u=a.copy(); l=a.copy()
            u[j]=min(u[j]+h,hi[j]); l[j]=max(l[j]-h,lo[j])
            cols.append((residual(u)-residual(l))/(u[j]-l[j]))
        return np.column_stack(cols)
    if fit:
        ans=least_squares(residual,np.clip(theta,lo,hi),jac=jac,bounds=(lo,hi),x_scale="jac",ftol=1e-10,xtol=1e-10,gtol=1e-8,max_nfev=100)
        theta=ans.x
    r=residual(theta); V=jac(theta)
    active=(theta<=lo+1e-7)|(theta>=hi-1e-7)
    grad=V.T@r
    grad[((theta<=lo+1e-7)&(grad>0))|((theta>=hi-1e-7)&(grad<0))]=0
    err=float(np.max(abs(grad)/np.maximum(np.linalg.norm(V,axis=0),1e-12)))
    success=bool((ans.success if fit else True) and err<.05)
    if not success: raise RuntimeError(f"Exposure {i} nuisance screen failed: scaled gradient {err:g}")
    Q=np.empty((len(r),0))
    if (~active).any():
        U,s,_=np.linalg.svd(V[:,~active],full_matrices=False)
        Q=U[:,s>max(1e-12,s[0]*1e-10)]
    q,cal=unpack(theta); f,T=M.intrinsic(i,q,M.x,S)
    e=M.native(i,cal); K=detector_response(e,M.R0,M.os,model_grid=M.x)[1]
    pred=M.integrate(f,e,M.R0)
    delta=K@f-pred
    if np.max(abs(delta))>5e-6 or np.sqrt(np.mean(delta**2))>1e-6:
        raise RuntimeError(f"Exposure {i} sparse / FFT mismatch")
    B=sparse.csr_matrix(BSpline.design_matrix(M.x-np.log1p(v/C),knots,3,extrapolate=False))
    A=(K[g]@B.multiply((-1e-3*weight*f)[:,None]).tocsr()).multiply(w[:,None]).tocsr()
    # Check actual injected-direction detector derivative, independently of
    # the sparse matrix. A is derivative of residual (model minus data).
    probe=np.sin(np.arange(A.shape[1])*.37)
    direct=M.integrate(-1e-3*weight*f*(B@probe),e,M.R0)[g]*w
    mismatch=np.linalg.norm(A@probe-direct)/max(np.linalg.norm(direct),1e-30)
    if not np.isfinite(mismatch) or mismatch>1e-5: raise RuntimeError(f"Planet derivative mismatch {mismatch:g}")
    W=A.T@Q
    gram=(A.T@A).tocsr()
    score=-np.asarray(A.T@(r-Q@(Q.T@r))).ravel()
    diag=dict(i=int(i),night=int(M.d["seed"][i]),exposure=int(M.d["exposure"][i]),velocity_kms=float(v),weight=float(weight),
        gradient=err,active_parameters=np.flatnonzero(active).tolist(),chi2_per_pixel=float(r@r/len(r)),derivative_error=float(mismatch),theta=theta.tolist())
    # Unweighted native flux, normalized by the original OOT scale.
    return gram,W,score,theta,diag,(f,e,B,pred,T,g,r,w)

def solve(H,s,prior):
    H=(H+H.T)/2; G=H+prior
    ev,U=eigh(G,check_finite=True)
    if ev[0]<=0: raise RuntimeError("Nonpositive regularized information")
    inv=(U/ev)@U.T
    # Per-exposure throughput absorbs constant differential depth at the
    # no-planet point. Impose mean coefficient zero explicitly, not via a
    # fictitious measurement of absolute transit depth. This is a linear
    # gauge convention; it is not a measurement of the continuum.
    one=np.ones(len(s)); u=inv@one
    inv-=np.outer(u,u)/(one@u)
    c=inv@s; response=inv@H
    cov=inv@H@inv; cov=(cov+cov.T)/2
    return c,response,cov

def fake_geometry(d,ids,reverse=False,shift=0.):
    """Map real transit velocity and weight quantiles onto OOT chronology.
    Does not claim a physical transit occurred in these exposures."""
    vel=[]; wt=[]
    for i in ids:
        night=d["seed"][i]; allids=ids[d["seed"][ids]==night]
        real=np.flatnonzero((d["seed"]==night)&(d["weight"]>0))
        if len(real)<2: raise ValueError("Missing real transit")
        frac=np.linspace(0,1,len(allids))[np.flatnonzero(allids==i)[0]]
        u=1-frac if reverse else frac
        v=np.interp(u,np.linspace(0,1,len(real)),d["vp"][real])
        w=np.interp(u,np.linspace(0,1,len(real)),d["weight"][real])
        vel.append(v+shift); wt.append(w)
    return np.array(vel),np.array(wt)

def truth_shapes(knots,amplitude,kind):
    # Arbitrary non-molecular features at fixed fractional wavelength
    # locations. Only used to generate injected differences.
    x=np.array([knots[j+1:j+4].mean() for j in range(len(knots)-4)])
    lo,hi=np.quantile(x,[.15,.85]); centers=lo+(hi-lo)*np.array([.12,.31,.52,.71,.88])
    widths=np.array([2.,3.,5.,8.,12.]) if kind=="lines" else np.array([12.,18.,25.,30.,40.])
    c=sum(a*np.exp(-.5*((x-z)*C/(w/2.354820045))**2) for z,w,a in zip(centers,widths,[1.,.6,.8,.45,.7]))
    return c*amplitude/1000/max(c)

def run_case(M,ids,v,weights,knots,prior,theta0,out,truth=None,base=None):
    out.mkdir(parents=True,exist_ok=True)
    n=len(knots)-4
    H=np.zeros((n,n)); s=np.zeros(n); by={}; rows=[]; spectra=[]
    for i,vi,wi in zip(ids,v,weights):
        i=int(i); cp=out/f"exposure_{i:04d}.npz"; rp=out/f"exposure_{i:04d}.json"
        if rp.exists():
            rec=json.loads(rp.read_text())
            if sha(cp)!=rec["sha256"]: raise ValueError("Exposure checkpoint changed")
            with np.load(cp,allow_pickle=False) as ff:
                gram=sparse.csr_matrix((ff["gram_data"],ff["gram_indices"],ff["gram_indptr"]),shape=(n,n))
                W,b=ff["cross"],ff["score"]
                plot={k:ff[k] for k in ("wavelength","residual","observed","prediction","telluric","valid")}
        else:
            count=int(np.isfinite(M.edges[i]).sum()-1)
            y=M.y[i,:count].copy()
            if truth is not None:
                # Generate from the corresponding uninjected local model,
                # before the LSF and pixel integration. Retain all original
                # residuals. Refit nuisances on the modified observations.
                tr=np.asarray(base[i]["theta"])
                q=tr[:M.nq]; cal=np.r_[tr[M.nq:],0.]
                f,_=M.intrinsic(i,q,M.x)
                e=M.native(i,cal)
                B=BSpline.design_matrix(M.x-np.log1p(vi/C),knots,3,extrapolate=False)
                y+=M.integrate(-1e-3*wi*f*(B@truth),e,M.R0)
            initial=np.asarray(base[i]["theta"]) if truth is not None else theta0[i]
            gram,W,b,theta,rec,arr=design(M,i,vi,wi,knots,initial,y)
            f,e,B,pred,T,g,r,w=arr
            plot=dict(wavelength=(e[1:]+e[:-1])/2,residual=np.where(g,(y-pred)*M.w[i,:count],np.nan),
                observed=y,prediction=pred,telluric=M.integrate(T,e,M.R0),valid=g)
            save(cp,gram_data=gram.data,gram_indices=gram.indices,gram_indptr=gram.indptr,cross=W,score=b,**plot); rec["sha256"]=sha(cp); atomic_json(rp,rec)
        h=gram.toarray()-W@W.T
        H+=h; s+=b; night=int(M.d["seed"][i])
        if night not in by: by[night]=[np.zeros_like(H),np.zeros_like(s)]
        by[night][0]+=h; by[night][1]+=b
        rows.append(rec); spectra.append(plot)
        print(out.name,i,rec["chi2_per_pixel"],rec["gradient"],flush=True)
    c,R,V=solve(H,s,prior)
    save(out/"measurement.npz",knots=knots,coefficients=c,H=H,score=s,prior=prior,response=R,sampling_covariance=V)
    nights={}
    for night,(h,b) in by.items():
        cc,rr,vv=solve(h,b,prior)
        save(out/f"night_{night}_measurement.npz",knots=knots,coefficients=cc,H=h,score=b,prior=prior,response=rr,sampling_covariance=vv)
        nights[str(night)]=cc
    atomic_json(out/"exposures.json",rows)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x=np.linspace(knots[3],knots[-4],4*n)
    B=BSpline.design_matrix(x,knots,3).toarray()
    err=np.sqrt(np.maximum(np.einsum("ij,ij->i",B@V,B),0))*1000
    f=B@c*1000
    fig,ax=plt.subplots(2,1,figsize=(15,8),sharex=True,layout="constrained")
    ax[0].plot(np.exp(x),f,label="Joint conditional spectrum"); ax[0].fill_between(np.exp(x),f-err,f+err,alpha=.25,label="Formal 1 sigma")
    for night,cc in nights.items(): ax[1].plot(np.exp(x),B@cc*1000,label="Night "+night,lw=.8)
    for a in ax: a.axhline(0,color="k",lw=.5); a.set_ylabel("Differential depth [ppm]"); a.legend()
    ax[1].set_xlabel("Planet rest vacuum nm"); fig.savefig(out/"planet_spectrum.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(len(by),2,figsize=(15,3*len(by)),squeeze=False,layout="constrained")
    for j,night in enumerate(by):
        ix=[k for k,r in enumerate(rows) if r["night"]==night]
        k=ix[len(ix)//2]; p=spectra[k]; g=p["valid"]
        ax[j,0].plot(p["wavelength"][g],p["observed"][g],lw=.6,label="Data")
        ax[j,0].plot(p["wavelength"][g],p["prediction"][g],lw=.7,label="No-planet fit")
        ax[j,0].plot(p["wavelength"][g],p["telluric"][g],lw=.6,label="Telluric component"); ax[j,0].legend()
        for t,k in enumerate(ix):
            p=spectra[k]; g=p["valid"]
            im=ax[j,1].scatter(p["wavelength"][g]/(1+rows[k]["velocity_kms"]/C),np.full(g.sum(),t),c=p["residual"][g],s=2,vmin=-5,vmax=5,cmap="RdBu_r")
        fig.colorbar(im,ax=ax[j,1]); ax[j,0].set(xlabel="Observer vacuum nm",ylabel="Normalized flux"); ax[j,1].set(xlabel="Trial planet rest vacuum nm",ylabel="Exposure")
    fig.savefig(out/"detector_atlas.png",dpi=140); plt.close(fig)
    raw_info=np.maximum(np.diag(H),0.)
    info_ref=float(np.median(raw_info[raw_info>0])) if np.any(raw_info>0) else 0.
    atomic_json(out/"summary.json",dict(exposures=len(ids),effective_dimension=float(np.trace(R)),formal_coefficient_rms_ppm=float(np.sqrt(np.mean(c*c))*1000),mean_depth_ppm=float(c.mean()*1000),constant_mode_response_norm=float(np.linalg.norm(R@np.ones(n))/np.sqrt(n)),weak_information_coefficients=int(np.sum(raw_info<.01*info_ref)),
        maximum_nuisance_gradient=max(r["gradient"] for r in rows),active_nuisance_exposures=sum(bool(r["active_parameters"]) for r in rows)))
    return c,R,V,{r["i"]:r for r in rows}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True); p.add_argument("--resolution-result",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True); p.add_argument("--width",type=float,default=2.)
    p.add_argument("--atmosphere-result",type=Path,help="Certified PLANET04 OOT nuisance development directory")
    p.add_argument("--atmosphere-candidate",default="physical",help="Candidate within atmosphere-result")
    p.add_argument("--spacing",type=float,default=1.5); p.add_argument("--smooth",type=float,default=.01); p.add_argument("--anchor",type=float,default=.01)
    p.add_argument("--amplitudes",type=float,nargs="+",default=[100.,300.,1000.])
    p.add_argument("--resume",action="store_true"); p.add_argument("--skip-transit",action="store_true"); p.add_argument("--transit-injection",type=float,default=None,help="Optional additional paired line injection on actual transit data, ppm"); a=p.parse_args()
    if min([a.spacing,a.smooth,a.anchor]+a.amplitudes+([] if a.transit_injection is None else [a.transit_injection]))<=0: raise ValueError("Positive settings required")
    _,od,cfg,master,norm,spec,_,train,val,test,_,prov=inputs(a.source.resolve())
    root=a.resolution_result.resolve(); out=a.output.resolve()
    for path in (root,a.source.resolve()):
        if path==out or path in out.parents or out in path.parents: raise ValueError("Separate output required")
    settings=json.loads((root/"settings.json").read_text())
    for k,v in prov.items():
        if settings[k]!=v: raise ValueError("RES02 provenance differs")
    dest=root/f"width_{a.width:g}"; state=dest/"fit.npz"; rec=json.loads((dest/"result.json").read_text())
    if not rec["eligible"] or sha(state)!=rec["fit_sha256"]: raise ValueError("Require certified RES02")
    with np.load(state,allow_pickle=False) as f: sk,c,q=f["knots"],f["physical_coefficients"],f["q"]
    old=Path(json.loads((a.source/"settings.json").read_text())["source"])
    plan=json.loads((old/"extraction_manifest.json").read_text())
    edges,d=load([Path(v) for v in plan["observations"]],cfg,prov["segment"])
    oot=np.flatnonzero(d["weight"]==0); it=np.flatnonzero(d["weight"]>0)
    for k in ("seed","exposure"): np.testing.assert_array_equal(d[k][oot],od[k])
    # Never use the stellar training exposures in the primary OOT controls.
    ids=oot[np.sort(np.r_[val,test])]
    atmosphere_hash=None; atmosphere_name=None; exterior=0.; separable=False
    if a.atmosphere_result is not None:
        ar=a.atmosphere_result.resolve()
        if ar==out or ar in out.parents or out in ar.parents: raise ValueError("Separate output required")
        ameta=json.loads((ar/"settings.json").read_text())
        for k,v in prov.items():
            if ameta[k]!=v: raise ValueError("Atmosphere provenance differs")
        if ameta["resolution_fit_sha256"]!=sha(state) or ameta["width"]!=a.width or ameta["oversampling"]!=settings["oversampling"]: raise ValueError("Atmosphere parent differs")
        folder=ar/a.atmosphere_candidate
        if folder.parent!=ar: raise ValueError("Invalid atmosphere candidate")
        rr=json.loads((folder/"result.json").read_text()); af=folder/"fit.npz"
        if not rr["eligible"] or rr["status"]!="stationarity_verified" or sha(af)!=rr["fit_sha256"]: raise ValueError("Require certified OOT nuisance fit")
        with np.load(af,allow_pickle=False) as ff:
            sk,c,q=ff["stellar_knots"],ff["physical_coefficients"],ff["q"][:,:3+spec["degree"]]
            mode=str(ff["mode"]); ns=int(ff["ns"]); nt=int(ff["nt0"]); z=ff["z"]; tk=ff["telluric_knots"]
            separable=bool(ff["separable_opacity"]) if "separable_opacity" in ff else False
        if separable!=bool(ameta.get("separable_opacity",False)): raise ValueError("Opacity convention differs")
        if mode=="hybrid":
            M=CorrectedScreen(edges,d,sk,c,norm,spec,master,settings["oversampling"])
            M.set_correction(tk,z[ns:ns+nt],z[ns+nt:ns+2*nt]); exterior=M.correction_exterior_fraction
        elif mode=="physical":
            M=(CorrectedScreen if separable else Screen)(edges,d,sk,c,norm,spec,master,settings["oversampling"])
        else: raise ValueError("Unsupported atmosphere mode")
        M.separable_opacity=separable
        atmosphere_hash=sha(af); atmosphere_name=a.atmosphere_candidate
    else:
        M=Screen(edges,d,sk,c,norm,spec,master,settings["oversampling"])
    theta=np.zeros((len(d["seed"]),M.nq+2))
    for night in np.unique(d["seed"]):
        theta[d["seed"]==night,:M.nq]=np.median(q[train[od["seed"][train]==night]],axis=0)
    cases=[("null_forward",*fake_geometry(d,ids)),("null_reverse",*fake_geometry(d,ids,True)),("null_shifted",*fake_geometry(d,ids,False,15.))]
    # A single common knot basis for controls, injections, and actual transit.
    knots=stellar_knots(M.x,np.concatenate([d["vp"][it]]+[v for _,v,w in cases]),a.spacing)
    n=len(knots)-4
    D=sparse.diags([np.ones(n-2),-2*np.ones(n-2),np.ones(n-2)],[0,1,2],shape=(n-2,n))
    prior=(a.smooth*(D.T@D)+a.anchor*sparse.eye(n)).toarray()
    out.mkdir(parents=True,exist_ok=a.resume)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    meta=dict(version=5,separable_opacity=separable,atmosphere_fit_sha256=atmosphere_hash,atmosphere_candidate=atmosphere_name,correction_exterior_fraction=exterior,**prov,resolution_fit_sha256=sha(state),width=a.width,spacing=a.spacing,smooth=a.smooth,anchor=a.anchor,amplitudes=a.amplitudes,
        oversampling=settings["oversampling"],oot_ids=ids.tolist(),it_ids=it.tolist(),skip_transit=a.skip_transit,transit_injection=a.transit_injection,
        limitations="Conditional signed linearized planet scores at independently reprofiled no-planet nuisance fits; fixed stellar spectrum, no stellar uncertainty propagation, independent pixel weights, no nonlinear joint certification. Mean spline coefficient fixed to zero as differential depth gauge; no absolute transit depth. Reused validation/test exposures, descriptive controls not calibrated false alarm probabilities.")
    sf=out/"settings.json"
    if sf.exists():
        if json.loads(sf.read_text())!=meta: raise ValueError("Resume settings changed")
    else: atomic_json(sf,meta)
    statuses={}
    def attempt(name,*args,**kwargs):
        # A failed case is never scored on a subset of its requested pixels.
        # Preserve its completed exposure checkpoints, record the failure,
        # and permit independent cases to continue.
        try:
            result=run_case(M,*args,out=out/name,**kwargs)
            statuses[name]=dict(status="completed_conditional")
            return result
        except (RuntimeError,ValueError,np.linalg.LinAlgError) as exc:
            statuses[name]=dict(status="failed",error=str(exc))
            print(name,"FAILED:",str(exc),flush=True)
            return None
        finally:
            atomic_json(out/"case_status.json",statuses)
    baseline=None
    for name,v,w in cases:
        result=attempt(name,ids,v,w,knots,prior,theta)
        if name=="null_forward": baseline=result
    v,w=cases[0][1:]
    reports=[]
    if baseline is not None: c0,R0,V0,base=baseline
    for kind in ("lines","broad"):
        for amp in a.amplitudes:
            truth=truth_shapes(knots,amp,kind)
            name=f"inject_{kind}_{amp:g}ppm"
            if baseline is None:
                statuses[name]=dict(status="blocked",error="Forward null baseline failed"); atomic_json(out/"case_status.json",statuses); continue
            injected=attempt(name,ids,v,w,knots,prior,theta,truth=truth,base=base)
            if injected is None: continue
            c1,R1,V1,_=injected
            change=c1-c0; expected=R0@truth
            gain=float(change@expected/max(expected@expected,1e-30))
            report=dict(case=name,amplitude_ppm=amp,response_adjusted_gain=gain,
                raw_differential_rms_error_ppm=float(np.sqrt(np.mean((change-(truth-truth.mean()))**2))*1000),
                response_adjusted_rms_error_ppm=float(np.sqrt(np.mean((change-expected)**2))*1000))
            save(out/name/"paired_recovery.npz",knots=knots,truth=truth,recovered_difference=change,expected_response=expected)
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            x=np.linspace(knots[3],knots[-4],4*n); B=BSpline.design_matrix(x,knots,3)
            fig,ax=plt.subplots(2,1,figsize=(15,7),sharex=True,layout="constrained")
            for z,label in ((truth-truth.mean(),"Injected (mean-zero convention)"),(expected,"Expected through baseline response"),(change,"Recovered paired difference")):
                ax[0].plot(np.exp(x),B@z*1000,label=label)
            ax[0].legend(); ax[0].set_ylabel("Depth [ppm]")
            ax[1].plot(np.exp(x),B@(change-expected)*1000); ax[1].set(xlabel="Planet rest vacuum nm",ylabel="Recovery discrepancy [ppm]")
            fig.savefig(out/name/"paired_recovery.png",dpi=150); plt.close(fig)
            reports.append(report); atomic_json(out/"injection_summary.json",reports); print(json.dumps(report),flush=True)
    if not a.skip_transit:
        actual=attempt("actual_transit_CONDITIONAL",it,d["vp"][it],d["weight"][it],knots,prior,theta)
        if a.transit_injection is not None and actual is None:
            statuses["actual_transit_paired_injection"]=dict(status="blocked",error="Actual transit baseline failed"); atomic_json(out/"case_status.json",statuses)
        if a.transit_injection is not None and actual is not None:
            c0,R0,V0,base=actual
            truth=truth_shapes(knots,a.transit_injection,"lines")
            dest=out/"actual_transit_paired_injection"
            injected=attempt(dest.name,it,d["vp"][it],d["weight"][it],knots,prior,theta,truth=truth,base=base)
            if injected is not None:
                c1,_,_,_=injected
                change=c1-c0; expected=R0@truth
                report=dict(case=dest.name,amplitude_ppm=a.transit_injection,response_adjusted_gain=float(change@expected/max(expected@expected,1e-30)),response_adjusted_rms_error_ppm=float(np.sqrt(np.mean((change-expected)**2))*1000))
                save(dest/"paired_recovery.npz",knots=knots,truth=truth,recovered_difference=change,expected_response=expected)
                import matplotlib.pyplot as plt
                x=np.linspace(knots[3],knots[-4],4*n); B=BSpline.design_matrix(x,knots,3)
                fig,ax=plt.subplots(2,1,figsize=(15,7),sharex=True,layout="constrained")
                for z,label in ((truth-truth.mean(),"Injected (mean-zero convention)"),(expected,"Expected response"),(change,"Recovered difference")):
                    ax[0].plot(np.exp(x),B@z*1000,label=label)
                ax[0].legend(); ax[0].set_ylabel("Depth [ppm]")
                ax[1].plot(np.exp(x),B@(change-expected)*1000); ax[1].set(xlabel="Planet rest vacuum nm",ylabel="Recovery discrepancy [ppm]")
                fig.savefig(dest/"paired_recovery.png",dpi=150); plt.close(fig)
                reports.append(report); atomic_json(out/"injection_summary.json",reports)
    atomic_json(out/"summary.json",dict(injections=reports,cases=statuses,limitations=meta["limitations"],actual_transit_run=statuses.get("actual_transit_CONDITIONAL",{}).get("status")=="completed_conditional"))
    lock.close()

if __name__=="__main__": main()
