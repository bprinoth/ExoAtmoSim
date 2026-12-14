"""REAL04d: targeted normalization/conditioning experiment, OOT only.

Fixed stellar reference coefficient, zero terrestrial reference coefficient,
and (variable columns only) a fixed positive terrestrial reference amplitude.
These are explicit conventions within the finite positive spline model, not
measurements of absolute stellar flux, grey opacity, or PWV. The reference
indices may restrict the admissible shape: report them and test sensitivity
before adopting the model. No library, no planet, no production changes.
"""
import argparse,json,fcntl
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator
from scipy.optimize import lsq_linear
from scipy.interpolate import BSpline
from .observational_empirical_tellurics import precision,profile,validate,plots,write
from .observational_telluric_followup import ProfiledModel,inputs,candidates
from .observational_extract import sha

def convention(M,z,q,ds,dt):
    z=z.copy(); q=q.copy()
    u,t=M.blocks(z)
    # Choose a well-supported stellar coefficient closest to the median
    # supported flux, not an extreme line or padded coefficient.
    good=np.flatnonzero(ds>.1*np.median(ds[ds>0]))
    j=int(good[np.argmin(abs(u[good]-np.median(u[good])))])
    shift=float(u[j]); u-=shift; q[:,0]+=shift
    # A nonnegative spline has a grey degeneracy; take its minimum
    # coefficient as the reference. This is a coefficient convention,
    # not a guarantee of zero physical opacity at a wavelength.
    k=int(np.argmin(t)); grey=float(t[k]); t-=grey
    q[:,0]-=M.am*np.exp(q[:,1])*grey
    goodt=np.flatnonzero(dt>.1*np.median(dt[dt>0]))
    l=int(goodt[np.argmax(t[goodt])])
    amplitude=float(t[l])
    if amplitude<=1e-8 or l==k: raise ValueError("No supported differential opacity")
    if np.any(abs(q[:,0])>=10) or u.min()<np.log(1e-4) or u.max()>np.log(20.):
        raise ValueError("Reference transformation violates existing bounds")
    return z,q,dict(stellar_index=j,telluric_zero_index=k,telluric_scale_index=l,
        telluric_scale=amplitude,removed_log_stellar_scale=shift,removed_grey=grey,
        stellar_reference_support=float(ds[j]),zero_reference_support=float(dt[k]),scale_reference_support=float(dt[l]))

def checkpoint(path,z,q,h,step):
    tmp=path.with_suffix(".tmp")
    with tmp.open("wb") as f:
        np.savez_compressed(f,z=z,q=q,iteration=step,history=json.dumps(h))
    tmp.replace(path)

def solve(M,ids,z,q,L,refs,variable,iterations,out,resume):
    # Remove convention coordinates from the linear operator entirely.
    fixed=[refs["stellar_index"],M.ns+refs["telluric_zero_index"]]
    if variable: fixed.append(M.ns+refs["telluric_scale_index"])
    free=np.setdiff1d(np.arange(len(z)),fixed)
    lo=np.r_[np.full(M.ns,np.log(1e-4)),np.zeros(M.nt)][free]
    hi=np.r_[np.full(M.ns,np.log(20.)),np.full(M.nt,20.)][free]
    Lf=L[:,free].tocsr()
    h=[]; start=0; damping=1e-3
    cp=out/"accepted.npz"
    if resume and cp.exists():
        with np.load(cp,allow_pickle=False) as f:
            zz=f["z"]; qq=f["q"]
            np.testing.assert_array_equal(zz[fixed],z[fixed])
            z,q=zz,qq; start=int(f["iteration"]); h=json.loads(str(f["history"]))
        if h: damping=float(h[-1].get("next_damping",damping))
    else: checkpoint(cp,z,q,h,0)
    status="iteration_limit"
    for j in range(start,iterations+1):
        print(json.dumps(dict(stage="profile",iteration=j,variable=variable)),flush=True)
        cost,q,A,Q,r=profile(M,ids,z,q,variable,L)
        A=A[:,free].tocsr()
        def proj(v): return v-Q@(Q.T@v)
        rr=np.r_[proj(r),L@z]
        grad=np.asarray(A.T@proj(r)+Lf.T@(L@z)).ravel()
        # Diagonal of the projected information, including nuisance
        # projection rather than the unprojected detector sensitivity.
        V=A.T@Q
        diag=np.asarray(A.power(2).sum(axis=0)-V.power(2).sum(axis=1).T+Lf.power(2).sum(axis=0)).ravel()
        scale=np.sqrt(np.maximum(diag,1e-8))
        pg=grad.copy(); x=z[free]
        pg[(x<=lo+1e-8)&(grad>0)]=0
        pg[(x>=hi-1e-8)&(grad<0)]=0
        def quadratic(damp,trust):
            m=A.shape[0]; l=Lf.shape[0]; n=len(free)
            def mv(v):
                s=v/scale
                return np.r_[proj(A@s),Lf@s,np.sqrt(damp)*v]
            def rm(v):
                return np.asarray(A.T@proj(v[:m])+Lf.T@v[m:m+l]).ravel()/scale+np.sqrt(damp)*v[m+l:]
            op=LinearOperator((m+l+n,n),matvec=mv,rmatvec=rm,dtype=float)
            rhs=-np.r_[rr,np.zeros(n)]
            lower=np.maximum(lo-x,-trust)*scale; upper=np.minimum(hi-x,trust)*scale
            ans=lsq_linear(op,rhs,bounds=(lower,upper),method="trf",tol=1e-10,
                lsmr_tol=1e-10,max_iter=150,lsmr_maxiter=max(2000,3*n))
            step=ans.x/scale; v=op@ans.x
            pred=float(2*(rhs@v)-v@v)
            # Do not accept solver status alone as quadratic stationarity.
            g=op.rmatvec(v-rhs)
            g[(ans.x<=lower+1e-8)&(g>0)]=0
            g[(ans.x>=upper-1e-8)&(g<0)]=0
            return step,pred,ans,float(np.max(abs(g)))
        rec=dict(iteration=j,objective=cost,projected_gradient_inf=float(np.max(abs(pg/scale))),
            tau_max=float(z[M.ns:].max()),stellar_min=float(np.exp(z[:M.ns]).min()),
            stellar_max=float(np.exp(z[:M.ns]).max()))
        if rec["projected_gradient_inf"]<np.sqrt(.005):
            print(json.dumps(dict(stage="undamped_certificate",iteration=j)),flush=True)
            step,pred,ans,kkt=quadratic(0.,np.inf)
            rec.update(undamped_decrease=pred,certificate_solver_status=int(ans.status),
                quadratic_kkt_inf=kkt,undamped_max_step=float(np.max(abs(step))))
            if ans.success and kkt<1e-4 and -1e-9<=pred<.005:
                status="stationarity_verified"; h.append(rec); checkpoint(cp,z,q,h,j); break
        print(json.dumps(rec),flush=True)
        h.append(rec)
        if j==iterations: checkpoint(cp,z,q,h,j); break
        accepted=False
        for attempt in range(12):
            print(json.dumps(dict(stage="quadratic_step",iteration=j,attempt=attempt,damping=damping)),flush=True)
            step,pred,ans,kkt=quadratic(damping,1.)
            if not ans.success or pred<=0:
                damping*=10; continue
            trial=z.copy(); trial[free]=np.clip(x+step,lo,hi)
            new,qn,*_=profile(M,ids,trial,q,variable,L,False)
            actual=cost-new
            rec.update(last_actual_decrease=actual,last_predicted_decrease=pred)
            if actual>0 and actual/pred>.1:
                z,q=trial,qn; accepted=True
                rec.update(actual_decrease=actual,predicted_decrease=pred,damping=damping)
                damping=max(1e-10,damping/5 if actual/pred>.75 else damping)
                rec["next_damping"]=damping
                checkpoint(cp,z,q,h,j+1)
                print(json.dumps(dict(stage="accepted",iteration=j+1,objective=new,actual_decrease=actual)),flush=True)
                break
            damping*=10
        if not accepted:
            status="no_descent_step"; checkpoint(cp,z,q,h,j); break
        # Stop rather than burn many hours when certified decrease and actual
        # progress are inconsistent. This is explicitly NOT certification.
        recent=[v for v in h[-6:] if "actual_decrease" in v]
        if len(recent)==6 and all(v["actual_decrease"]<.5 for v in recent) and rec.get("undamped_decrease",0)>1.:
            status="ill_conditioned_stagnation"; break
    return z,q,h,status

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--empirical",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--segment",type=int,default=16)
    p.add_argument("--iterations",type=int,default=60)
    p.add_argument("--resume",action="store_true")
    a=p.parse_args()
    source=a.source.resolve(); emp=a.empirical.resolve(); out=a.output.resolve()
    if any(out==r or r in out.parents for r in (source,emp)): raise ValueError("Separate output required")
    if a.iterations<1: raise ValueError("Positive iteration limit required")
    plan,edges,d,train,val,score,norm=inputs(source,emp,a.segment)
    rows=candidates(emp)
    out.mkdir(parents=True,exist_ok=a.resume)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    sf=out/"settings.json"
    settings=dict(source=str(source),empirical=str(emp),segment=a.segment,iterations=a.iterations,
        manifest_sha256=sha(source/"extraction_manifest.json"),empirical_settings_sha256=sha(emp/"settings.json"),
        version=1)
    if sf.exists():
        saved=json.loads(sf.read_text()); name=saved.pop("candidate"); digest=saved.pop("checkpoint_sha256")
        if saved!=settings: raise ValueError("Resume settings changed")
        r,state=next((r,f) for r,f in rows if r["name"]==name)
        if r["fit_sha256"]!=digest: raise ValueError("Source checkpoint changed")
    else:
        r,state=min(rows,key=lambda rf:rf[0]["validation"]["balanced"])
        write(sf,dict(settings,candidate=r["name"],checkpoint_sha256=r["fit_sha256"]))
    spec=r["spec"]; cfg=plan["config"]
    M=ProfiledModel(edges,d,cfg["resolution"],cfg["oversampling"],spec["stellar_spacing"],spec["telluric_spacing"],norm)
    with np.load(state,allow_pickle=False) as f:
        np.testing.assert_array_equal(M.sk,f["stellar_knots"])
        np.testing.assert_array_equal(M.tk,f["telluric_knots"])
        z0=f["z"]; q0=f["q"]
    L,ds,dt=precision(M,train,spec["stellar_penalty"],spec["telluric_penalty"])
    # Remove the old soft mean-stellar gauge: the reference coefficient
    # is now fixed exactly. All spectral smoothness/support rows remain.
    L=L[:-1].tocsr()
    z,q,refs=convention(M,z0,q0,ds,dt)
    delta=max(float(np.max(abs(M.predict(i,z,q[i])-M.predict(i,z0,q0[i])))) for i in train)
    if delta>1e-10: raise RuntimeError("Reference transform changed detector predictions")
    write(out/"reference_convention.json",dict(refs,max_prediction_change=delta,
        limitations="Reference coordinates and column prior change the regularized objective. Fixed zero coefficient restricts shapes with a different minimum; fixed amplitude selects scale. No absolute continuum measurement."))
    records=[]
    for variable in (False,True):
        dest=out/("variable_columns" if variable else "fixed_airmass"); dest.mkdir(exist_ok=True)
        result=dest/"result.json"
        # Both tests start from the same gauge-transformed original fixed
        # solution. Thus the variable scale reference is identical even if
        # the new fixed-airmass fit changes differential line amplitude.
        if a.resume and result.exists():
            rec=json.loads(result.read_text())
            if sha(dest/"fit.npz")!=rec["fit_sha256"]: raise ValueError("Completed fit changed")
            records.append(rec); continue
        zz,qq,h,status=solve(M,train,z.copy(),q.copy(),L,refs,variable,a.iterations,dest,a.resume)
        write(dest/"history.json",h)
        v,Z,qv=validate(M,zz,qq,val,score,variable)
        bounds=int(np.sum(abs(qq[train,0])>=10-1e-7)+np.sum(abs(qq[train,1])>=3-1e-7))
        if status=="stationarity_verified" and bounds: status="nuisance_boundary"
        np.savez_compressed(dest/"fit.npz",z=zz,q=qq,stellar_knots=M.sk,telluric_knots=M.tk,
            raw_stellar_support=ds,raw_telluric_support=dt,validation_residual=Z,validation_q=qv)
        plots(M,zz,qq,train,Z,dest,status)
        rec=dict(variable_column=variable,status=status,validation=v,terminal=h[-1],
            nuisance_bound_count=bounds,fit_sha256=sha(dest/"fit.npz"))
        write(result,rec); records.append(rec); write(out/"progress.json",records)
        print(json.dumps(rec),flush=True)
    write(out/"summary.json",dict(source_candidate=r["name"],original_fixed_validation=r["validation"],
        reference=refs,candidates=records,limitations="Exploratory gauge-fixed comparison. No absolute atmospheric scale, no new independent test, no planetary fit."))
    lock.close()

if __name__=="__main__": main()
