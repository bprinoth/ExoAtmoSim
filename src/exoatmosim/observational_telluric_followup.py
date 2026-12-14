"""REAL04 follow-up: two targeted tests, separate from ongoing REAL04.

Variable-column continuation never opens the library. Library audit only
compares completed fixed-airmass solutions against reference optical depths.
No planetary fit, no upload, no changes to input checkpoints.
"""
import argparse,json,fcntl
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline,PchipInterpolator
from scipy.optimize import minimize_scalar,lsq_linear
from .observational_empirical_tellurics import Model,precision,optimize,validate,plots,write
from .observational_extract import load,sha
from .observing.native_predictive import partitions
from .observing.native_pixel_forward import C

class ProfiledModel(Model):
    """Analytically profile positive throughput; optimize only log column."""
    def row(self,i,z,q,variable,mask=None,design=True):
        if not variable:
            return super().row(i,z,q,False,mask,design)
        u,t=self.blocks(z); c=np.exp(u)
        S=self.B[i]@c; tau=self.T@t
        g=self.g[i] if mask is None else self.g[i]&mask
        K=self.detector(i)[g]; w=self.w[i,g]; y=self.y[i,g]*w
        if g.sum()<10: raise ValueError("Insufficient calibration pixels")
        prior=self.column_prior_sigma
        def terms(b):
            col=self.am[i]*np.exp(b)
            f=np.exp(-col*tau)
            p=(K@(S*f))*w
            denom=float(p@p)
            if denom<=0: raise ValueError("Zero detector model")
            a=float(np.clip((p@y)/denom,np.exp(-10.),np.exp(10.)))
            r=a*p-y
            db=-a*col*(K@(S*f*tau))*w
            return a,col,f,r,db
        def cost(b):
            _,_,_,r,_=terms(b)
            return float(r@r+(b/prior)**2)
        # One-dimensional coarse bracket scan; refine each sampled minimum.
        # Includes previous value and both endpoints. Not a global guarantee.
        grid=np.linspace(-3.,3.,13)
        values=np.array([cost(b) for b in grid])
        candidates=[(values[0],grid[0]),(values[-1],grid[-1]),(cost(q[1]),q[1])]
        for j in range(1,len(grid)-1):
            if values[j]<=values[j-1] and values[j]<=values[j+1]:
                ans=minimize_scalar(cost,bounds=(grid[j-1],grid[j+1]),method="bounded",
                    options=dict(xatol=1e-10,maxiter=150))
                if ans.success: candidates.append((float(ans.fun),float(ans.x)))
        # Check intervals adjacent to endpoints as well: a narrow minimum
        # between a boundary and the first interior sample can otherwise be missed.
        for left,right in ((grid[0],grid[1]),(grid[-2],grid[-1])):
            edge=minimize_scalar(cost,bounds=(left,right),method="bounded",
                options=dict(xatol=1e-10,maxiter=150))
            if edge.success: candidates.append((float(edge.fun),float(edge.x)))
        # Also refine the interval surrounding the previous solution.
        j=int(np.clip(np.searchsorted(grid,q[1]),1,len(grid)-1))
        ans=minimize_scalar(cost,bounds=(grid[max(0,j-2)],grid[min(len(grid)-1,j+1)]),
            method="bounded",options=dict(xatol=1e-10,maxiter=150))
        if ans.success: candidates.append((float(ans.fun),float(ans.x)))
        _,b=min(candidates)
        a,col,f,r,db=terms(b)
        # Independent local projected-gradient check. A boundary is allowed
        # only with the correct one-sided derivative.
        grad=float(r@db+b/prior**2)
        scale=max(1.,np.sqrt(float(db@db)+1/prior**2))
        if (b<=-3+1e-7 and grad>0) or (b>=3-1e-7 and grad<0): grad=0.
        if abs(grad)/scale>1e-4:
            # Scalar objective can lose precision near its minimum. Root
            # refine the exact profile gradient within a local bracket.
            from scipy.optimize import brentq
            def derivative(v):
                _,_,_,rr,dd=terms(v)
                return float(rr@dd+v/prior**2)
            left=max(-3.,b-.05); right=min(3.,b+.05)
            if derivative(left)*derivative(right)<0:
                root=brentq(derivative,left,right,xtol=1e-13)
                if cost(root)<=cost(b)+1e-7:
                    b=root; a,col,f,r,db=terms(b)
            grad=float(r@db+b/prior**2)
            scale=max(1.,np.sqrt(float(db@db)+1/prior**2))
            if (b<=-3+1e-7 and grad>0) or (b>=3-1e-7 and grad<0): grad=0.
            if abs(grad)/scale>1e-4:
                raise RuntimeError(f"Uncertified profiled exposure {i}: gradient {grad/scale}")
        q=np.array([np.log(a),b]); r=np.r_[r,b/prior]
        if not design: return q,r,None,None
        f=a*f
        As=(K@self.B[i].multiply(f[:,None]).tocsr()).multiply(c[None,:])
        At=K@self.T.multiply((-col*S*f)[:,None]).tocsr()
        A=sparse.hstack((As,At),format="csr").multiply(w[:,None]).tocsr()
        A=sparse.vstack((A,sparse.csr_matrix((1,A.shape[1]))),format="csr")
        V=np.column_stack((np.r_[(K@(S*f))*w,0.],np.r_[db,1/prior]))
        free=(np.abs(q)<np.array([10.,3.])-1e-7)
        V=V[:,free]
        if V.shape[1]:
            U,s,_=np.linalg.svd(V,full_matrices=False)
            Q=U[:,s>max(1e-12,s[0]*1e-10)]
        else: Q=np.empty((len(r),0))
        return q,r,A,Q

def inputs(source,empirical,segment):
    manifest=source/"extraction_manifest.json"
    plan=json.loads(manifest.read_text())
    settings=json.loads((empirical/"settings.json").read_text())
    if settings["manifest_sha256"]!=sha(manifest) or settings["segment"]!=segment:
        raise ValueError("REAL04 source/segment mismatch")
    roots=[Path(v) for v in plan["observations"]]
    for r in roots:
        for name in ["observing_conditions.ecsv" if (r/"observing_conditions.ecsv").exists() else "obs_times"]+[f"{s}_{segment}.fits" for s in ("order","sigma","wave")]:
            f=r/name
            if sha(f)!=plan["input_sha256"][str(f)]: raise ValueError(f"Input changed: {f}")
    edges,d=load(roots,plan["config"],segment)
    oot=np.flatnonzero(d["weight"]==0)
    if edges.ndim==2: edges=edges[oot]
    d={k:v[oot] for k,v in d.items()}
    train,val,test,score=partitions(d["seed"],d["exposure"],d["weight"],d["y"].shape[1])
    for key,v in (("train",train),("validation",val),("reserved_test",test)):
        np.testing.assert_array_equal(settings[key],v)
    norm=float(settings["normalization"])
    np.testing.assert_allclose(norm,np.median(d["y"][train][d["valid"][train]]),rtol=1e-12)
    return plan,edges,d,train,val,score,norm

def candidates(empirical):
    # Snapshot completed records only. No reading of in-progress fit.npz.
    rows=[]
    for f in sorted(empirical.glob("*/result.json")):
        r=json.loads(f.read_text())
        if r["status"]!="stationarity_verified" or r["spec"]["variable_column"]: continue
        state=f.parent/"fit.npz"
        if sha(state)!=r["fit_sha256"]: raise ValueError(f"Checkpoint changed: {state}")
        rows.append((r,state))
    if not rows: raise ValueError("No completed certified fixed-airmass fits")
    return rows

def audit(plan,rows,out):
    from .observing.native_telluric import load_master
    from .observing.native_orders import vacuum
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    master=Path(plan["master"])
    if sha(master)!=plan["master_sha256"]: raise ValueError("Master changed")
    reports=[]
    for r,state in rows:
        dest=out/r["name"]; dest.mkdir(exist_ok=True)
        with np.load(state,allow_pickle=False) as f:
            k=f["telluric_knots"]; t=f["z"][-(len(k)-4):]
            support=f["raw_telluric_support"]
        # Intrinsic differential optical-depth comparison, not a detector
        # likelihood. Exclude unsupported spline padding for this diagnostic.
        x=np.linspace(k[3],k[-4],max(2000,8*len(t)))
        B=BSpline.design_matrix(x,k,3)
        mask=(B@(support>.01*np.median(support[support>0])).astype(float))>.99
        x=x[mask]; empirical=BSpline(k,t,3)(x)
        w,dry,wet,ref,names,meta=load_master(master,float(np.exp(x[0])-1.),float(np.exp(x[-1])+1.))
        lw=np.log(w); D=PchipInterpolator(lw,dry); W=PchipInterpolator(lw,wet)
        def compare(xx):
            # Free signed constant accounts for grey opacity convention;
            # nonnegative dry/wet columns. Diagnostic, not fitted to raw data.
            A=np.column_stack((np.ones(len(xx)),D(xx),W(xx)))
            fit=lsq_linear(A,empirical,bounds=([-np.inf,0.,0.],[np.inf,np.inf,np.inf]))
            if not fit.success: raise RuntimeError("Library comparison solve failed")
            residual=empirical-A@fit.x
            return float(np.sqrt(np.mean(residual**2))),fit.x,A@fit.x
        scan=[]
        for dv in np.linspace(-2.,2.,17):
            rms,coef,_=compare(x-np.log1p(dv/C))
            scan.append(dict(shift_kms=float(dv),rms=rms,offset=float(coef[0]),dry=float(coef[1]),wet=float(coef[2])))
        # Hypothetical medium errors: only compare if within loaded coverage.
        # vacuum() maps air to vacuum; evaluate both signs of the local
        # refractive displacement as diagnostics, not a proposed correction.
        airshift=np.log(vacuum(np.exp(x),"air"))-x
        medium=[]
        for sign in (-1,1):
            xx=x+sign*airshift
            if xx.min()>=lw[0] and xx.max()<=lw[-1]:
                rms,coef,_=compare(xx)
                medium.append(dict(sign=sign,rms=rms,offset=float(coef[0]),dry=float(coef[1]),wet=float(coef[2])))
        best=min(scan,key=lambda a:a["rms"]); rms,coef,pred=compare(x-np.log1p(best["shift_kms"]/C))
        zero=scan[8]
        rec=dict(name=r["name"],checkpoint_sha256=r["fit_sha256"],reference_pwv_mm=ref,
            species=names,metadata=meta,zero_shift=zero,best_small_shift=best,scan=scan,medium_hypotheses=medium,
            limitations="Intrinsic differential optical-depth comparison with free grey offset. Empirical spectrum can contain stellar leakage. Not a detector likelihood, independent atmospheric calibration or proof of a wavelength convention error.")
        write(dest/"audit.json",rec); reports.append(rec)
        fig,ax=plt.subplots(3,1,figsize=(14,9),layout="constrained")
        wave=np.exp(x)
        ax[0].plot(wave,empirical,label="Empirical")
        ax[0].plot(wave,pred,label="Best dry + wet + grey",alpha=.8)
        ax[0].legend(); ax[0].set_ylabel("Reference optical depth")
        ax[1].plot(wave,empirical-pred,lw=.7)
        ax[1].set(xlabel="Observer vacuum nm",ylabel="Optical-depth difference")
        ax[2].plot([a["shift_kms"] for a in scan],[a["rms"] for a in scan],".-")
        ax[2].set(xlabel="Hypothetical library shift [km/s]",ylabel="Optical-depth RMS")
        fig.savefig(dest/"library_comparison.png",dpi=150); plt.close(fig)
    write(out/"audit_summary.json",reports)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--empirical",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--segment",type=int,default=16)
    p.add_argument("--iterations",type=int,default=80)
    p.add_argument("--mode",choices=("columns","audit"),required=True)
    p.add_argument("--resume",action="store_true")
    a=p.parse_args()
    source=a.source.resolve(); emp=a.empirical.resolve(); out=a.output.resolve()
    if any(out==r or r in out.parents for r in (source,emp)): raise ValueError("Separate output required")
    if a.iterations<1: raise ValueError("Positive iterations required")
    plan,edges,d,train,val,score,norm=inputs(source,emp,a.segment)
    rows=candidates(emp)
    # One best fixed-column solution per completed basis; freeze snapshot
    # on first invocation so an evolving REAL04 run cannot change resume.
    best={}
    for r,f in rows:
        key=(r["spec"]["stellar_spacing"],r["spec"]["telluric_spacing"])
        if key not in best or r["validation"]["balanced"]<best[key][0]["validation"]["balanced"]: best[key]=(r,f)
    out.mkdir(parents=True,exist_ok=a.resume)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    settings=dict(source=str(source),empirical=str(emp),segment=a.segment,mode=a.mode,iterations=a.iterations,
        manifest_sha256=sha(source/"extraction_manifest.json"),empirical_settings_sha256=sha(emp/"settings.json"))
    sf=out/"settings.json"
    if sf.exists():
        saved=json.loads(sf.read_text())
        snapshot=saved.pop("snapshot")
        if saved!=settings: raise ValueError("Resume settings changed")
        lookup={r["name"]:(r,f) for r,f in rows}
        chosen=[lookup[v["name"]] for v in snapshot]
        if any(r["fit_sha256"]!=v["sha256"] for (r,f),v in zip(chosen,snapshot)): raise ValueError("Snapshot changed")
    else:
        chosen=list(best.values())
        write(sf,dict(settings,snapshot=[dict(name=r["name"],sha256=r["fit_sha256"]) for r,f in chosen]))
    if a.mode=="audit":
        audit(plan,chosen,out); lock.close(); return
    records=[]
    cfg=plan["config"]
    for r,state in chosen:
        spec=r["spec"]; dest=out/r["name"]; dest.mkdir(exist_ok=True)
        result=dest/"result.json"
        if a.resume and result.exists():
            rec=json.loads(result.read_text())
            if rec["status"]=="stationarity_verified" and sha(dest/"fit.npz")!=rec["fit_sha256"]: raise ValueError("Output checkpoint changed")
            records.append(rec); continue
        rec=dict(name=r["name"],source_sha256=r["fit_sha256"],fixed_validation=r["validation"],spec=spec,status="failed")
        try:
            M=ProfiledModel(edges,d,cfg["resolution"],cfg["oversampling"],spec["stellar_spacing"],spec["telluric_spacing"],norm)
            with np.load(state,allow_pickle=False) as f:
                np.testing.assert_array_equal(M.sk,f["stellar_knots"])
                np.testing.assert_array_equal(M.tk,f["telluric_knots"])
                z=f["z"]; q=f["q"]
            L,ds,dt=precision(M,train,spec["stellar_penalty"],spec["telluric_penalty"])
            zz,qq,h,status=optimize(M,train,z.copy(),q.copy(),True,L,a.iterations)
            write(dest/"history.json",h)
            v,Z,qv=validate(M,zz,qq,val,score,True)
            bounds=int(np.sum(np.abs(qq[train,1])>=3-1e-7)+np.sum(np.abs(qq[train,0])>=10-1e-7))
            if status=="stationarity_verified" and bounds: status="nuisance_boundary"
            np.savez_compressed(dest/"fit.npz",z=zz,q=qq,stellar_knots=M.sk,telluric_knots=M.tk,
                raw_stellar_support=ds,raw_telluric_support=dt,validation_residual=Z,validation_q=qv)
            plots(M,zz,qq,train,Z,dest,status)
            rec.update(status=status,validation=v,fit_sha256=sha(dest/"fit.npz"),terminal=h[-1],nuisance_bounds=bounds)
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc: rec["error"]=str(exc)
        finally:
            if "M" in locals(): del M
        write(result,rec); records.append(rec); write(out/"progress.json",records)
        print(json.dumps(rec),flush=True)
    write(out/"summary.json",dict(candidates=records,limitations="One variable-column continuation per completed basis, unchanged spectral penalties. Prior-dependent grey and column normalization. Reused validation partition; no planet."))

if __name__=="__main__": main()
