"""REAL03 exploratory OOT-only stellar reconstruction and instrument tests.

No planet fit, no upload, no changes to observational inputs. Sequential jobs
with checkpoint hashes. Validation exposures are reused from REAL01/02.
"""
import argparse,json,gc,fcntl
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline
from scipy.linalg import eigh
from .observational_extract import load,sha
from .observational_oot_diagnostics import build,initial,support,residual_metrics,atomic_json
from .observing.native_profile import optimize_profile,local,penalty
from .observing.native_predictive import partitions,heldout
from .observing.native_pixel_forward import C
from .observational_component_plots import save_components

def design_penalty(J,ids,anchor,degree):
    # Fixed training-only flat-star geometric/atmospheric sensitivity.
    # This is not a mask, and does not depend on fitted line amplitudes.
    N=int(J.g[ids].sum())
    raw=np.zeros(J.n)
    for i in ids:
        A=J.detector(i)[J.g[i]]@J.B[i].multiply(J.transmission(i,np.zeros(J.nuisance_size))[:,None]).tocsr()
        A=A.multiply(J.w[i,J.g[i],None])
        raw+=np.asarray(A.power(2).sum(axis=0)).ravel()
    pos=raw[raw>0]
    ref=float(np.median(pos)) if len(pos) else 0.
    weak=np.clip(1-raw/max(.01*ref,1e-30),0,1)
    # Anchor low-support log coefficients to zero (unit normalized flux).
    # Strength is explicitly tested, not a physical stellar prior.
    rows=[sparse.diags(np.sqrt(anchor*max(ref,1e-30)*weak),format="csr")]
    x=np.array([J.knots[k+1:k+4].mean() for k in range(J.n)])
    x=2*(x-x.min())/(x.max()-x.min())-1
    # Extra continuum constraints are approximate conventions, not exact
    # gauge symmetries of a finite spline basis. Test their impact.
    for k in range(1,degree+1):
        v=x if k==1 else 2*x*x-1
        v=v-v.mean(); v=v/np.linalg.norm(v)
        rows.append(sparse.csr_matrix((np.sqrt(N/J.n)*v)[None,:]))
    return sparse.vstack(rows,format="csr"),raw,weak

def full_information(J,c,q,ids,L,out):
    # Full dense projected curvature for selected solutions only.
    H=sparse.csr_matrix((J.n,J.n)); cross=[]
    for i in ids:
        _,r,A,Q=local(J,i,np.log(c),q[i],True)
        H+=A.T@A
        cross.append(np.asarray(A.T@Q))
    H=H.toarray()
    for k in range(0,len(cross),24):
        V=np.concatenate(cross[k:k+24],axis=1)
        H-=V@V.T
    H=(H+H.T)/2
    P=(L.T@L).toarray()
    ev,U=eigh(H,check_finite=False)
    scale=max(float(ev[-1]),1e-30)
    epost,V=eigh(H+P,check_finite=False)
    keep=epost>max(float(epost[-1])*1e-12,1e-20)
    cov=(V[:,keep]/epost[keep])@V[:,keep].T
    # Conditional local regularized curvature; not calibrated uncertainty.
    np.savez_compressed(out/"stellar_information.npz",H=H,P=P,eigenvalues=ev,
        covariance=cov,knots=J.knots,c=c,log_coefficients=np.log(c))
    return dict(rank_relative_1e_8=int(np.sum(ev>scale*1e-8)),dimension=J.n,
        min_eigenvalue=float(ev[0]),max_eigenvalue=float(ev[-1]),
        regularized_rank=int(keep.sum()),negative_relative_min=float(ev[0]/scale))

def line_diagnostics(J,c,q,ids,score,d,out):
    """Fixed-model diagnostic derivatives on score pixels, no refitting to them."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    oldg=J.g.copy(); oldw=J.w.copy()
    rows=[]; fitted=[]
    h=.05
    star=BSpline(J.knots,c,3,extrapolate=True)
    for i in ids:
        hold=oldg[i]&score[i]; cal=oldg[i]&~score[i]
        try:
            J.g[i]=cal; J.w[i]=np.where(cal,oldw[i],0.)
            qi,*_=local(J,i,np.log(c),q[i],True)
        finally:
            J.g[i]=oldg[i]; J.w[i]=oldw[i]
        fitted.append(qi.copy())
        K=J.detector(i)[hold]; wt=oldw[i,hold]
        S=J.B[i]@c; T=J.transmission(i,qi)
        a=np.exp(qi[2]+(qi[3:]@J.poly[:J.degree] if J.degree else 0.))
        x=J.x-np.log1p(J.rv[i]/C)
        dx=h/C
        ds=(star(x-dx)-star(x+dx))/(2*h)
        # Numerical derivative of telluric-template position, holding
        # throughput and stellar spectrum fixed.
        dt=(np.exp(-J.tau(i,qi,J.x-dx))-np.exp(-J.tau(i,qi,J.x+dx)))/(2*h)
        deriv=np.column_stack(((K@(ds*T))*wt,(K@(S*a*dt))*wt))
        z=(J.y[i,hold]-J.predict(i,c,qi)[hold])*wt
        # Correlations only: a derivative-like residual can have multiple
        # origins; these are not estimates of calibrated velocity offsets.
        den=np.linalg.norm(deriv,axis=0)*np.linalg.norm(z)
        corr=np.divide(deriv.T@z,den,out=np.zeros(2),where=den>0)
        rows.append(dict(night=int(d["seed"][i]),exposure=int(d["exposure"][i]),
            stellar_derivative_cosine=float(corr[0]),telluric_derivative_cosine=float(corr[1])))
    atomic_json(out/"line_diagnostics.json",rows)
    fig,ax=plt.subplots(2,1,figsize=(12,6),layout="constrained")
    for night in np.unique(d["seed"][ids]):
        rr=[r for r in rows if r["night"]==night]
        for j,k in enumerate(("stellar_derivative_cosine","telluric_derivative_cosine")):
            ax[j].plot([r["exposure"] for r in rr],[r[k] for r in rr],".-",label=f"Night {night}")
            ax[j].set(ylabel=k.replace("_"," "),xlabel="Exposure index")
    for a in ax: a.axhline(0,color="k",lw=.5); a.legend()
    fig.savefig(out/"line_diagnostics.png",dpi=150); plt.close(fig)
    # Plot wavelength dependent throughput separately; existing components
    # plot reports only its scalar term.
    fig,ax=plt.subplots(len(np.unique(d["seed"][ids])),1,figsize=(12,7),squeeze=False,layout="constrained")
    for a,night in zip(ax[:,0],np.unique(d["seed"][ids])):
        x=J.x[::max(1,len(J.x)//2000)]
        pol=J.poly[:J.degree,::max(1,len(J.x)//2000)]
        fq=np.asarray(fitted)[d["seed"][ids]==night]
        vals=np.exp(fq[:,2,None]+fq[:,3:]@pol)
        lo,med,hi=np.percentile(vals,[5,50,95],axis=0)
        a.plot(np.exp(x),med); a.fill_between(np.exp(x),lo,hi,alpha=.2)
        a.set(title=f"Night {night}: validation calibration pixels",xlabel="Observer vacuum nm",ylabel="Throughput")
    fig.savefig(out/"throughput_shape.png",dpi=150); plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--segment",type=int,default=16)
    p.add_argument("--iterations",type=int,default=120)
    p.add_argument("--resume",action="store_true")
    a=p.parse_args()
    source=a.source.resolve(); out=a.output.resolve()
    if out==source or source in out.parents: raise ValueError("Separate output required")
    if a.iterations<1: raise ValueError("Positive iteration limit required")
    manifest=source/"extraction_manifest.json"
    plan=json.loads(manifest.read_text()); cfg=plan["config"]
    if not cfg.get("fit_throughput"): raise ValueError("Require REAL01 scalar throughput source")
    master=Path(plan["master"]); roots=[Path(v) for v in plan["observations"]]
    if sha(master)!=plan["master_sha256"]: raise ValueError("Master changed")
    for r in roots:
        for name in ["observing_conditions.ecsv" if (r/"observing_conditions.ecsv").exists() else "obs_times"]+[f"{s}_{a.segment}.fits" for s in ("order","sigma","wave")]:
            f=r/name
            if sha(f)!=plan["input_sha256"][str(f)]: raise ValueError(f"Input changed: {f}")
    sel=source/f"selection_{a.segment:02d}"
    report=json.loads((sel/"selection.json").read_text())
    winner=[r for r in report["candidates"] if r["spacing_kms"]==report["selected_spacing_kms"] and r["penalty"]==report["selected_penalty"] and r["status"]=="stationarity_verified"]
    if len(winner)!=1: raise ValueError("Require certified REAL01 training solution")
    warm=sel/"selected_training.npz"
    with np.load(warm,allow_pickle=False) as f:
        start=(f["stellar_knots"],f["stellar_coefficients"],f["log_columns"])
        norm=float(f["normalization"])
    edges,d=load(roots,cfg,a.segment)
    oot=np.flatnonzero(d["weight"]==0)
    if edges.ndim==2: edges=edges[oot]
    d={k:v[oot] for k,v in d.items()}
    train,val,test,score=partitions(d["seed"],d["exposure"],d["weight"],d["y"].shape[1])
    for key,v in (("train_ids",train),("validation_ids",val),("test_ids",test),("exposure_seed",d["seed"]),("source_exposure",d["exposure"])):
        np.testing.assert_array_equal(report[key],v)
    out.mkdir(parents=True,exist_ok=a.resume)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    settings=dict(source=str(source),manifest_sha256=sha(manifest),selection_sha256=sha(sel/"selection.json"),
        warm_sha256=sha(warm),segment=a.segment,iterations=a.iterations,train=train.tolist(),validation=val.tolist(),
        reserved_test=test.tolist(),tolerance=.005,version=1,
        limitations="Reused OOT validation; no independent new test; independent provided pixel weights. Support anchor and continuum conventions are explicit modelling assumptions. No planet.")
    settings_path=out/"settings.json"
    if settings_path.exists():
        if json.loads(settings_path.read_text())!=settings: raise ValueError("Resume settings changed")
    else: atomic_json(settings_path,settings)
    records=[]
    base=dict(shifts=[0.]*len(roots),R=float(cfg["resolution"]),degree=0,tell_shift=0.,
        spacing=float(report["selected_spacing_kms"]),lam=float(report["selected_penalty"]),anchor=0.,continuum=0)
    def run(name,spec,old,ids=train,vids=val,full=False,cold=False):
        dest=out/name; dest.mkdir(exist_ok=True)
        record=dest/"result.json"; state=dest/"fit.npz"
        key=dict(spec=spec,train=ids.tolist(),validation=vids.tolist(),full=full,cold=cold)
        if a.resume and record.exists():
            rec=json.loads(record.read_text())
            if rec["key"]!=key: raise ValueError("Candidate settings changed")
            fit=None
            if rec["status"]=="stationarity_verified":
                if sha(state)!=rec["fit_sha256"]: raise ValueError("Checkpoint changed")
                with np.load(state,allow_pickle=False) as f: fit=(f["knots"],f["c"],f["q"])
            records.append(rec); return rec,fit
        rec=dict(name=name,key=key,spec=spec,status="failed")
        try:
            J=build(edges,d,cfg,master,spec["spacing"],norm,spec)
            Lx,raw,weak=design_penalty(J,ids,spec["anchor"],spec["continuum"])
            np.savez_compressed(dest/"fixed_support.npz",raw=raw,weak=weak,knots=J.knots)
            if cold: c=np.ones(J.n); q=np.zeros((len(d["seed"]),J.nuisance_size))
            else:
                try: c,q=initial(J,old)
                except (ValueError,RuntimeError,np.linalg.LinAlgError):
                    c=np.ones(J.n); q=np.zeros((len(d["seed"]),J.nuisance_size))
                    rec["warm_fallback"]="flat"
            c,q,h=optimize_profile(J,ids,c,q,spec["lam"],a.iterations,name,tol=.005,extra_precision_rows=Lx)
            atomic_json(dest/"history.json",h)
            status=h[-1]["status"]
            np.savez_compressed(state,knots=J.knots,c=c,q=q)
            rec.update(status=status,training=J.metrics(ids,c,q),fit_sha256=sha(state))
            save_components(J,c,q,d,dest,ids=ids,status=status)
            if status=="stationarity_verified":
                if c.min()<=1.01e-4 or c.max()>=19.99: raise ValueError("Stellar coefficient boundary")
                v,_=heldout(J,vids,c,q,score); rec["validation"]=v
                rec["support"]=support(J,c,q,ids,d,dest)
                rec["residuals_by_night"]=residual_metrics(J,c,q,vids,score,d,dest)
                rec["balanced_validation"]=float(np.mean([r["chi2_per_valid"] for r in rec["residuals_by_night"]]))
                rec["nuisance_bound_count"]=int(np.sum((q[ids]<=J.nuisance_bounds[0]+1e-7)|(q[ids]>=J.nuisance_bounds[1]-1e-7)))
                if full:
                    L=sparse.vstack((penalty(J,spec["lam"],int(J.g[ids].sum())),Lx),format="csr")
                    rec["information"]=full_information(J,c,q,ids,L,dest)
                    line_diagnostics(J,c,q,vids,score,d,dest)
                fit=(J.knots.copy(),c,q)
            else: fit=None
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
            rec.update(status="failed",error=str(exc)); fit=None
        finally:
            if "J" in locals(): del J
            gc.collect()
        atomic_json(record,rec); records.append(rec)
        atomic_json(out/"progress.json",records)
        print(json.dumps(rec),flush=True)
        return rec,fit
    def choose(options):
        good=[(r,f) for r,f in options if r["status"]=="stationarity_verified" and f is not None]
        if not good: return None
        return min(good,key=lambda rf:rf[0]["balanced_validation"])
    baseline=run("a00_baseline",base,start,full=True)
    # Compare three support strengths. Keep baseline as diagnostic control.
    anchors=[run(f"a_anchor_{v:g}",dict(base,anchor=v),start) for v in (.01,.1,1.)]
    anchored=choose(anchors)
    if anchored is None: anchored=baseline if baseline[1] is not None else (dict(spec=dict(base,anchor=.1)),start)
    # Full spacing/penalty grid. Fresh warm start for each spacing; descend
    # from strong to weak regularization within each spacing.
    grid=[]
    for sp in (1.,1.5,2.,3.):
        old=anchored[1]
        for lam in (10000.,1000.,100.,10.,1.,.1):
            spec=dict(base,spacing=sp,lam=lam,anchor=anchored[0]["spec"]["anchor"])
            if spec["anchor"]==0.: spec["anchor"]=.1
            r,f=run(f"b_spacing_{sp:g}_lambda_{lam:g}",spec,old)
            grid.append((r,f))
            if f is not None: old=f
    best=choose(grid+anchors)
    if best is None: raise RuntimeError("No certified anchored candidate; see progress.json")
    # Repeat continuum models with and without extra polynomial constraints.
    options=[best]
    for deg in (1,2):
        for constraint in (0,deg):
            spec=dict(best[0]["spec"],degree=deg,continuum=constraint)
            options.append(run(f"c_degree_{deg}_constraint_{constraint}",spec,best[1]))
    best=choose(options)
    # Finite instrumental scans on the improved stellar representation.
    for night in range(len(roots)):
        options=[best]
        for dv in (-1.,-.25,.25,1.):
            spec=dict(best[0]["spec"]); spec["shifts"]=list(spec["shifts"]); spec["shifts"][night]=dv
            options.append(run(f"d_night_{night}_shift_{dv:+g}",spec,best[1]))
        best=choose(options)
    options=[best]
    for R in (70000.,85000.,115000.,130000.):
        options.append(run(f"d_R_{R:g}",dict(best[0]["spec"],R=R),best[1]))
    best=choose(options)
    options=[best]
    for dv in (-.5,-.25,.25,.5):
        options.append(run(f"e_template_shift_{dv:+g}",dict(best[0]["spec"],tell_shift=dv),best[1]))
    best=choose(options)
    final=run("f_joint_selected",best[0]["spec"],best[1],full=True)
    cold=run("f_joint_cold",best[0]["spec"],best[1],full=True,cold=True)
    best=choose([best,final,cold])
    # Independent night fits on the same coordinate basis. Only that night's
    # training pixels contribute to the objective and support regularization.
    night_fits=[]
    for night in range(len(roots)):
        ids=train[d["seed"][train]==night]; vids=val[d["seed"][val]==night]
        r,f=run(f"g_night_{night}_only",best[0]["spec"],best[1],ids=ids,vids=vids,full=True,cold=True)
        night_fits.append((r,f))
    # Compare coefficient-space curvature bands on same wavelength grid.
    # No post-hoc continuum alignment: differences include normalization.
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,1,figsize=(14,9),layout="constrained")
    knots,c,q=best[1]; x=np.linspace(knots[3],knots[-4],3*len(c))
    B=BSpline.design_matrix(x,knots,3).toarray()
    ax[0].plot(np.exp(x),B@c,label="Joint selected",color="k")
    for r,f in night_fits:
        if f is None: continue
        k,ci,qi=f; b=BSpline.design_matrix(x,k,3,extrapolate=False).toarray()
        with np.load(out/r["name"]/"stellar_information.npz",allow_pickle=False) as z:
            cov=z["covariance"]; H=z["H"]
        sup=np.maximum(np.diag(H),0); pos=sup[sup>0]
        if not len(pos): continue
        mask=(b@(sup>.01*np.median(pos)).astype(float))>.99
        y=b@ci
        # The local log-coefficient covariance transforms through dS/du.
        A=b*ci[None,:]
        se=np.sqrt(np.maximum(np.einsum("ij,jk,ik->i",A,cov,A),0))
        line,=ax[0].plot(np.exp(x),np.where(mask,y,np.nan),lw=.7,label=r["name"])
        ax[0].fill_between(np.exp(x),np.where(mask,y-se,np.nan),np.where(mask,y+se,np.nan),color=line.get_color(),alpha=.12)
        ax[1].plot(np.exp(x),np.where(mask,y-B@c,np.nan),lw=.7,label=r["name"])
    ax[0].set_ylabel("Relative stellar flux"); ax[0].legend()
    ax[1].set(xlabel="Stellar rest vacuum nm",ylabel="Night minus joint (normalization-dependent)")
    ax[1].legend(); fig.savefig(out/"night_consistency.png",dpi=150); plt.close(fig)
    good=[r for r in records if r["status"]=="stationarity_verified" and r["key"]["train"]==train.tolist()]
    fig,ax=plt.subplots(figsize=(13,max(5,.32*len(good))),layout="constrained")
    ax.barh([r["name"] for r in good],[r["balanced_validation"] for r in good]); ax.invert_yaxis()
    ax.set_xlabel("Mean of night-specific held-out chi-square per pixel")
    fig.savefig(out/"model_comparison.png",dpi=150); plt.close(fig)
    atomic_json(out/"summary.json",dict(selected=best[0],baseline=baseline[0],candidates=records,
        night_fits=[r for r,f in night_fits],limitations=settings["limitations"]))
    lock.close()

if __name__=="__main__":
    main()
