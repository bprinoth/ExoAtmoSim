"""SIM09/REAL09: accelerated S06, verified checkpoint continuation."""
import argparse, json, time, sys, subprocess, fcntl, shutil
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline
from scipy.optimize import lsq_linear
from scipy.ndimage import gaussian_filter1d
from .observational_sim07 import Model as ReferenceModel, GRID, precision, plot_checkpoint, kkt
from .observational_fast09 import FastModel as Model, assemble, objective, fast_box as dense_box, check_kernels
from .observational_real06 import get_inputs, base_model, save_npz
from .observational_extract import sha
from .observational_overnight import atomic, read
from .observing.native_pixel_forward import C
from .observing.native_planet_information import information

def optimize_oot(M,ids,z,q,L,out,iterations):
    cp=out/"accepted.npz"; h=[]; start=0; damping=1e-4
    if cp.exists():
        with np.load(cp,allow_pickle=False) as f:
            z,q=f["z"],f["q"]; start=int(f["iteration"]); h=json.loads(str(f["history"])); damping=float(f["damping"])
    R=(L.T@L).toarray(); ns=M.ns+M.nt
    M.check_id=int(ids[0])
    def save(j):
        save_npz(cp,z=z,q=q,iteration=j,history=json.dumps(h),damping=damping)
        atomic(out/"history.json",h)
        plot_checkpoint(M,z,out)
    if start>iterations: raise ValueError("Iteration cap precedes checkpoint; increase --iterations")
    status="iteration_limit"
    for j in range(start,iterations+1):
        tic=time.monotonic(); print("profile",j,flush=True)
        cost,q,H,g,_=assemble(M,ids,z,q,L)
        qp_start=time.monotonic()
        H+=R; g+=R@z
        scale=np.sqrt(np.maximum(np.diag(H),1e-8))
        H/=scale[:,None]; H/=scale[None,:]; g/=scale
        lo=(M.zlo-z)*scale; hi=(M.zhi-z)*scale
        rec=dict(iteration=j,objective=cost,gradient=kkt(np.zeros(len(z)),g,lo,hi))
        h.append(rec)
        step,_,_=dense_box(H,g,lo,hi)
        decrease=float(-2*g@step-step@H@step)
        cert=kkt(step,H@step+g,lo,hi)
        rec["quadratic_seconds"]=time.monotonic()-qp_start
        rec.update(undamped_decrease=decrease,quadratic_kkt=cert)
        if cert<=1e-4 and -1e-10<=decrease<.005 and rec["gradient"]<np.sqrt(.005):
            status="stationarity_verified"; save(j); break
        if j==iterations: save(j); break
        # First iteration: conditional planet-only step (same objective).
        # Subsequent iterations: full joint solve, different units for trust.
        for attempt in range(10):
            radius=np.r_[np.ones(ns),np.full(M.np,10.)]*scale
            low=np.maximum(lo,-radius); high=np.minimum(hi,radius)
            low[ns:]=0.; high[ns:]=0.
            D=H.copy(); D.flat[::len(z)+1]+=damping
            v,_,_=dense_box(D,g,low,high)
            predicted=float(-2*g@v-v@H@v)
            if kkt(v,D@v+g,low,high)>1e-4 or predicted<=0: damping*=10; continue
            trial=np.clip(z+v/scale,M.zlo,M.zhi)
            try: new,qn=objective(M,ids,trial,q,L)
            except RuntimeError: damping*=10; continue
            if cost-new>0 and (cost-new)/predicted>.1:
                z,q=trial,qn
                rec.update(actual_decrease=cost-new,predicted_decrease=predicted,seconds=time.monotonic()-tic)
                damping=max(1e-10,damping/5)
                save(j+1); break
            damping*=10
        else: status="no_descent_step"; save(j); break
        print(json.dumps(rec),flush=True)
    return z,q,h,status


def optimize(M,ids,z,q,L,out,iterations):
    cp=out/"accepted.npz"; h=[]; start=0; damping=1e-4
    if cp.exists():
        with np.load(cp,allow_pickle=False) as f:
            z,q=f["z"],f["q"]; start=int(f["iteration"]); h=json.loads(str(f["history"])); damping=float(f["damping"])
    R=(L.T@L).toarray(); ns=M.ns+M.nt
    M.check_id=int(next(i for i in ids if M.d["weight"][i]>0))
    def save(j):
        save_npz(cp,z=z,q=q,iteration=j,history=json.dumps(h),damping=damping)
        atomic(out/"history.json",h)
        plot_checkpoint(M,z,out)
    status="iteration_limit"
    for j in range(start,iterations+1):
        tic=time.monotonic(); print("profile",j,flush=True)
        cost,q,H,g,_=assemble(M,ids,z,q,L)
        qp_start=time.monotonic()
        H+=R; g+=R@z
        scale=np.sqrt(np.maximum(np.diag(H),1e-8))
        H/=scale[:,None]; H/=scale[None,:]; g/=scale
        lo=(M.zlo-z)*scale; hi=(M.zhi-z)*scale
        rec=dict(iteration=j,objective=cost,gradient=kkt(np.zeros(len(z)),g,lo,hi))
        h.append(rec)
        step,_,_=dense_box(H,g,lo,hi)
        decrease=float(-2*g@step-step@H@step)
        cert=kkt(step,H@step+g,lo,hi)
        rec["quadratic_seconds"]=time.monotonic()-qp_start
        rec.update(undamped_decrease=decrease,quadratic_kkt=cert)
        if cert<=1e-4 and -1e-10<=decrease<.005 and rec["gradient"]<np.sqrt(.005):
            status="stationarity_verified"; save(j); break
        if j==iterations: save(j); break
        # First iteration: conditional planet-only step (same objective).
        # Subsequent iterations: full joint solve, different units for trust.
        for attempt in range(10):
            radius=np.r_[np.ones(ns),np.full(M.np,10.)]*scale
            low=np.maximum(lo,-radius); high=np.minimum(hi,radius)
            if j==0 and attempt==0: low[:ns]=0.; high[:ns]=0.
            D=H.copy(); D.flat[::len(z)+1]+=damping
            v,_,_=dense_box(D,g,low,high)
            predicted=float(-2*g@v-v@H@v)
            if kkt(v,D@v+g,low,high)>1e-4 or predicted<=0: damping*=10; continue
            trial=np.clip(z+v/scale,M.zlo,M.zhi)
            try: new,qn=objective(M,ids,trial,q,L)
            except RuntimeError: damping*=10; continue
            if cost-new>0 and (cost-new)/predicted>.1:
                z,q=trial,qn
                rec.update(actual_decrease=cost-new,predicted_decrease=predicted,seconds=time.monotonic()-tic)
                damping=max(1e-10,damping/5)
                save(j+1); break
            damping*=10
        else: status="no_descent_step"; save(j); break
        print(json.dumps(rec),flush=True)
    return z,q,h,status


def transfer(M,ref,z,q):
    with np.load(ref/"oot_initialization.npz",allow_pickle=False) as f:
        sk=f["stellar_knots"]; c=f["stellar_coefficients"]; q0=f["log_columns"]
    oldnorm=read(ref/"fit_settings.json")["normalization"]
    x=np.linspace(M.sk[3],M.sk[-4],8*M.ns)
    y=BSpline(sk,c,3)(np.clip(x,sk[3],sk[-4]))*oldnorm/M.norm
    B=BSpline.design_matrix(x,M.sk,3)@M.mix
    ans=lsq_linear(B,y,bounds=(1e-4,20.),tol=1e-10,max_iter=150)
    if not ans.success: raise RuntimeError("OOT transfer failed")
    z[:M.ns]=np.log(ans.x); q[:,:2]=q0[:,:2]
    if q0.shape[1]>2: q[:,2]=q0[:,2]
    return z,np.clip(q,M.ql,M.qh)

def fit(plan,k,out):
    cfg=plan["config"]; edges,d,b=get_inputs(plan,k)
    flags=GRID[plan["case"]]; _,_,_,_,ss,sw,ps,pw=flags
    ids=np.arange(len(d["weight"])); oot=ids[d["weight"]==0]; inside=ids[d["weight"]>0]
    if len(oot)<10 or not len(inside): raise ValueError("Insufficient OOT/transit")
    norm=float(np.median(d["y"][oot][d["valid"][oot]]))
    if not np.isfinite(norm) or norm<=0: raise ValueError("Invalid normalization")
    args,_=base_model(edges,d,b,cfg,Path(plan["master"]),norm,ss,sw)
    M=Model(*args,width=sw,blaze=b,planet_spacing=ps,planet_width=pw,flags=flags,workers=plan["threads"],cache_mb=plan["cache_mb"])
    z=np.zeros(len(M.zlo)); q=np.zeros((len(ids),M.nq+3))
    for i in ids:
        g=M.g[i]; q[i,2]=np.log(max(float(np.median(M.y[i,g]/b[i,g])),1e-4))
    q=np.clip(q,M.ql,M.qh)
    L=precision(M,ids,cfg,plan["stellar_penalty"])
    out.mkdir(parents=True,exist_ok=True)
    import_checkpoints(plan,k,out)
    o=out/"oot"; o.mkdir(exist_ok=True)
    if plan["checkpoint_only"] and not (o/"fit.npz").exists(): raise ValueError("Checkpoint-only requires saved OOT fit")
    if (o/"fit.npz").exists():
        with np.load(o/"fit.npz",allow_pickle=False) as f: z,q=f["z"],f["q"]
        osummary=read(o/"summary.json")
    elif str(k) in plan["warm_segments"]:
        ref=Path(plan["reference"])/f"segment_{k:02d}"
        if sha(ref/"oot_initialization.npz")!=plan["warm_segments"][str(k)]: raise ValueError("Changed reference")
        z,q=transfer(M,ref,z,q)
        osummary=dict(status="original_oot_transfer")
        atomic(o/"summary.json",osummary); save_npz(o/"fit.npz",z=z,q=q)
    else:
        # Same S06 objective and physical model, zero planet in OOT.
        z,q,h,status=optimize_oot(M,oot,z,q,L,o,plan["oot_iterations"])
        osummary=dict(status=status,history=h)
        atomic(o/"summary.json",osummary); save_npz(o/"fit.npz",z=z,q=q)
    if not np.allclose(z[M.ns+M.nt:],0.,atol=1e-12,rtol=0): raise ValueError("Nonzero OOT planet")
    oot_z=z.copy()
    j=out/"joint"; j.mkdir(exist_ok=True)
    cp=j/"accepted.npz"
    if cp.exists():
        with np.load(cp,allow_pickle=False) as f: z,q=f["z"],f["q"]
    checks=[check_kernels(M,z,q,int(i)) for i in (oot[0],inside[0],inside[-1])]
    atomic(out/"kernel_checks.json",checks)
    if plan["benchmark_rows"] and not (out/"benchmark.json").exists():
        benchmark(M,args,b,flags,sw,ps,pw,z,q,ids,out,plan["benchmark_rows"])
    if plan["checkpoint_only"]:
        if not cp.exists(): raise ValueError("Checkpoint-only requires an accepted joint state")
        h=[]; status="provisional_checkpoint"
        with np.load(cp,allow_pickle=False) as f: h=json.loads(str(f["history"]))
        M.check_id=int(inside[0])
    else:
        z,q,h,status=optimize(M,ids,z,q,L,j,plan["iterations"])
    M.check_id=int(inside[0])
    cost,q,H,g,G=assemble(M,ids,z,q,L,noise=True)
    R=(L.T@L).toarray(); info=information(H,R,G,M.ns+M.nt)
    atomic(out/"timings.json",M.timings)
    M.close()
    pred=np.stack([M.prediction(i,z,q[i]) for i in ids])
    resid=(pred-M.y)*M.w
    sx=np.linspace(M.sk[3],M.sk[-4],8*M.ns)
    star=BSpline(M.sk,M.mix@np.exp(z[:M.ns]),3)(sx)
    star0=BSpline(M.sk,M.mix@np.exp(oot_z[:M.ns]),3)(sx)
    depth=z[M.ns+M.nt:]*1000
    save_npz(out/"measurement.npz",planet_knots=M.pk,planet_mixing=M.pm.toarray(),
        planet_coefficients_ppm=depth,planet_precision=R[M.ns+M.nt:,M.ns+M.nt:],
        shared=z,local=q,stellar_knots=M.sk,stellar_coefficients=M.mix@np.exp(z[:M.ns]),
        stellar_wavelength_nm=np.exp(sx),stellar_flux=star,oot_stellar_flux=star0,
        telluric_knots=M.tk,seed=d["seed"],exposure=d["exposure"],transit_weight=d["weight"],
        fit_ids=ids,detector_edges_nm=edges,residual_sigma=resid,valid=M.g,normalization=norm,**info)
    x=np.arange(M.pk[3],M.pk[-4],.5/C)
    ee=M.edges[inside]; shifts=np.log1p(d["vp"][inside]/C)
    lo=max(x[0],np.max(np.log(ee[:,0])-shifts)+20/C)
    hi=min(x[-1],np.min(np.log(ee[:,-1])-shifts)-20/C)
    keep=(x>=lo)&(x<=hi)
    if not keep.any(): raise ValueError("No common rest coverage")
    B=(BSpline.design_matrix(x,M.pk,3)@M.pm).toarray()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(3,1,figsize=(14,10),layout="constrained")
    ax[0].plot(np.exp(sx),star0,label="OOT"); ax[0].plot(np.exp(sx),star,label="Joint"); ax[0].legend()
    dry=np.exp(M.T@z[M.ns:M.ns+M.nt0]); wet=np.exp(M.T@z[M.ns+M.nt0:M.ns+M.nt])
    ax[1].plot(np.exp(M.x),dry,label="Dry opacity correction"); ax[1].plot(np.exp(M.x),wet,label="Wet opacity correction"); ax[1].legend()
    for rr in (100000,50000):
        sig=C*np.sqrt(max(0.,1/rr**2-1/100000**2))/np.sqrt(8*np.log(2))/.5
        T=(gaussian_filter1d(B,sig,axis=0) if sig>0 else B)[keep][::4]
        T=T-T.mean(axis=0)
        w=np.exp(x[keep][::4]); y=T@depth
        cov=T@info["detector_noise_covariance"]@T.T*1e6
        se=np.sqrt(np.maximum(np.diag(cov),0))
        save_npz(out/f"report_R{rr}.npz",wavelength_nm=w,depth_ppm=y,covariance_ppm2=cov,
                 reporting_matrix=T,response_to_latent=T@info["response"],planet_knots=M.pk,planet_mixing=M.pm.toarray())
        ax[2].plot(w,y,label=f"Nominal R{rr}"); ax[2].fill_between(w,y-se,y+se,alpha=.15)
    ax[2].set(xlabel="Planet rest vacuum nm",ylabel="Mean-relative depth ppm"); ax[2].legend()
    fig.savefig(out/"spectra.png",dpi=130); plt.close(fig)
    fig,ax=plt.subplots(1,3,figsize=(16,6),layout="constrained")
    for a,arr,title in zip(ax,(M.y,pred,resid),("Observed normalized flux","Predicted normalized flux","Residual / sigma")):
        im=a.imshow(np.where(M.g,arr,np.nan),aspect="auto",**(dict(vmin=-5,vmax=5,cmap="RdBu_r") if title.startswith("Residual") else {}))
        a.set(title=title,xlabel="Native pixel",ylabel="Exposure"); fig.colorbar(im,ax=a)
    fig.savefig(out/"detector.png",dpi=130); plt.close(fig)
    shared_bounds=int(np.sum((z<=M.zlo+1e-8)|(z>=M.zhi-1e-8)))
    summary=dict(segment=k,case=plan["case"],status=status,oot=osummary,history=h,
        detector_chi2=float(np.mean(resid[M.g]**2)),response_trace=float(np.trace(info["response"])),
        shared_bounds=shared_bounds,marginal_nuisance_calls=M.marginal_count,
        marginal_max_predicted_decrease=M.marginal_max,
        noise_floor_active=int(np.sum(M.g&(d["sigma"]/norm<1e-6))),
        fit_sha256=sha(out/"measurement.npz"),
        limitations="Exploratory local response; shared active bounds not projected. Fixed orbital geometry and stellar RV; Gaussian LSF; no independent holdout, null test or empirical response certification. Reporting resolutions nominal.")
    atomic(out/"summary.json",summary)

def benchmark(M,args,b,flags,sw,ps,pw,z,q,ids,out,count):
    # Compare the original serial exposure profiler against the parallel
    # implementation on identical initial states and evenly spaced rows.
    sample=np.unique(ids[np.linspace(0,len(ids)-1,min(count,len(ids)),dtype=int)])
    ref=ReferenceModel(*args,width=sw,blaze=b,planet_spacing=ps,planet_width=pw,flags=flags)
    ref.check_id=int(sample[0]); M.check_id=int(sample[0])
    probe=np.random.default_rng(91).normal(size=len(z))
    def reduced(result):
        qi,r,A,Q=result; v=A@probe
        return qi,r,v-Q@(Q.T@v)
    tic=time.monotonic()
    old=[reduced(ref.row(int(i),z,q[i],True,design=True)) for i in sample]
    slow=time.monotonic()-tic
    tic=time.monotonic()
    new=[reduced(result) for i,result in M.rows(sample,z,q,True)]
    fast=time.monotonic()-tic
    comparisons=[]
    for i,(qo,ro,vo),(qn,rn,vn) in zip(sample,old,new):
        comparisons.append(dict(exposure=int(i),nuisance_max_abs=float(np.max(abs(qo-qn))),
            residual_relative=float(np.linalg.norm(ro-rn)/max(np.linalg.norm(ro),1e-30)),
            objective_relative=float(abs(ro@ro-rn@rn)/max(ro@ro,1.)),
            projected_derivative_relative=float(np.linalg.norm(vo-vn)/max(np.linalg.norm(vo),1e-30))))
    result=dict(rows=len(sample),threads=M.workers,reference_seconds=slow,fast_seconds=fast,speedup=slow/max(fast,1e-30),comparisons=comparisons)
    atomic(out/"benchmark.json",result); print(json.dumps(result),flush=True)
    if any(r["objective_relative"]>1e-5 or r["residual_relative"]>1e-3 or r["projected_derivative_relative"]>1e-3 for r in comparisons):
        raise RuntimeError("Fast/reference exposure benchmark mismatch; inspect benchmark.json")

def import_checkpoints(plan,k,out):
    source=plan.get("resume_from")
    if not source: return
    src=Path(source)/f"segment_{k:02d}"
    if (out/"checkpoint_transfer.json").exists(): return
    copied={}
    for name in ("oot/fit.npz","oot/summary.json","oot/accepted.npz","joint/accepted.npz"):
        old=src/name; new=out/name
        if not old.is_file(): continue
        digest=sha(old)
        if new.exists():
            if sha(new)!=digest: raise ValueError("Refuse to overwrite destination checkpoint")
        else:
            new.parent.mkdir(parents=True,exist_ok=True)
            tmp=new.with_name(new.name+".transfer.tmp")
            shutil.copy2(old,tmp)
            if sha(tmp)!=digest: raise ValueError("Checkpoint copy mismatch")
            tmp.replace(new)
        copied[name]=digest
    atomic(out/"checkpoint_transfer.json",copied)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--kind",choices=["simulation","real"],required=True)
    p.add_argument("--config",type=Path)
    p.add_argument("--reference",type=Path,required=True,help="REG01 reference fixes numerical priors; its OOT initialization reused only for matching simulation inputs")
    p.add_argument("--master",type=Path)
    p.add_argument("--observations",type=Path,nargs="+")
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--case",choices=["S05_lsf","S06_planet_coarse"],default="S06_planet_coarse")
    p.add_argument("--segments",type=int,nargs="+",default=[16]+[k for k in range(21) if k!=16])
    p.add_argument("--iterations",type=int,default=20)
    p.add_argument("--oot-iterations",type=int,default=20)
    p.add_argument("--hours",type=float,default=12.)
    p.add_argument("--segment-hours",type=float,default=3.)
    p.add_argument("--benchmark-rows",type=int,default=0,help="Optional original-versus-fast exposure profiler comparison per segment")
    p.add_argument("--threads",type=int,default=4)
    p.add_argument("--cache-mb",type=int,default=512)
    p.add_argument("--resume-from",type=Path)
    p.add_argument("--checkpoint-only",action="store_true")
    p.add_argument("--worker",type=int)
    a=p.parse_args(); out=a.output.resolve(); ref=a.reference.resolve()
    if len(set(a.segments))!=len(a.segments) or any(k not in range(21) for k in a.segments): p.error("Invalid segments")
    if min(a.hours,a.segment_hours,a.iterations,a.oot_iterations,a.threads)<=0 or min(a.cache_mb,a.benchmark_rows)<0: p.error("Invalid budget")
    if a.worker is not None:
        # The parent already validated the frozen full campaign plan. Check
        # only this worker's data and shared inputs, not all 21 segments.
        plan=read(out/"settings.json")
        if a.worker not in plan["segments"]: raise ValueError("Unplanned worker")
        from . import observational_sim07, observational_real06, observational_fast09
        code={str(Path(f).name):sha(Path(f)) for f in (__file__,observational_sim07.__file__,observational_real06.__file__,observational_fast09.__file__)}
        if code!=plan["code_sha256"]: raise ValueError("Worker code changed")
        if sha(Path(plan["master"]))!=plan["master_sha256"]: raise ValueError("Changed master")
        if sha(Path(plan["reference"])/"extraction_manifest.json")!=plan["reference_manifest_sha256"]: raise ValueError("Changed reference")
        for root in map(Path,plan["observations"]):
            names=["observing_conditions.ecsv"]+[f"{key}_{a.worker}.fits" for key in ("order","sigma","wave")+(("blaze",) if plan["kind"]=="real" else ())]
            if plan["kind"]=="real": names.append("manifest.json")
            for name in names:
                path=root/name
                if sha(path)!=plan["input_sha256"][str(path)]: raise ValueError("Changed observation "+str(path))
        source_lock=None
        if plan.get("resume_from"):
            source_lock=(Path(plan["resume_from"])/".lock").open("a")
            fcntl.flock(source_lock,fcntl.LOCK_SH|fcntl.LOCK_NB)
        try: fit(plan,a.worker,out/f"segment_{a.worker:02d}")
        finally:
            if source_lock is not None: source_lock.close()
        return
    m=read(ref/"extraction_manifest.json")
    prior=read(ref/"segment_16"/"fit_settings.json")
    if read(ref/"segment_16"/"summary.json")["status"]!="stationarity_verified": raise ValueError("Uncertified reference")
    if a.kind=="real" and (a.config is None or a.observations is None): p.error("Real mode requires explicit config and observations")
    cfg=read(a.config) if a.config else dict(m["config"])
    for name in ("planet_smooth","planet_anchor"): cfg[name]=m["config"][name]
    roots=[Path(x).resolve() for x in (a.observations or m["observations"])]
    master=Path(a.master or m["master"]).resolve()
    if len(set(roots))!=len(roots): p.error("Repeated roots")
    for r in [ref,*roots]:
        if r==out or r in out.parents or out in r.parents: p.error("Separate outputs")
    if cfg.get("time_convention")!="midpoint_jd_utc" or cfg.get("berv_convention")!="add_to_observed": p.error("Invalid geometry convention")
    hashes={}
    for r in roots:
        names=["observing_conditions.ecsv"]+[f"{s}_{k}.fits" for k in a.segments for s in ("order","sigma","wave")+(("blaze",) if a.kind=="real" else ())]
        if a.kind=="real": names+=["manifest.json"]
        for n in names: hashes[str(r/n)]=sha(r/n)
    masterhash=sha(master)
    warm={}
    if a.kind=="simulation" and cfg==m["config"] and list(map(str,roots))==m["observations"] and masterhash==m["master_sha256"]:
        for k in a.segments:
            f=ref/f"segment_{k:02d}"/"oot_initialization.npz"
            names=[str(r/n) for r in roots for n in ("observing_conditions.ecsv",f"order_{k}.fits",f"sigma_{k}.fits",f"wave_{k}.fits")]
            if f.exists() and all(m["input_sha256"].get(n)==hashes[n] for n in names):
                warm[str(k)]=sha(f)
    from . import observational_sim07, observational_real06, observational_fast09
    plan=dict(kind=a.kind,config=cfg,observations=list(map(str,roots)),master=str(master),master_sha256=masterhash,
        threads=a.threads,cache_mb=a.cache_mb,benchmark_rows=a.benchmark_rows,checkpoint_only=a.checkpoint_only,resume_from=str(a.resume_from.resolve()) if a.resume_from else None,
        reference=str(ref),reference_manifest_sha256=sha(ref/"extraction_manifest.json"),stellar_penalty=prior["stellar_penalty"],
        case=a.case,segments=a.segments,iterations=a.iterations,oot_iterations=a.oot_iterations,warm_segments=warm,
        input_sha256=hashes,code_sha256={str(Path(f).name):sha(Path(f)) for f in (__file__,observational_sim07.__file__,observational_real06.__file__,observational_fast09.__file__)})
    source_lock=None
    if a.resume_from:
        src=a.resume_from.resolve()
        if src==out or src in out.parents or out in src.parents: p.error("Separate resume source and destination")
        old=read(src/"settings.json")
        for key in ("kind","config","observations","master","master_sha256","case","stellar_penalty","reference_manifest_sha256"):
            if old[key]!=plan[key]: raise ValueError("Resume source mismatch: "+key)
        for name,digest in hashes.items():
            if old["input_sha256"].get(name)!=digest: raise ValueError("Resume source input mismatch: "+name)
        for name in ("observational_sim07.py","observational_real06.py"):
            if old["code_sha256"].get(name)!=plan["code_sha256"][name]: raise ValueError("Resume source physics code mismatch: "+name)
        # Parent holds source lock across all workers. Shared lock prevents a
        # still-running old campaign from changing the copied checkpoints.
        source_lock=(src/".lock").open("a")
        fcntl.flock(source_lock,fcntl.LOCK_SH|fcntl.LOCK_NB)
    path=out/"settings.json"
    out.mkdir(parents=True,exist_ok=True)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    if path.exists() and read(path)!=plan: raise ValueError("Changed settings; use new output")
    atomic(path,plan)
    sp=out/"campaign_status.json"; status=read(sp) if sp.exists() else {}
    deadline=time.monotonic()+3600*a.hours
    for k in a.segments:
        key=str(k); dest=out/f"segment_{k:02d}"
        if status.get(key,{}).get("status")=="exported":
            if sha(dest/"measurement.npz")!=status[key]["sha256"]: raise ValueError("Changed result")
            continue
        remain=deadline-time.monotonic()
        if remain<=0: break
        status[key]=dict(status="running"); atomic(sp,status)
        print("Starting segment",k,flush=True)
        with (out/f"segment_{k:02d}.log").open("a") as log:
            try:
                r=subprocess.run([sys.executable,"-u","-m",__spec__.name,*sys.argv[1:],"--worker",key],stdout=log,stderr=subprocess.STDOUT,timeout=min(remain,3600*a.segment_hours))
                if r.returncode==0:
                    s=read(dest/"summary.json")
                    status[key]=dict(status="exported",optimizer=s["status"],sha256=s["fit_sha256"])
                else: status[key]=dict(status="failed",returncode=r.returncode)
            except subprocess.TimeoutExpired: status[key]=dict(status="timeout")
        atomic(sp,status); print(key,status[key],flush=True)
        # Common implementation errors must not consume every segment.
        if status[key]["status"]=="failed":
            tail=(out/f"segment_{k:02d}.log").read_text()[-8000:]
            if any(x in tail for x in ("NameError:","ImportError:","AttributeError:","TypeError:")): break
    lock.close()
    if source_lock is not None: source_lock.close()

if __name__=="__main__": main()
