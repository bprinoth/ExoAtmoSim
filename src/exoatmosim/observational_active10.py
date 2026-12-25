"""REAL10A/SIM10A: conditional active-set information, no spectral refit.

Reassemble the same SIM09 objective at a stationary exported solution.
Hold active shared nuisance coefficients fixed; never accept active planet
coefficients. Test the piecewise quadratic response against bounded QP
perturbations. These are local tests, NOT nonlinear detector injections.
"""
import argparse,fcntl,json,time
from pathlib import Path
import numpy as np
from scipy.linalg import cho_factor,cho_solve,eigh,cholesky
from . import observational_sim09 as driver
from . import observational_fast09,observational_sim07,observational_real06
from .observational_extract import sha
from .observational_overnight import read,atomic
from .observational_real06 import save_npz

TOL=1e-8

def conditional_information(H,P,G,ns,active):
    """Profile only free shared nuisance directions, all planet modes free."""
    active=np.asarray(active,bool)
    if active[ns:].any(): raise ValueError("Active planetary coefficient")
    f=np.flatnonzero(~active[:ns]); p=np.arange(ns,len(H)); ix=np.r_[f,p]
    if not len(f): raise ValueError("No free shared nuisance directions")
    Hr=H[np.ix_(ix,ix)]; Pr=P[np.ix_(ix,ix)]; Gr=G[np.ix_(ix,ix)]
    info=driver.information(Hr,Pr,Gr,len(f))
    # Actual derivative of the estimated planet to an arbitrary intrinsic
    # shared nuisance perturbation, including held-fixed active directions.
    U=cho_solve(cho_factor(Hr[:len(f),:len(f)]+Pr[:len(f),:len(f)]),Hr[:len(f),len(f):])
    V=np.hstack((-U.T,np.eye(len(p))))
    leak=info["covariance"]@V@H[np.ix_(ix,np.arange(ns))]
    info["nuisance_to_planet_response"]=leak
    info["free_nuisance_indices"]=f
    info["active_shared_mask"]=active
    return info

def relative(a,b):
    return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-30))

def screen(H,P,G,g,z,lo,hi,ns,active,T,info,seed=410):
    """Compare bounded local quadratic with the frozen-active-set derivative.

    Includes smooth signed planet perturbations and detector-score noise.
    Uses the original profile curvature and noise covariance. The thresholds
    are exploratory numerical screens, not a coverage guarantee.
    """
    A=H+P; scale=np.sqrt(np.maximum(np.diag(A),1e-8))
    D=A/scale[:,None]/scale[None,:]; gg=(g+P@z)/scale
    low=(lo-z)*scale; high=(hi-z)*scale
    base,_,_=driver.dense_box(D,gg,low,high)
    kkt=driver.kkt(base,D@base+gg,low,high)
    decrease=float(-2*gg@base-base@D@base)
    grad=float(driver.kkt(np.zeros(len(z)),gg,low,high))
    if not(kkt<=1e-4 and -1e-10<=decrease<.005 and grad<np.sqrt(.005)):
        raise ValueError("Reassembled solution fails original stationarity check")
    free=np.flatnonzero(~active)
    fac=cho_factor(D[np.ix_(free,free)])
    cov=T@info["detector_noise_covariance"]@T.T
    e,U=eigh((cov+cov.T)/2)
    if e[-1]<=0 or e[0]<-1e-8*e[-1]: raise ValueError("Invalid conditional covariance")
    keep=e>e[-1]*1e-8
    W=U[:,keep].T/np.sqrt(e[keep])[:,None]
    B=W@T
    # Parameter scale is 1000 ppm. Generic test functions are not
    # atmospheric templates and never enter extraction or retrieval.
    n=len(z)-ns; x=np.linspace(0,1,n)
    probes=[]
    for cycles in (3,17):
        v=np.sin(2*np.pi*cycles*x)+.4*np.cos(2*np.pi*(cycles+2)*x)
        v/=np.sqrt(np.mean(v*v))
        for amp in (.1,.5):
            for sign in (-1,1):
                dp=sign*amp*v
                probes.append((f"planet_{cycles}_{amp*1000:g}ppm_{sign:+d}",H[:,ns:]@dp/scale))
    # Two deterministic draws of the projected detector score. A tiny
    # numerical jitter in scaled coordinates permits semidefinite G.
    Gn=G/scale[:,None]/scale[None,:]; Gn=(Gn+Gn.T)/2
    jitter=max(float(np.max(np.diag(Gn))),1.)*1e-12
    try:
        F=cholesky(Gn+np.eye(len(z))*jitter,lower=True)
    except np.linalg.LinAlgError:
        ev,V=eigh(Gn)
        if ev[0]<-1e-8*max(ev[-1],1.): raise ValueError("Invalid score covariance")
        F=V*np.sqrt(np.maximum(ev,0))
    rng=np.random.default_rng(seed)
    for i in range(2): probes.append((f"noise_{i}",F@rng.standard_normal(len(z))))
    records=[]
    for name,forcing in probes:
        step,_,_=driver.dense_box(D,gg-forcing,low,high)
        err=float(driver.kkt(step,D@step+gg-forcing,low,high))
        if err>1e-4: raise ValueError("Perturbed quadratic KKT failure")
        actual=(step-base)/scale
        expected=np.zeros(len(z)); expected[free]=cho_solve(fac,forcing[free])/scale[free]
        aa=B@actual[ns:]; bb=B@expected[ns:]
        norm=float(np.linalg.norm(bb)); diff=float(np.linalg.norm(aa-bb))
        zz=z+step/scale
        changed=(zz<=lo+TOL)|(zz>=hi-TOL)
        records.append(dict(probe=name,relative_report_error=diff/max(norm,1e-30),
            whitened_error_rms=diff/np.sqrt(len(e[keep])),
            whitened_error_norm=diff,expected_whitened_norm=norm,
            released_nuisance=int(np.sum(active[:ns]&~changed[:ns])),
            newly_active_nuisance=int(np.sum(~active[:ns]&changed[:ns])),
            active_planet=int(changed[ns:].sum()),quadratic_kkt=err))
    # Allow harmless active-set switches only when their actual impact on
    # the reported planet is small. Use both absolute and relative tests.
    passed=all(r["active_planet"]==0 and r["relative_report_error"]<=.05 and
               r["whitened_error_rms"]<=.05 for r in records)
    return dict(passed=bool(passed),rank=int(keep.sum()),stationarity_decrease=decrease,
        stationarity_gradient=grad,stationarity_kkt=kkt,noise_score_jitter=jitter,
        relative_threshold=.05,whitened_rms_threshold=.05,probes=records,
        limitations="Local bounded Gauss-Newton QP only; no nonlinear refits or empirical detector injections. Conditional on local nuisance model and detector noise.")

def run_segment(plan,source,out,k,threads,cache_mb):
    folder=source/f"segment_{k:02d}"; dest=out/f"segment_{k:02d}"
    meta=read(folder/"summary.json")
    rec=read(source/"campaign_status.json")[str(k)]
    path=folder/"measurement.npz"
    if rec["status"]!="exported" or rec["optimizer"]!="stationarity_verified" or meta["status"]!="stationarity_verified":
        raise ValueError("Require stationary exported source")
    if sha(path)!=rec["sha256"] or sha(path)!=meta["fit_sha256"]: raise ValueError("Changed source measurement")
    source_digest=rec["sha256"]
    with np.load(path,allow_pickle=False) as a:
        z=a["shared"]; q=a["local"]; pk=a["planet_knots"]; mix=a["planet_mixing"]
        dppm=a["planet_coefficients_ppm"]; sk=a["stellar_knots"]; tk=a["telluric_knots"]
        old_response=a["response"]; old_cov=a["detector_noise_covariance"]
        saved_norm=float(a["normalization"])
    ns0=len(sk)-4; nt0=len(tk)-4; ns=ns0+2*nt0
    if len(z)!=ns+len(pk)-4: raise ValueError("Unexpected source parameter layout")
    lo=np.r_[np.full(ns0,np.log(1e-4)),np.full(2*nt0,-3.),np.full(len(pk)-4,-100.)]
    hi=np.r_[np.full(ns0,np.log(20.)),np.full(2*nt0,3.),np.full(len(pk)-4,100.)]
    active=(z<=lo+TOL)|(z>=hi-TOL)
    if int(active.sum())!=meta["shared_bounds"]: raise ValueError("Source bounds count mismatch")
    if active[ns:].any(): raise ValueError("Planetary bounds active; separate investigation required")
    # Check every native input used by this segment, before reading it.
    for root in map(Path,plan["observations"]):
        names=["observing_conditions.ecsv"]+[f"{s}_{k}.fits" for s in ("order","sigma","wave")+(("blaze",) if plan["kind"]=="real" else ())]
        if plan["kind"]=="real": names.append("manifest.json")
        for name in names:
            p=root/name
            if sha(p)!=plan["input_sha256"][str(p)]: raise ValueError("Changed native input")
    edges,d,b=driver.get_inputs(plan,k); cfg=plan["config"]
    flags=driver.GRID[plan["case"]]; _,_,_,_,ss,sw,ps,pw=flags
    ids=np.arange(len(d["weight"])); oot=ids[d["weight"]==0]; inside=ids[d["weight"]>0]
    norm=float(np.median(d["y"][oot][d["valid"][oot]]))
    np.testing.assert_allclose(norm,saved_norm,rtol=1e-12,atol=0)
    args,_=driver.base_model(edges,d,b,cfg,Path(plan["master"]),norm,ss,sw)
    M=driver.Model(*args,width=sw,blaze=b,planet_spacing=ps,planet_width=pw,flags=flags,workers=threads,cache_mb=cache_mb)
    try:
        np.testing.assert_array_equal(M.pk,pk); np.testing.assert_array_equal(M.sk,sk); np.testing.assert_array_equal(M.tk,tk)
        np.testing.assert_array_equal(M.pm.toarray(),mix)
        np.testing.assert_array_equal(M.zlo,lo); np.testing.assert_array_equal(M.zhi,hi)
        np.testing.assert_allclose(dppm,z[ns:]*1000,rtol=0,atol=1e-9)
        L=driver.precision(M,ids,cfg,plan["stellar_penalty"])
        M.check_id=int(inside[0])
        kernel=driver.check_kernels(M,z,q,int(inside[0]))
        cost,qn,H,g,G=driver.assemble(M,ids,z,q,L,noise=True)
        P=(L.T@L).toarray()
    finally: M.close()
    info=conditional_information(H,P,G,ns,active)
    reports={}
    for rr in (100000,50000):
        with np.load(folder/f"report_R{rr}.npz",allow_pickle=False) as a:
            w=a["wavelength_nm"]; T=a["reporting_matrix"]; y=a["depth_ppm"]
            np.testing.assert_array_equal(a["planet_knots"],pk)
            np.testing.assert_array_equal(a["planet_mixing"],mix)
            np.testing.assert_allclose(y,T@dppm,rtol=1e-9,atol=1e-7)
            np.testing.assert_allclose(a["response_to_latent"],T@old_response,rtol=1e-9,atol=1e-10)
            np.testing.assert_allclose(a["covariance_ppm2"],T@old_cov@T.T*1e6,rtol=1e-8,atol=1e-6)
        reports[rr]=(w,T,y)
    tests=screen(H,P,G,g,z,lo,hi,ns,active,reports[100000][1],info)
    regression=dict(response_relative=relative(info["response"],old_response),
        covariance_relative=relative(info["detector_noise_covariance"],old_cov))
    if not active.any() and max(regression.values())>1e-5:
        raise ValueError("No-bound response/covariance regression failed")
    dest.mkdir(parents=True,exist_ok=True)
    # Minimal retrieval measurement; original detector/stellar/telluric
    # arrays remain in the immutable source campaign.
    save_npz(dest/"measurement.npz",planet_knots=pk,planet_mixing=mix,
        planet_coefficients_ppm=dppm,planet_precision=P[ns:,ns:],
        shared=z,local=qn,stellar_knots=sk,telluric_knots=tk,
        normalization=norm,**info)
    for rr,(w,T,y) in reports.items():
        save_npz(dest/f"report_R{rr}.npz",wavelength_nm=w,depth_ppm=y,
            covariance_ppm2=T@info["detector_noise_covariance"]@T.T*1e6,
            reporting_matrix=T,response_to_latent=T@info["response"],planet_knots=pk,planet_mixing=mix)
    atomic(dest/"active_set_screen.json",tests)
    atomic(dest/"kernel_checks.json",kernel)
    atomic(dest/"summary.json",dict(meta,fit_sha256=sha(dest/"measurement.npz"),
        source_measurement_sha256=source_digest,source_segment=str(folder),
        response_trace=float(np.trace(info["response"])),
        active_set=dict(method="fixed_active_nuisance_v1",planet_bounds=0,
            stellar_bounds=int(active[:ns0].sum()),dry_bounds=int(active[ns0:ns0+nt0].sum()),
            wet_bounds=int(active[ns0+nt0:ns].sum()),screen_passed=tests["passed"],
            screen_sha256=sha(dest/"active_set_screen.json"),regression=regression),
        limitations="Conditional fixed-active-nuisance local response. No nonlinear response certification, no null test, no real-data systematic covariance. Original spectra unchanged."))
    return read(dest/"summary.json")

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--segments",type=int,nargs="+")
    p.add_argument("--threads",type=int,default=4)
    p.add_argument("--cache-mb",type=int,default=512)
    a=p.parse_args(argv); source=a.source.resolve(); out=a.output.resolve()
    if source==out or source in out.parents or out in source.parents: p.error("Separate output")
    if a.threads<1 or a.cache_mb<0: p.error("Invalid resources")
    with (source/".lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_SH|fcntl.LOCK_NB)
        plan=read(source/"settings.json")
        for module in (driver,observational_fast09,observational_sim07,observational_real06):
            path=Path(module.__file__)
            if sha(path)!=plan["code_sha256"][path.name]: raise ValueError("Source physics/solver code changed")
        if sha(Path(plan["master"]))!=plan["master_sha256"]: raise ValueError("Changed master")
        if sha(Path(plan["reference"])/"extraction_manifest.json")!=plan["reference_manifest_sha256"]: raise ValueError("Changed reference")
        status=read(source/"campaign_status.json")
        if a.segments is None:
            chosen=[]
            for k in plan["segments"]:
                r=status.get(str(k),{})
                if r.get("status")!="exported" or r.get("optimizer")!="stationarity_verified": continue
                with np.load(source/f"segment_{k:02d}"/"measurement.npz",allow_pickle=False) as f:
                    if np.any(np.abs(f["planet_coefficients_ppm"])>=100000-1e-5): continue
                chosen.append(k)
        else: chosen=a.segments
        if not chosen or len(set(chosen))!=len(chosen) or not set(chosen)<=set(plan["segments"]): p.error("Invalid segments")
        out.mkdir(parents=True,exist_ok=True)
        with (out/".lock").open("a") as destlock:
            fcntl.flock(destlock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            settings=dict(plan,segments=chosen,active_set_version="fixed_active_nuisance_v1",
                active_set_source=str(source),active_set_source_settings_sha256=sha(source/"settings.json"),
                active_set_source_status_sha256=sha(source/"campaign_status.json"),active_set_code_sha256=sha(Path(__file__)),
                active_set_threads=a.threads,active_set_cache_mb=a.cache_mb)
            sp=out/"settings.json"
            if sp.exists() and read(sp)!=settings: raise ValueError("Changed campaign settings; use separate output")
            atomic(sp,settings)
            cp=out/"campaign_status.json"; result=read(cp) if cp.exists() else {}
            for k in chosen:
                key=str(k); dest=out/f"segment_{k:02d}"
                if result.get(key,{}).get("status")=="exported":
                    if sha(dest/"measurement.npz")!=result[key]["sha256"]: raise ValueError("Changed output")
                    continue
                print("Active-set information segment",k,flush=True)
                tic=time.monotonic()
                try:
                    m=run_segment(plan,source,out,k,a.threads,a.cache_mb)
                    result[key]=dict(status="exported",optimizer=m["status"],sha256=m["fit_sha256"],
                        active_set_screen_passed=m["active_set"]["screen_passed"],seconds=time.monotonic()-tic)
                except Exception as exc:
                    result[key]=dict(status="failed",error=repr(exc))
                atomic(cp,result); print(key,result[key],flush=True)

if __name__=="__main__": main()
