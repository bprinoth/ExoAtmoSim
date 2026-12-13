"""Single-segment eccentric orbital profile pilot, not an orbital posterior.

Uses a certified observation-only extraction for initialization and numerical
settings. Fixed detector masks, normalization, stellar basis and common planet
basis across all trials. No spectral templates or injected RVs. Absolute
systemic velocity is a wavelength-coordinate gauge, not a measured parameter.
"""
import argparse,json,fcntl,time
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline
from scipy.sparse.linalg import lsqr
from .observational_extract import load,metadata,make_joint,sha
from .observing.native_linear import stellar_knots
from .observing.native_pixel_forward import C
from .observing.native_profile import penalty
from .observing.native_planet_information import refine,assemble
from .retrieval_information import score_coordinates,ScoreLikelihood

def atomic(path,value):
    tmp=path.with_suffix(".tmp")
    tmp.write_text(json.dumps(value,indent=2,allow_nan=False))
    tmp.replace(path)

def project(knots,old,c,shift):
    x=np.linspace(knots[3],knots[-4],max(1000,8*(len(knots)-4)))
    B=BSpline.design_matrix(x,knots,3)
    y=BSpline(old,c,3)(np.clip(x+shift,old[3],old[-4]))
    fit=lsqr(B,y,atol=1e-12,btol=1e-12,iter_lim=10*B.shape[1])
    if fit[1] not in (0,1,2,4,5): raise RuntimeError("Initial spline projection failed")
    return fit[0]

def trial_geometry(roots,cfg,x):
    kp,h,k=map(float,x); e=h*h+k*k
    if not 0<=e<.95 or kp<=0: raise ValueError("Invalid orbital trial")
    omega=float(np.degrees(np.arctan2(k,h))) if e else 90.
    local=dict(cfg,kp_kms=kp,eccentricity=e,omega_deg=omega)
    arr=[metadata(r,local) for r in roots]
    vp=np.concatenate([a[3] for a in arr]); w=np.concatenate([a[4] for a in arr])
    if not np.any(w>0): raise ValueError("No transit in trial")
    # Remove a constant log Doppler shift exactly: empirical wavelength gauge.
    # Center on the mean over ALL exposures, independent of transit weighting.
    shift=np.log1p(vp/C); zero=float(shift.mean())
    centered=shift-zero
    return dict(kp_kms=kp,h=h,k=k,eccentricity=e,omega_deg=omega,
        shift=centered,zero=zero,weight=w,rv=vp)

def velocity_factor(h,k):
    e=h*h+k*k
    if e>=.95: raise ValueError("Invalid eccentricity")
    return (1+np.sqrt(e)*k)**2/(1-e*e)**1.5

def joint_design(center,kp_step,hk_step):
    # Work in slope proxy S=Kp*f(h,k), h, k. Full quadratic design
    # (axis points plus all pairwise mixed perturbations), 19 trials.
    kp,h,k=center; factor=velocity_factor(h,k)
    base=np.array([kp*factor,h,k]); scales=np.array([kp_step*factor,hk_step,hk_step])
    offsets=[np.zeros(3)]
    for j in range(3):
        for sign in (-1,1):
            v=np.zeros(3); v[j]=sign; offsets.append(v)
    for j in range(3):
        for l in range(j+1,3):
            for a in (-1,1):
                for b in (-1,1):
                    v=np.zeros(3); v[j]=a; v[l]=b; offsets.append(v)
    points=[]
    for v in offsets:
        S,hh,kk=base+scales*v
        points.append([S/velocity_factor(hh,kk),hh,kk])
    points[0]=center.tolist()
    return points

def joint_report(rows,center,kp_step,hk_step):
    from itertools import combinations
    factor=velocity_factor(center[1],center[2])
    base=np.array([center[0]*factor,center[1],center[2]])
    scale=np.array([kp_step*factor,hk_step,hk_step])
    good=[r for r in rows if r["status"]=="stationarity_verified"]
    report=dict(certified=len(good),total=len(rows),coordinate_names=["slope_proxy_kms","h","k"],center=base.tolist(),scale=scale.tolist())
    if not good: return report
    best=min(good,key=lambda r:r["objective"])
    report["best_tested"]=best
    X=np.array([(np.array([r["kp_kms"]*velocity_factor(r["h"],r["k"]),r["h"],r["k"]])-base)/scale for r in good])
    y=np.array([r["objective"]-rows[0]["objective"] for r in good]) if rows[0]["status"]=="stationarity_verified" else np.array([r["objective"]-best["objective"] for r in good])
    pairs=list(combinations(range(3),2))
    A=np.column_stack([np.ones(len(X)),X,X**2,*[X[:,i]*X[:,j] for i,j in pairs]])
    beta,_,rank,_=np.linalg.lstsq(A,y,rcond=None)
    H=np.diag(2*beta[4:7])
    for b,(i,j) in zip(beta[7:],pairs): H[i,j]=H[j,i]=b
    eig,V=np.linalg.eigh(H)
    report.update(quadratic_rank=int(rank),quadratic_rms=float(np.sqrt(np.mean((A@beta-y)**2))),
        gradient=beta[1:4].tolist(),hessian=H.tolist(),eigenvalues=eig.tolist(),eigenvectors_columns=V.tolist(),
        limitations="Local quadratic diagnostic in scaled slope coordinates; not calibrated uncertainties. No extrapolated optimum accepted.")
    if rank==10 and np.all(eig>0):
        z=-np.linalg.solve(H,beta[1:4])
        S,h,k=base+scale*z
        if np.max(abs(z))<=1 and h*h+k*k<.95 and S>0:
            report["suggested_verification_point"]=[float(S/velocity_factor(h,k)),float(h),float(k)]
    return report

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extraction",type=Path,required=True)
    p.add_argument("--segment",type=int,default=16)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--kp-step",type=float,default=5.)
    p.add_argument("--hk-step",type=float,default=.05)
    p.add_argument("--vsys-step",type=float,default=5.)
    p.add_argument("--joint-design",action="store_true",help="19-point mixed design in near-transit velocity slope, h, k")
    p.add_argument("--compact",action="store_true",help="Save coefficients and certificate, omit large conditional matrices; diagnostic only")
    p.add_argument("--trials",type=Path,help="JSON list of [Kp,h,k] joint trial points, appended to default design")
    p.add_argument("--vary-transit-weights",action="store_true",help="Include candidate-dependent occultation; default isolates Doppler information")
    p.add_argument("--iterations",type=int,default=40)
    p.add_argument("--resume",action="store_true")
    a=p.parse_args(argv)
    if a.segment not in range(21) or min(a.kp_step,a.hk_step,a.vsys_step)<=0 or a.iterations<1: p.error("Invalid trial settings")
    root=a.extraction.resolve(); out=a.output.resolve()
    manifest=root/"extraction_manifest.json"; plan=json.loads(manifest.read_text())
    if plan["orbit"]!="fixed": raise ValueError("Expected fixed observational extraction")
    if plan["config"].get("fit_throughput",False): raise ValueError("Orbit profiling with throughput is not yet validated")
    cfg=plan["config"]; roots=[Path(v) for v in plan["observations"]]; master=Path(plan["master"])
    recs=json.loads((root/"segments.json").read_text())
    rec=next(r for r in recs if r["segment"]==a.segment)
    src=root/f"segment_{a.segment:02d}"
    if rec["status"]!="certified" or sha(src/"measurement.npz")!=rec["measurement_sha256"]: raise ValueError("Uncertified source")
    if json.loads((src/"summary.json").read_text())["status"]!="stationarity_verified": raise ValueError("Uncertified source fit")
    if sha(master)!=plan["master_sha256"]: raise ValueError("Telluric master changed")
    for r in roots:
        for name in ["observing_conditions.ecsv" if (r/"observing_conditions.ecsv").exists() else "obs_times"]+[f"{s}_{a.segment}.fits" for s in ("order","sigma","wave")]:
            f=r/name
            if sha(f)!=plan["input_sha256"][str(f)]: raise ValueError(f"Input changed: {f}")
    settings=json.loads((src/"fit_settings.json").read_text())
    edges,d=load(roots,cfg,a.segment)
    with np.load(src/"planet_blind.npz",allow_pickle=False) as f:
        c0=f["stellar_coefficients"]; q0=f["log_columns"]; old=f["planet_knots"]; depth0=f["planet_coefficients_ppm"]/1000
        sk=f["stellar_knots"]
        np.testing.assert_array_equal(f["valid"],d["valid"])
        np.testing.assert_array_equal(f["exposure_seed"],d["seed"])
        np.testing.assert_array_equal(f["source_exposure"],d["exposure"])
        np.testing.assert_allclose(f["transit_weight"],d["weight"],rtol=0,atol=1e-10)
    norm=settings["normalization"]
    J=make_joint(edges,d,cfg,master,settings["stellar_spacing_kms"],np.arange(len(q0)),norm)
    np.testing.assert_array_equal(J.knots,sk)
    e=cfg["eccentricity"]; omega=np.deg2rad(cfg["omega_deg"])
    center=np.array([cfg["kp_kms"],np.sqrt(e)*np.cos(omega),np.sqrt(e)*np.sin(omega)])
    points=[center]
    for j,step in enumerate([a.kp_step,a.hk_step,a.hk_step]):
        delta=np.zeros(3); delta[j]=step
        points.extend([center-delta,center+delta])
    if a.joint_design: points=joint_design(center,a.kp_step,a.hk_step)
    if a.trials:
        for x in json.loads(a.trials.read_text()):
            x=np.asarray(x,float)
            if x.shape!=(3,) or not np.isfinite(x).all(): raise ValueError("Invalid joint trial")
            points.append(x)
    points=np.unique(np.array(points),axis=0)
    # reference first, then all other points in deterministic order
    points=np.vstack([center,points[np.any(points!=center,axis=1)]])
    trials=[trial_geometry(roots,cfg,x) for x in points]
    for t in trials:
        if not a.vary_transit_weights: t["weight"]=d["weight"].copy()
    shifts=np.concatenate([t["shift"][t["weight"]>0] for t in trials])
    knots=stellar_knots(J.x,C*np.expm1(shifts),settings["planet_spacing_kms"])
    n=len(knots)-4
    D=sparse.diags([np.ones(n-2),-2*np.ones(n-2),np.ones(n-2)],[0,1,2],shape=(n-2,n))
    P=(settings["planet_smooth"]*(D.T@D)+settings["planet_anchor"]*sparse.eye(n)).toarray()
    L=penalty(J,settings["stellar_penalty"],int(J.g.sum()))
    R=sparse.block_diag((L.T@L,P)).toarray()
    spec=dict(segment=a.segment,source=str(root),source_manifest_sha256=sha(manifest),source_fit_sha256=sha(src/"planet_blind.npz"),
        points=points.tolist(),iterations=a.iterations,vsys_step=a.vsys_step,vary_transit_weights=a.vary_transit_weights,
        tolerance=.005,normalization=norm,planet_knots=knots.tolist(),
        limitations="Finite joint profile design, not an optimized orbit or posterior. Systemic velocity fixed as gauge; common planet basis in centered log Doppler coordinates; fixed stellar basis; fixed supplied detector errors. No spectral template.")
    if a.joint_design or a.compact: spec.update(joint_design=a.joint_design,compact=a.compact)
    out.mkdir(parents=True,exist_ok=a.resume)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    sp=out/"profile_settings.json"
    if sp.exists():
        if json.loads(sp.read_text())!=spec: raise ValueError("Resume settings changed")
    else: atomic(sp,spec)
    # The reference physical spectrum is used solely as a numerical warm start,
    # after changing coordinates to the centered empirical wavelength gauge.
    depth_start=project(knots,old,depth0,-trials[0]["zero"])
    rows=[]
    for i,t in enumerate(trials):
        dest=out/f"trial_{i:03d}"; certificate=dest/"certificate.json"
        if certificate.exists():
            saved=json.loads(certificate.read_text())
            if saved["status"]=="stationarity_verified" and ((a.compact and (dest/"fit.npz").exists() and sha(dest/"fit.npz")==saved.get("fit_sha256")) or (not a.compact and (dest/"measurement.npz").exists() and sha(dest/"measurement.npz")==saved.get("measurement_sha256"))):
                rows.append(saved); continue
        if dest.exists(): dest.rename(dest.with_name(dest.name+f".interrupted_{time.time_ns()}"))
        dest.mkdir()
        w=t["weight"]; shift=t["shift"]
        def basis(j):
            if w[j]==0: return sparse.csr_matrix((len(J.x),n))
            return sparse.csr_matrix(BSpline.design_matrix(J.x-shift[j],knots,3,extrapolate=False))
        record={k:v for k,v in t.items() if k not in ("shift","weight","rv")}
        record.update(trial=i,weight_sum=float(w.sum()),in_transit=int((w>0).sum()))
        try:
            c,depth,q,info,h,status=refine(J,c0.copy(),depth_start.copy(),q0.copy(),basis,w,R,a.iterations,tol=.005)
            atomic(dest/"history.json",h)
            record.update(status=status,undamped_decrease=h[-1]["undamped_decrease"])
            if status=="stationarity_verified":
                chi,q,_,_,_=assemble(J,np.log(c),depth,q,basis,w,False)
                z=np.r_[np.log(c),depth]; prior=float(z@R@z)
                record.update(chi2=float(chi),penalty=prior,objective=float(chi+prior))
                if a.compact:
                    np.savez_compressed(dest/"fit.npz",stellar_knots=sk,stellar_coefficients=c,log_columns=q,
                        planet_knots=knots,planet_coefficients_ppm=depth*1000,transit_weight=w,
                        planet_observer_rv_kms=t["rv"],planet_log_doppler_zero=t["zero"])
                    record.update(fit_sha256=sha(dest/"fit.npz"),conditional_matrices_saved=False)
                else:
                    E=info["information"]; N=info["detector_noise_covariance"]; A=info["response"]
                    s,G,_=score_coordinates(depth,E,P,N,A)
                    np.savez_compressed(dest/"measurement.npz",planet_knots=knots,score=s,score_covariance=G,
                        information=E,planet_precision=P,response=A,detector_noise_covariance=N,empirical_coefficients=depth,
                        coefficient_unit="1000 ppm",wavelength_coordinate="centered log vacuum nm",schema_version=1)
                    np.savez_compressed(dest/"fit.npz",stellar_knots=sk,stellar_coefficients=c,log_columns=q,
                        planet_knots=knots,planet_coefficients_ppm=depth*1000,transit_weight=w,planet_observer_rv_kms=t["rv"],
                        planet_log_doppler_zero=t["zero"],**info)
                    record.update(rank=ScoreLikelihood(G).rank,measurement_sha256=sha(dest/"measurement.npz"))
        except (RuntimeError,ValueError,np.linalg.LinAlgError) as exc: record.update(status="failed",error=str(exc))
        atomic(certificate,record); rows.append(record); atomic(out/"orbital_profile.json",rows)
        print(json.dumps(record),flush=True)
    atomic(out/"orbital_profile.json",rows)
    # Exact coordinate-gauge test: shifting knots and coordinates together
    # cannot change a spline or its regularization. Not a physical vsys fit.
    x=np.linspace(knots[3],knots[-4],1000)
    y=BSpline(knots,depth_start,3)(x)
    gauge=[]
    for v in (-a.vsys_step,0.,a.vsys_step):
        delta=np.log1p(v/C)
        yy=BSpline(knots-delta,depth_start,3)(x-delta)
        gauge.append(dict(label_velocity_kms=v,max_abs_depth_difference_ppm=float(np.max(abs(y-yy))*1000)))
    atomic(out/"velocity_gauge.json",dict(test=gauge,limitations="Coordinate relabeling only. No detector likelihood constraint on absolute systemic velocity is claimed."))
    good=[r for r in rows if r["status"]=="stationarity_verified"]
    if good:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig,ax=plt.subplots(1,3,figsize=(13,4),layout="constrained")
        minimum=min(r["objective"] for r in good)
        for j,key in enumerate(("kp_kms","h","k")):
            other=[k for k in ("kp_kms","h","k") if k!=key]
            axis=[r for r in good if all(np.isclose(r[k],rows[0][k],rtol=0,atol=1e-12) for k in other)]
            axis.sort(key=lambda r:r[key])
            ax[j].plot([r[key] for r in axis],[r["objective"]-minimum for r in axis],"o-")
            ax[j].set(xlabel=key,ylabel="Delta penalized detector objective")
        fig.savefig(out/"orbital_profile.png",dpi=160); plt.close(fig)
    if a.joint_design:
        atomic(out/"joint_diagnostics.json",joint_report(rows,center,a.kp_step,a.hk_step))
    if len(good)!=len(rows): raise RuntimeError("Some orbital trials uncertified; inspect logs")
    lock.close()

if __name__=="__main__": main()
