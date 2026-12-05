"""Regularized out-of-transit master and native-pixel differential RV diagnostic.

The master is fitted directly to the reference pixels, with a Gaussian
resolution operator for each exposure. No target spectrum is resampled.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from .timing import resolve_timing, select_references
from scipy.interpolate import BSpline
from scipy.sparse import diags, vstack
from scipy.sparse.linalg import lsqr
from scipy.optimize import minimize_scalar, brentq
from .differential import load_epoch
from .extract import write_csv
from .rv import C

GH_X, GH_W = np.polynomial.hermite.hermgauss(9)
GH_W = GH_W / np.sqrt(np.pi)


def extra_sigma(resolution, base_resolution):
    return C / np.sqrt(8*np.log(2)) * np.sqrt(max(0., resolution**-2-base_resolution**-2))


def design(x, knots, width):
    a = None
    for q, w in zip(GH_X, GH_W):
        b = BSpline.design_matrix(x+np.sqrt(2)*width*q, knots, 3)*w
        a = b if a is None else a+b
    return a


def coverage(x, ref):
    """Count only reference intervals bounded by adjacent good pixels."""
    w, _, _, m, _ = ref
    j = np.searchsorted(w, x)
    left = np.clip(j-1,0,len(w)-1)
    right = np.clip(j,0,len(w)-1)
    return ((j>0)&(j<len(w))&m[left]&m[right]
            &((w[right]-w[left])<1.6*np.median(np.diff(w))))


def master(refs, base_resolution, spacing=1., penalty=.3):
    lo = min(r[0][0] for r in refs)-12
    hi = max(r[0][-1] for r in refs)+12
    edges = np.linspace(lo,hi,int(np.ceil((hi-lo)/spacing))+1)
    knots = np.r_[np.repeat(lo,3),edges,np.repeat(hi,3)]
    matrices=[]; vectors=[]; weights=[]
    for x,f,s,m,r in refs:
        a=design(x[m],knots,extra_sigma(r,base_resolution))
        matrices.append(a.multiply(1/s[m,None]))
        vectors.append(f[m]/s[m]); weights.extend(1/s[m])
    n=len(knots)-4
    d=diags([np.ones(n-2),-2*np.ones(n-2),np.ones(n-2)],[0,1,2],shape=(n-2,n))
    # Penalize curvature and weakly anchor completely unconstrained coefficients.
    strength=np.median(weights)*penalty
    anchor=diags(np.full(n,np.median(weights)*.001))
    a=vstack([*matrices,d*strength,anchor]).tocsr()
    y=np.r_[*vectors,np.zeros(n-2),np.full(n,np.median(weights)*.001)]
    sol=lsqr(a,y,atol=1e-10,btol=1e-10,iter_lim=10*n)
    if sol[1] not in (1,2,4,5): raise ValueError(f"Master solver failed: {sol[1]}")
    spline=BSpline(knots,sol[0],3,extrapolate=False)
    grid=np.arange(lo,hi,.1)
    count=sum(coverage(grid,r).astype(int) for r in refs)
    return spline,grid,count


def fit_epoch(epoch, model, base_resolution, half_width=1., minimum_refs=2, clip_sigma=0., clip_iterations=2, min_pixels=100):
    x,f,s,m,r=epoch
    spline,grid,count=model
    width=extra_sigma(r,base_resolution)
    margin=half_width+np.sqrt(2)*width*max(abs(GH_X))+.1
    # Require coverage throughout the velocity-search and convolution interval.
    bad=np.r_[0,np.cumsum(count<minimum_refs)]
    left=np.searchsorted(grid,x-margin,side="left")
    right=np.searchsorted(grid,x+margin,side="right")
    good=m&(left>0)&(right<len(grid))&(right>left)&(bad[right]==bad[left])
    q,y,e=x[good],f[good],s[good]
    if len(q)<min_pixels or np.ptp(q)<=0: raise ValueError("Insufficient supported master pixels")
    p=np.polynomial.legendre.legvander(2*(q-q.min())/np.ptp(q)-1,2)
    def spectrum(v):
        return sum(w*spline(q-v+np.sqrt(2)*width*z) for z,w in zip(GH_X,GH_W))
    def residuals(v):
        a=spectrum(v)[:,None]*p/e[:,None]
        coef,_,rank,_=np.linalg.lstsq(a,y/e,rcond=None)
        if rank!=3: raise ValueError('Singular continuum fit')
        return y/e-a@coef
    def profile(v):
        residual=residuals(v)
        return float(residual@residual)
    vgrid=np.linspace(-half_width,half_width,401)
    initial_pixels=len(q)
    for iteration in range(clip_iterations+1):
        chi=np.array([profile(v) for v in vgrid])
        j=int(np.argmin(chi))
        if j in (0,len(chi)-1) or not np.isfinite(chi[j]): raise ValueError("Minimum at boundary or invalid")
        opt=minimize_scalar(profile,bounds=(vgrid[j-1],vgrid[j+1]),method="bounded",options={"xatol":1e-8})
        if not opt.success: raise ValueError("RV optimizer failed")
        v=opt.x; best=opt.fun
        if not clip_sigma or iteration==clip_iterations: break
        res=residuals(v)
        center=np.median(res)
        scale=max(1.,1.4826*np.median(abs(res-center)))
        keep=abs(res-center)<=clip_sigma*scale
        if keep.all(): break
        if keep.sum()<min_pixels or keep.sum()<.8*initial_pixels:
            raise ValueError("Excessive spectral clipping")
        q,y,e,p=q[keep],y[keep],e[keep],p[keep]
    crossings=[]
    for edge in (-half_width,half_width):
        prev=v
        for t in np.linspace(v,edge,401)[1:]:
            if profile(t)-best>1:
                crossings.append(brentq(lambda z:profile(z)-best-1,min(prev,t),max(prev,t)))
                break
            prev=t
    minima=np.flatnonzero((chi[1:-1]<chi[:-2])&(chi[1:-1]<chi[2:]))+1
    others=[chi[k]-best for k in minima if abs(vgrid[k]-v)>.025]
    competing=min(others,default=np.inf)
    error=(crossings[1]-crossings[0])*500 if len(crossings)==2 else np.nan
    status="ambiguous" if competing<9 or not np.isfinite(error) else "ok"
    return dict(rv_ms=v*1000,error_ms=error,chi2_red=best/(len(q)-4),
                pixels=len(q),initial_pixels=initial_pixels,clipped_pixels=initial_pixels-len(q),second_min_delta_chi2=competing,status=status),vgrid*1000,chi-best


def aligned_master(epochs, refs, base_resolution, spacing, penalty,
                   half_width=1., iterations=8, tolerance_ms=2.,
                   clip_sigma=5., clip_iterations=2, groups=0):
    """Align training references only, in a fixed zero-mean velocity gauge.

    Shift wavelength coordinates, never interpolate flux or modify input arrays.
    The withheld target must not appear in refs. Each iteration measures
    residual shifts against a master built without that reference.
    """
    refs=list(refs)
    if len(refs)<4:
        raise ValueError("Iterative alignment needs at least four training references")
    shifts=np.zeros(len(refs))
    history=[]
    def shifted(i):
        x,f,s,m,r=epochs[refs[i]]
        return x-shifts[i],f,s,m,r
    for iteration in range(iterations):
        updates=np.empty(len(refs))
        # Optional interleaved cross-fitting: each reference is evaluated
        # against a master excluding its entire group, not only itself.
        folds=[np.array([i]) for i in range(len(refs))] if not groups else [
            np.arange(k,len(refs),min(groups,len(refs))) for k in range(min(groups,len(refs)))]
        print(f"Alignment iteration {iteration+1}/{iterations}: {len(refs)} references, {len(folds)} training masters",flush=True)
        for fold in folds:
            held=set(fold.tolist())
            model=master([shifted(j) for j in range(len(refs)) if j not in held],
                         base_resolution,spacing,penalty)
            for i in fold:
                result,_,_=fit_epoch(shifted(i),model,base_resolution,half_width,
                                     clip_sigma=clip_sigma,clip_iterations=clip_iterations)
                if result["status"]!="ok":
                    raise ValueError(f"Unidentifiable alignment RV for reference {refs[i]}")
                updates[i]=result["rv_ms"]/1000
                print(f"  reference {refs[i]}: residual {result['rv_ms']:.2f} m/s",flush=True)
        updates-=updates.mean()
        # Damping avoids overshooting the leave-one-out fixed point.
        shifts+=.7*updates
        shifts-=shifts.mean()
        maximum=float(np.max(np.abs(updates))*1000)
        history.append(maximum)
        print(f"Alignment maximum centered update: {maximum:.3f} m/s",flush=True)
        if maximum<=tolerance_ms:break
    converged=history[-1]<=tolerance_ms
    model=master([shifted(i) for i in range(len(refs))],base_resolution,spacing,penalty)
    return model,dict(reference_indices=refs,shifts_kms=shifts.tolist(),
                      max_update_ms=history,converged=converged,crossfit_groups=groups)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--night",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--segment",default="D3_04_01")
    p.add_argument("--references",nargs="+",type=int)
    p.add_argument("--transmission",type=float,default=0.)
    p.add_argument("--clean-master",action="store_true")
    p.add_argument("--phoenix-wave",type=Path)
    p.add_argument("--phoenix-flux",type=Path)
    p.add_argument("--phoenix-vsini",type=float)
    p.add_argument("--phoenix-rv",type=float,help="Barycentric systemic velocity in km/s")
    p.add_argument("--clean-transmission",type=float,default=.85)
    p.add_argument("--clean-depth",type=float,default=.01)
    p.add_argument("--clean-fraction",type=float,default=.7)
    p.add_argument("--clean-penalty",type=float,default=3.)
    p.add_argument("--align-stellar",action="store_true",help="Iteratively align OOT reference spectra only")
    p.add_argument("--align-groups",type=int,default=0,help="Interleaved training cross-fit groups; 0 uses exact leave-one-out")
    p.add_argument("--validation-groups",type=int,default=0,help="Hold out interleaved OOT groups instead of individual references; 0 retains exact LOO")
    p.add_argument("--skip-line-rvs",action="store_true",help="Skip optional individual line RV fits")
    p.add_argument("--master-only",action="store_true",help="Save full master and diagnostics without extracting target RVs")
    p.add_argument("--align-iterations",type=int,default=8)
    p.add_argument("--align-tolerance-ms",type=float,default=2.)
    p.add_argument("--spacing",type=float,default=1.)
    p.add_argument("--penalty",type=float,default=.3)
    p.add_argument("--half-width",type=float,default=1.)
    p.add_argument("--edge-pixels",type=int,default=100)
    p.add_argument("--clip-sigma",type=float,default=5.)
    p.add_argument("--clip-iterations",type=int,default=2)
    p.add_argument("--config",type=Path,help="Planet config containing P, Tc, T14")
    p.add_argument("--mid-transit",type=float,help="BJD TDB of this transit")
    p.add_argument("--duration-hours",type=float)
    p.add_argument("--oot-margin-minutes",type=float,default=5.)
    args=p.parse_args()
    if not np.isfinite([args.oot_margin_minutes,args.clip_sigma]).all() or args.edge_pixels<0 or args.clip_sigma<0 or args.clip_iterations<0 or args.oot_margin_minutes<0:
        p.error("Invalid clipping or transit settings")
    if not 0<=args.transmission<=1 or not .3<=args.spacing<=3 or not 0<args.penalty<=10 or not .05<=args.half_width<=3:
        p.error("Require >=3 distinct references and valid fit settings")
    if args.validation_groups not in (0,3,4,5):p.error("Use 0, 3, 4 or 5 validation groups")
    if args.align_groups not in (0,3,4,5):p.error("Use 0, 3, 4 or 5 alignment groups")
    if args.align_iterations<1 or not np.isfinite(args.align_tolerance_ms) or args.align_tolerance_ms<=0:
        p.error("Invalid alignment settings")
    if args.clean_master:
        if args.config is not None:
            from ..config import Config
            cfg=Config.from_file(args.config)
            if args.phoenix_vsini is None:args.phoenix_vsini=cfg.get_float("vsini")
            if args.phoenix_rv is None:args.phoenix_rv=cfg.get_float("vsys")
        if args.phoenix_wave is None or args.phoenix_flux is None or args.phoenix_vsini is None or args.phoenix_rv is None:
            p.error("Clean mode needs PHOENIX wavelength/flux files and vsini/systemic RV (CLI or config)")
        if not np.isfinite([args.phoenix_vsini,args.phoenix_rv,args.clean_transmission,args.clean_depth,args.clean_fraction,args.clean_penalty]).all() or args.phoenix_vsini<0 or not 0<=args.clean_transmission<=1 or not 0<args.clean_depth<1 or not .5<=args.clean_fraction<=1 or args.clean_penalty<=0:
            p.error("Invalid clean master parameters")
        from .clean import load_phoenix,select_lines
        phoenix=load_phoenix(args.phoenix_wave,args.phoenix_flux)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    meta=json.loads((args.night/"processing.json").read_text())["exposures"]
    oot=resolve_timing(args,meta)
    t1=args.mid_transit-args.duration_hours/48
    t4=args.mid_transit+args.duration_hours/48
    print(f"Transit BJD TDB: T1={t1:.9f}, center={args.mid_transit:.9f}, T4={t4:.9f}",flush=True)
    epochs={}; failures=[]
    for folder in sorted((args.night/"native").glob("exposure_*")):
        suffix=folder.name.removeprefix("exposure_")
        if not suffix.isdecimal(): continue
        i=int(suffix)
        if i>=len(meta): raise ValueError("Unexpected native exposure index")
        try: epochs[i]=load_epoch(folder/(args.segment+".npz"),meta[i],args.transmission,edge_pixels=args.edge_pixels)
        except (OSError,ValueError,KeyError) as exc: failures.append(dict(native_index=i,reason=str(exc)))
    refs=select_references(args.references,epochs.keys(),oot)
    print(f"OOT references: {refs}",flush=True)
    base=max(r[-1] for r in epochs.values())
    alignment={}
    clean_diagnostics={}
    clean_epochs={}
    if args.clean_master:
        for folder in sorted((args.night/"native").glob("exposure_*")):
            suffix=folder.name.removeprefix("exposure_")
            if not suffix.isdecimal() or int(suffix) not in epochs:continue
            i=int(suffix)
            try:clean_epochs[i]=load_epoch(folder/(args.segment+".npz"),meta[i],max(args.transmission,args.clean_transmission),edge_pixels=args.edge_pixels)
            except (OSError,ValueError,KeyError):pass
    validation_folds=[refs[k::args.validation_groups] for k in range(args.validation_groups)] if args.validation_groups else [[i] for i in refs]
    validation_folds=[fold for fold in validation_folds if fold]
    fold_by_ref={i:fold for fold in validation_folds for i in fold}
    def training_key(training):
        return "full" if list(training)==list(refs) else "held_"+ "_".join(str(i) for i in refs if i not in training)
    def clean(model,training,diag=None):
        if not args.clean_master:return model
        shifts=dict(zip(diag["reference_indices"],diag["shifts_kms"])) if diag else {}
        rr=[]
        for i in training:
            if i not in clean_epochs:continue
            x,f,s,m,r=clean_epochs[i]
            rr.append((x-shifts.get(i,0.),f,s,m,r))
        if len(rr)<max(3,int(np.ceil(args.clean_fraction*len(training)))):
            raise ValueError("Too few telluric-screened training references")
        # A stronger regularization suppresses high-frequency empirical noise.
        # PHOENIX selects windows but does not contribute any fitted flux.
        regularized=master(rr,base,args.spacing,args.clean_penalty)
        mask,predicted,lines,info=select_lines(regularized,rr,phoenix,args.phoenix_vsini,base,
            args.phoenix_rv,min_depth=args.clean_depth,min_fraction=args.clean_fraction)
        spline,grid,count=regularized
        support=count>=max(2,int(np.ceil(args.clean_fraction*len(rr))))
        mask &= support
        if not mask.any():raise ValueError("No supported clean line windows")
        key=training_key(training)
        clean_diagnostics[key]=dict(lines=lines,**info)
        if key=="full":
            clean_diagnostics[key].update(grid=grid,predicted=predicted,mask=mask,raw=model)
        # Excluded pixels have no support; fit_epoch requires the entire
        # trial-shift and convolution interval to remain inside the mask.
        return spline,grid,np.where(mask,count,0)

    def build(training):
        if not args.align_stellar:
            model=master([epochs[i] for i in training],base,args.spacing,args.penalty)
            return clean(model,training),0.
        print(f"Building aligned master from {len(training)} OOT references",flush=True)
        model,diag=aligned_master(epochs,training,base,args.spacing,args.penalty,
            args.half_width,args.align_iterations,args.align_tolerance_ms,
            args.clip_sigma,args.clip_iterations,args.align_groups)
        alignment[training_key(training)]=diag
        if not diag["converged"]:
            raise ValueError(f"Stellar alignment failed to converge: {diag}")
        # A LOO template has its own arbitrary zero point. Transfer it into
        # the full template gauge using shifts of shared training references.
        gauge=0.
        if list(training)!=list(refs):
            full_shifts=dict(zip(alignment["full"]["reference_indices"],alignment["full"]["shifts_kms"]))
            gauge=float(np.mean([full_shifts[i]-v for i,v in zip(training,diag["shifts_kms"])]))
        return clean(model,training,diag),gauge
    if args.clean_master and len(refs)<4:
        raise ValueError("Clean extraction requires at least four OOT references")
    if args.align_stellar and len(refs)<5:
        raise ValueError("Aligned extraction requires at least five OOT references for independent LOO alignment")
    if args.validation_groups and min(len(refs)-len(fold) for fold in validation_folds)<(4 if args.align_stellar else 3):
        raise ValueError("Too few references in validation training groups")
    full,_=build(refs)
    args.output.mkdir(parents=True,exist_ok=False)
    spline,grid,count=full
    np.savez_compressed(args.output/"master.npz",wavelength_nm=np.exp(grid/C),flux=spline(grid),
                        reference_count=count,reference_indices=refs,resolution=base)
    (args.output/"settings.json").write_text(json.dumps(dict(references=refs,segment=args.segment,
        validation_groups=args.validation_groups,skip_line_rvs=args.skip_line_rvs,validation_folds=validation_folds,
        align_stellar=args.align_stellar,align_groups=args.align_groups,align_iterations=args.align_iterations,align_tolerance_ms=args.align_tolerance_ms,
        clean_master=args.clean_master,phoenix_wave=str(args.phoenix_wave),phoenix_flux=str(args.phoenix_flux),
        phoenix_vsini=args.phoenix_vsini,phoenix_rv=args.phoenix_rv,clean_transmission=args.clean_transmission,
        clean_depth=args.clean_depth,clean_fraction=args.clean_fraction,clean_penalty=args.clean_penalty,
        base_resolution=base,spacing=args.spacing,penalty=args.penalty,transmission=args.transmission,
        edge_pixels=args.edge_pixels,clip_sigma=args.clip_sigma,clip_iterations=args.clip_iterations,
        mid_transit=args.mid_transit,duration_hours=args.duration_hours,oot_margin_minutes=args.oot_margin_minutes,
        uncertainty="conditional on master and telluric calibration; shared covariance not included"),indent=2))
    fig,ax=plt.subplots(figsize=(13,4))
    for i in refs:
        x,f,s,m,r=epochs[i]
        if args.align_stellar:x=x-alignment["full"]["shifts_kms"][refs.index(i)]
        ax.plot(np.exp(x/C),np.where(m,f,np.nan),alpha=.18 if args.clean_master else .4,lw=.6,label=("OOT spectra" if i==refs[0] else "_nolegend_") if args.clean_master else str(i))
    if args.clean_master:
        d=clean_diagnostics["full"]
        raw_spline,raw_grid,raw_count=d["raw"]
        ax.plot(np.exp(raw_grid/C),np.where(raw_count>=2,raw_spline(raw_grid),np.nan),
                color=".35",lw=.8,label="Original empirical master")
        ax.plot(np.exp(grid/C),d["predicted"],color="tab:orange",lw=1.,label="PHOENIX (broadened, aligned)")
        ax.plot(np.exp(grid/C),np.where(d["mask"],spline(grid),np.nan),
                color="tab:blue",lw=1.5,label="Final clean master (fit windows)")
        for line in d["lines"]:
            if line["accepted"]:
                c=C*np.log(line["wavelength_nm"]);h=line["half_width_kms"]
                ax.axvspan(np.exp((c-h)/C),np.exp((c+h)/C),color="tab:green",alpha=.08)
        np.savez_compressed(args.output/"clean_master.npz",wavelength_nm=np.exp(grid/C),
            flux=np.where(d["mask"],spline(grid),1.),empirical_flux=spline(grid),
            phoenix_flux=d["predicted"],rv_mask=d["mask"],reference_count=count,resolution=base)
        write_csv(args.output/"line_quality.csv",d["lines"])
        ax.legend(loc="upper center",bbox_to_anchor=(.5,1.22),ncol=3,fontsize=8)
    else:
        ax.plot(np.exp(grid/C),np.where(count>=2,spline(grid),np.nan),"k",lw=.8,label="Master at base R")
        ax.legend()
    ax.set(xlabel="Calibrated vacuum wavelength [nm]",ylabel="Normalized flux")
    fig.tight_layout(); fig.savefig(args.output/"master.png",dpi=150); plt.close(fig)
    if args.master_only:
        if args.align_stellar:
            (args.output/"alignment.json").write_text(json.dumps(alignment,indent=2))
        if args.clean_master:
            (args.output/"clean_selection.json").write_text(json.dumps({
                k:{a:b for a,b in d.items() if a not in ("grid","predicted","mask","raw")}
                for k,d in clean_diagnostics.items()},indent=2))
        print("Master-only diagnostics complete; no RVs extracted.",flush=True)
        return
    rows=[]; curves={}; line_rvs=[]; validation_models={}; validation_failures={}
    print("Full master saved; starting exposure RV extraction",flush=True)
    for i,epoch in sorted(epochs.items()):
        row=dict(native_index=i,bjd=meta[i]["bjd_tdb"],reference=i in refs,out_of_transit=oot(i),hours_from_mid=(meta[i]["bjd_tdb"]-args.mid_transit)*24,status="failed")
        try:
            # Leave each OOT epoch out of its own reference to avoid self-fit.
            print(f"Exposure {i}: starting RV extraction",flush=True)
            training=[j for j in refs if j not in fold_by_ref[i]] if i in refs else refs
            key=training_key(training)
            if i in refs:
                if key in validation_failures:raise ValueError(validation_failures[key])
                if key not in validation_models:
                    print(f"Building validation master {key}",flush=True)
                    try:validation_models[key]=build(training)
                    except (ValueError,np.linalg.LinAlgError) as exc:
                        validation_failures[key]=str(exc)
                        raise
                model,gauge=validation_models[key]
                if not args.validation_groups:validation_models.pop(key)
            else:model,gauge=full,0.
            target=clean_epochs.get(i) if args.clean_master else epoch
            if target is None:raise ValueError("No usable telluric-screened target pixels")
            result,v,chi=fit_epoch(target,model,base,args.half_width,clip_sigma=args.clip_sigma,clip_iterations=args.clip_iterations,min_pixels=30 if args.clean_master else 100)
            result["rv_ms"]+=1000*gauge
            row.update(result); curves[str(i)]=np.stack([v+1000*gauge,chi])
            if args.clean_master and not args.skip_line_rvs:
                sp,g,cnt=model
                for line in clean_diagnostics[key]["lines"]:
                    if not line["accepted"]:continue
                    center=C*np.log(line["wavelength_nm"])
                    lc=np.where(abs(g-center)<=line["half_width_kms"],cnt,0)
                    lr=dict(native_index=i,wavelength_nm=line["wavelength_nm"],status="failed")
                    try:
                        fit,_,_=fit_epoch(target,(sp,g,lc),base,args.half_width,
                            clip_sigma=args.clip_sigma,clip_iterations=args.clip_iterations,min_pixels=12)
                        fit["rv_ms"]+=1000*gauge;lr.update(fit)
                    except (ValueError,np.linalg.LinAlgError) as exc:lr["reason"]=str(exc)
                    line_rvs.append(lr)
        except (ValueError,np.linalg.LinAlgError) as exc: row["reason"]=str(exc)
        rows.append(row)
        write_csv(args.output/"rv_partial.csv",rows)
        print(i,row["status"],row.get("rv_ms",""),flush=True)
    baseline=np.array([r["rv_ms"] for r in rows if r["status"]=="ok" and r["out_of_transit"]])
    center=np.median(baseline) if len(baseline)>=3 else np.nan
    scatter=1.4826*np.median(abs(baseline-center)) if len(baseline)>=3 else np.nan
    for r in rows:
        r["rv_outlier_flag"]=bool(r["status"]=="ok" and np.isfinite(scatter) and scatter>0
            and abs(r["rv_ms"]-center)>5*np.hypot(scatter,r["error_ms"]))
    if args.align_stellar:
        (args.output/"alignment.json").write_text(json.dumps(alignment,indent=2))
    if args.clean_master:
        if line_rvs:write_csv(args.output/"line_rvs.csv",line_rvs)
        (args.output/"clean_selection.json").write_text(json.dumps({
            k:{a:b for a,b in d.items() if a not in ("grid","predicted","mask","raw")}
            for k,d in clean_diagnostics.items()},indent=2))
    write_csv(args.output/"rv.csv",rows)
    if failures: write_csv(args.output/"failed.csv",failures)
    np.savez_compressed(args.output/"likelihoods.npz",**curves)
    fig,ax=plt.subplots(figsize=(9,5))
    for r in rows:
        if str(r["native_index"]) in curves:
            v,chi=curves[str(r["native_index"])]
            ax.plot(v,chi,alpha=.4,lw=.8)
    ax.set(xlabel="Relative RV [m/s]",ylabel="Delta chi squared",ylim=(0,30))
    fig.tight_layout(); fig.savefig(args.output/"likelihoods.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(figsize=(9,4))
    origin=args.mid_transit
    ax.axvspan(-args.duration_hours/2,args.duration_hours/2,color="tab:blue",alpha=.10,label="Transit")
    for t,label in [(-args.duration_hours/2,"Ingress"),(0.,"Mid-transit"),(args.duration_hours/2,"Egress")]:
        ax.axvline(t,ls="--",color="0.5",lw=.8)
        ax.text(t,.98,label,transform=ax.get_xaxis_transform(),rotation=90,va="top",ha="right",fontsize=8,clip_on=True)
    for status in ("ok","ambiguous"):
        rr=[r for r in rows if r["status"]==status]
        if rr: ax.errorbar([(r["bjd"]-origin)*24 for r in rr],[r["rv_ms"] for r in rr],
                           yerr=[r["error_ms"] for r in rr],fmt=".",label=status)
    flagged=[r for r in rows if r["rv_outlier_flag"]]
    if flagged: ax.scatter([r["hours_from_mid"] for r in flagged],[r["rv_ms"] for r in flagged],
                           facecolors="none",edgecolors="red",s=65,label="RV flag (retained)")
    times=[r["hours_from_mid"] for r in rows]
    ax.set_xlim(min(times)-.15,max(times)+.15)
    ax.set(xlabel="Hours from mid-transit",ylabel="Relative RV [m/s]"); ax.legend()
    fig.tight_layout(); fig.savefig(args.output/"rv.png",dpi=150); plt.close(fig)


if __name__=="__main__":
    main()
