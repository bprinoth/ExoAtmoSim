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


def fit_epoch(epoch, model, base_resolution, half_width=1., minimum_refs=2, clip_sigma=0., clip_iterations=2):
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
    if len(q)<100 or np.ptp(q)<=0: raise ValueError("Insufficient supported master pixels")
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
        if keep.sum()<100 or keep.sum()<.8*initial_pixels:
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
                   clip_sigma=5., clip_iterations=2):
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
        updates=[]
        for i in range(len(refs)):
            model=master([shifted(j) for j in range(len(refs)) if j!=i],
                         base_resolution,spacing,penalty)
            result,_,_=fit_epoch(shifted(i),model,base_resolution,half_width,
                                 clip_sigma=clip_sigma,clip_iterations=clip_iterations)
            if result["status"]!="ok":
                raise ValueError(f"Unidentifiable alignment RV for reference {refs[i]}")
            updates.append(result["rv_ms"]/1000)
        updates=np.asarray(updates)
        updates-=updates.mean()
        # Damping avoids overshooting the leave-one-out fixed point.
        shifts+=.7*updates
        shifts-=shifts.mean()
        maximum=float(np.max(np.abs(updates))*1000)
        history.append(maximum)
        if maximum<=tolerance_ms:break
    converged=history[-1]<=tolerance_ms
    model=master([shifted(i) for i in range(len(refs))],base_resolution,spacing,penalty)
    return model,dict(reference_indices=refs,shifts_kms=shifts.tolist(),
                      max_update_ms=history,converged=converged)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--night",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--segment",default="D3_04_01")
    p.add_argument("--references",nargs="+",type=int)
    p.add_argument("--transmission",type=float,default=0.)
    p.add_argument("--align-stellar",action="store_true",help="Iteratively align OOT reference spectra only")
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
    if args.align_iterations<1 or not np.isfinite(args.align_tolerance_ms) or args.align_tolerance_ms<=0:
        p.error("Invalid alignment settings")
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
    def build(training):
        if not args.align_stellar:
            return master([epochs[i] for i in training],base,args.spacing,args.penalty),0.
        model,diag=aligned_master(epochs,training,base,args.spacing,args.penalty,
            args.half_width,args.align_iterations,args.align_tolerance_ms,
            args.clip_sigma,args.clip_iterations)
        alignment["full" if list(training)==list(refs) else str(next(i for i in refs if i not in training))]=diag
        if not diag["converged"]:
            raise ValueError(f"Stellar alignment failed to converge: {diag}")
        # A LOO template has its own arbitrary zero point. Transfer it into
        # the full template gauge using shifts of shared training references.
        gauge=0.
        if list(training)!=list(refs):
            full_shifts=dict(zip(alignment["full"]["reference_indices"],alignment["full"]["shifts_kms"]))
            gauge=float(np.mean([full_shifts[i]-v for i,v in zip(training,diag["shifts_kms"])]))
        return model,gauge
    if args.align_stellar and len(refs)<5:
        raise ValueError("Aligned extraction requires at least five OOT references for independent LOO alignment")
    full,_=build(refs)
    args.output.mkdir(parents=True,exist_ok=False)
    spline,grid,count=full
    np.savez_compressed(args.output/"master.npz",wavelength_nm=np.exp(grid/C),flux=spline(grid),
                        reference_count=count,reference_indices=refs,resolution=base)
    (args.output/"settings.json").write_text(json.dumps(dict(references=refs,segment=args.segment,
        align_stellar=args.align_stellar,align_iterations=args.align_iterations,align_tolerance_ms=args.align_tolerance_ms,
        base_resolution=base,spacing=args.spacing,penalty=args.penalty,transmission=args.transmission,
        edge_pixels=args.edge_pixels,clip_sigma=args.clip_sigma,clip_iterations=args.clip_iterations,
        mid_transit=args.mid_transit,duration_hours=args.duration_hours,oot_margin_minutes=args.oot_margin_minutes,
        uncertainty="conditional on master and telluric calibration; shared covariance not included"),indent=2))
    fig,ax=plt.subplots(figsize=(13,4))
    for i in refs:
        x,f,s,m,r=epochs[i]
        if args.align_stellar:x=x-alignment["full"]["shifts_kms"][refs.index(i)]
        ax.plot(np.exp(x/C),np.where(m,f,np.nan),alpha=.4,lw=.6,label=str(i))
    ax.plot(np.exp(grid/C),np.where(count>=2,spline(grid),np.nan),"k",lw=.8,label="Master at base R")
    ax.set(xlabel="Calibrated vacuum wavelength [nm]",ylabel="Normalized flux"); ax.legend()
    fig.tight_layout(); fig.savefig(args.output/"master.png",dpi=150); plt.close(fig)
    rows=[]; curves={}
    for i,epoch in sorted(epochs.items()):
        row=dict(native_index=i,bjd=meta[i]["bjd_tdb"],reference=i in refs,out_of_transit=oot(i),hours_from_mid=(meta[i]["bjd_tdb"]-args.mid_transit)*24,status="failed")
        try:
            # Leave each OOT epoch out of its own reference to avoid self-fit.
            model,gauge=build([j for j in refs if j!=i]) if i in refs else (full,0.)
            result,v,chi=fit_epoch(epoch,model,base,args.half_width,clip_sigma=args.clip_sigma,clip_iterations=args.clip_iterations)
            result["rv_ms"]+=1000*gauge
            row.update(result); curves[str(i)]=np.stack([v+1000*gauge,chi])
        except (ValueError,np.linalg.LinAlgError) as exc: row["reason"]=str(exc)
        rows.append(row)
        print(i,row["status"],row.get("rv_ms",""),flush=True)
    baseline=np.array([r["rv_ms"] for r in rows if r["status"]=="ok" and r["out_of_transit"]])
    center=np.median(baseline) if len(baseline)>=3 else np.nan
    scatter=1.4826*np.median(abs(baseline-center)) if len(baseline)>=3 else np.nan
    for r in rows:
        r["rv_outlier_flag"]=bool(r["status"]=="ok" and np.isfinite(scatter) and scatter>0
            and abs(r["rv_ms"]-center)>5*np.hypot(scatter,r["error_ms"]))
    if args.align_stellar:
        (args.output/"alignment.json").write_text(json.dumps(alignment,indent=2))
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
