"""Exploratory native-pixel stellar line residual maps (not a tomography fit).

Positive residuals indicate less absorption than the OOT template.
No measured in-transit RV or predicted shadow is used to align spectra.
"""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter1d
from .differential import load_epoch
from .master import extra_sigma
from .rv import C
from .timing import resolve_timing


def stack_lines(epoch, grid, flux, support, base, lines, velocity, sampling="linear", orbital_shift=0.):
    """Stack line-depth-normalized residuals; propagate marginal pixel variances."""
    x,f,s,m,r=epoch
    # Shift coordinates using only the supplied orbital reflex prediction.
    x=x-orbital_shift
    step=velocity[1]-velocity[0]
    sigma=extra_sigma(r,base)
    dx=np.median(np.diff(grid))
    # Do not let convolution interpolate across unsupported template gaps.
    model=gaussian_filter1d(flux,sigma/dx,mode="nearest") if sigma>1e-8 else flux
    margin=4*sigma+dx
    bad=np.r_[0,np.cumsum(~support)]
    l=np.searchsorted(grid,x-margin);h=np.searchsorted(grid,x+margin,side="right")
    good=m&(l>0)&(h<len(grid))&(h>l)&(bad[h]==bad[l])
    pred=np.interp(x,grid,model)
    # Fit only a smooth multiplicative continuum, not a velocity shift.
    u=2*(x-x.min())/np.ptp(x)-1
    p=np.polynomial.legendre.legvander(u,2)
    if good.sum()<30:raise ValueError("Insufficient supported pixels")
    a=pred[good,None]*p[good]/s[good,None]
    coef,_,rank,_=np.linalg.lstsq(a,f[good]/s[good],rcond=None)
    continuum=p@coef
    if rank!=3 or np.any(continuum<=0):raise ValueError("Invalid continuum")
    residual=f/continuum-pred
    error=s/continuum
    # Assign overlapping windows to nearest accepted line: no double counting.
    centers=np.array([v[0] for v in lines])
    nearest=np.argmin(abs(x[:,None]-centers),axis=1)
    depths=np.array([v[1] for v in lines])[nearest]
    halfwidths=np.array([v[2] for v in lines])[nearest]
    offset=x-centers[nearest]
    good &= (abs(offset)<=halfwidths)&np.isfinite(residual)&np.isfinite(error)&(error>0)
    if sampling=="linear":
        numerator=np.zeros(len(velocity));denominator=numerator.copy()
        spacing=np.median(np.diff(x))
        for j,(center,depth,halfwidth) in enumerate(lines):
            if depth<=0:continue
            q=center+velocity
            right=np.searchsorted(x,q,side="right")
            left=np.clip(right-1,0,len(x)-1)
            right=np.clip(right,0,len(x)-1)
            gap=x[right]-x[left]
            valid=(gap>0)&(gap<=1.6*spacing)&good[left]&good[right]
            valid &= (nearest[left]==j)&(nearest[right]==j)&(abs(velocity)<=halfwidth)
            valid &= (q>=x[left])&(q<=x[right])
            k=np.flatnonzero(valid)
            if not len(k):continue
            l,r=left[k],right[k]
            frac=(q[k]-x[l])/gap[k]
            value=(1-frac)*residual[l]+frac*residual[r]
            var=(1-frac)**2*error[l]**2+frac**2*error[r]**2
            w=depth**2/var
            numerator[k]+=w*value/depth
            denominator[k]+=w
        return numerator,denominator
    # Original independent native-pixel binning for comparison.
    idx=np.floor((offset-velocity[0])/step+.5).astype(int)
    use=good&(idx>=0)&(idx<len(velocity))&np.isfinite(residual)&(depths>0)
    w=depths[use]**2/error[use]**2
    numerator=np.bincount(idx[use],weights=w*residual[use]/depths[use],minlength=len(velocity))
    denominator=np.bincount(idx[use],weights=w,minlength=len(velocity))
    return numerator,denominator


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--night",type=Path,required=True)
    p.add_argument("--config",type=Path,required=True)
    p.add_argument("--masters",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--mid-transit",type=float)
    p.add_argument("--duration-hours",type=float)
    p.add_argument("--oot-margin-minutes",type=float,default=5.)
    p.add_argument("--references",nargs="+",type=int)
    p.add_argument("--velocity-max",type=float,default=15.)
    p.add_argument("--velocity-step",type=float,default=.25)
    p.add_argument("--sampling",choices=("linear","native-bin"),default="linear",
                   help="Linear interpolation across adjacent good native pixels, or native binning")
    p.add_argument("--selection",type=Path,help="recombine optimized/selection.json: use selected segments only")
    p.add_argument("--orbit-config",type=Path,help="Optional independent orbital config for reflex-motion correction, not measured RM RVs")
    p.add_argument("--color-limit",type=float,help="Fixed absolute residual color limit shared by detector plots")
    args=p.parse_args()
    if not np.isfinite([args.velocity_max,args.velocity_step]).all() or args.velocity_step<=0 or args.velocity_max<args.velocity_step:p.error("Invalid velocity grid")
    if args.color_limit is not None and (not np.isfinite(args.color_limit) or args.color_limit<=0):p.error("Invalid color limit")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    meta=json.loads((args.night/"processing.json").read_text())["exposures"]
    oot=resolve_timing(args,meta)
    n=len(meta)
    selected=None
    if args.selection is not None:
        selected=set(json.loads(args.selection.read_text())["segments"])
        if not selected:raise ValueError("Empty segment selection")
    orbit=np.zeros(n)
    if args.orbit_config is not None:
        from ..config import Config
        from radvel.orbit import timetrans_to_timeperi
        from radvel.kepler import rv_drive
        cfg=Config.from_file(args.orbit_config)
        P,Tc,e,w,K=[cfg.get_float(k) for k in ("P","Tc","ecc","omega","K")]
        if not np.isfinite([P,Tc,e,w,K]).all() or P<=0 or not 0<=e<1 or K<0:
            raise ValueError("Invalid orbital configuration")
        w=np.deg2rad(w)
        t=np.array([m["bjd_tdb"]-Tc for m in meta])
        tp=timetrans_to_timeperi(tc=0.,per=P,ecc=e,omega=w)
        orbit=rv_drive(t,[P,tp,e,w,K]) # config K is km/s
    k=int(args.velocity_max/args.velocity_step)
    velocity=np.arange(-k,k+1)*args.velocity_step
    total=np.zeros((n,len(velocity)));weight=total.copy()
    detector={};used=[];failures=[]; per_segment={}
    for folder in sorted(args.masters.glob("D*")):
        if selected is not None and folder.name not in selected:continue
        if not (folder/"clean_master.npz").is_file() or not (folder/"rv.csv").is_file():continue
        settings=json.loads((folder/"settings.json").read_text())
        if any(not oot(i) for i in settings["references"]):
            failures.append((folder.name,"Reference overlaps requested transit; rebuild master"))
            continue
        with np.load(folder/"clean_master.npz",allow_pickle=False) as d:
            grid=C*np.log(d["wavelength_nm"]);flux=d["empirical_flux"];support=d["rv_mask"].astype(bool);base=float(d["resolution"])
        shifts=orbit-np.mean(orbit[np.asarray(settings["references"],dtype=int)])
        lines=[]
        with (folder/"line_quality.csv").open() as f:
            for row in csv.DictReader(f):
                if row["accepted"].lower()!="true":continue
                center=C*np.log(float(row["wavelength_nm"]))
                # Refine the synthetic center locally on supported empirical data.
                local=support&(abs(grid-center)<=3.)
                if not local.any():continue
                j=np.flatnonzero(local)[np.argmin(flux[local])]
                depth=float(row["empirical_depth"])
                if depth>0:lines.append((grid[j],depth,float(row["half_width_kms"])))
        if not lines:continue
        a=np.zeros_like(total);b=np.zeros_like(total)
        for i in range(n):
            try:
                epoch=load_epoch(args.night/"native"/f"exposure_{i:04d}"/(folder.name+".npz"),meta[i],
                                 settings["clean_transmission"],edge_pixels=settings["edge_pixels"])
                a[i],b[i]=stack_lines(epoch,grid,flux,support,base,lines,velocity,args.sampling,shifts[i])
            except (OSError,ValueError,KeyError,np.linalg.LinAlgError) as exc:
                failures.append((folder.name,i,str(exc)))
        if not b.any():continue
        used.append(folder.name)
        total+=a;weight+=b
        per_segment[folder.name]=(a,b)
        det=folder.name.split("_")[0]
        if det not in detector:detector[det]=(np.zeros_like(total),np.zeros_like(total))
        detector[det][0][:]+=a;detector[det][1][:]+=b
        print(f"{folder.name}: {len(lines)} lines, {np.count_nonzero(b.any(axis=1))} exposures",flush=True)
    if not used:raise ValueError(f"No usable segments: {failures[:10]}")
    if selected is not None:
        for seg in sorted(selected-set(used)):failures.append((seg,"Selected segment unavailable"))
    args.output.mkdir(parents=True,exist_ok=False)
    time=(np.array([m["bjd_tdb"] for m in meta])-args.mid_transit)*24
    outside=np.array([oot(i) for i in range(n)])
    def map_of(a,b):
        return np.divide(a,b,out=np.full_like(a,np.nan),where=b>0)
    color_limit=args.color_limit if args.color_limit is not None else np.nanpercentile(abs(map_of(total,weight)),98)
    if not np.isfinite(color_limit) or color_limit<=0:color_limit=1.
    def plot(name,a,b,coverage=False):
        image=map_of(a,b)
        # No OOT subtraction or trajectory filtering; preserve systematics.
        vmax=np.nanmax(image) if coverage else color_limit
        if not np.isfinite(vmax) or vmax<=0:vmax=1.
        order=np.argsort(time)
        fig,ax=plt.subplots(figsize=(9,6))
        im=ax.pcolormesh(velocity,time[order],image[order],shading="nearest",cmap="viridis" if coverage else "RdBu_r",vmin=0 if coverage else -vmax,vmax=vmax)
        for t in (-args.duration_hours/2,0,args.duration_hours/2):ax.axhline(t,color=".3",ls="--",lw=.8)
        ax.axvline(0,color=".3",ls=":",lw=.8)
        ax.set(xlabel="Velocity relative to empirical stellar line [km/s]",ylabel="Hours from supplied mid-transit",title=name)
        fig.colorbar(im,ax=ax,label="Effective inverse variance" if coverage else "Flux residual / line depth")
        fig.tight_layout();fig.savefig(args.output/(name+".png"),dpi=170);plt.close(fig)
        return image
    image=plot("combined_shadow",total,weight)
    plot("coverage",weight, np.ones_like(weight),coverage=True)
    for det,(a,b) in detector.items():plot(det+"_shadow",a,b)
    arrays=dict(velocity_kms=velocity,hours_from_mid=time,out_of_transit=outside,
                residual=image,weight=weight,segments=np.array(used),orbital_rv_kms=orbit,
                formal_error=np.divide(1.,np.sqrt(weight),out=np.full_like(weight,np.nan),where=weight>0))
    for name,(a,b) in per_segment.items():
        arrays[name+"_numerator"]=a;arrays[name+"_weight"]=b
    np.savez_compressed(args.output/"shadow.npz",**arrays)
    (args.output/"settings.json").write_text(json.dumps(dict(arguments=vars(args),segments=used,failures=failures,
        caveats="Full OOT master includes OOT targets; OOT residual noise is biased low. Linear interpolation correlates adjacent bins; weights include marginal native-pixel noise only, not template/continuum covariance. No local-profile calibration. Orbital correction optional, with OOT mean zero point. RV optimizer selection is optional; its RV weights are not profile weights. Not a detection significance."),default=str,indent=2))
    print(f"Saved residual maps for {len(used)} segments to {args.output}",flush=True)


if __name__=="__main__":
    main()
