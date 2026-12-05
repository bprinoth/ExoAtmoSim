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


def stack_lines(epoch, grid, flux, support, base, lines, velocity):
    """Inverse-variance bin native pixels once, scaling by stellar line depth."""
    x,f,s,m,r=epoch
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
    offset=x-centers[nearest]
    # Remove empirical line-center mismatch by using centers measured in master.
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
    p.add_argument("--velocity-step",type=float,default=1.5)
    args=p.parse_args()
    if not np.isfinite([args.velocity_max,args.velocity_step]).all() or args.velocity_step<=0 or args.velocity_max<args.velocity_step:p.error("Invalid velocity grid")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    meta=json.loads((args.night/"processing.json").read_text())["exposures"]
    oot=resolve_timing(args,meta)
    n=len(meta)
    k=int(args.velocity_max/args.velocity_step)
    velocity=np.arange(-k,k+1)*args.velocity_step
    total=np.zeros((n,len(velocity)));weight=total.copy()
    detector={};used=[];failures=[]; per_segment={}
    for folder in sorted(args.masters.glob("D*")):
        if not (folder/"clean_master.npz").is_file() or not (folder/"rv.csv").is_file():continue
        settings=json.loads((folder/"settings.json").read_text())
        if any(not oot(i) for i in settings["references"]):
            failures.append((folder.name,"Reference overlaps requested transit; rebuild master"))
            continue
        with np.load(folder/"clean_master.npz",allow_pickle=False) as d:
            grid=C*np.log(d["wavelength_nm"]);flux=d["empirical_flux"];support=d["rv_mask"].astype(bool);base=float(d["resolution"])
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
                if depth>0:lines.append((grid[j],depth))
        if not lines:continue
        a=np.zeros_like(total);b=np.zeros_like(total)
        for i in range(n):
            try:
                epoch=load_epoch(args.night/"native"/f"exposure_{i:04d}"/(folder.name+".npz"),meta[i],
                                 settings["clean_transmission"],edge_pixels=settings["edge_pixels"])
                a[i],b[i]=stack_lines(epoch,grid,flux,support,base,lines,velocity)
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
    args.output.mkdir(parents=True,exist_ok=False)
    time=(np.array([m["bjd_tdb"] for m in meta])-args.mid_transit)*24
    outside=np.array([oot(i) for i in range(n)])
    def map_of(a,b):
        return np.divide(a,b,out=np.full_like(a,np.nan),where=b>0)
    def plot(name,a,b):
        image=map_of(a,b)
        # No OOT subtraction or trajectory filtering; preserve systematics.
        vmax=np.nanpercentile(abs(image),98)
        if not np.isfinite(vmax) or vmax<=0:vmax=1.
        order=np.argsort(time)
        fig,ax=plt.subplots(figsize=(9,6))
        im=ax.pcolormesh(velocity,time[order],image[order],shading="nearest",cmap="RdBu_r",vmin=-vmax,vmax=vmax)
        for t in (-args.duration_hours/2,0,args.duration_hours/2):ax.axhline(t,color=".3",ls="--",lw=.8)
        ax.axvline(0,color=".3",ls=":",lw=.8)
        ax.set(xlabel="Velocity relative to empirical stellar line [km/s]",ylabel="Hours from supplied mid-transit",title=name)
        fig.colorbar(im,ax=ax,label="Flux residual / line depth")
        fig.tight_layout();fig.savefig(args.output/(name+".png"),dpi=170);plt.close(fig)
        return image
    image=plot("combined_shadow",total,weight)
    plot("coverage",weight, (weight>0).astype(float))
    for det,(a,b) in detector.items():plot(det+"_shadow",a,b)
    arrays=dict(velocity_kms=velocity,hours_from_mid=time,out_of_transit=outside,
                residual=image,weight=weight,segments=np.array(used))
    for name,(a,b) in per_segment.items():
        arrays[name+"_numerator"]=a;arrays[name+"_weight"]=b
    np.savez_compressed(args.output/"shadow.npz",**arrays)
    (args.output/"settings.json").write_text(json.dumps(dict(arguments=vars(args),segments=used,failures=failures,
        caveats="Full OOT master includes OOT targets; OOT residual noise is biased low. No template covariance, local-profile calibration, or orbital reflex subtraction. Not a detection significance."),default=str,indent=2))
    print(f"Saved residual maps for {len(used)} segments to {args.output}",flush=True)


if __name__=="__main__":
    main()
