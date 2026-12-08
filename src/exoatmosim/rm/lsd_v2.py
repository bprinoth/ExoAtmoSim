"""Exploratory least-squares stellar profile reconstruction on native pixels.

The clean empirical master defines line locations and relative depths only.
The common profile is reconstructed independently in each exposure, without
an RM trajectory or measured in-transit RV. OOT profiles are cross-fitted.

Method credit: least-squares deconvolution (LSD), Donati et al. (1997),
MNRAS 291, 658; see also Kochukhov et al. (2010), A&A 524, A5.
This native-pixel regularized design is a local implementation of the method.
"""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.linalg import solve, cho_factor, cho_solve
from .differential import load_epoch
from .extract import write_csv
from .rv import C
from .timing import resolve_timing


def line_matrix(x, centers, depths, velocity):
    """Linear interpolation basis for a sum of shifted absorption profiles."""
    step=velocity[1]-velocity[0]
    A=np.zeros((len(x),len(velocity)))
    for center,depth in zip(centers,depths):
        u=(x-center-velocity[0])/step
        rows=np.flatnonzero((u>=0)&(u<len(velocity)-1))
        j=np.floor(u[rows]).astype(int)
        f=u[rows]-j
        A[rows,j]+=depth*(1-f)
        A[rows,j+1]+=depth*f
    return A


def reconstruct(epoch, centers, depths, velocity, common_resolution, penalty, anchor_width):
    x,f,s,m,r=epoch
    # Match the design to each native exposure's instrumental resolution.
    # Reconstruct an intrinsic regularized profile, then smooth all recovered
    # profiles to the same (worst) instrumental resolution for comparison.
    dv=velocity[1]-velocity[0]
    sigma=C/r/np.sqrt(8*np.log(2))
    basis=gaussian_filter1d(np.eye(len(velocity)),sigma/dv,axis=0,mode="constant")
    L=line_matrix(x,centers,depths,velocity)
    free=abs(velocity)<abs(velocity[-1])-anchor_width
    if free.sum()<10:raise ValueError("Too few free profile coefficients")
    A=(L@basis)[:,free]
    good=m&np.isfinite(f)&np.isfinite(s)&(s>0)
    if good.sum()<max(100,len(velocity)):raise ValueError("Insufficient pixels")
    x=x[good];y=f[good];err=s[good];A=A[good]
    continuum_pixels=np.min(abs(x[:,None]-np.asarray(centers)),axis=1)>abs(velocity[-1])
    if continuum_pixels.sum()<12:raise ValueError("Insufficient independent continuum pixels")
    u=2*(x-x.min())/np.ptp(x)-1
    P=np.polynomial.legendre.legvander(u,2)
    # Alternating multiplicative continuum and additive absorption profile.
    D=np.diff(np.eye(len(velocity)),n=2,axis=0)
    smooth=(D.T@D)[np.ix_(free,free)]
    profile=np.zeros(free.sum())
    cp=continuum_pixels
    coef,_,rank,_=np.linalg.lstsq(P[cp]/err[cp,None],y[cp]/err[cp],rcond=None)
    if rank!=3:raise ValueError("Continuum anchors do not constrain polynomial")
    continuum=P@coef
    if np.any(continuum<=0):raise ValueError("Invalid continuum anchors")
    # Fix continuum to independent line-free pixels to avoid absorbing shadow.
    for _ in range(1):
        W=A*continuum[:,None]/err[:,None]
        rhs=(continuum-y)/err
        H=W.T@W
        scale=max(np.median(np.diag(H)),1e-12)
        # A weak ridge anchors unconstrained bins; curvature regularizes the
        # oversampled profile, not the observed spectra.
        H=H+scale*(penalty*smooth+1e-5*np.eye(free.sum()))
        profile=solve(H,W.T@rhs,assume_a="pos")

    pred=continuum*(1-A@profile)
    chi=float(np.mean(((y-pred)/err)**2))
    common_sigma=C/common_resolution/np.sqrt(8*np.log(2))
    B=gaussian_filter1d(np.eye(len(velocity)),common_sigma/dv,axis=0,mode="constant")
    B=B[:,free]
    # Conditional noise covariance of the regularized estimator, not H^-1.
    # Propagate continuum coefficient uncertainty using the local Jacobian.
    Hinv=cho_solve(cho_factor(H),np.eye(free.sum()))
    G=Hinv@W.T
    # Differentiate the regularized normal equations with respect to continuum.
    dW=A[:,:,None]*P[:,None,:]/err[:,None,None]
    dr=P/err[:,None]
    J=Hinv@np.column_stack([dW[:,:,j].T@(rhs-W@profile)+W.T@(dr[:,j]-dW[:,:,j]@profile) for j in range(3)])
    Q=P[cp]/err[cp,None]
    # Continuum and profile use some of the same pixels: include cross terms.
    G[:,cp]+=J@np.linalg.pinv(Q)
    T=B@G
    cov=T@T.T
    return B@profile,chi,cov,(x,y,err,pred)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--night",type=Path,required=True)
    p.add_argument("--masters",type=Path,required=True)
    p.add_argument("--config",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--mid-transit",type=float)
    p.add_argument("--duration-hours",type=float)
    p.add_argument("--oot-margin-minutes",type=float,default=5.)
    p.add_argument("--velocity-max",type=float,default=25.)
    p.add_argument("--velocity-step",type=float,default=.25)
    p.add_argument("--penalty",type=float,default=10.)
    p.add_argument("--anchor-width",type=float,default=5.)
    p.add_argument("--plot-max",type=float,default=10.)
    p.add_argument("--orbit-config",type=Path)
    p.add_argument("--min-oot",type=int,default=8)
    args=p.parse_args()
    if not np.isfinite([args.velocity_max,args.velocity_step,args.penalty]).all() or args.velocity_step<=0 or args.velocity_max<=args.velocity_step or args.penalty<=0 or args.min_oot<4:p.error("Invalid profile settings")
    if not 0<args.anchor_width<args.velocity_max-2*args.velocity_step or not 0<args.plot_max<args.velocity_max:p.error("Invalid anchor or plot range")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    meta=json.loads((args.night/"processing.json").read_text())["exposures"]
    oot=resolve_timing(args,meta)
    n=len(meta);outside=np.array([oot(i) for i in range(n)])
    k=int(args.velocity_max/args.velocity_step)
    velocity=np.arange(-k,k+1)*args.velocity_step
    time=(np.array([m["bjd_tdb"] for m in meta])-args.mid_transit)*24
    orbit=np.zeros(n)
    if args.orbit_config is not None:
        from ..config import Config
        from radvel.orbit import timetrans_to_timeperi
        from radvel.kepler import rv_drive
        cfg=Config.from_file(args.orbit_config)
        P,Tc,e,w,K=[cfg.get_float(k) for k in ("P","Tc","ecc","omega","K")]
        if not np.isfinite([P,Tc,e,w,K]).all() or P<=0 or not 0<=e<1 or K<0:raise ValueError("Invalid orbital configuration")
        w=np.deg2rad(w);tp=timetrans_to_timeperi(tc=0.,per=P,ecc=e,omega=w)
        orbit=rv_drive(np.array([m["bjd_tdb"]-Tc for m in meta]),[P,tp,e,w,K])
    prepared={};failures=[]
    for folder in sorted(args.masters.glob("D*")):
        if not (folder/"clean_master.npz").is_file() or not (folder/"rv.csv").is_file():continue
        settings=json.loads((folder/"settings.json").read_text())
        if any(not oot(i) for i in settings["references"]):
            failures.append((folder.name,"Master reference overlaps requested transit"));continue
        with np.load(folder/"clean_master.npz",allow_pickle=False) as d:
            grid=C*np.log(d["wavelength_nm"]);flux=d["empirical_flux"];support=d["rv_mask"].astype(bool);predicted=d["phoenix_flux"];counts=d["reference_count"]
        centers=[];depths=[]
        with (folder/"line_quality.csv").open() as f:
            for row in csv.DictReader(f):
                if row["accepted"].lower()!="true":continue
                center=C*np.log(float(row["wavelength_nm"]))
                local=support&(abs(grid-center)<=3.)
                if not local.any():continue
                j=np.flatnonzero(local)[np.argmin(flux[local])]
                depth=float(row["empirical_depth"])
                if depth>0 and all(abs(grid[j]-c)>1. for c in centers):
                    centers.append(grid[j]);depths.append(depth)
        if not centers:continue
        epochs={}
        shift=orbit-np.mean(orbit[np.asarray(settings["references"],int)])
        for i in range(n):
            try:
                x,f,s,m,r=load_epoch(args.night/"native"/f"exposure_{i:04d}"/(folder.name+".npz"),meta[i],settings["clean_transmission"],edge_pixels=settings["edge_pixels"])
                x=x-shift[i]
                # Use all valid pixels in the detector, but exclude regions
                # containing unmodelled absorption. Keep supported line regions
                # and clean continuum for normalization.
                ix=np.searchsorted(grid,x).clip(1,len(grid)-1)
                supported=support[ix]&support[ix-1]
                clean_cont=(abs(np.interp(x,grid,flux)-1)<.005)&(abs(np.interp(x,grid,predicted)-1)<.005)&(x>grid[0])&(x<grid[-1])&(np.min(abs(x[:,None]-np.asarray(centers)),axis=1)>args.velocity_max)
                m=m&(supported|clean_cont)
                epochs[i]=(x,f,s,m,r)
            except (OSError,ValueError,KeyError,IndexError) as exc:failures.append((folder.name,i,str(exc)))
        if sum(outside[i] for i in epochs)>=args.min_oot:prepared[folder.name]=(centers,depths,epochs)
    if not prepared:raise ValueError("No usable line masks and OOT exposures")
    common_resolution=min(ep[-1] for _,_,epochs in prepared.values() for ep in epochs.values())
    args.output.mkdir(parents=True,exist_ok=False)
    profiles={};residuals={};quality=[];covariances={};pre_maps={};post_maps={};diagnostics={}
    core=abs(velocity)<=10
    for name,(centers,depths,epochs) in prepared.items():
        z=np.full((n,len(velocity)),np.nan);chi=np.full(n,np.nan)
        cov=np.full((n,len(velocity),len(velocity)),np.nan,dtype=np.float32)
        for i,ep in epochs.items():
            try:
                z[i],chi[i],cov[i],diag=reconstruct(ep,centers,depths,velocity,common_resolution,args.penalty,args.anchor_width)
                if outside[i] and name not in diagnostics:diagnostics[name]=diag
            except (ValueError,np.linalg.LinAlgError) as exc:failures.append((name,i,str(exc)))
        good=np.isfinite(z).all(axis=1);refs=np.flatnonzero(good&outside)
        if len(refs)<args.min_oot:continue
        ref=np.mean(z[refs],axis=0)
        # Positive residual = less absorption (missing local stellar profile).
        residual=ref-z
        for i in refs:residual[i]=np.mean(z[refs[refs!=i]],axis=0)-z[i]
        rms=float(np.sqrt(np.mean(residual[refs][:,core]**2)))
        if not np.isfinite(rms) or rms<=0:continue
        profiles[name]=z;residuals[name]=residual;covariances[name]=cov
        for side,store in ((refs[time[refs]<0],pre_maps),(refs[time[refs]>0],post_maps)):
            if len(side)>=3:
                rr=np.mean(z[side],axis=0)-z
                for i in side:rr[i]=np.mean(z[side[side!=i]],axis=0)-z[i]
                store[name]=rr
        quality.append(dict(segment=name,lines=len(centers),oot=len(refs),available=int(good.sum()),oot_rms=rms,median_chi2=float(np.nanmedian(chi))))
        print(name,quality[-1],flush=True)
    if not quality:raise ValueError("No reconstructable profiles")
    write_csv(args.output/"profile_quality.csv",quality)
    # Equal weight and OOT-only inverse-variance weighted maps, no rejection
    # based on in-transit morphology. These are exploratory profile weights.
    names=list(profiles)
    def combine(group,weighted):
        a=np.array([residuals[s] for s in group])
        w=np.array([next(q["oot_rms"] for q in quality if q["segment"]==s)**-2 if weighted else 1. for s in group])[:,None,None]
        den=np.sum(np.isfinite(a)*w,axis=0)
        return np.divide(np.nansum(a*w,axis=0),den,out=np.full_like(den,np.nan),where=den>0)
    combined=combine(names,True);equal=combine(names,False)
    # Held-out OOT weights and templates: train on all other interleaved folds.
    # Line mask remains common to the full OOT master, so this is conditional CV.
    cv=np.full_like(combined,np.nan)
    for held in np.array_split(np.flatnonzero(outside),3):
        num=np.zeros((len(held),len(velocity)));den=num.copy()
        for name,z in profiles.items():
            train=np.flatnonzero(outside&np.isfinite(z).all(axis=1)&~np.isin(np.arange(n),held))
            if len(train)<4:continue
            reference=z[train].mean(axis=0)
            rms=np.sqrt(np.mean(((z[train][:,core]-reference[core])*len(train)/(len(train)-1))**2))
            if not np.isfinite(rms) or rms<=0:continue
            a=reference-z[held];w=1/rms**2
            num+=np.nan_to_num(a)*w;den+=np.isfinite(a)*w
        cv[held]=np.divide(num,den,out=np.full_like(num,np.nan),where=den>0)
    limit=np.nanpercentile(abs(cv[outside][:,core]),98)
    if not np.isfinite(limit) or limit<=0:limit=1.
    def plot(name,image):
        order=np.argsort(time);fig,ax=plt.subplots(figsize=(9,6))
        im=ax.pcolormesh(velocity,time[order],image[order],shading="nearest",cmap="RdBu_r",vmin=-limit,vmax=limit)
        for t in (-args.duration_hours/2,0,args.duration_hours/2):ax.axhline(t,ls="--",color=".4")
        ax.set_xlim(-args.plot_max,args.plot_max)
        ax.set(xlabel="Velocity [km/s]",ylabel="Hours from supplied transit center",title=name)
        fig.colorbar(im,ax=ax,label="Missing absorption / empirical line depth")
        fig.tight_layout();fig.savefig(args.output/(name+".png"),dpi=160);plt.close(fig)
    plot("shadow_weighted",combined);plot("shadow_equal",equal);plot("oot_cross_validation",cv)
    for label,store in (("pre",pre_maps),("post",post_maps)):
        if store:
            a=np.array(list(store.values()));w=np.array([next(q["oot_rms"] for q in quality if q["segment"]==s)**-2 for s in store])[:,None,None]
            den=np.sum(np.isfinite(a)*w,axis=0)
            plot("shadow_"+label,np.divide(np.nansum(a*w,axis=0),den,out=np.full_like(den,np.nan),where=den>0))
    for name,(x,y,err,pred) in diagnostics.items():
        fig,ax=plt.subplots(2,1,sharex=True,figsize=(12,5))
        ax[0].plot(np.exp(x/C),y,".",ms=2);ax[0].plot(np.exp(x/C),pred,".",ms=2)
        ax[1].plot(np.exp(x/C),(y-pred)/err,".",ms=2);ax[1].set_xlabel("Wavelength [nm]");ax[1].set_ylabel("Residual / sigma")
        fig.tight_layout();fig.savefig(args.output/(name+"_spectrum.png"),dpi=140);plt.close(fig)
    for det in sorted({s.split("_")[0] for s in names}):
        plot(det+"_shadow",combine([s for s in names if s.startswith(det+"_")],True))
    fig,ax=plt.subplots(figsize=(10,5))
    for name,z in profiles.items():ax.plot(velocity,np.nanmean(z[outside],axis=0),label=name,lw=1)
    ax.set(xlabel="Velocity [km/s]",ylabel="Mean absorption / empirical line depth");ax.legend(ncol=3,fontsize=7)
    fig.tight_layout();fig.savefig(args.output/"oot_profiles.png",dpi=160);plt.close(fig)
    np.savez_compressed(args.output/"lsd.npz",velocity_kms=velocity,hours_from_mid=time,out_of_transit=outside,
        weighted=combined,equal=equal,oot_cv=cv,segments=np.array(names),common_resolution=common_resolution,orbital_rv_kms=orbit,
        **{s+"_profile":profiles[s] for s in names},**{s+"_residual":residuals[s] for s in names},
        **{s+"_covariance":covariances[s] for s in names},**{s+"_pre_residual":a for s,a in pre_maps.items()},**{s+"_post_residual":a for s,a in post_maps.items()})
    (args.output/"settings.json").write_text(json.dumps(dict(arguments=vars(args),common_resolution=common_resolution,failures=failures,
        caveats="Exploratory linear common-profile model. OOT reference profiles leave target out, but mask and empirical depths use full training master; weights estimated from same OOT residuals. Continuum and unmodelled blends may bias profiles. Conditional per-exposure profile covariance only; no shared master/line-mask covariance or shadow significance. CV weights and reference profiles exclude held-out exposures but masks do not. Fixed zero intrinsic wings are a modelling assumption."),default=str,indent=2))
    print("Saved profile diagnostics",args.output,flush=True)


if __name__=="__main__":
    main()
