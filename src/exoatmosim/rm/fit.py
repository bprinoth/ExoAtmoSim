"""Fit observed empirical RVs with rmfit's Hirano model and Keplerian RV.

No synthetic RVs, detrending or rejection by RV amplitude. Config values
without uncertainties are fixed, not assigned invented Gaussian errors.
"""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import null_space
from ..config import Config
from .extract import write_csv


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rv",type=Path,required=True,help="combined.csv or master rv.csv")
    p.add_argument("--night",type=Path,required=True)
    p.add_argument("--config",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--u1",type=float,help="Quadratic limb darkening for observed band; defaults to config rm_u1")
    p.add_argument("--u2",type=float,help="Defaults to config rm_u2")
    p.add_argument("--beta",type=float,help="Gaussian line dispersion in km/s; defaults to config rm_beta_kms")
    p.add_argument("--vsini-sigma",type=float,help="External Gaussian uncertainty in km/s; otherwise fixed")
    p.add_argument("--k-sigma",type=float,help="External Gaussian uncertainty in m/s; otherwise fixed")
    p.add_argument("--steps",type=int,default=3000)
    p.add_argument("--burn",type=int,default=1000)
    p.add_argument("--seed",type=int,default=42)
    args=p.parse_args()
    cfg=Config.from_file(args.config)
    for arg,key in (("u1","rm_u1"),("u2","rm_u2"),("beta","rm_beta_kms"),
                    ("vsini_sigma","rm_vsini_sigma_kms"),("k_sigma","rm_k_sigma_ms")):
        if getattr(args,arg) is None and key in cfg:
            setattr(args,arg,cfg.get_float(key))
    if any(v is None for v in (args.u1,args.u2,args.beta)):
        p.error("Supply --u1, --u2, --beta or config rm_u1, rm_u2, rm_beta_kms for the observed band")
    if not 0<=args.burn<args.steps or not np.isfinite([args.u1,args.u2,args.beta]).all() or args.beta<=0 or args.u1<0 or args.u1+args.u2>1 or args.u1+2*args.u2<0:
        p.error("Invalid sampling, limb darkening or beta")
    for sigma in (args.vsini_sigma,args.k_sigma):
        if sigma is not None and (not np.isfinite(sigma) or sigma<=0): p.error("Prior sigma must be positive")
    from rmfit import RMHirano
    from radvel.orbit import timetrans_to_timeperi
    from radvel.kepler import rv_drive
    import emcee
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fixed={k:cfg.get_float(k) for k in ("P","Tc","T14","aRstar","RpRstar","inclination","ecc","vsini","K")}
    fixed["omega"]=cfg.get_float("omega",np.nan)
    if fixed["ecc"]==0 and not np.isfinite(fixed["omega"]): fixed["omega"]=90.
    if not np.isfinite(list(fixed.values())).all(): raise ValueError("Nonfinite required orbital/stellar config values")
    if not (fixed["P"]>0 and fixed["Tc"]>2400000 and 0<fixed["T14"]<24*fixed["P"] and fixed["aRstar"]>1 and 0<fixed["RpRstar"]<1 and 0<fixed["inclination"]<180 and 0<=fixed["ecc"]<1 and fixed["vsini"]>0 and fixed["K"]>=0):
        raise ValueError("Unphysical config values")
    fixed["K"]*=1000 # ExoAtmoSim config km/s, rmfit m/s
    meta=json.loads((args.night/"processing.json").read_text())["exposures"]
    with args.rv.open() as f: rows=list(csv.DictReader(f))
    good=[]
    for j,r in enumerate(rows):
        if r.get("status","ok")!="ok": continue
        try: v,e=float(r["rv_ms"]),float(r["error_ms"])
        except (ValueError,KeyError): continue
        if np.isfinite(v) and np.isfinite(e) and e>0: good.append(j)
    if len(good)<8: raise ValueError("Need at least eight identifiable RVs")
    indices=[int(rows[j]["native_index"]) for j in good]
    if len(set(indices))!=len(indices) or min(indices)<0 or max(indices)>=len(meta): raise ValueError("Invalid exposure indices")
    t=np.array([float(rows[j]["bjd"]) for j in good])
    y=np.array([float(rows[j]["rv_ms"]) for j in good])
    err=np.array([float(rows[j]["error_ms"]) for j in good])
    exposure=np.array([float(meta[i]["exposure_s"]) for i in indices])
    if not np.isfinite(t).all() or not np.isfinite(exposure).all() or np.any(exposure<=0) or not np.allclose(t,[meta[i]["bjd_tdb"] for i in indices],rtol=0,atol=1e-8):
        raise ValueError("RV timestamps/durations disagree with native metadata")
    tc=fixed["Tc"]+round((np.median(t)-fixed["Tc"])/fixed["P"])*fixed["P"]
    t=t-tc
    h=fixed["T14"]/48
    if not np.any(abs(t)<=h) or not np.any(abs(t)-exposure/172800>h): raise ValueError("Need in-transit and out-of-transit data")
    # Remove the arbitrary constant gauge using orthonormal contrasts. This
    # works for both singular zero-mean combined covariance and single orders.
    Q=null_space(np.ones((1,len(t))))
    covpath=args.rv.parent/"covariance_ms2.npy"
    if args.rv.name=="combined.csv" and covpath.exists():
        cov=np.load(covpath,allow_pickle=False)
        if cov.shape!=(len(rows),len(rows)) or not np.isfinite(cov).all() or not np.allclose(cov,cov.T): raise ValueError("Invalid covariance")
        cov=cov[np.ix_(good,good)]
        if not np.allclose(np.diag(cov),err**2,rtol=1e-5,atol=1e-6): raise ValueError("Covariance does not match CSV errors")
        covariance_source=str(covpath)
    else:
        cov=np.diag(err**2)
        covariance_source="Diagonal formal errors only"
    eigen,U=np.linalg.eigh(Q.T@cov@Q)
    if np.any(eigen<=0): raise ValueError("Nonpositive contrast covariance")
    W=U.T@Q.T
    z=W@y
    # Integrate the complete model, not just transit flux, across each exposure.
    nodes,weights=np.polynomial.legendre.leggauss(9)
    weights=weights/2
    sample=(t[:,None]+exposure[:,None]/172800*nodes).ravel()
    names=["lambda_deg","jitter_ms"]
    scale=max(10.,np.std(y),np.median(err))
    bounds=[(-180.,180.),(0.,max(500.,10*scale))]
    centers=[0.,min(scale,bounds[1][1]/2)]
    prior={"lambda_deg":{"uniform":bounds[0]},"jitter_ms":{"uniform":bounds[1]}}
    for name,value,sigma in (("vsini",fixed["vsini"],args.vsini_sigma),("K",fixed["K"],args.k_sigma)):
        if sigma is not None:
            names.append(name);bounds.append((max(1e-8,value-8*sigma),value+8*sigma));centers.append(value)
            prior[name]={"normal":[value,sigma],"bounds":bounds[-1]}
    def unpack(x):
        d=dict(fixed);d.update(zip(names,x));return d
    def model(x,times,rm=True):
        d=unpack(x)
        # Relative days are valid for RadVel, but some rmfit releases convert
        # get_rv_curve inputs into calendar dates and reject JD near zero.
        omega_rad=np.deg2rad(d["omega"])
        t_peri=timetrans_to_timeperi(tc=0.,per=d["P"],ecc=d["ecc"],omega=omega_rad)
        orbital=rv_drive(np.asarray(times,dtype=float),[d["P"],t_peri,d["ecc"],omega_rad,d["K"]])
        if not rm:return orbital,np.zeros_like(orbital)
        anomaly=RMHirano(d["lambda_deg"],d["vsini"],d["P"],0.,d["aRstar"],d["inclination"],
                         d["RpRstar"],d["ecc"],d["omega"],[args.u1,args.u2],args.beta,
                         d["vsini"]/1.31,supersample_factor=1,exp_time=0.,limb_dark="quadratic").evaluate(times)
        return orbital,anomaly
    def integrated(x,rm=True):
        return tuple(v.reshape(len(t),9)@weights for v in model(x,sample,rm))
    def likelihood(x,rm=True):
        if any(not lo<=v<=hi for v,(lo,hi) in zip(x,bounds)):return -np.inf
        d=unpack(x); variance=eigen+d["jitter_ms"]**2
        a,b=integrated(x,rm)
        res=z-W@(a+b)
        val=-.5*np.sum(res**2/variance+np.log(2*np.pi*variance))
        for name,sigma in (("vsini",args.vsini_sigma),("K",args.k_sigma)):
            if sigma is not None: val-=.5*((d[name]-fixed[name])/sigma)**2
        return float(val) if np.isfinite(val) else -np.inf
    trials=[]
    for angle in np.linspace(-165,165,12):
        start=np.array(centers);start[0]=angle
        opt=minimize(lambda x:-likelihood(x),start,bounds=bounds,method="Powell")
        if np.isfinite(opt.fun):trials.append(opt)
    if not trials: raise ValueError("No finite fit")
    best=min(trials,key=lambda o:o.fun).x
    # Independent chains initialized across the full allowed lambda range.
    rng=np.random.default_rng(args.seed);np.random.seed(args.seed)
    nwalkers=max(48,4*len(names))
    initial=np.empty((nwalkers,len(names)))
    for i in range(nwalkers):
        for attempt in range(1000):
            x=best.copy()
            x[0]=rng.uniform(-180,180)
            x[1]=rng.uniform(.01,min(bounds[1][1],max(1.,best[1]*3+scale)))
            for k in range(2,len(names)):
                lo,hi=bounds[k];x[k]=np.clip(rng.normal(centers[k],prior[names[k]]["normal"][1]),lo+1e-10,hi-1e-10)
            if np.isfinite(likelihood(x)):break
        else:raise ValueError("Could not initialize walkers")
        initial[i]=x
    args.output.mkdir(parents=True,exist_ok=False)
    (args.output/"priors.json").write_text(json.dumps(dict(fixed_config=fixed,free=prior,mid_transit_bjd=tc,
        u1=args.u1,u2=args.u2,beta_kms=args.beta,sigma_model="vsini/1.31",covariance=covariance_source,
        offset="arbitrary constant removed by orthonormal contrasts",config=str(args.config),
        input_rv=str(args.rv),indices=indices,seed=args.seed,steps=args.steps,burn=args.burn,
        caveat="Formal covariance excludes shared template/calibration noise; no time-correlated noise model"),indent=2))
    sampler=emcee.EnsembleSampler(nwalkers,len(names),likelihood)
    sampler.run_mcmc(initial,args.steps,progress=True)
    chain=sampler.get_chain();flat=sampler.get_chain(discard=args.burn,flat=True)
    np.savez_compressed(args.output/"posterior.npz",chain=chain,log_probability=sampler.get_log_prob(),names=names)
    quant={name:dict(zip(("p16","p50","p84"),map(float,np.percentile(flat[:,i],[16,50,84])))) for i,name in enumerate(names)}
    # Lambda is circular; linear percentiles can mislead near +/-180.
    angles=np.deg2rad(flat[:,0]); circular=np.angle(np.mean(np.exp(1j*angles)),deg=True)
    delta=(flat[:,0]-circular+180)%360-180
    tau=None
    try:tau=sampler.get_autocorr_time(discard=args.burn,tol=0).tolist()
    except Exception:pass
    null=minimize(lambda x:-likelihood(x,False),best,bounds=bounds,method="Powell")
    report=dict(map=dict(zip(names,map(float,best))),percentiles=quant,lambda_circular_center_deg=float(circular),
                lambda_relative_percentiles_deg=np.percentile(delta,[16,50,84]).tolist(),
                lambda_resultant=float(abs(np.mean(np.exp(1j*angles)))),
                acceptance_fraction=float(np.mean(sampler.acceptance_fraction)),autocorr_steps=tau,
                chain_length_after_burn=args.steps-args.burn,
                rm_log_posterior=likelihood(best),orbit_only_log_posterior=likelihood(null.x,False),
                warning="Posterior convergence and systematics must be checked; log posterior difference is not a detection significance.")
    (args.output/"summary.json").write_text(json.dumps(report,indent=2))
    a,b=integrated(best); offset=float(np.mean(y-a-b))
    residual=y-a-b-offset
    write_csv(args.output/"fit.csv",[dict(native_index=i,bjd=float(tt+tc),rv_ms=float(v),error_ms=float(e),
        orbit_ms=float(oo),rm_ms=float(rr),offset_ms=offset,model_ms=float(oo+rr+offset),residual_ms=float(res))
        for i,tt,v,e,oo,rr,res in zip(indices,t,y,err,a,b,residual)])
    dense=np.linspace(t.min(),t.max(),1000);oa,ob=model(best,dense)
    fig,ax=plt.subplots(3,1,sharex=True,figsize=(10,9))
    ax[0].errorbar(t*24,y,yerr=err,fmt=".k",label="Observed RV")
    ax[0].plot(dense*24,oa+ob+offset,label="MAP orbit + RM")
    ax[0].plot(dense*24,oa+offset,"--",label="Orbit + offset")
    ax[1].errorbar(t*24,y-a-offset,yerr=err,fmt=".k")
    ax[1].plot(dense*24,ob,label="MAP RM")
    ax[2].errorbar(t*24,residual,yerr=err,fmt=".k")
    for axis,label in zip(ax,("RV [m/s]","Orbit-subtracted RV [m/s]","Residual [m/s]")):
        axis.axvspan(-h*24,h*24,alpha=.1);axis.axvline(-h*24,ls="--",color=".5")
        axis.axvline(h*24,ls="--",color=".5");axis.axhline(0,color=".7",lw=.6);axis.set_ylabel(label)
    ax[0].legend();ax[1].legend();ax[-1].set_xlabel("Hours from config mid-transit")
    fig.tight_layout();fig.savefig(args.output/"fit.png",dpi=160);plt.close(fig)
    fig,axes=plt.subplots(len(names),1,sharex=True,figsize=(10,2*len(names)),squeeze=False)
    for i,name in enumerate(names):
        axes[i,0].plot(chain[:,:,i],alpha=.2,lw=.5);axes[i,0].set_ylabel(name)
    axes[-1,0].set_xlabel("MCMC step");fig.tight_layout();fig.savefig(args.output/"trace.png",dpi=150);plt.close(fig)
    import corner
    fig=corner.corner(flat,labels=names);fig.savefig(args.output/"corner.png",dpi=150);plt.close(fig)
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
