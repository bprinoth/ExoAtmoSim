"""Fit observed empirical RVs with rmfit's Hirano model and Keplerian RV.

No synthetic RVs, detrending or rejection by RV amplitude. Config values
without uncertainties are fixed, not assigned invented Gaussian errors.

The RMHirano and light-curve calls use rmfit by Gudmundur Stefansson and
contributors (https://github.com/gummiks/rmfit); cite Stefansson et al.
(2022, ApJ 931, L15) and Hirano et al. (2011, ApJ 742, 69). The optional
atmospheric response is inspired by the atmospheric RM effect described by
Borsa et al. (2019), https://doi.org/10.1051/0004-6361/201935718;
it is not a reproduction of their full model. These are method/API credits, not claims of copied code.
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


def contact_offsets(period, ars, rprs, inclination, ecc, omega):
    """Contact times in days relative to inferior conjunction (batman convention).

    Solve projected separation = 1 + Rp/Rs on either side of conjunction.
    Supports arrays for posterior summaries. Invalid geometry returns NaN.
    """
    P,a,k,i,e,w=np.broadcast_arrays(period,ars,rprs,np.deg2rad(inclination),ecc,np.deg2rad(omega))
    f0=np.pi/2-w
    def sep(df):
        f=f0+df
        r=a*(1-e*e)/(1+e*np.cos(f))
        return r*np.sqrt(np.sin(df)**2+np.cos(i)**2*np.cos(df)**2)
    valid=(a*(1-e)>1+k)&(sep(0)<1+k)&(e>=0)&(e<1)
    def root(sign):
        lo=np.zeros_like(f0);hi=np.full_like(f0,np.pi/2)
        for _ in range(40):
            mid=(lo+hi)/2
            outside=sep(sign*mid)>1+k
            hi=np.where(outside,mid,hi);lo=np.where(outside,lo,mid)
        return sign*(lo+hi)/2
    def mean_anomaly(f):
        E=2*np.arctan2(np.sqrt(1-e)*np.sin(f/2),np.sqrt(1+e)*np.cos(f/2))
        return E-e*np.sin(E)
    M0=mean_anomaly(f0)
    # Contacts lie within one orbit of conjunction; preserve the side.
    before=-((M0-mean_anomaly(f0+root(-1)))%(2*np.pi))*P/(2*np.pi)
    after=((mean_anomaly(f0+root(1))-M0)%(2*np.pi))*P/(2*np.pi)
    return np.where(valid,before,np.nan),np.where(valid,after,np.nan)


def bin_operator(t, indices, errors, size, gap_factor=3.):
    """Fixed inverse-formal-variance weights; avoid missing exposures and long gaps."""
    t=np.asarray(t);indices=np.asarray(indices);errors=np.asarray(errors)
    if size<1 or gap_factor<=0:raise ValueError("Invalid binning")
    order=np.argsort(t)
    if size==1:return np.eye(len(t)),[[int(i)] for i in range(len(t))]
    cadence=np.median(np.diff(t[order]))
    groups=[];group=[]
    for j in order:
        if group and (len(group)>=size or indices[j]!=indices[group[-1]]+1 or t[j]-t[group[-1]]>gap_factor*cadence):
            groups.append(group);group=[]
        group.append(int(j))
    if group:groups.append(group)
    B=np.zeros((len(groups),len(t)))
    for k,g in enumerate(groups):
        w=1/errors[g]**2;B[k,g]=w/w.sum()
    return B,groups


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
    p.add_argument("--tc-sigma-min",type=float,help="Transit epoch prior uncertainty at observed epoch, minutes")
    p.add_argument("--tc-window-min",type=float,help="Uniform transit-center offset within +/- minutes; overrides config timing sigma")
    p.add_argument("--ecc-sigma",type=float,help="Gaussian eccentricity prior width")
    p.add_argument("--omega-sigma-deg",type=float,help="Gaussian angular prior width in degrees")
    p.add_argument("--duration-sigma-min",type=float,help="Optional Gaussian prior on derived T14, centered on config")
    p.add_argument("--ars-sigma",type=float)
    p.add_argument("--rprs-sigma",type=float)
    p.add_argument("--inclination-sigma",type=float)
    p.add_argument("--u1-sigma",type=float)
    p.add_argument("--u2-sigma",type=float)
    p.add_argument("--beta-sigma",type=float)
    p.add_argument("--lambda-prior-deg",type=float,help="Literature projected obliquity prior center")
    p.add_argument("--lambda-sigma-deg",type=float,help="Angular Gaussian prior width")
    p.add_argument("--lambda-unsigned",action="store_true",help="Allow both signs of literature obliquity")
    p.add_argument("--atm-width-max-kms",type=float,default=30.)
    p.add_argument("--atm-wind-max-kms",type=float,default=30.)
    p.add_argument("--atm-strength-max",type=float,default=.1)
    p.add_argument("--atmosphere",action="store_true",help="Borsa-inspired IR absorption response")
    p.add_argument("--kp-kms",type=float,help="Planet orbital semi-amplitude; otherwise derive from geometry")
    p.add_argument("--atm-width-kms",type=float,default=5.,help="Atmospheric Gaussian dispersion initial value")
    p.add_argument("--bin-size",type=int,default=1,help="Combine up to N consecutive exposures in the likelihood")
    p.add_argument("--bin-gap-factor",type=float,default=3.,help="Start a new bin across gaps exceeding this multiple of median cadence")
    p.add_argument("--steps",type=int,default=3000)
    p.add_argument("--burn",type=int,default=1000)
    p.add_argument("--seed",type=int,default=42)
    args=p.parse_args()
    if args.bin_size<1 or not np.isfinite(args.bin_gap_factor) or args.bin_gap_factor<=0:p.error("Invalid RV binning")
    cfg=Config.from_file(args.config)
    for arg,key in (("u1","rm_u1"),("u2","rm_u2"),("beta","rm_beta_kms"),
                    ("vsini_sigma","rm_vsini_sigma_kms"),("k_sigma","rm_k_sigma_ms")):
        if getattr(args,arg) is None and key in cfg:
            setattr(args,arg,cfg.get_float(key))
    for arg in ("tc_sigma_min","ecc_sigma","omega_sigma_deg","duration_sigma_min","ars_sigma","rprs_sigma","inclination_sigma","u1_sigma","u2_sigma","beta_sigma"):
        key="rm_"+arg
        if getattr(args,arg) is None and key in cfg: setattr(args,arg,cfg.get_float(key))
    if args.tc_window_min is not None:
        if not np.isfinite(args.tc_window_min) or args.tc_window_min<=0:p.error("Invalid transit center window")
        args.tc_sigma_min=None
    if args.omega_sigma_deg is not None and args.omega_sigma_deg>180:p.error("Omega sigma must be <=180 deg")
    if args.kp_kms is not None and (not np.isfinite(args.kp_kms) or args.kp_kms<=0):
        p.error("Invalid Kp")
    if (args.lambda_prior_deg is None)!=(args.lambda_sigma_deg is None):
        p.error("Supply both lambda prior center and sigma")
    if args.lambda_prior_deg is not None and (not np.isfinite([args.lambda_prior_deg,args.lambda_sigma_deg]).all() or abs(args.lambda_prior_deg)>180 or args.lambda_sigma_deg<=0):
        p.error("Invalid lambda prior")
    if args.lambda_unsigned and args.lambda_prior_deg is None: p.error("Unsigned prior needs a center")
    if not np.isfinite([args.atm_width_max_kms,args.atm_wind_max_kms,args.atm_strength_max]).all() or not .5<=args.atm_width_kms<=args.atm_width_max_kms or args.atm_width_max_kms<=.5 or args.atm_wind_max_kms<=0 or not 0<args.atm_strength_max<=1:
        p.error("Invalid atmospheric prior bounds")
    if any(v is None for v in (args.u1,args.u2,args.beta)):
        p.error("Supply --u1, --u2, --beta or config rm_u1, rm_u2, rm_beta_kms for the observed band")
    if not 0<=args.burn<args.steps or not np.isfinite([args.u1,args.u2,args.beta]).all() or args.beta<=0 or args.u1<0 or args.u1+args.u2>1 or args.u1+2*args.u2<0:
        p.error("Invalid sampling, limb darkening or beta")
    for sigma in (args.vsini_sigma,args.k_sigma,args.tc_sigma_min,args.ecc_sigma,args.omega_sigma_deg,args.duration_sigma_min,args.ars_sigma,args.rprs_sigma,args.inclination_sigma,args.u1_sigma,args.u2_sigma,args.beta_sigma):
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
    fixed.update(dt_min=0.,u1=args.u1,u2=args.u2,beta=args.beta,atm_strength=0.,atm_wind_kms=0.,atm_width_kms=args.atm_width_kms)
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
    native_t=t.copy();native_y=y.copy();native_err=err.copy()
    B,groups=bin_operator(t,indices,err,args.bin_size,args.bin_gap_factor)
    t=B@native_t;y=B@native_y;cov=B@cov@B.T
    err=np.sqrt(np.maximum(np.diag(cov),0.))
    if len(t)<8:raise ValueError("Need at least eight RV bins")
    Q=null_space(np.ones((1,len(t))))
    # Whiten the propagated independent native-exposure jitter covariance,
    # then diagonalize the formal covariance in the contrast space.
    J=Q.T@B@B.T@Q
    L=np.linalg.cholesky(J)
    contrast=np.linalg.solve(L,Q.T)
    eigen,U=np.linalg.eigh(contrast@cov@contrast.T)
    if np.any(eigen<=0): raise ValueError("Nonpositive contrast covariance")
    W=U.T@contrast
    z=W@y
    print(f"RV binning: {len(native_t)} exposures -> {len(t)} bins",flush=True)
    # Integrate the complete model, not just transit flux, across each exposure.
    nodes,weights=np.polynomial.legendre.leggauss(9)
    weights=weights/2
    sample=(native_t[:,None]+exposure[:,None]/172800*nodes).ravel()
    names=["lambda_deg","jitter_ms"]
    scale=max(10.,np.std(native_y),np.median(native_err))
    bounds=[(-180.,180.),(0.,max(500.,10*scale))]
    centers=[0.,min(scale,bounds[1][1]/2)]
    prior={"lambda_deg":{"uniform":bounds[0]},"jitter_ms":{"uniform":bounds[1]}}
    if args.lambda_prior_deg is not None:
        prior["lambda_deg"]={"angular_normal":[args.lambda_prior_deg,args.lambda_sigma_deg],"unsigned":args.lambda_unsigned,"bounds":bounds[0]}
    def angle_delta(angle,center):
        return (angle-center+180)%360-180
    def lambda_logprior(angle):
        if args.lambda_prior_deg is None:return 0.
        center=args.lambda_prior_deg; sig=args.lambda_sigma_deg
        lp=-.5*(angle_delta(angle,center)/sig)**2
        if args.lambda_unsigned:
            lp=np.logaddexp(lp,-.5*(angle_delta(angle,-center)/sig)**2)-np.log(2.)
        return float(lp)
    for name,value,sigma in (("vsini",fixed["vsini"],args.vsini_sigma),("K",fixed["K"],args.k_sigma)):
        if sigma is not None:
            names.append(name);bounds.append((max(1e-8,value-8*sigma),value+8*sigma));centers.append(value)
            prior[name]={"normal":[value,sigma],"bounds":bounds[-1]}
    for name,value,sigma,physical in (
        ("dt_min",0.,args.tc_sigma_min,(-fixed["P"]*720,fixed["P"]*720)),
        ("aRstar",fixed["aRstar"],args.ars_sigma,(1.00001,np.inf)),
        ("RpRstar",fixed["RpRstar"],args.rprs_sigma,(1e-5,.999)),
        ("inclination",fixed["inclination"],args.inclination_sigma,(1e-5,179.999)),
        ("u1",args.u1,args.u1_sigma,(0.,2.)),
        ("u2",args.u2,args.u2_sigma,(-1.,1.)),
        ("beta",args.beta,args.beta_sigma,(.1,np.inf))):
        if sigma is not None:
            names.append(name);bounds.append((max(physical[0],value-8*sigma),min(physical[1],value+8*sigma)))
            centers.append(value);prior[name]={"normal":[value,sigma],"bounds":bounds[-1]}
    if args.tc_window_min is not None:
        if args.tc_window_min>=fixed["P"]*720:p.error("Transit center window must be shorter than half the period")
        names.append("dt_min");bounds.append((-args.tc_window_min,args.tc_window_min));centers.append(0.)
        prior["dt_min"]={"uniform":bounds[-1]}
    if args.ecc_sigma is not None:
        value=fixed["ecc"];sig=args.ecc_sigma
        names.append("ecc");bounds.append((max(0.,value-8*sig),min(.999,value+8*sig)));centers.append(value)
        prior["ecc"]={"normal":[value,sig],"bounds":bounds[-1]}
    if args.omega_sigma_deg is not None:
        sig=args.omega_sigma_deg
        names.append("domega_deg");bounds.append((-min(180.,8*sig),min(180.,8*sig)));centers.append(0.)
        prior["domega_deg"]={"normal":[0.,sig],"bounds":bounds[-1]}
    if args.atmosphere:
        for name,limits,center in (
            ("atm_strength",(0.,args.atm_strength_max),min(.001,args.atm_strength_max/2)),
            ("atm_wind_kms",(-args.atm_wind_max_kms,args.atm_wind_max_kms),0.),
            ("atm_width_kms",(.5,args.atm_width_max_kms),args.atm_width_kms)):
            names.append(name);bounds.append(limits);centers.append(center);prior[name]={"uniform":limits}
    def unpack(x):
        d=dict(fixed);d.update(zip(names,x));d["omega"]=(d["omega"]+d.get("domega_deg",0.))%360;return d
    def model(x,times,rm=True):
        d=unpack(x)
        # Relative days are valid for RadVel, but some rmfit releases convert
        # get_rv_curve inputs into calendar dates and reject JD near zero.
        center=d["dt_min"]/1440
        omega_rad=np.deg2rad(d["omega"])
        t_peri=timetrans_to_timeperi(tc=center,per=d["P"],ecc=d["ecc"],omega=omega_rad)
        orbital=rv_drive(np.asarray(times,dtype=float),[d["P"],t_peri,d["ecc"],omega_rad,d["K"]])
        if not rm:return orbital,np.zeros_like(orbital),np.zeros_like(orbital)
        anomaly=RMHirano(d["lambda_deg"],d["vsini"],d["P"],center,d["aRstar"],d["inclination"],
                         d["RpRstar"],d["ecc"],d["omega"],[d["u1"],d["u2"]],d["beta"],
                         d["vsini"]/1.31,supersample_factor=1,exp_time=0.,limb_dark="quadratic").evaluate(times)
        atmospheric=np.zeros_like(orbital)
        if args.atmosphere:
            from rmfit import get_lc_batman
            # Planet velocity relative to star, opposite stellar reflex.
            # aRstar * Rs is the relative orbital semi-major axis.
            rs=cfg.get_float("Rs")
            kp=args.kp_kms if args.kp_kms is not None else (
                2*np.pi*d["aRstar"]*rs*695700*np.sin(np.deg2rad(d["inclination"])) /
                (d["P"]*86400*np.sqrt(1-d["ecc"]**2))-d["K"]/1000)
            if not np.isfinite(kp) or kp<=0: raise ValueError("Invalid planetary Kp; supply --kp-kms")
            vp=-rv_drive(np.asarray(times,dtype=float),[d["P"],t_peri,d["ecc"],omega_rad,kp+d["K"]/1000])+d["atm_wind_kms"]
            # Use broadband transit flux as illumination/overlap proxy.
            flux=get_lc_batman(times,center,d["P"],d["inclination"],d["RpRstar"],
                               d["aRstar"],d["ecc"],d["omega"],u=[d["u1"],d["u2"]],
                               supersample_factor=1,exp_time=0.,limbdark="quadratic")
            envelope=np.maximum(0.,1-flux)/d["RpRstar"]**2
            # Linearized velocity response to an extra absorption Gaussian
            # in an effective Gaussian stellar line (not an exact pixel model).
            ss=np.hypot(d["vsini"]/1.31,d["beta"])
            sa=d["atm_width_kms"]
            atmospheric=1000*d["atm_strength"]*envelope*vp*(2*ss**2/(ss**2+sa**2))**1.5*np.exp(-vp**2/(2*(ss**2+sa**2)))
        return orbital,anomaly,atmospheric
    def integrated(x,rm=True):
        return tuple(B@(v.reshape(len(native_t),9)@weights) for v in model(x,sample,rm))
    def likelihood(x,rm=True):
        if any(not lo<=v<=hi for v,(lo,hi) in zip(x,bounds)):return -np.inf
        d=unpack(x); variance=eigen+d["jitter_ms"]**2
        if d["u1"]<0 or d["u1"]+d["u2"]>1 or d["u1"]+2*d["u2"]<0: return -np.inf
        # Reject intersecting or nontransiting geometries, including for the
        # orbit-only comparison (the system is independently known to transit).
        if d["aRstar"]*(1-d["ecc"])<=1+d["RpRstar"]:return -np.inf
        impact=abs(d["aRstar"]*(1-d["ecc"]**2)/(1+d["ecc"]*np.sin(np.deg2rad(d["omega"])))*np.cos(np.deg2rad(d["inclination"])))
        if impact>=1+d["RpRstar"]:return -np.inf
        duration_lp=0.
        if args.duration_sigma_min is not None:
            c1,c4=contact_offsets(d["P"],d["aRstar"],d["RpRstar"],d["inclination"],d["ecc"],d["omega"])
            duration_lp=-.5*((float(c4-c1)*1440-fixed["T14"]*60)/args.duration_sigma_min)**2
        a,b,c=integrated(x,rm)
        res=z-W@(a+b+c)
        val=-.5*np.sum(res**2/variance+np.log(2*np.pi*variance))
        for name,spec in prior.items():
            if "normal" in spec:
                mu,sigma=spec["normal"];val-=.5*((d[name]-mu)/sigma)**2
        val+=duration_lp
        if rm: val+=lambda_logprior(d["lambda_deg"])
        return float(val) if np.isfinite(val) else -np.inf
    trials=[]
    angles=np.linspace(-165,165,12) if args.lambda_prior_deg is None else np.array([args.lambda_prior_deg,*([-args.lambda_prior_deg] if args.lambda_unsigned else [])])
    for angle in angles:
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
            if args.lambda_prior_deg is None:
                x[0]=rng.uniform(-180,180)
            else:
                mu=args.lambda_prior_deg*(-1 if args.lambda_unsigned and i%2 else 1)
                x[0]=angle_delta(rng.normal(mu,args.lambda_sigma_deg),0.)
            x[1]=rng.uniform(.01,min(bounds[1][1],max(1.,best[1]*3+scale)))
            for k in range(2,len(names)):
                lo,hi=bounds[k];spec=prior[names[k]]
                x[k]=np.clip(rng.normal(centers[k],spec["normal"][1]),lo+1e-10,hi-1e-10) if "normal" in spec else rng.uniform(lo,hi)
            if np.isfinite(likelihood(x)):break
        else:raise ValueError("Could not initialize walkers")
        initial[i]=x
    args.output.mkdir(parents=True,exist_ok=False)
    np.savez_compressed(args.output/"binning.npz",operator=B,native_indices=indices,native_bjd=native_t+tc,formal_covariance_ms2=cov,jitter_covariance_factor=B@B.T)
    (args.output/"priors.json").write_text(json.dumps(dict(fixed_config=fixed,free=prior,mid_transit_bjd=tc,duration_prior_sigma_min=args.duration_sigma_min,duration_definition="Projected separation contacts relative to inferior conjunction; omega follows existing RM model convention",
        atmosphere=args.atmosphere,kp_kms=args.kp_kms,atmospheric_model="Borsa-inspired Gaussian absorption response; not pixel-level IR calibration",u1=args.u1,u2=args.u2,beta_kms=args.beta,sigma_model="vsini/1.31",covariance=covariance_source,
        offset="arbitrary constant removed by orthonormal contrasts",config=str(args.config),
        input_rv=str(args.rv),indices=indices,bin_size=args.bin_size,bin_gap_factor=args.bin_gap_factor,bin_members=[[indices[j] for j in g] for g in groups],jitter_definition="Independent native-exposure jitter propagated through bin operator",seed=args.seed,steps=args.steps,burn=args.burn,
        caveat="Formal covariance excludes shared template/calibration noise; no time-correlated noise model"),indent=2))
    sampler=emcee.EnsembleSampler(nwalkers,len(names),likelihood)
    sampler.run_mcmc(initial,args.steps,progress=True)
    chain=sampler.get_chain();flat=sampler.get_chain(discard=args.burn,flat=True)
    def column(name):
        return flat[:,names.index(name)] if name in names else np.full(len(flat),fixed[name])
    omega=(fixed["omega"]+(column("domega_deg") if "domega_deg" in names else 0.))%360
    omega=np.broadcast_to(omega,(len(flat),))
    c1,c4=contact_offsets(fixed["P"],column("aRstar"),column("RpRstar"),column("inclination"),column("ecc"),omega)
    duration=(c4-c1)*24
    mid=tc+column("dt_min")/1440
    np.savez_compressed(args.output/"posterior.npz",chain=chain,log_probability=sampler.get_log_prob(),names=names,
        derived_duration_hours=duration,derived_mid_transit_bjd=mid,derived_omega_deg=omega,
        derived_t1_bjd=mid+c1,derived_t4_bjd=mid+c4)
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
    d=unpack(best)
    c1map,c4map=contact_offsets(d["P"],d["aRstar"],d["RpRstar"],d["inclination"],d["ecc"],d["omega"])
    report["derived_map"]=dict(duration_hours=float(c4map-c1map)*24,mid_transit_bjd=tc+d["dt_min"]/1440,omega_deg=d["omega"],
        t1_bjd=tc+d["dt_min"]/1440+float(c1map),t4_bjd=tc+d["dt_min"]/1440+float(c4map))
    report["derived_percentiles"]={name:dict(zip(("p16","p50","p84"),map(float,np.percentile(v,[16,50,84]))))
        for name,v in (("duration_hours",duration),("mid_transit_bjd",mid),("omega_offset_deg",(omega-fixed["omega"]+180)%360-180),("t1_bjd",mid+c1),("t4_bjd",mid+c4))}
    (args.output/"summary.json").write_text(json.dumps(report,indent=2))
    a,b,c=integrated(best); offset=float(np.mean(y-a-b-c))
    residual=y-a-b-c-offset
    write_csv(args.output/"fit.csv",[dict(native_index=i,bjd=float(tt+tc),rv_ms=float(v),error_ms=float(e),
        orbit_ms=float(oo),rm_ms=float(rr),atmosphere_ms=float(aa),offset_ms=offset,model_ms=float(oo+rr+aa+offset),residual_ms=float(res))
        for i,tt,v,e,oo,rr,aa,res in zip([indices[g[0]] for g in groups],t,y,err,a,b,c,residual)])
    write_csv(args.output/"bins.csv",[dict(bin_index=k,n_exposures=len(g),native_indices=";".join(str(indices[j]) for j in g),bjd=float(t[k]+tc),rv_ms=float(y[k]),error_ms=float(err[k]),jitter_scale=float(np.sqrt(np.sum(B[k]**2)))) for k,g in enumerate(groups)])
    dense=np.linspace(t.min(),t.max(),1000);oa,ob,oc=model(best,dense)
    fig,ax=plt.subplots(3,1,sharex=True,figsize=(10,9))
    if args.bin_size>1:ax[0].errorbar(native_t*24,native_y,yerr=native_err,fmt=".",color=".75",alpha=.4,label="Native RVs")
    ax[0].errorbar(t*24,y,yerr=err,fmt=".k",label="Binned RV" if args.bin_size>1 else "Observed RV")
    ax[0].plot(dense*24,oa+ob+oc+offset,label="MAP total")
    if args.bin_size>1:
        ax[0].plot(t*24,a+b+c+offset,"o",mfc="none",label="Binned model")
        ax[1].plot(t*24,b+c,"o",mfc="none",label="Binned model")
    ax[0].plot(dense*24,oa+offset,"--",label="Orbit + offset")
    ax[1].errorbar(t*24,y-a-offset,yerr=err,fmt=".k")
    ax[1].plot(dense*24,ob+oc,label="MAP total RM")
    if args.atmosphere:
        ax[1].plot(dense*24,ob,"--",label="Classical RM")
        ax[1].plot(dense*24,oc,":",label="Atmospheric response")
    ax[2].errorbar(t*24,residual,yerr=err,fmt=".k")
    for axis,label in zip(ax,("RV [m/s]","Orbit-subtracted RV [m/s]","Residual [m/s]")):
        shift=unpack(best)["dt_min"]/60
        axis.axvspan(shift+float(c1map)*24,shift+float(c4map)*24,alpha=.1);axis.axvline(shift+float(c1map)*24,ls="--",color=".5")
        axis.axvline(shift+float(c4map)*24,ls="--",color=".5");axis.axvline(shift,ls=":",color=".5");axis.axhline(0,color=".7",lw=.6);axis.set_ylabel(label)
    ax[0].legend();ax[1].legend();ax[-1].set_xlabel("Hours from config mid-transit")
    fig.tight_layout();fig.savefig(args.output/"fit.png",dpi=160);plt.close(fig)
    fig,axes=plt.subplots(len(names),1,sharex=True,figsize=(10,2*len(names)),squeeze=False)
    for i,name in enumerate(names):
        axes[i,0].plot(chain[:,:,i],alpha=.2,lw=.5);axes[i,0].set_ylabel(name)
    axes[-1,0].set_xlabel("MCMC step");fig.tight_layout();fig.savefig(args.output/"trace.png",dpi=150);plt.close(fig)
    import corner
    fig=corner.corner(flat,labels=names)
    axes=np.asarray(fig.axes).reshape(len(names),len(names))
    for j,name in enumerate(names):
        values=flat[:,j]
        # Angular parameters need circular statistics across the wrap boundary.
        if name in ("lambda_deg","domega_deg"):
            resultant=np.mean(np.exp(1j*np.deg2rad(values)))
            origin=np.rad2deg(np.angle(resultant))
            delta=(values-origin+180)%360-180
            median=(origin+np.median(delta)+180)%360-180
            std=np.rad2deg(np.sqrt(-2*np.log(np.clip(abs(resultant),np.finfo(float).tiny,1.))))
        else:
            median=np.median(values)
            std=np.std(values,ddof=1)
        axes[j,j].set_title(f"{name}\n{median:.5g} ± {std:.3g}",fontsize=10)
    fig.savefig(args.output/"corner.png",dpi=150,bbox_inches="tight");plt.close(fig)
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
