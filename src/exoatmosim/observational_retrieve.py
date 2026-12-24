"""Observation-only, absolute-abundance transmission retrieval.

Consumes certified score products, never a simulation directory or truth file.
Independent, explicit physical configuration in JSON. Fixed-orbit products only.
"""
import argparse
import hashlib
import json
from itertools import product
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline
from .native_retrieval_sample import Measurement
from .backend_paths import configure_backend_path, configure_poseidon_environment, discover_site_config
from .config import Config

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def composition(logx, helium_fraction):
    trace=10.**np.asarray(logx,float)
    remainder=1.-trace.sum()
    if not np.isfinite(trace).all() or remainder<=0 or not 0<helium_fraction<1:
        raise ValueError("Invalid normalized composition")
    return np.r_[remainder*(1-helium_fraction),remainder*helium_fraction,trace]

class AbsoluteForward:
    def __init__(self,cfg,w,bounds):
        from POSEIDON.constants import R_Sun,R_J,M_J
        from POSEIDON.core import create_star,create_planet,define_model,read_opacities,make_atmosphere,compute_spectrum
        self.star=create_star(cfg["stellar_radius_solar"]*R_Sun,cfg["stellar_teff_K"],cfg["stellar_logg_cgs"],cfg["stellar_metallicity"])
        self.radius=cfg["planet_radius_jupiter"]*R_J
        self.planet=create_planet(cfg["planet"],self.radius,mass=cfg["planet_mass_jupiter"]*M_J,T_eq=cfg["equilibrium_temperature_K"])
        self.species=list(cfg["species"])
        self.helium=cfg["helium_fraction_of_bulk"]
        names=["H2","He"]+self.species
        self.model=define_model("absolute_free_chemistry",names[:2],names[2:],PT_profile="file_read",X_profile="file_read",cloud_model="cloud-free",radius_unit="R_J")
        order=list(self.model["chemical_species"])
        if len(order)!=len(names) or set(order)!=set(names): raise ValueError("Backend species mismatch")
        self.order=[names.index(k) for k in order]
        self.p=np.geomspace(cfg["pressure_max_bar"],cfg["pressure_min_bar"],cfg["pressure_layers"])
        self.pref=cfg["reference_pressure_bar"]
        if not self.p[-1]<=self.pref<=self.p[0]: raise ValueError("Reference pressure outside grid")
        self.wl=w/1000.
        dt=cfg["opacity_temperature_step_K"]
        t=np.arange(max(dt,dt*np.floor((bounds[0,0]-100)/dt)),dt*np.ceil((bounds[0,1]+200)/dt)+dt/2,dt)
        lo,hi=np.log10(self.p[-1]),np.log10(self.p[0])
        pp=np.linspace(lo,hi,int(np.ceil((hi-lo)/cfg["opacity_log_pressure_step"]))+1)
        self.make=make_atmosphere; self.compute=compute_spectrum
        print("Loading opacities",len(w),t[[0,-1]],flush=True)
        self.op=read_opacities(self.model,self.wl,"opacity_sampling",t,pp)
    def __call__(self,theta):
        x=composition(theta[1:],self.helium)[self.order]
        atm=self.make(self.planet,self.model,self.p,self.pref,self.radius,T_input=np.full(len(self.p),theta[0]),X_input=np.repeat(x[:,None],len(self.p),axis=1))
        y=1-np.asarray(self.compute(self.planet,self.star,self.model,atm,self.op,self.wl,spectrum_type="transmission",save_spectrum=False)).squeeze()
        if y.shape!=self.wl.shape or not np.isfinite(y).all(): raise RuntimeError("Invalid physical spectrum")
        return y

def main(argv=None):
    import sys
    argv=list(sys.argv[1:] if argv is None else argv)
    if "--differential" in argv:
        from .observational_retrieve_differential import main as differential_main
        argv.remove("--differential")
        return differential_main(argv)
    p=argparse.ArgumentParser(prog="exoatmosim retrieve",description=__doc__)
    p.add_argument("--differential",action="store_true",help="Use differential SIM08/09 or REAL08/09 response-aware products (see --differential --help)")
    p.add_argument("--planet",required=True)
    p.add_argument("--data-dir","--data-root",type=Path,default=Path("data"))
    p.add_argument("--extraction",type=Path)
    p.add_argument("--config",type=Path,required=True)
    p.add_argument("--site-config",type=Path)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--live",type=int,default=400)
    p.add_argument("--draws",type=int,default=64)
    p.add_argument("--validate-only",action="store_true")
    a=p.parse_args(argv)
    root=a.data_dir/a.planet.replace(" ","_")
    extraction=a.extraction
    if extraction is None:
        candidates=[q for q in (root/"extractions").glob("*") if (q/"segments.json").is_file()]
        if len(candidates)!=1: p.error("Specify --extraction; expected exactly one candidate")
        extraction=candidates[0]
    elif not extraction.is_absolute(): extraction=root/"extractions"/extraction
    manifest=extraction/"extraction_manifest.json"
    if manifest.exists() and json.loads(manifest.read_text())["config"].get("fit_throughput",False):
        raise ValueError("Throughput-profiled retrieval needs separate differential score validation")
    cfg=json.loads(a.config.read_text())
    required={"planet","stellar_radius_solar","stellar_teff_K","stellar_logg_cgs","stellar_metallicity","planet_radius_jupiter","planet_mass_jupiter","equilibrium_temperature_K","species","helium_fraction_of_bulk","pressure_min_bar","pressure_max_bar","pressure_layers","reference_pressure_bar","opacity_temperature_step_K","opacity_log_pressure_step","model_resolving_power","temperature_prior_K","log_vmr_priors","offset_sigma_ppm"}
    if set(cfg)!=required or cfg["planet"]!=a.planet: raise ValueError("Configuration keys or planet mismatch: "+str(required.symmetric_difference(cfg)))
    species=cfg["species"]
    if not species or len(set(species))!=len(species) or set(species)&{"H2","He"} or set(cfg["log_vmr_priors"])!=set(species): raise ValueError("Invalid species configuration")
    bounds=np.array([cfg["temperature_prior_K"]]+[cfg["log_vmr_priors"][k] for k in species],float)
    if bounds.shape!=(len(species)+1,2) or not np.isfinite(bounds).all() or np.any(bounds[:,0]>=bounds[:,1]) or bounds[0,0]<=0: raise ValueError("Invalid priors")
    composition(bounds[1:,1],cfg["helium_fraction_of_bulk"])
    for key in ("stellar_radius_solar","stellar_teff_K","planet_radius_jupiter","planet_mass_jupiter","equilibrium_temperature_K","pressure_min_bar","pressure_max_bar","reference_pressure_bar","opacity_temperature_step_K","opacity_log_pressure_step","model_resolving_power","offset_sigma_ppm"):
        if not np.isfinite(cfg[key]) or cfg[key]<=0: raise ValueError("Invalid "+key)
    if cfg["pressure_min_bar"]>=cfg["pressure_max_bar"] or cfg["pressure_layers"]<2 or a.live<20 or a.draws<2: raise ValueError("Invalid settings")
    rows=json.loads((extraction/"segments.json").read_text())
    rows=sorted(rows,key=lambda r:r["segment"])
    if not rows or len(set(r["segment"] for r in rows))!=len(rows) or any(r["status"]!="certified" for r in rows): raise ValueError("Require certified unique segments")
    if len(rows)!=21 or [r["segment"] for r in rows]!=list(range(21)): raise ValueError("Pilot requires complete CRIRES K campaign")
    paths=[]; ranges=[]
    for r in rows:
        path=extraction/f"segment_{r['segment']:02d}"/"measurement.npz"
        if sha(path)!=r["measurement_sha256"]: raise ValueError("Measurement hash mismatch")
        with np.load(path,allow_pickle=False) as f: lo,hi=np.exp(f["planet_knots"][[3,-4]])
        ranges.append((lo-1,hi+1)); paths.append(path)
    # Independent constant-log grid. Union only, including interpolation margins.
    step=1/cfg["model_resolving_power"]
    start=np.log(min(lo for lo,hi in ranges))
    ids=[np.arange(int(np.floor((np.log(lo)-start)/step)),int(np.ceil((np.log(hi)-start)/step))+1) for lo,hi in ranges]
    union=np.unique(np.concatenate(ids)); w=np.exp(start+step*union)
    indices=[np.searchsorted(union,i) for i in ids]
    Ms=[Measurement(path,w[ix],cfg["offset_sigma_ppm"]) for path,ix in zip(paths,indices)]
    site=discover_site_config(a.site_config)
    if site:
        raw=Config.from_file(site)
        safe=Config.from_mapping({k:raw[k] for k in ("poseidon_path","poseidon_input_data","pysyn_cdbs") if k in raw})
        configure_poseidon_environment(safe)
        configure_backend_path(safe,key="poseidon_path",package="POSEIDON",config_dir=site.parent)
    out=a.output if a.output.is_absolute() else root/"retrievals"/a.output
    out.mkdir(parents=True,exist_ok=False)
    parameters=["temperature_K"]+["log10_VMR_"+k for k in species]
    settings=dict(config=cfg,parameters=parameters,bounds=bounds.tolist(),segments=rows,extraction=str(extraction),ranks=[M.rank for M in Ms],grid_samples=len(w),live=a.live,offset_mode="independent",offset_sigma_ppm=cfg["offset_sigma_ppm"],limitations="Fixed-orbit certified input required; local score likelihood, independent segment offsets, no cross-segment covariance. Isothermal constant VMR cloud-free normalized H2/He model. No truth inputs.")
    (out/"sampling_settings.json").write_text(json.dumps(settings,indent=2))
    F=AbsoluteForward(cfg,w,bounds)
    def project(y): return [M.project(y[ix]) for M,ix in zip(Ms,indices)]
    def loglike(theta): return sum(M.loglike(c) for M,c in zip(Ms,project(F(theta))))
    for theta in product(*bounds):
        if not np.isfinite(loglike(theta)): raise RuntimeError("Invalid prior corner")
    print("Physical prior-corner preflight passed",flush=True)
    if a.validate_only: return
    import pymultinest
    n=len(parameters); base=str(out/"chains-"); errors=[]
    def prior(cube,ndim,nparams):
        for j in range(n): cube[j]=bounds[j,0]+cube[j]*(bounds[j,1]-bounds[j,0])
    def likelihood(cube,ndim,nparams):
        try:
            val=loglike([cube[j] for j in range(n)])
            if not np.isfinite(val): raise ValueError("Nonfinite likelihood")
            return val
        except Exception as exc:
            if not errors: errors.append(repr(exc)); print("FATAL",errors[0],flush=True)
            return -1e100
    pymultinest.run(likelihood,prior,n,outputfiles_basename=base,n_live_points=a.live,resume=False,verbose=True,evidence_tolerance=.5,sampling_efficiency=.3,seed=42,use_MPI=False)
    if errors: raise RuntimeError(str(errors))
    analyzer=pymultinest.Analyzer(n_params=n,outputfiles_basename=base)
    post=analyzer.get_equal_weighted_posterior()
    if post.ndim!=2 or post.shape[1]!=n+1 or not np.isfinite(post).all(): raise RuntimeError("Invalid posterior")
    np.save(out/"posterior_equal_weight.npy",post)
    (out/"posterior_summary.json").write_text(json.dumps(analyzer.get_stats(),indent=2,default=lambda x:np.asarray(x).tolist()))
    samples=post[:,:n]; quant=np.quantile(samples,[.025,.16,.5,.84,.975],axis=0)
    (out/"posterior_diagnostics.json").write_text(json.dumps(dict(parameters=parameters,quantiles=quant.tolist(),correlation=np.corrcoef(samples.T).tolist()),indent=2))
    rng=np.random.default_rng(42); draw=samples[rng.choice(len(samples),min(a.draws,len(samples)),replace=False)]
    best=samples[np.argmax(post[:,-1])]; Y=np.stack([F(t) for t in draw]); ybest=F(best)
    np.savez_compressed(out/"posterior_predictive_intrinsic.npz",wavelength_nm=w,draw_parameters=draw,depth_ppm=(1-Y)*1e6,best_parameters=best,best_depth_ppm=(1-ybest)*1e6)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(n,n,figsize=(3*n,3*n),squeeze=False,layout="constrained")
    for j in range(n):
        for k in range(n):
            z=ax[j,k]
            if k>j: z.axis("off"); continue
            if j==k: z.hist(samples[:,j],bins=35,histtype="step")
            else: z.scatter(samples[:,k],samples[:,j],s=2,alpha=.15)
            z.set_xlabel(parameters[k])
            if j!=k: z.set_ylabel(parameters[j])
    fig.savefig(out/"posterior_corner.png",dpi=150); plt.close(fig)
    fig,aa=plt.subplots(7,3,figsize=(19,22),layout="constrained")
    fig2,bb=plt.subplots(7,3,figsize=(19,22),layout="constrained")
    quality=[]
    for j,(path,M,ix) in enumerate(zip(paths,Ms,indices)):
        with np.load(path.parent/"planet_blind.npz") as f,np.load(path.parent/"spectral_quality.npz") as q:
            wave=f["planet_wavelength_nm"]; empirical=f["planet_depth_ppm"]; se=f["detector_sigma_ppm"]; A=f["response"]; mask=q["spectral_mask"]
        B=BSpline.design_matrix(np.clip(np.log(wave),M.k[3],M.k[-4]),M.k,3)
        curves=[]
        for y in Y:
            c=M.project(y[ix]); b=M.v@(M.z-M.A@c)/M.prec+rng.normal()/np.sqrt(M.prec)
            curves.append(B@(A@(c+b))*1000)
        pred=np.quantile(curves,[.16,.5,.84],axis=0); intrinsic=np.quantile((1-Y[:,ix])*1e6,[.16,.5,.84],axis=0)
        c=M.project(ybest[ix]); b=M.v@(M.z-M.A@c)/M.prec
        white=M.z-M.A@c-M.v*b
        quality.append(dict(segment=rows[j]["segment"],rank=M.rank,conditional_whitened_residual_sum_squares=float(white@white),offset_ppm=float(b*1000)))
        np.savez_compressed(out/f"segment_{j:02d}_predictive.npz",wavelength_nm=wave,empirical_ppm=empirical,detector_sigma_ppm=se,mask=mask,predictive_quantiles_ppm=pred,intrinsic_wavelength_nm=w[ix],intrinsic_quantiles_ppm=intrinsic,whitened_score_residual=white)
        baseline=np.median(empirical[mask]) if mask.any() else 0
        z=aa.flat[j]; z.plot(wave,np.where(mask,empirical-baseline,np.nan),color=".3",lw=.6)
        z.fill_between(wave,np.where(mask,empirical-se-baseline,np.nan),np.where(mask,empirical+se-baseline,np.nan),color=".5",alpha=.15)
        z.plot(wave,np.where(mask,pred[1]-baseline,np.nan),color="blue"); z.fill_between(wave,np.where(mask,pred[0]-baseline,np.nan),np.where(mask,pred[2]-baseline,np.nan),alpha=.2)
        z.set(title=f"Segment {j}",xlabel="Vacuum nm",ylabel="Relative ppm")
        z=bb.flat[j]; z.plot(w[ix],intrinsic[1],color="blue"); z.fill_between(w[ix],intrinsic[0],intrinsic[2],alpha=.2)
        z.set(title=f"Segment {j}",xlabel="Vacuum nm",ylabel="Model depth ppm")
    fig.savefig(out/"response_predictive_atlas.png",dpi=150); plt.close(fig)
    fig2.savefig(out/"intrinsic_predictive_atlas.png",dpi=150); plt.close(fig2)
    (out/"segment_diagnostics.json").write_text(json.dumps(quality,indent=2))
    print("Completed absolute abundance retrieval",flush=True)

if __name__=="__main__": main()
