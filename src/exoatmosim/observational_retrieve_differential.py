"""Exploratory response-aware retrieval of differential SIM08/09 and REAL08/09 spectra.

No truth file is read. The physical model supplies its own broadband depth.
Use only one reporting resolution per likelihood. Covariance is detector-noise
covariance, not the penalized posterior covariance.
"""
import argparse,json,time
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline,CubicSpline
from scipy.linalg import eigh,svd
from .observational_extract import sha
from .observational_overnight import read,atomic
from .observing.native_pixel_forward import interpolator
from .observational_retrieve import AbsoluteForward,composition
from .backend_paths import configure_backend_path,configure_poseidon_environment,discover_site_config
from .config import Config

class DifferentialMeasurement:
    def __init__(self,folder,record,w,resolution,offset_sigma_ppm,cutoff=1e-8,allow_conditional=False):
        meta=read(folder/"summary.json")
        path=folder/"measurement.npz"
        digest=sha(path)
        if digest!=record["sha256"] or digest!=meta["fit_sha256"]: raise ValueError("Measurement hash mismatch")
        if meta["status"]!="stationarity_verified" or record["optimizer"]!=meta["status"]:
            raise ValueError("Require stationarity-verified measurement")
        conditional=meta.get("active_set")
        if conditional is not None:
            if not allow_conditional: raise ValueError("Conditional active-set products require --allow-conditional-active-set")
            screen=folder/"active_set_screen.json"
            if conditional.get("method")!="fixed_active_nuisance_v1" or conditional.get("planet_bounds")!=0:
                raise ValueError("Unsupported active-set response")
            if sha(screen)!=conditional.get("screen_sha256") or not read(screen).get("passed") or not conditional.get("screen_passed") or not record.get("active_set_screen_passed"):
                raise ValueError("Active-set screen not passed or changed")
            if sum(conditional[k] for k in ("stellar_bounds","dry_bounds","wet_bounds"))!=meta["shared_bounds"]:
                raise ValueError("Active-set bounds count mismatch")
        elif meta["shared_bounds"]: raise ValueError("Active shared bounds not handled by this likelihood")
        self.conditional=conditional is not None
        with np.load(path,allow_pickle=False) as f:
            self.k=f["planet_knots"]; mix=f["planet_mixing"]; d=f["planet_coefficients_ppm"]
            R=f["response"]; cov=f["detector_noise_covariance"]*1e6
        rp=folder/f"report_R{resolution}.npz"
        with np.load(rp,allow_pickle=False) as f:
            self.wave=f["wavelength_nm"]; T=f["reporting_matrix"]; self.y=f["depth_ppm"]
            np.testing.assert_array_equal(f["planet_knots"],self.k)
            np.testing.assert_array_equal(f["planet_mixing"],mix)
            np.testing.assert_allclose(self.y,T@d,rtol=1e-9,atol=1e-7)
            np.testing.assert_allclose(f["response_to_latent"],T@R,rtol=1e-9,atol=1e-10)
            C=T@cov@T.T; C=(C+C.T)/2
            np.testing.assert_allclose(f["covariance_ppm2"],C,rtol=1e-8,atol=1e-6)
        e,U=eigh(C)
        if e[-1]<=0 or e[0]<-1e-8*e[-1]: raise ValueError("Invalid report covariance")
        keep=e>e[-1]*cutoff
        self.W=U[:,keep].T/np.sqrt(e[keep])[:,None]; self.rank=int(keep.sum())
        self.sigma=np.sqrt(np.maximum(np.diag(C),0))
        self.z=self.W@self.y; self.A=T@R; self.Aw=self.W@self.A
        self.grey=self.Aw@np.ones(len(d)); self.sig=float(offset_sigma_ppm)
        self.prec=float(self.grey@self.grey+1/self.sig**2)
        self.lognorm=float(np.sum(np.log(e[keep]))+self.rank*np.log(2*np.pi)+np.log(self.prec*self.sig**2))
        self.x=np.linspace(self.k[3],self.k[-4],max(24000,40*len(d)))
        self.w=w
        if np.log(w[0])>self.x[0] or np.log(w[-1])<self.x[-1]: raise ValueError("Incomplete physical wavelength coverage")
        # Exact cubic interpolation on the fixed physical grid is linear.
        # Compress the dense-grid least-squares projection onto physical
        # samples once, using batched cubic interpolation.
        B=np.asarray(BSpline.design_matrix(self.x,self.k,3)@mix)
        u,s,v=svd(B,full_matrices=False,check_finite=False)
        good=s>s[0]*1e-10
        left=v[good].T/s[good]
        P=u[:,good].T.copy(order="C")
        # Center the dense-grid truth before applying the pseudoinverse.
        P-=P.mean(axis=1,keepdims=True)
        # Interpolation is evaluated in small batches of physical basis
        # vectors, preserving SciPy's exact cubic boundary convention.
        # This avoids retaining a ~rank x 24000 matrix per segment.
        mean=np.empty(len(w)); compressed=np.empty((len(s[good]),len(w)))
        for j in range(0,len(w),32):
            end=min(j+32,len(w)); eye=np.zeros((len(w),end-j))
            eye[np.arange(j,end),np.arange(end-j)]=1.
            values=CubicSpline(np.log(w),eye,axis=0,extrapolate=False)(self.x)
            compressed[:,j:end]=P@values
            mean[j:end]=values.mean(axis=0)
        self.projection=left@compressed+mean[None,:]
        self.projection_rank=int(good.sum())
        self.fast_response=self.Aw@self.projection
        # Check the compressed projection against direct cubic evaluation
        # on a deterministic, nonconstant test spectrum.
        test=np.sin(np.arange(len(w))*.37)+.2*np.cos(np.arange(len(w))*.91)
        direct=CubicSpline(np.log(w),test)(self.x)
        expected=left@(P@direct)+direct.mean()
        np.testing.assert_allclose(self.projection@test,expected,rtol=1e-6,atol=1e-6)
        self.segment=int(meta["segment"]); self.hash=digest
        self.report_hash=sha(rp)
    def project(self,flux):
        return self.projection@((1-np.asarray(flux))*1e6)
    def evaluate_flux(self,flux):
        return self.evaluate_residual(self.z-self.fast_response@((1-np.asarray(flux))*1e6))
    def evaluate(self,c):
        r=self.z-self.Aw@c
        return self.evaluate_residual(r)
    def evaluate_residual(self,r):
        # A finite physically motivated Gaussian grey uncertainty is safe;
        # do NOT freely profile a nearly null grey mode.
        b=float(self.grey@r/self.prec)
        white=r-self.grey*b
        return float(-.5*(white@white+(b/self.sig)**2+self.lognorm)),b,white

def load_config(path,planet):
    cfg=read(path)
    required={"planet","stellar_radius_solar","stellar_teff_K","stellar_logg_cgs","stellar_metallicity","planet_radius_jupiter","planet_mass_jupiter","equilibrium_temperature_K","species","helium_fraction_of_bulk","pressure_min_bar","pressure_max_bar","pressure_layers","reference_pressure_bar","opacity_temperature_step_K","opacity_log_pressure_step","model_resolving_power","temperature_prior_K","log_vmr_priors","offset_sigma_ppm"}
    if set(cfg)!=required or cfg["planet"]!=planet: raise ValueError("Configuration keys or planet mismatch: "+str(required.symmetric_difference(cfg)))
    species=cfg["species"]
    if not species or len(set(species))!=len(species) or set(species)&{"H2","He"} or set(cfg["log_vmr_priors"])!=set(species): raise ValueError("Invalid species configuration")
    bounds=np.array([cfg["temperature_prior_K"]]+[cfg["log_vmr_priors"][k] for k in species],float)
    if bounds.shape!=(len(species)+1,2) or not np.isfinite(bounds).all() or np.any(bounds[:,0]>=bounds[:,1]) or bounds[0,0]<=0: raise ValueError("Invalid priors")
    composition(bounds[1:,1],cfg["helium_fraction_of_bulk"])
    for key in ("stellar_radius_solar","stellar_teff_K","planet_radius_jupiter","planet_mass_jupiter","equilibrium_temperature_K","pressure_min_bar","pressure_max_bar","reference_pressure_bar","opacity_temperature_step_K","opacity_log_pressure_step","model_resolving_power","offset_sigma_ppm"):
        if not np.isfinite(cfg[key]) or cfg[key]<=0: raise ValueError("Invalid "+key)
    if cfg["pressure_min_bar"]>=cfg["pressure_max_bar"] or cfg["pressure_layers"]<2: raise ValueError("Invalid pressure grid")
    return cfg,bounds

def main(argv=None):
    p=argparse.ArgumentParser(prog="exoatmosim retrieve --differential",description=__doc__)
    p.add_argument("--planet",required=True)
    p.add_argument("--data-dir","--data-root",type=Path,default=Path("data"))
    p.add_argument("--extraction",type=Path,required=True)
    p.add_argument("--config",type=Path,required=True)
    p.add_argument("--site-config",type=Path)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--segments",type=int,nargs="+",default=list(range(21)))
    p.add_argument("--exclude-segments",type=int,nargs="+",default=[])
    p.add_argument("--report-resolution",type=int,choices=[100000,50000],default=100000)
    p.add_argument("--covariance-cutoff",type=float,default=1e-8)
    p.add_argument("--live",type=int,default=400)
    p.add_argument("--draws",type=int,default=32)
    p.add_argument("--validate-only",action="store_true")
    p.add_argument("--allow-conditional-active-set",action="store_true",help="Explicitly accept exploratory fixed-active-nuisance response products that passed the local quadratic screen")
    p.add_argument("--preflight-only",action="store_true",help="Validate measurement products and likelihood matrices without loading POSEIDON")
    a=p.parse_args(argv)
    if len(set(a.segments))!=len(a.segments) or any(k not in range(21) for k in a.segments+a.exclude_segments): p.error("Invalid segments")
    if a.live<20 or a.draws<2 or not 0<a.covariance_cutoff<1: p.error("Invalid numerical settings")
    chosen=sorted(set(a.segments)-set(a.exclude_segments))
    if not chosen: p.error("No selected segments")
    root=a.data_dir/a.planet.replace(" ","_")
    extraction=(a.extraction if a.extraction.is_absolute() else root/"extractions"/a.extraction).resolve()
    out=(a.output if a.output.is_absolute() else root/"retrievals"/a.output).resolve()
    if out==extraction or extraction in out.parents or out in extraction.parents: p.error("Use separate output")
    cfg,bounds=load_config(a.config,a.planet)
    plan=read(extraction/"settings.json"); status=read(extraction/"campaign_status.json")
    if plan["case"] not in ("S05_lsf","S06_planet_coarse"): raise ValueError("Require compatible differential extraction")
    ranges=[]
    for k in chosen:
        rec=status.get(str(k),{})
        if rec.get("status")!="exported" or rec.get("optimizer")!="stationarity_verified": raise ValueError(f"Segment {k} not converged/exported; explicitly exclude")
        path=extraction/f"segment_{k:02d}"/"measurement.npz"
        if sha(path)!=rec["sha256"]: raise ValueError("Changed measurement")
        with np.load(path,allow_pickle=False) as f: lo,hi=np.exp(f["planet_knots"][[3,-4]])
        ranges.append((lo-1,hi+1))
    step=1/cfg["model_resolving_power"]; start=np.log(min(lo for lo,hi in ranges))
    ids=[np.arange(int(np.floor((np.log(lo)-start)/step)),int(np.ceil((np.log(hi)-start)/step))+1) for lo,hi in ranges]
    union=np.unique(np.concatenate(ids)); w=np.exp(start+step*union)
    indices=[np.searchsorted(union,i) for i in ids]
    Ms=[]
    for k,ix in zip(chosen,indices):
        M=DifferentialMeasurement(extraction/f"segment_{k:02d}",status[str(k)],w[ix],a.report_resolution,cfg["offset_sigma_ppm"],a.covariance_cutoff,a.allow_conditional_active_set)
        Ms.append(M); print("Loaded segment",k,"rank",M.rank,"projection rank",M.projection_rank,flush=True)
    parameters=["temperature_K"]+["log10_VMR_"+k for k in cfg["species"]]
    settings=dict(config=cfg,parameters=parameters,bounds=bounds.tolist(),extraction=str(extraction),extraction_settings_sha256=sha(extraction/"settings.json"),
        segments=[dict(segment=M.segment,measurement_sha256=M.hash,report_sha256=M.report_hash,rank=M.rank,projection_rank=M.projection_rank,grey_whitened_norm_per_ppm=float(np.linalg.norm(M.grey))) for M in Ms],
        report_resolution=a.report_resolution,covariance_cutoff=a.covariance_cutoff,grid_samples=len(w),live=a.live,
        conditional_active_set_segments=[M.segment for M in Ms if M.conditional],
        limitations="Exploratory local linear response; conditional active-set products assume locally fixed nuisance constraints and have passed only a quadratic perturbation screen. No empirical response/null certification. Independent segments, detector-noise covariance only; finite Gaussian grey uncertainty, model supplies absolute depth. Fixed radius/pressure, isothermal constant VMR cloud-free model; no absolute depth constraint from high-resolution data. No truth inputs.")
    out.mkdir(parents=True,exist_ok=False)
    atomic(out/"sampling_settings.json",settings)
    if a.preflight_only: return
    site=discover_site_config(a.site_config)
    if site:
        raw=Config.from_file(site)
        safe=Config.from_mapping({k:raw[k] for k in ("poseidon_path","poseidon_input_data","pysyn_cdbs") if k in raw})
        configure_poseidon_environment(safe)
        configure_backend_path(safe,key="poseidon_path",package="POSEIDON",config_dir=site.parent)
    F=AbsoluteForward(cfg,w,bounds)
    def project(y): return [M.project(y[ix]) for M,ix in zip(Ms,indices)]
    def loglike(theta):
        flux=F(theta)
        return sum(M.evaluate_flux(flux[ix])[0] for M,ix in zip(Ms,indices))
    # Midpoint and one-at-a-time endpoints, rather than exponential corners.
    center=bounds.mean(axis=1); tests=[center.copy(),bounds[:,0].copy(),bounds[:,1].copy()]
    for j in range(len(center)):
        for v in bounds[j]:
            t=center.copy(); t[j]=v; tests.append(t)
    pre=[]
    for t in tests:
        tic=time.monotonic(); value=loglike(t)
        if not np.isfinite(value): raise RuntimeError("Nonfinite prior preflight")
        pre.append(dict(theta=t.tolist(),loglike=value,seconds=time.monotonic()-tic))
    atomic(out/"physical_preflight.json",pre)
    if a.validate_only: return
    import pymultinest
    n=len(parameters); base=str(out/"chains-"); errors=[]
    def prior(cube,ndim,nparams):
        for j in range(n): cube[j]=bounds[j,0]+cube[j]*(bounds[j,1]-bounds[j,0])
    def likelihood(cube,ndim,nparams):
        try:
            value=loglike([cube[j] for j in range(n)])
            if not np.isfinite(value): raise ValueError("Nonfinite likelihood")
            return value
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
    atomic(out/"posterior_diagnostics.json",dict(parameters=parameters,quantiles=quant.tolist(),correlation=np.corrcoef(samples.T).tolist()))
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
            else: z.scatter(samples[:,k],samples[:,j],s=2,alpha=.15,rasterized=True)
            z.set_xlabel(parameters[k])
            if j!=k: z.set_ylabel(parameters[j])
    fig.savefig(out/"posterior_corner.png",dpi=150); plt.close(fig)
    nr=int(np.ceil(len(Ms)/3))
    fig,aa=plt.subplots(nr,3,figsize=(19,3.3*nr),squeeze=False,layout="constrained")
    fig2,bb=plt.subplots(nr,3,figsize=(19,3.3*nr),squeeze=False,layout="constrained")
    quality=[]
    for j,(M,ix) in enumerate(zip(Ms,indices)):
        curves=[]
        for y in Y:
            c=M.project(y[ix]); _,b,_=M.evaluate(c)
            b+=rng.normal()/np.sqrt(M.prec)
            curves.append(M.A@(c+b))
        pred=np.quantile(curves,[.16,.5,.84],axis=0); intrinsic=np.quantile((1-Y[:,ix])*1e6,[.16,.5,.84],axis=0)
        c=M.project(ybest[ix]); _,b,white=M.evaluate(c)
        quality.append(dict(segment=M.segment,rank=M.rank,conditional_whitened_residual_sum_squares=float(white@white),offset_ppm=b))
        np.savez_compressed(out/f"segment_{M.segment:02d}_predictive.npz",wavelength_nm=M.wave,empirical_ppm=M.y,detector_sigma_ppm=M.sigma,predictive_quantiles_ppm=pred,intrinsic_wavelength_nm=w[ix],intrinsic_quantiles_ppm=intrinsic,whitened_residual=white)
        z=aa.flat[j]; z.plot(M.wave,M.y,color=".3",lw=.6)
        z.fill_between(M.wave,M.y-M.sigma,M.y+M.sigma,color=".5",alpha=.15)
        z.plot(M.wave,pred[1],color="blue"); z.fill_between(M.wave,pred[0],pred[2],alpha=.2)
        z.set(title=f"Segment {M.segment}",xlabel="Vacuum nm",ylabel="Differential ppm")
        z=bb.flat[j]; z.plot(w[ix],intrinsic[1],color="blue"); z.fill_between(w[ix],intrinsic[0],intrinsic[2],alpha=.2)
        z.set(title=f"Segment {M.segment}",xlabel="Vacuum nm",ylabel="Intrinsic depth ppm")
    for j in range(len(Ms),nr*3): aa.flat[j].axis("off"); bb.flat[j].axis("off")
    fig.savefig(out/"response_predictive_atlas.png",dpi=150); plt.close(fig)
    fig2.savefig(out/"intrinsic_predictive_atlas.png",dpi=150); plt.close(fig2)
    atomic(out/"segment_diagnostics.json",quality)
    print("Completed exploratory differential retrieval",flush=True)

if __name__=="__main__": main()
