"""Pilot cached POSEIDON / PyMultiNest retrieval; original numerical benchmark only."""
import argparse
import json
import hashlib
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline
from scipy.linalg import cho_factor, cho_solve
from .native_retrieval_physical import perturb
from .retrieval_information import ScoreLikelihood
from .observing.native_pixel_forward import interpolator


class Forward:
    def __init__(self, original, wl, bounds):
        from .config import Config
        from .atmosphere import Atmosphere
        from .profiles import AbundanceProfile
        from .objects import Star, Planet
        from .backend_paths import configure_backend_path, configure_poseidon_environment
        from .poseidon import validate_hminus_continuum
        cfg=Config.from_file(original/"config")
        atm=Atmosphere.from_config(cfg,config_dir=original)
        self.ab=AbundanceProfile.from_file(original/"diagnostics/fastchem_abundances.dat",
            bulk_species=cfg["bulk_species"]).on_atmosphere(atm)
        if np.ptp(atm.temperature_k)>1e-8: raise ValueError("Isothermal pilot only")
        self.T=float(atm.temperature_k[0]); self.p=atm.pressure_bar[::-1]
        configure_poseidon_environment(cfg)
        configure_backend_path(cfg,key="poseidon_path",package="POSEIDON")
        from POSEIDON.constants import R_Sun,R_J,M_J
        from POSEIDON.core import create_star,create_planet,define_model,read_opacities,make_atmosphere,compute_spectrum
        st=Star.from_config(cfg); pl=Planet.from_config(cfg)
        self.star=create_star(st.radius_solar*R_Sun,st.teff_k,st.logg_cgs,cfg.get_float("metallicity",0.))
        self.planet=create_planet("WASP189_RET06",pl.radius_jupiter*R_J,mass=pl.mass_jupiter*M_J,T_eq=pl.equilibrium_temperature_k)
        self.radius=pl.radius_jupiter*R_J; self.pref=cfg.get_float("P_ref_bar",1.)
        bulk=self.ab.bulk_species
        self.model=define_model("WASP189_RET06",list(bulk),[k for k in self.ab.mixing_ratios if k not in bulk],
            PT_profile="file_read",X_profile="file_read",cloud_model="cloud-free",radius_unit="R_J")
        validate_hminus_continuum(self.model,self.ab.mixing_ratios)
        self.order=list(self.model["chemical_species"])
        if len(self.order)!=len(self.ab.mixing_ratios) or set(self.order)!=set(self.ab.mixing_ratios):
            raise ValueError("Backend species mismatch")
        self.wl=np.asarray(wl,float); self.bounds=np.asarray(bounds,float)
        # Match the phase of the original 20 K interpolation lattice.
        t0=self.T-100
        low=t0+20*np.floor((bounds[0,0]-100-t0)/20)
        high=t0+20*np.ceil((bounds[0,1]+200-t0)/20)
        self.fine_t=np.arange(low,high+1,20.)
        l,h=np.floor(np.log10(self.p.min())),np.ceil(np.log10(self.p.max()))
        self.fine_p=np.linspace(l,h,int(np.ceil((h-l)/.2))+1)
        self.make=make_atmosphere; self.compute=compute_spectrum
        print("Loading cached opacities",self.fine_t[[0,-1]],len(wl),flush=True)
        self.op=read_opacities(self.model,self.wl,"opacity_sampling",self.fine_t,self.fine_p)
        # Rectangular prior must be valid at its maximum trace abundances.
        perturb(self.ab.mixing_ratios,bulk,bounds[1,1],bounds[2,1])

    def __call__(self,theta):
        T,co,water=theta
        x=perturb(self.ab.mixing_ratios,self.ab.bulk_species,co,water)
        X=np.stack([x[k][::-1] for k in self.order])
        atm=self.make(self.planet,self.model,self.p,self.pref,self.radius,T_input=np.full(len(self.p),T),X_input=X)
        y=1-np.asarray(self.compute(self.planet,self.star,self.model,atm,self.op,self.wl,
            spectrum_type="transmission",save_spectrum=False)).squeeze()
        if y.shape!=self.wl.shape or not np.isfinite(y).all(): raise RuntimeError("Invalid POSEIDON spectrum")
        return y


class Measurement:
    def __init__(self,path,w,offset_sigma_ppm):
        with np.load(path,allow_pickle=False) as f:
            if f["coefficient_unit"].item()!="1000 ppm" or f["wavelength_coordinate"].item()!="log vacuum nm":
                raise ValueError("Unexpected measurement units")
            self.k=f["planet_knots"]; E=f["information"]; G=f["score_covariance"]; s=f["score"]
        self.w=w; self.x=np.linspace(self.k[3],self.k[-4],max(12000,len(s)*20))
        self.B=BSpline.design_matrix(self.x,self.k,3).tocsr()
        self.factor=cho_factor((self.B.T@self.B).toarray())
        L=ScoreLikelihood(G,1e-8); self.A=L.W@E; self.z=L.W@s
        self.v=self.A@np.ones(len(s)); self.sig=offset_sigma_ppm/1000
        self.prec=float(self.v@self.v+1/self.sig**2)
        self.rank=L.rank

    def project(self,y):
        return cho_solve(self.factor,self.B.T@((1-interpolator(self.w,y)(self.x))*1000))

    def loglike(self,c):
        # Proper Gaussian prior on additive offset, marginalized analytically.
        r=self.z-self.A@c; h=float(self.v@r)
        b=h/self.prec
        # Stable completed square, including prior cost.
        r=r-self.v*b
        return float(-.5*(r@r+(b/self.sig)**2+np.log(self.prec*self.sig**2)+self.rank*np.log(2*np.pi)))

    def profile(self,c):
        r=self.z-self.A@c
        r-=self.v*(self.v@r)/(self.v@self.v)
        return float(r@r)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("validate","sample"))
    for name in ("original","library","measurement","output"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--temperature",nargs=2,type=float,default=[2953,3753])
    p.add_argument("--co",nargs=2,type=float,default=[-1,1])
    p.add_argument("--water",nargs=2,type=float,default=[-2,2])
    p.add_argument("--offset-sigma-ppm",type=float,default=10000)
    p.add_argument("--live",type=int,default=400)
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    bounds=np.array([a.temperature,a.co,a.water])
    if not np.isfinite(bounds).all() or np.any(bounds[:,0]>=bounds[:,1]) or not np.isfinite(a.offset_sigma_ppm) or a.offset_sigma_ppm<=0: raise ValueError("Invalid priors")
    with np.load(a.library/"physical_models.npz",allow_pickle=False) as f:
        wl=f["raw_wavelength_um"]; w=f["wavelength_vacuum_nm"]; flux=f["flux"]; params=f["parameters"]; names=f["names"]
    gen=json.loads((a.library/"generation.json").read_text())
    if hashlib.sha256(a.measurement.read_bytes()).hexdigest()!=gen["measurement_sha256"]: raise ValueError("Measurement mismatch")
    M=Measurement(a.measurement,w,a.offset_sigma_ppm)
    F=Forward(a.original,wl,bounds)
    report=dict(bounds=bounds.tolist(),offset_sigma_ppm=a.offset_sigma_ppm,rank=M.rank,
        fine_temperature_K=F.fine_t.tolist(),library_sha256=hashlib.sha256((a.library/"physical_models.npz").read_bytes()).hexdigest(),
        measurement_sha256=gen["measurement_sha256"],axis_checks=[])
    origin=np.array([F.T,0.,0.]); ref=M.project(flux[0])
    for name,t,y in zip(names,params,flux):
        new=F(origin+t); c=M.project(new)
        row=dict(name=str(name),max_flux_error_ppm=float(np.max(abs(new-y))*1e6),
            profile_objective_difference=M.profile(c)-M.profile(M.project(y)))
        report["axis_checks"].append(row); print(json.dumps(row),flush=True)
    (a.output/"cache_validation.json").write_text(json.dumps(report,indent=2))
    if max(abs(r["profile_objective_difference"]) for r in report["axis_checks"])>.05 or max(r["max_flux_error_ppm"] for r in report["axis_checks"])>.1:
        raise RuntimeError("Cached opacity model does not reproduce original axis library")
    if a.mode=="validate":
        f=json.loads((a.library/"likelihood.json").read_text())
        e,V=np.linalg.eigh(np.asarray(f["sampling_fisher"]))
        scales=np.asarray(f["normalized_parameter_units"])
        points=[np.zeros(3)]
        labels=["reference"]
        for j in (0,1):
            if e[j]<=0: raise ValueError("Nonpositive physical information")
            v=V[:,j]*scales/np.sqrt(e[j])
            for n in (-2,-1,1,2):
                t=n*v
                if np.all(origin+t>=bounds[:,0]) and np.all(origin+t<=bounds[:,1]):
                    points.append(t); labels.append(f"eigen{j}_{n:+d}")
        if len(points)<3: raise ValueError("Too few combined points within bounds")
        C=np.column_stack([M.project(F(origin+t)) for t in points])
        np.savez_compressed(a.output/"combined_coefficients.npz",coefficients=C,parameters=points,names=labels,planet_knots=M.k)
        print("Combined models",labels,flush=True)
        return
    # A finite preflight catches unsupported atmospheric corners before entering
    # a native callback. It is not a proof of validity throughout the prior.
    from itertools import product
    for theta in product(*bounds):
        val=M.loglike(M.project(F(np.array(theta))))
        if not np.isfinite(val):
            raise RuntimeError(f"Nonfinite prior-corner likelihood: {theta}")
    import pymultinest
    base=str(a.output/"chains-")
    if list(a.output.glob("chains-*")): raise RuntimeError("Use fresh output directory for nested sampling")
    def prior(cube,ndim,nparams):
        for i in range(3): cube[i]=bounds[i,0]+cube[i]*(bounds[i,1]-bounds[i,0])
    def likelihood(cube,ndim,nparams):
        return M.loglike(M.project(F(np.array([cube[i] for i in range(3)]))))
    (a.output/"sampling_settings.json").write_text(json.dumps(dict(report,live=a.live,
        parameters=["temperature_K","delta_log_CO","delta_log_H2O"],
        limitations="Original numerical atmosphere, fixed orbit, local score likelihood, fixed opacity lattice, Gaussian broadband nuisance marginalized. Evidence in retained whitened score coordinates only."),indent=2))
    pymultinest.run(likelihood,prior,3,outputfiles_basename=base,n_live_points=a.live,
        resume=False,verbose=True,evidence_tolerance=.5,sampling_efficiency=.3,seed=42)
    analyzer=pymultinest.Analyzer(n_params=3,outputfiles_basename=base)
    post=analyzer.get_equal_weighted_posterior()
    np.save(a.output/"posterior_equal_weight.npy",post)
    stats=analyzer.get_stats()
    (a.output/"posterior_summary.json").write_text(json.dumps(stats,indent=2,default=lambda x:np.asarray(x).tolist()))
    if post.ndim!=2 or post.shape[1]!=4 or not np.isfinite(post).all():
        raise RuntimeError("Unexpected equal-weighted posterior")
    samples=post[:,:3]
    quant=np.quantile(samples,[.16,.5,.84],axis=0)
    fraction=(samples-bounds[:,0])/(bounds[:,1]-bounds[:,0])
    diagnostic=dict(parameters=["temperature_K","delta_log_CO","delta_log_H2O"],
        quantiles_16_50_84=quant.tolist(),equal_weighted_samples=len(samples),
        fraction_lower_5_percent=np.mean(fraction<.05,axis=0).tolist(),
        fraction_upper_5_percent=np.mean(fraction>.95,axis=0).tolist(),
        correlation=np.corrcoef(samples.T).tolist())
    (a.output/"posterior_diagnostics.json").write_text(json.dumps(diagnostic,indent=2))
    print("Posterior quantiles",quant,flush=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    labels=["Temperature [K]","Delta log CO [dex]","Delta log H2O [dex]"]
    fig,ax=plt.subplots(3,3,figsize=(10,10),layout="constrained")
    for i in range(3):
        for j in range(3):
            q=ax[i,j]
            if j>i:
                q.axis("off")
                continue
            if i==j:
                q.hist(samples[:,i],bins=35,density=True,histtype="step")
                q.axvline(origin[i],ls="--",color=".4")
                for v0 in quant[:,i]: q.axvline(v0,alpha=.5)
                q.set_yticks([])
            else:
                q.scatter(samples[:,j],samples[:,i],s=2,alpha=.15,rasterized=True)
                q.axvline(origin[j],ls="--",color=".4")
                q.axhline(origin[i],ls="--",color=".4")
                q.set_ylim(bounds[i])
            q.set_xlim(bounds[j])
            if i==2: q.set_xlabel(labels[j])
            if j==0 and i: q.set_ylabel(labels[i])
    fig.savefig(a.output/"posterior_corner.png",dpi=180)
    plt.close(fig)

if __name__=="__main__":
    main()
