"""Joint native-segment POSEIDON retrieval with automatic predictive diagnostics."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from .native_retrieval_sample import Forward, Measurement
from .native_retrieval_physical import perturb
from .observing.native_orders import vacuum
from scipy.interpolate import BSpline


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("original","truth","measurements","output"): p.add_argument("--"+n,type=Path,required=True)
    p.add_argument("--live",type=int,default=400)
    p.add_argument("--offset-sigma-ppm",type=float,default=10000)
    p.add_argument("--offset-mode",choices=("independent","shared"),default="independent")
    p.add_argument("--temperature",nargs=2,type=float,default=[2953,3753])
    p.add_argument("--co",nargs=2,type=float,default=[-1,1])
    p.add_argument("--water",nargs=2,type=float,default=[-2,2])
    p.add_argument("--draws",type=int,default=64)
    p.add_argument("--validate-only",action="store_true")
    a=p.parse_args()
    bounds=np.array([a.temperature,a.co,a.water])
    if not np.isfinite(bounds).all() or np.any(bounds[:,0]>=bounds[:,1]) or not np.isfinite(a.offset_sigma_ppm) or a.offset_sigma_ppm<=0 or a.draws<2 or a.live<20: raise ValueError("Invalid settings")
    a.output.mkdir(parents=True,exist_ok=True)
    rows=json.loads((a.measurements/"segments.json").read_text())
    if sorted(r["segment"] for r in rows)!=list(range(21)) or any(r["status"]!="certified" for r in rows):
        raise ValueError("All 21 certified segments required")
    saved=a.original/"diagnostics/poseidon_arrays"
    raw=np.load(saved/"wavelength_um.npy",allow_pickle=False)
    ref=np.load(saved/"transmission.npy",allow_pickle=False)
    with np.load(a.truth,allow_pickle=False) as f:
        w=vacuum(f["wavelength_nm"],str(f["wavelength_medium"].item()))
        np.testing.assert_array_equal(f["flux"],ref)
    if w.shape!=raw.shape or np.max(abs(np.log(w/(raw*1000))*299792.458))>.01: raise ValueError("Reference grid mismatch")
    paths=[]; ids=[]; Ms=[]
    for row in sorted(rows,key=lambda r:r["segment"]):
        root=a.measurements/f"segment_{row['segment']:02d}"
        path=root/"measurement.npz"
        if hashlib.sha256(path.read_bytes()).hexdigest()!=row["measurement_sha256"]: raise ValueError("Measurement hash mismatch")
        with np.load(path,allow_pickle=False) as f: lo,hi=np.exp(f["planet_knots"][[3,-4]])
        ix=np.flatnonzero((w>=lo-1)&(w<=hi+1))
        if len(ix)<8 or w[ix[0]]>=lo or w[ix[-1]]<=hi: raise ValueError(f"Insufficient original wavelength coverage: {root}")
        paths.append(root); ids.append(ix); Ms.append(Measurement(path,w[ix],a.offset_sigma_ppm))
    union=np.unique(np.concatenate(ids)); indices=[np.searchsorted(union,i) for i in ids]
    F=Forward(a.original,raw[union],bounds)
    origin=np.array([F.T,0.,0.]); yy=F(origin)
    err=float(np.max(abs(yy-ref[union]))*1e6)
    if err>.1: raise RuntimeError(f"Cached union-grid reference mismatch {err} ppm")
    sig=a.offset_sigma_ppm/1000
    shared_prec=sum(float(M.v@M.v) for M in Ms)+1/sig**2
    def projected(y): return [M.project(y[i]) for M,i in zip(Ms,indices)]
    def offsets(cs):
        h=[float(M.v@(M.z-M.A@c)) for M,c in zip(Ms,cs)]
        if a.offset_mode=="shared": return np.full(len(Ms),sum(h)/shared_prec)
        return np.array([v/M.prec for v,M in zip(h,Ms)])
    def loglike(cs):
        if a.offset_mode=="independent": return sum(M.loglike(c) for M,c in zip(Ms,cs))
        b=offsets(cs)[0]
        rs=[M.z-M.A@c-M.v*b for M,c in zip(Ms,cs)]
        return -.5*(sum(float(r@r) for r in rs)+(b/sig)**2+np.log(shared_prec*sig**2)+sum(M.rank for M in Ms)*np.log(2*np.pi))
    settings=dict(bounds=bounds.tolist(),live=a.live,offset_mode=a.offset_mode,offset_sigma_ppm=a.offset_sigma_ppm,
        ranks=[M.rank for M in Ms],samples=len(union),reference_max_error_ppm=err,segments=rows,
        limitations="Independent detector noise and separately fitted stellar/telluric nuisances conditional on fixed orbit; cross-segment covariance not modeled. Original numerical atmosphere and local score likelihood. Display masks never enter likelihood.")
    (a.output/"sampling_settings.json").write_text(json.dumps(settings,indent=2))
    from itertools import product
    for theta in product(*bounds):
        if not np.isfinite(loglike(projected(F(np.array(theta))))): raise RuntimeError("Nonfinite prior corner")
    print("All-order preflight passed",json.dumps({k:v for k,v in settings.items() if k!="segments"}),flush=True)
    if a.validate_only: return
    import pymultinest
    import importlib
    print("MultiNest library",importlib.import_module("pymultinest.run").lib.run,flush=True)
    base=str(a.output/"chains-")
    postpath=a.output/"posterior_equal_weight.npy"
    if postpath.exists():
        raise RuntimeError("Use fresh output directory; do not overwrite existing posterior")
    if list(a.output.glob("chains-*")): raise RuntimeError("Use fresh output directory")
    def prior(cube,ndim,nparams):
        for j in range(3): cube[j]=bounds[j,0]+cube[j]*(bounds[j,1]-bounds[j,0])
    errors=[]
    def likelihood(cube,ndim,nparams):
        try:
            val=loglike(projected(F(np.array([cube[j] for j in range(3)]))))
            if not np.isfinite(val): raise ValueError("Nonfinite likelihood")
            return val
        except Exception as exc:
            if not errors:
                errors.append(repr(exc)); print("FATAL callback error",errors[0],flush=True)
            return -1e100
    pymultinest.run(likelihood,prior,3,outputfiles_basename=base,n_live_points=a.live,resume=False,
        verbose=True,evidence_tolerance=.5,sampling_efficiency=.3,seed=42,use_MPI=False)
    if errors: raise RuntimeError(f"Invalid sampling run: {errors}")
    analyzer=pymultinest.Analyzer(n_params=3,outputfiles_basename=base)
    post=analyzer.get_equal_weighted_posterior()
    if post.ndim!=2 or post.shape[1]!=4 or not np.isfinite(post).all(): raise RuntimeError("Invalid posterior")
    np.save(postpath,post)
    (a.output/"posterior_summary.json").write_text(json.dumps(analyzer.get_stats(),indent=2,default=lambda x:np.asarray(x).tolist()))
    samples=post[:,:3]; quant=np.quantile(samples,[.16,.5,.84],axis=0)
    frac=(samples-bounds[:,0])/(bounds[:,1]-bounds[:,0])
    (a.output/"posterior_diagnostics.json").write_text(json.dumps(dict(quantiles_16_50_84=quant.tolist(),
        correlation=np.corrcoef(samples.T).tolist(),fraction_lower_5_percent=np.mean(frac<.05,axis=0).tolist(),
        fraction_upper_5_percent=np.mean(frac>.95,axis=0).tolist()),indent=2))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    labels=["Temperature [K]","Delta log CO [dex]","Delta log H2O [dex]"]
    fig,ax=plt.subplots(3,3,figsize=(10,10),layout="constrained")
    for j in range(3):
        for k in range(3):
            q=ax[j,k]
            if k>j: q.axis("off"); continue
            if j==k:
                q.hist(samples[:,j],bins=35,density=True,histtype="step")
                for val in quant[:,j]: q.axvline(val,alpha=.5)
            else:
                q.scatter(samples[:,k],samples[:,j],s=2,alpha=.15,rasterized=True)
                q.axhline(origin[j],ls="--",color=".4"); q.set_ylim(bounds[j])
            q.axvline(origin[k],ls="--",color=".4"); q.set_xlim(bounds[k])
            if j==2: q.set_xlabel(labels[k])
            if k==0 and j: q.set_ylabel(labels[j])
    fig.savefig(a.output/"posterior_corner.png",dpi=180); plt.close(fig)
    # Draw conditional broadband offsets, including their conditional variance.
    rng=np.random.default_rng(42)
    draw=samples[rng.choice(len(samples),size=min(a.draws,len(samples)),replace=False)]
    best=samples[np.argmax(post[:,-1])]
    ybest=F(best); cbest=projected(ybest); bbest=offsets(cbest)
    Y=[]; CC=[]; BB=[]
    for theta in draw:
        y=F(theta); cs=projected(y); b=offsets(cs)
        if a.offset_mode=="shared": b+=rng.normal()/np.sqrt(shared_prec)
        else: b+=rng.normal(size=len(Ms))/np.sqrt([M.prec for M in Ms])
        Y.append(y); CC.append(cs); BB.append(b)
    Y=np.asarray(Y); BB=np.asarray(BB)
    np.savez_compressed(a.output/"posterior_predictive_intrinsic.npz",wavelength_nm=w[union],draw_parameters=draw,
        depth_ppm=(1-Y)*1e6,reference_depth_ppm=(1-ref[union])*1e6,best_parameters=best,best_depth_ppm=(1-ybest)*1e6,offset_draws_ppm=BB*1000)
    # Existing backend's isolated-opacity spectra, NOT additive or knockout spectra.
    components={}
    try:
        from POSEIDON.contributions import spectral_contribution
        x=perturb(F.ab.mixing_ratios,F.ab.bulk_species,best[1],best[2])
        atm=F.make(F.planet,F.model,F.p,F.pref,F.radius,T_input=np.full(len(F.p),best[0]),X_input=np.stack([x[k][::-1] for k in F.order]))
        result=spectral_contribution(F.planet,F.star,F.model,atm,F.op,F.wl,spectrum_type="transmission",
            save_spectrum=False,contribution_species_list=["CO","H2O"],bulk_species=False)
        np.testing.assert_allclose(np.asarray(result[0]).squeeze(),1-ybest,atol=1e-7,rtol=0)
        pairs=[]
        for j in range(1,len(result)-1):
            try:
                lab=list(result[j]); arr=np.asarray(result[j+1])
                if all(isinstance(s,str) for s in lab) and arr.shape==(len(lab),len(union)) and set(["CO","H2O"])<=set(lab): pairs.append((lab,arr))
            except (TypeError,ValueError): pass
        if len(pairs)!=1: raise ValueError("Unexpected contribution output")
        lab,arr=pairs[0]
        components={s:1-arr[lab.index(s)] for s in ("CO","H2O")}
    except Exception as exc:
        (a.output/"contribution_error.txt").write_text(repr(exc))
        print("Contribution diagnostic failed:",repr(exc),flush=True)
    # Remove only molecular line cross sections, keeping atmospheric structure
    # and continuum fixed. No chemistry or hydrostatic recomputation here.
    knockout={}
    try:
        x=perturb(F.ab.mixing_ratios,F.ab.bulk_species,best[1],best[2])
        atm=F.make(F.planet,F.model,F.p,F.pref,F.radius,T_input=np.full(len(F.p),best[0]),X_input=np.stack([x[k][::-1] for k in F.order]))
        active=list(F.model["active_species"])
        sigma=F.op["sigma_stored"]
        if sigma.ndim!=4 or sigma.shape[0]!=len(active) or sigma.shape[-1]!=len(union):
            raise ValueError("Unexpected opacity array axes")
        for species in ("CO","H2O"):
            i=active.index(species)
            original_sigma=sigma[i].copy()
            try:
                sigma[i]=0
                yy=1-np.asarray(F.compute(F.planet,F.star,F.model,atm,F.op,F.wl,spectrum_type="transmission",save_spectrum=False)).squeeze()
                if yy.shape!=ybest.shape or not np.isfinite(yy).all(): raise ValueError("Invalid knockout spectrum")
                knockout[species]=yy
            finally:
                sigma[i]=original_sigma
        np.testing.assert_allclose(F(best),ybest,atol=1e-10,rtol=0)
        np.savez_compressed(a.output/"line_opacity_knockouts.npz",wavelength_nm=w[union],full_depth_ppm=(1-ybest)*1e6,
            **{species+"_removed_depth_ppm":(1-y)*1e6 for species,y in knockout.items()})
    except Exception as exc:
        knockout={}
        (a.output/"knockout_error.txt").write_text(repr(exc))
        print("Knockout diagnostic failed:",repr(exc),flush=True)
    fig,atlas=plt.subplots(7,3,figsize=(19,22),layout="constrained")
    fig2,intr=plt.subplots(7,3,figsize=(19,22),layout="constrained")
    quality=[]
    for j,(root,M,ix) in enumerate(zip(paths,Ms,indices)):
        with np.load(root/"planet_blind.npz") as f, np.load(root/"spectral_quality.npz") as q:
            wave=f["planet_wavelength_nm"]; empirical=f["planet_depth_ppm"]; se=f["detector_sigma_ppm"]; A=f["response"]; mask=q["spectral_mask"]
        B=BSpline.design_matrix(np.clip(np.log(wave),M.k[3],M.k[-4]),M.k,3)
        curves=np.stack([B@(A@(cs[j]+b[j]))*1000 for cs,b in zip(CC,BB)])
        pred=np.quantile(curves,[.16,.5,.84],axis=0)
        depth=np.quantile((1-Y[:,ix])*1e6,[.16,.5,.84],axis=0)
        model=B@(A@(cbest[j]+bbest[j]))*1000
        residual=empirical-model
        white=M.z-M.A@cbest[j]-M.v*bbest[j]
        quality.append(dict(segment=j,rank=M.rank,conditional_whitened_residual_sum_squares=float(white@white),offset_ppm=float(bbest[j]*1000),display_fraction=float(mask.mean())))
        np.savez_compressed(a.output/f"segment_{j:02d}_predictive.npz",wavelength_nm=wave,empirical_ppm=empirical,
            detector_sigma_ppm=se,mask=mask,predictive_quantiles_ppm=pred,best_ppm=model,residual_ppm=residual,whitened_score_residual=white,
            intrinsic_wavelength_nm=w[union[ix]],intrinsic_quantiles_ppm=depth)
        aa=atlas.flat[j]; bb=intr.flat[j]
        baseline=np.median(empirical[mask]) if mask.any() else 0
        aa.plot(wave,np.where(mask,empirical-baseline,np.nan),color=".3",lw=.6,label="Empirical")
        aa.fill_between(wave,np.where(mask,empirical-se-baseline,np.nan),np.where(mask,empirical+se-baseline,np.nan),color=".5",alpha=.15)
        aa.plot(wave,np.where(mask,pred[1]-baseline,np.nan),label="Predictive")
        aa.fill_between(wave,np.where(mask,pred[0]-baseline,np.nan),np.where(mask,pred[2]-baseline,np.nan),alpha=.25)
        bb.plot(w[union[ix]],(1-ref[union[ix]])*1e6,color=".5",ls="--",label="Injected")
        bb.plot(w[union[ix]],depth[1],label="Predictive")
        bb.fill_between(w[union[ix]],depth[0],depth[2],alpha=.2)
        f,axs=plt.subplots(4,1,figsize=(13,11),layout="constrained")
        axs[0].plot(wave,np.where(mask,empirical,np.nan),color=".3",lw=.7,label="Empirical")
        axs[0].fill_between(wave,np.where(mask,empirical-se,np.nan),np.where(mask,empirical+se,np.nan),color=".5",alpha=.2)
        axs[0].plot(wave,np.where(mask,pred[1],np.nan),label="Predictive median")
        axs[0].fill_between(wave,np.where(mask,pred[0],np.nan),np.where(mask,pred[2],np.nan),alpha=.25)
        axs[1].plot(wave,np.where(mask,residual,np.nan),lw=.7); axs[1].axhline(0,color=".5")
        axs[2].plot(w[union[ix]],depth[1],label="Full predictive")
        axs[2].fill_between(w[union[ix]],depth[0],depth[2],alpha=.2)
        axs[2].plot(w[union[ix]],(1-ref[union[ix]])*1e6,ls="--",label="Injected")
        for species,y in components.items():
            dep=(1-y[ix])*1e6; resp=B@(A@M.project(y[ix]))*1000
            axs[2].plot(w[union[ix]],dep,label=f"{species} isolated opacity")
            axs[3].plot(wave,np.where(mask,resp-np.median(resp[mask]) if mask.any() else resp,np.nan),label=species)
        if knockout:
            g,zz=plt.subplots(2,1,figsize=(13,6),layout="constrained")
            for species,y in knockout.items():
                diff=(y[ix]-ybest[ix])*1e6
                resp=B@(A@(cbest[j]-M.project(y[ix])))*1000
                zz[0].plot(w[union[ix]],diff,label=species)
                zz[1].plot(wave,np.where(mask,resp,np.nan),label=species)
            for z,label in zip(zz,("Intrinsic full minus knockout [ppm]","Response full minus knockout [ppm]")):
                z.set(xlabel="Vacuum wavelength [nm]",ylabel=label); z.legend()
                z.axhline(0,color=".5",lw=.6)
            g.suptitle(f"Segment {j}: molecular line opacity removed at fixed structure")
            g.savefig(a.output/f"segment_{j:02d}_knockouts.png",dpi=150); plt.close(g)
        g,zz=plt.subplots(1,2,figsize=(10,4),layout="constrained")
        zz[0].hist(white,bins=35,density=True,histtype="step")
        xx=np.linspace(-4,4,200); zz[0].plot(xx,np.exp(-xx**2/2)/np.sqrt(2*np.pi),ls="--")
        zz[0].set(xlabel="Whitened score residual",ylabel="Density")
        zz[1].plot(np.arange(len(white)),white,".",ms=2); zz[1].set(xlabel="Whitened eigenmode index (not wavelength)",ylabel="Residual")
        g.savefig(a.output/f"segment_{j:02d}_whitened.png",dpi=150); plt.close(g)
        axs[0].set_ylabel("Extracted depth [ppm]"); axs[1].set_ylabel("Best-model residual [ppm]")
        axs[2].set_ylabel("Intrinsic depth [ppm]"); axs[3].set_ylabel("Isolated response structure [ppm]")
        for z in axs: z.set_xlabel("Vacuum wavelength [nm]")
        for z in (axs[0],axs[2],axs[3]):
            if z.lines: z.legend()
        f.suptitle(f"Segment {j}: isolated opacity curves are not additive")
        f.savefig(a.output/f"segment_{j:02d}_diagnostics.png",dpi=150); plt.close(f)
        for z in (aa,bb): z.set_title(f"Segment {j}"); z.set_xlabel("Vacuum nm"); z.set_ylabel("Relative ppm" if z is aa else "Depth ppm")
    fig.savefig(a.output/"response_predictive_atlas.png",dpi=150); plt.close(fig)
    fig2.savefig(a.output/"intrinsic_predictive_atlas.png",dpi=150); plt.close(fig2)
    if components: np.savez_compressed(a.output/"isolated_opacity_spectra.npz",wavelength_nm=w[union],**{s:(1-y)*1e6 for s,y in components.items()})
    (a.output/"segment_diagnostics.json").write_text(json.dumps(quality,indent=2))
    fig,ax=plt.subplots(2,1,figsize=(12,7),layout="constrained")
    ax[0].bar(range(21),[r["conditional_whitened_residual_sum_squares"]/r["rank"] for r in quality])
    ax[0].set_ylabel("Score residual norm squared / rank")
    ax[1].bar(range(21),[r["offset_ppm"] for r in quality]); ax[1].set_ylabel("Conditional offset [ppm]")
    for z in ax: z.set_xlabel("Detector segment"); z.set_xticks(range(21))
    fig.savefig(a.output/"segment_likelihood_diagnostics.png",dpi=150); plt.close(fig)
    print("Joint posterior quantiles",quant,flush=True)


if __name__=="__main__": main()
