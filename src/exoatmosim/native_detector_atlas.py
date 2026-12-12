"""Post-fit native detector atlas, including independent injected telluric controls.
Never refits or modifies inputs. Physical overlay holds empirical nuisances fixed.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline, PchipInterpolator
from .native_extraction import load_segment
from .native_campaign import digest
from .observing.native_orders import vacuum
from .observing.native_pixel_forward import C, pixel_edges
from .observing.native_linear import detector_response, stellar_knots
from .observing.native_telluric import load_master
from .observing.conditions import read_observing_conditions
from .native_retrieval_sample import Measurement


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("campaign","master","measurements","retrieval","output"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--segments",type=int,nargs="+",default=list(range(21)))
    a=p.parse_args()
    if len(set(a.segments))!=len(a.segments) or any(k not in range(21) for k in a.segments):
        p.error("Invalid segments")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    a.output.mkdir(parents=True,exist_ok=False)
    master_hash=digest(a.master)
    with np.load(a.retrieval/"posterior_predictive_intrinsic.npz",allow_pickle=False) as f:
        pw=f["wavelength_nm"]; pf=1-f["best_depth_ppm"]/1e6
    rs=json.loads((a.retrieval/"sampling_settings.json").read_text())
    offsets={r["segment"]:r["offset_ppm"] for r in json.loads((a.retrieval/"segment_diagnostics.json").read_text())}
    measurements={r["segment"]:r for r in rs["segments"]}
    reports=[]
    def ratio(n,d):
        return np.divide(n,d,out=np.full_like(n,np.nan),where=d>0)
    for k in a.segments:
        root=a.measurements/f"segment_{k:02d}"
        settings=json.loads((root/"fit_settings.json").read_text())
        summary=json.loads((root/"summary.json").read_text())
        if summary["status"]!="stationarity_verified" or settings["variant"]!="N5_noisy_planet" or settings["noise_realization"] is not None:
            raise ValueError("Expected certified original N5 fit")
        if digest(root/"measurement.npz")!=measurements[k]["measurement_sha256"]:
            raise ValueError("Measurement hash mismatch")
        with np.load(root/"planet_blind.npz",allow_pickle=False) as f:
            saved={n:f[n] for n in ("stellar_knots","stellar_coefficients","planet_knots","planet_coefficients_ppm","log_columns","residual_ppm","valid","exposure_seed","source_exposure","transit_weight")}
        data=[]
        for seed in sorted(settings["seeds"]):
            folder=a.campaign/f"seed_{seed:04d}"
            w,y,s,g,m=load_segment(folder,settings["variant"],k)
            if m["master_sha256"]!=master_hash: raise ValueError("Master mismatch")
            rv=np.atleast_1d(np.genfromtxt(folder/"rv_kms.csv",names=True,delimiter=","))
            cond=read_observing_conditions(folder/"observing_conditions.ecsv")
            if not np.array_equal(rv["source_exposure"],m["source_exposures"]) or len(cond)!=len(y) or not np.allclose(rv["mid_jd_utc"],cond["midpoint_jd_utc"],rtol=0,atol=1e-8):
                raise ValueError("Geometry mismatch")
            vac=vacuum(w,m["wavelength_medium"])
            ix=np.flatnonzero((vac>=settings["window_nm"][0])&(vac<=settings["window_nm"][1]))
            if len(ix)<8 or np.any(np.diff(ix)!=1): raise ValueError("Invalid window")
            e=vacuum(pixel_edges(w),m["wavelength_medium"])[ix[0]:ix[-1]+2]
            if not data:
                edges=e; centers=vac[ix]; R=float(m["resolution"])
            elif not np.array_equal(edges,e) or not np.array_equal(centers,vac[ix]) or R!=float(m["resolution"]):
                raise ValueError("Grid mismatch")
            controls=[]
            for variant in ("N1_star","N2_joint_null","N4_planet"):
                cw,cy,_,_,cm=load_segment(folder,variant,k)
                if not np.array_equal(cw,w) or cm["source_exposures"]!=m["source_exposures"] or cm["master_sha256"]!=master_hash:
                    raise ValueError("Control provenance mismatch")
                controls.append(cy[:,ix])
            data.append(dict(seed=seed,y=y[:,ix],s=s[:,ix],g=g[:,ix],rv=rv,cond=cond,controls=controls))
        yy=np.concatenate([d["y"] for d in data]); gg=np.concatenate([d["g"] for d in data])
        weights=np.concatenate([d["rv"]["transit_weight"] for d in data])
        np.testing.assert_array_equal(weights,saved["transit_weight"])
        np.testing.assert_array_equal(gg,saved["valid"])
        norm=float(np.median(yy[weights==0][gg[weights==0]]))
        x,K=detector_response(edges,R,settings["oversampling"])
        vs=np.concatenate([d["rv"]["rvstar_observer_kms"] for d in data])
        np.testing.assert_array_equal(stellar_knots(x,vs,settings["stellar_spacing_kms"]),saved["stellar_knots"])
        w,dry,wet,ref,_,_=load_master(a.master,edges[0]-.5,edges[-1]+.5)
        sk=saved["stellar_knots"]; sc=saved["stellar_coefficients"]
        pk=saved["planet_knots"]; pc=saved["planet_coefficients_ppm"]
        lo,hi=np.exp(pk[[3,-4]])
        ix=np.flatnonzero((pw>=lo-1)&(pw<=hi+1))
        M=Measurement(root/"measurement.npz",pw[ix],rs["offset_sigma_ppm"])
        np.testing.assert_array_equal(M.k,pk)
        physical=M.project(pf[ix])*1000+offsets[k]
        pos=0
        for d in data:
            seed=d["seed"]; rv=d["rv"]; cond=d["cond"]; n=len(rv); sl=slice(pos,pos+n)
            np.testing.assert_array_equal(saved["exposure_seed"][sl],np.full(n,seed))
            np.testing.assert_array_equal(saved["source_exposure"][sl],rv["source_exposure"])
            q=saved["log_columns"][sl]; am=np.asarray(cond["airmass"])
            maps={name:[] for name in ("star","star_telluric","telluric_only","empirical_model","physical_model")}
            for i in range(n):
                star=BSpline(sk,sc,3,extrapolate=False)(x-np.log1p(rv["rvstar_observer_kms"][i]/C))
                tau=PchipInterpolator(np.log(w),am[i]*(np.exp(q[i,0])*dry+np.exp(q[i,1])*wet),extrapolate=False)(x)
                if not np.isfinite(tau).all(): raise ValueError("Telluric coverage")
                t=np.exp(-np.maximum(tau,0))
                st=star*t
                ep=ph=np.ones_like(x)
                if rv["transit_weight"][i]>0:
                    xp=x-np.log1p(rv["rvplanet_observer_kms"][i]/C)
                    B=BSpline.design_matrix(xp,pk,3,extrapolate=False)
                    ep=1-rv["transit_weight"][i]*(B@pc)/1e6
                    ph=1-rv["transit_weight"][i]*(B@physical)/1e6
                for name,v in zip(maps,(star,st,t,st*ep,st*ph)):
                    maps[name].append(K@v)
            maps={name:np.asarray(v) for name,v in maps.items()}
            obs=d["y"]/norm; valid=d["g"]; sigma=np.maximum(d["s"]/norm,1e-6)
            residual=(maps["empirical_model"]-np.where(valid,obs,0))*1e6
            err=float(np.max(np.abs(residual-saved["residual_ppm"][sl])))
            if err>0.01: raise RuntimeError(f"Checkpoint reconstruction mismatch {err} ppm")
            n1,n2,n4=d["controls"]
            injected=ratio(n2,n1)
            recovered=ratio(maps["star_telluric"],maps["star"])
            maps.update(observed=obs,valid=valid,sigma_effective=sigma,
                        injected_telluric=injected,recovered_telluric=recovered,
                        telluric_difference_ppm=(recovered-injected)*1e6,
                        injected_planet_ppm=(1-ratio(n4,n2))*1e6,
                        empirical_planet_ppm=(1-ratio(maps["empirical_model"],maps["star_telluric"]))*1e6,
                        physical_planet_ppm=(1-ratio(maps["physical_model"],maps["star_telluric"]))*1e6,
                        residual_ppm=np.where(valid,residual,np.nan),
                        standardized_residual=np.where(valid,residual/1e6/sigma,np.nan),
                        physical_residual_ppm=np.where(valid,(maps["physical_model"]-obs)*1e6,np.nan))
            tag=f"segment_{k:02d}_seed_{seed:04d}"
            np.savez_compressed(a.output/(tag+".npz"),wavelength_nm=centers,pixel_edges_nm=edges,
                source_exposure=rv["source_exposure"],mid_jd_utc=rv["mid_jd_utc"],planet_rv_kms=rv["rvplanet_observer_kms"],
                transit_weight=rv["transit_weight"],airmass=am,pwv_mm=np.asarray(cond["pwv_mm"]),log_columns=q,
                normalization=norm,**maps)
            fig,axs=plt.subplots(4,3,figsize=(17,13),layout="constrained")
            def panel(ax,name,title,lim=None,cmap="viridis",rest=False):
                z=maps[name]
                if lim is None:
                    v=float(np.nanpercentile(np.abs(z),99)); lim=(-max(v,1e-12),max(v,1e-12))
                xe=edges
                if rest:
                    shift=1+rv["rvplanet_observer_kms"]/C
                    mid=(shift[:-1]+shift[1:])/2
                    bound=np.r_[shift[0],mid,shift[-1]]
                    xe=edges[None,:]/bound[:,None]
                    ye=np.broadcast_to(np.arange(n+1)[:,None]-.5,xe.shape)
                else: ye=np.arange(n+1)-.5
                im=ax.pcolormesh(xe,ye,z,shading="flat",cmap=cmap,vmin=lim[0],vmax=lim[1],rasterized=True)
                ax.set(title=title,xlabel="Planet rest vacuum nm" if rest else "Observer vacuum nm",ylabel="Exposure index")
                fig.colorbar(im,ax=ax,shrink=.75)
            fl=(0,float(np.nanpercentile(maps["star"],99)))
            panel(axs[0,0],"observed","Observed N5 / OOT scale",fl)
            panel(axs[0,1],"star","Recovered star only",fl)
            panel(axs[0,2],"empirical_model","Full empirical model",fl)
            panel(axs[1,0],"injected_telluric","Injected telluric attenuation N2 / N1",(0,1))
            panel(axs[1,1],"recovered_telluric","Recovered attenuation K[ST] / K[S]",(0,1))
            panel(axs[1,2],"telluric_difference_ppm","Recovered minus injected attenuation [ppm]",None,"RdBu_r")
            vals=np.concatenate([maps[nm].ravel() for nm in ("injected_planet_ppm","empirical_planet_ppm","physical_planet_ppm")])
            v=max(float(np.nanpercentile(np.abs(vals),99)),1.)
            for ax,nm,title in zip(axs[2],("injected_planet_ppm","empirical_planet_ppm","physical_planet_ppm"),("Injected planetary attenuation","Empirical planetary attenuation","Physical planet, fixed nuisance")):
                panel(ax,nm,title+" [ppm]",(-v,v),"RdBu_r")
            panel(axs[3,0],"residual_ppm","Empirical model minus observed [ppm]",None,"RdBu_r")
            panel(axs[3,1],"standardized_residual","Standardized residual",(-4,4),"RdBu_r")
            panel(axs[3,2],"standardized_residual","Standardized residual, planet frame",(-4,4),"RdBu_r",True)
            fig.suptitle(f"{tag}: native detector diagnostics; truth only after fit")
            fig.savefig(a.output/(tag+".png"),dpi=140); plt.close(fig)
            fig,axs=plt.subplots(2,1,figsize=(12,6),layout="constrained")
            axs[0].plot(rv["source_exposure"],np.exp(q[:,0]),label="Fitted dry / reference")
            axs[0].plot(rv["source_exposure"],np.ones(n),ls="--",label="Injected dry / reference")
            axs[0].legend()
            axs[1].plot(rv["source_exposure"],ref*np.exp(q[:,1]),label="Fitted PWV equivalent")
            axs[1].plot(rv["source_exposure"],np.asarray(cond["pwv_mm"]),ls="--",label="Injected PWV")
            axs[1].set(xlabel="Source exposure",ylabel="PWV [mm]"); axs[1].legend()
            fig.savefig(a.output/(tag+"_columns.png"),dpi=140); plt.close(fig)
            rec=dict(segment=k,seed=seed,exposures=n,valid_fraction=float(valid.mean()),
                checkpoint_max_error_ppm=err,injected_transmission_median=float(np.nanmedian(injected)),
                injected_transmission_min=float(np.nanmin(injected)),
                fraction_below_50_percent=float(np.mean(injected<.5)),
                fraction_below_10_percent=float(np.mean(injected<.1)),
                attenuation_difference_rms_ppm=float(np.sqrt(np.nanmean(maps["telluric_difference_ppm"]**2))),
                standardized_rms=float(np.sqrt(np.nanmean(maps["standardized_residual"]**2))))
            reports.append(rec)
            (a.output/"summary.json").write_text(json.dumps(reports,indent=2))
            print(json.dumps(rec),flush=True)
            pos+=n
    fig,ax=plt.subplots(2,1,figsize=(12,7),layout="constrained")
    for seed in sorted(set(r["seed"] for r in reports)):
        rr=[r for r in reports if r["seed"]==seed]
        ax[0].plot([r["segment"] for r in rr],[r["injected_transmission_median"] for r in rr],"o-",label=f"Seed {seed}")
        ax[1].plot([r["segment"] for r in rr],[100*r["fraction_below_50_percent"] for r in rr],"o-",label=f"Seed {seed}")
    ax[0].set_ylabel("Median injected N2/N1"); ax[1].set_ylabel("Measurements below 50% transmission [%]")
    for z in ax: z.set_xlabel("Detector segment"); z.legend()
    fig.savefig(a.output/"telluric_contamination_overview.png",dpi=150); plt.close(fig)

if __name__=="__main__":
    main()
