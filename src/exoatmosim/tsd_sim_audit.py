"""Validation only: never imported by extraction. Compare saved generating
velocities, exact physical product and separately broadened product.
"""
import argparse,json
from pathlib import Path
import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
from .config import Config
from .observational_extract import load,metadata,sha
from .observing.native_orders import vacuum
from .observing.native_pixel_forward import C,pixel_edges,interpolator,integrate_pixels
from .observing.rotation_reference import rotated_spectrum
from .observing.native_atmosphere import atmosphere_factory
from .observing.conditions import read_observing_conditions
from .observational_oot_diagnostics import atomic_json
from .observational_planet_tests import save

def stats(v):
    return dict(rms=float(np.sqrt(np.mean(v*v))),max_abs=float(np.max(abs(v))),mean=float(np.mean(v)))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest",type=Path,required=True)
    p.add_argument("--campaign",type=Path,required=True)
    p.add_argument("--seeds",type=int,nargs="+",required=True)
    p.add_argument("--segment",type=int,default=16)
    p.add_argument("--samples-per-night",type=int,default=12)
    p.add_argument("--velocity-only",action="store_true",help="Skip spectral synthesis; test all exposure velocities and weights")
    p.add_argument("--require-rv-agreement",action="store_true",help="Fail unless all nights meet regression thresholds")
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    plan=json.loads(a.manifest.read_text()); cfg=plan["config"]; master=Path(plan["master"])
    roots=[Path(v) for v in plan["observations"]]
    if len(roots)!=len(a.seeds) or a.samples_per_night<2: raise ValueError("Require one generating seed per observation directory")
    if sha(master)!=plan["master_sha256"]: raise ValueError("Master changed")
    for path,digest in plan["input_sha256"].items():
        if sha(Path(path))!=digest: raise ValueError(f"Input changed: {path}")
    edges,d=load(roots,cfg,a.segment)
    out=a.output.resolve()
    if any(out==r.resolve() or r.resolve() in out.parents or out in r.resolve().parents for r in roots+[a.campaign]): raise ValueError("Separate validation directory required")
    out.mkdir(parents=True,exist_ok=False)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    reports=[]
    for night,(root,seed) in enumerate(zip(roots,a.seeds)):
        src=a.campaign/f"seed_{seed:04d}"; dest=out/f"night_{night}"; dest.mkdir()
        manifests=[src/name for name in ("campaign_manifest.json","manifest.json") if (src/name).is_file()]
        if not manifests: raise FileNotFoundError(f"No campaign_manifest.json or manifest.json in {src}")
        m=json.loads(manifests[0].read_text())
        if len(manifests)>1 and json.loads(manifests[1].read_text())!=m:
            raise ValueError(f"Conflicting campaign manifests in {src}")
        required=("master_sha256","source_config_sha256","wavelength_medium","resolution","forward_oversampling","vsini_kms")
        missing=[key for key in required if key not in m]
        if missing: raise ValueError(f"{manifests[0]} lacks native campaign fields {missing}; available keys: {sorted(m)}")
        print(f"Using generating manifest {manifests[0]}",flush=True)
        if m["master_sha256"]!=sha(master) or sha(src/"source_config")!=m["source_config_sha256"]: raise ValueError("Generating provenance mismatch")
        rv=np.atleast_1d(np.genfromtxt(src/"rv_kms.csv",delimiter=",",names=True))
        cond=read_observing_conditions(src/"observing_conditions.ecsv")
        t,am,vs,vp,w=metadata(root,cfg)
        np.testing.assert_allclose(t,rv["mid_jd_utc"],rtol=0,atol=1e-8)
        np.testing.assert_allclose(t,cond["midpoint_jd_utc"],rtol=0,atol=1e-8)
        np.testing.assert_allclose(am,cond["airmass"],rtol=0,atol=1e-8)
        sv=rv["rvstar_observer_kms"]; pv=rv["rvplanet_observer_kms"]; wt=rv["transit_weight"]
        inside=(wt>0)|(w>0)
        if not inside.any(): raise ValueError("No transit")
        wave=fits.getdata(src/"N4_planet"/f"wave_{a.segment}.fits")
        if wave.ndim==1: wave=np.broadcast_to(wave,(len(t),len(wave)))
        ee=np.stack([vacuum(pixel_edges(v),m["wavelength_medium"]) for v in wave])
        obs=edges[d["seed"]==night] if edges.ndim==2 else np.broadcast_to(edges,ee.shape)
        if obs.shape!=ee.shape: raise ValueError("Detector shape differs")
        dv=C*np.log(obs/ee)*1000
        report=dict(seed=seed,stellar_velocity_error_ms=stats((vs-sv)*1000),planet_velocity_error_ms=stats((vp[inside]-pv[inside])*1000),
            weight_error=stats(w-wt),edge_error_ms=stats(dv),transit_classification_disagreements=int(np.sum((w>0)!=(wt>0))))
        save(dest/"velocity_tracks.npz",time=t,generated_star=sv,extraction_star=vs,generated_planet=pv,extraction_planet=vp,generated_weight=wt,extraction_weight=w)
        fig,ax=plt.subplots(3,2,figsize=(13,9),layout="constrained")
        hours=(t-t[0])*24
        for row,g,r,unit in zip(ax,(sv,pv,wt),(vs,vp,w),("km/s","km/s","fraction")):
            row[0].plot(hours,g,label="Generated"); row[0].plot(hours,r,ls="--",label="Extraction"); row[0].legend(); row[0].set_ylabel(unit)
            row[1].plot(hours,(r-g)*(1000 if unit=="km/s" else 1)); row[1].set_ylabel("Difference m/s" if unit=="km/s" else "Difference")
        for a1 in ax[-1]: a1.set_xlabel("Hours since first exposure")
        fig.savefig(dest/"velocity_tracks.png",dpi=150); plt.close(fig)
        report["rv_regression_passed"]=bool(report["stellar_velocity_error_ms"]["max_abs"]<.1 and report["planet_velocity_error_ms"]["max_abs"]<.1 and report["weight_error"]["max_abs"]<1e-6 and report["transit_classification_disagreements"]==0 and report["edge_error_ms"]["max_abs"]<.1)
        if a.velocity_only:
            atomic_json(dest/"summary.json",report); reports.append(report); print(json.dumps(report),flush=True); continue
        # Reproduce native synthesis rotation cache and quadrature exactly.
        with np.load(src/"truth"/"stellar_intrinsic.npz",allow_pickle=False) as f:
            sw=vacuum(f["wavelength_nm"],str(f["wavelength_medium"])); sf=f["flux"]
        with np.load(src/"truth"/"planet_intrinsic.npz",allow_pickle=False) as f:
            pw=vacuum(f["wavelength_nm"],str(f["wavelength_medium"])); pf=f["flux"]
        norm=float(np.median(sf)); R=float(m["resolution"]); os=float(m["forward_oversampling"])
        sig=1/(R*np.sqrt(8*np.log(2))); pad=12*sig
        if not np.all(ee==ee[0]): raise ValueError("Expected fixed native simulation grid")
        e=ee[0]; lo=np.log(e[0])-pad-np.max(np.log1p(sv/C)); hi=np.log(e[-1])+pad-np.min(np.log1p(sv/C))
        grid=np.linspace(lo,hi,int(np.ceil((hi-lo)*R*os*2))+1)
        rotation=rotated_spectrum(interpolator(sw,sf/norm),m["vsini_kms"],n=128)
        star=interpolator(np.exp(grid),rotation(grid)); planet=interpolator(pw,pf)
        scfg=Config.from_file(src/"source_config")
        factory=atmosphere_factory(scfg,src/"source_config",np.asarray(cond["airmass"]),np.asarray(cond["pwv_mm"]),master=master)(a.segment,e)
        x=np.linspace(np.log(e[0])-9*sig,np.log(e[-1])+9*sig,int(np.ceil((np.log(e[-1])-np.log(e[0])+18*sig)*R*os))+1)
        # Match the generator's actual endpoint subtraction when rounding n.
        lo,hi=np.log(e[0])-9*sig,np.log(e[-1])+9*sig
        x=np.linspace(lo,hi,int(np.ceil((hi-lo)*R*os))+1)
        def broad(f): return gaussian_filter1d(f,sig/(x[1]-x[0]),mode="nearest",truncate=8.)
        def pix(f): return integrate_pixels(x,f,e)
        truth=fits.getdata(src/"truth"/f"N4_planet_noiseless_{a.segment}.fits")/norm
        null=fits.getdata(src/"truth"/f"N2_joint_null_noiseless_{a.segment}.fits")/norm
        ids=np.unique(np.r_[np.linspace(0,len(t)-1,a.samples_per_night,dtype=int),np.flatnonzero(wt==0)[[0,-1]],np.argmax(wt)])
        records=[]; arrays=[]
        for i in ids:
            S=star(x-np.log1p(sv[i]/C)); T=np.exp(-factory(i)(x))
            P=1+wt[i]*(planet(x-np.log1p(pv[i]/C))-1) if wt[i]>0 else np.ones_like(x)
            Sb,Tb,Pb=map(broad,(S,T,P))
            exact=pix(broad(S*T*P)); exact0=pix(broad(S*T))
            resolved=pix(Sb*Tb*Pb); resolved0=pix(Sb*Tb)
            Sr=star(x-np.log1p(vs[i]/C))
            Pr=1+w[i]*(planet(x-np.log1p(vp[i]/C))-1) if w[i]>0 else np.ones_like(x)
            rvonly=pix(broad(Sr*T*Pr))
            errors=dict(reproduction=(exact-truth[i])*1e6,null_reproduction=(exact0-null[i])*1e6,
                resolved_product=(resolved-exact)*1e6,resolved_null=(resolved0-exact0)*1e6,
                differential_planet=((resolved-resolved0)-(exact-exact0))*1e6,velocity_and_weight=(rvonly-exact)*1e6)
            records.append(dict(exposure=int(i),weight=float(wt[i]),**{k:stats(v) for k,v in errors.items()}))
            arrays.append((exact,resolved,exact0,resolved0,errors))
        report["forward_checks"]=records
        report["reproduction_verified"]=all(max(r["reproduction"]["max_abs"],r["null_reproduction"]["max_abs"])<1 for r in records)
        atomic_json(dest/"summary.json",report); reports.append(report)
        wavelength=np.sqrt(e[:-1]*e[1:])
        j=int(np.argmax(wt[ids])); exact,resolved,exact0,resolved0,err=arrays[j]
        fig,ax=plt.subplots(4,1,figsize=(14,10),sharex=True,layout="constrained")
        ax[0].plot(wavelength,exact,label="Exact product then LSF"); ax[0].plot(wavelength,resolved,ls="--",label="Resolved product"); ax[0].legend()
        ax[1].plot(wavelength,err["resolved_product"],label="Resolved minus exact"); ax[1].plot(wavelength,err["velocity_and_weight"],label="Velocity/weight only"); ax[1].legend(); ax[1].set_ylabel("Error ppm")
        ax[2].plot(wavelength,(exact-exact0)*1e6,label="Exact planet difference"); ax[2].plot(wavelength,(resolved-resolved0)*1e6,ls="--",label="Resolved planet difference"); ax[2].legend(); ax[2].set_ylabel("Flux difference ppm")
        ax[3].plot(wavelength,err["differential_planet"]); ax[3].set(xlabel="Observer vacuum nm",ylabel="Planet approximation error ppm")
        fig.savefig(dest/"forward_atlas.png",dpi=150); plt.close(fig)
        fig,ax=plt.subplots(3,1,figsize=(14,9),layout="constrained")
        for axis,key in zip(ax,("resolved_null","differential_planet","velocity_and_weight")):
            image=np.stack([v[-1][key] for v in arrays]); lim=max(np.percentile(abs(image),98),1e-6)
            im=axis.imshow(image,aspect="auto",extent=[wavelength[0],wavelength[-1],len(ids)-.5,-.5],cmap="RdBu_r",vmin=-lim,vmax=lim)
            axis.set(title=key,ylabel="Sampled exposure index"); fig.colorbar(im,ax=axis,label="ppm")
        ax[-1].set_xlabel("Observer vacuum nm"); fig.savefig(dest/"error_maps.png",dpi=150); plt.close(fig)
        print(json.dumps({k:v for k,v in report.items() if k!="forward_checks"}),flush=True)
    atomic_json(out/"summary.json",dict(manifest_sha256=sha(a.manifest),segment=a.segment,nights=reports,
        limitations="Truth-only validation, no fitting. Sampled forward comparisons; all exposure velocity tracks. Resolved product uses same Gaussian and quadrature as exact model, not fitted spline or empirical atmospheric corrections. Interpret approximation errors only if saved noiseless reproduction passes. Does not test residual derivative projections or real-data calibration."))

    if a.require_rv_agreement and not all(r["rv_regression_passed"] for r in reports):
        raise RuntimeError("RV regression failed; inspect saved diagnostics before refitting")

if __name__=="__main__": main()
