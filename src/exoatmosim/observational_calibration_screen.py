"""REAL01d: conditional calibration diagnostics, no stellar or planetary refit.

The REAL01c training-only stellar spectrum is held fixed. All exposure-local
calibration and atmospheric parameters are estimated on calibration pixels;
scores use disjoint detector pixels. Night-shared values are medians from
a deterministic subset of training exposures, not joint night optima.
No resampling of measurements; only forward-model quadrature is interpolated.
"""
import argparse,json,fcntl
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline,PchipInterpolator,CubicSpline
from scipy.optimize import least_squares
from scipy.signal import fftconvolve
from scipy.ndimage import gaussian_filter1d
from .observational_extract import load,sha
from .observational_oot_diagnostics import atomic_json
from .observing.native_telluric import load_master
from .observing.native_linear import detector_response
from .observing.native_predictive import partitions
from .observing.native_pixel_forward import C

SQ=np.sqrt(8*np.log(2.))
MODES={"D0_nominal":(), "D2_offset":(0,), "D3_offset_stretch":(0,1),
       "D5_resolution":(2,), "D6_joint":(0,1,2)}
# Calibration is log-wavelength shift [km/s], half-span stretch [km/s],
# and log(R/R0). Signs describe corrections to supplied pixel edges.
CAL_LO=np.array([-3.,-2.,np.log(.7)])
CAL_HI=np.array([3.,2.,np.log(1.3)])

class Screen:
    def __init__(self,edges,d,knots,c,norm,spec,master,os,*,load_library=True):
        self.edges=np.broadcast_to(edges,(len(d["seed"]),edges.shape[-1])) if edges.ndim==1 else edges
        self.d=d; self.norm=norm; self.R0=float(spec["R"]); self.degree=int(spec["degree"]); self.os=float(os)
        if any(spec["shifts"]) or spec["tell_shift"]!=0: raise ValueError("Screen expects nominal REAL01c coordinates")
        self.nq=3+self.degree
        self.loq=np.r_[np.log([.1,.005]),-10.,np.full(self.degree,-2.)]
        self.hiq=np.r_[np.log([5.,30.]),10.,np.full(self.degree,2.)]
        self.y=np.where(d["valid"],d["y"]/norm,0.)
        self.w=np.where(d["valid"],1/np.maximum(np.where(d["valid"],d["sigma"]/norm,1.),1e-6),0.)
        elo,ehi=np.log(np.nanmin(self.edges)),np.log(np.nanmax(self.edges))
        self.mid=(elo+ehi)/2; self.half=(ehi-elo)/2
        sig=1/(self.R0*SQ)
        self.oldlo,self.oldhi=elo-9*sig,ehi+9*sig
        self.oldx=np.linspace(self.oldlo,self.oldhi,int(np.ceil((self.oldhi-self.oldlo)*self.R0*self.os))+1)
        pad=12/(.7*self.R0*SQ)+6/C
        lo,hi=elo-pad,ehi+pad
        self.x=np.linspace(lo,hi,int(np.ceil((hi-lo)*1.3*self.R0*self.os))+1)
        self.dx=self.x[1]-self.x[0]
        self.star=BSpline(knots,c,3,extrapolate=False); self.knots=knots; self.c=c
        if load_library:
            w,dr,we,_,_,_=load_master(master,np.exp(lo)-.5,np.exp(hi)+.5)
            self.lw=np.log(w); self.dry=dr; self.wet=we
            if self.lw[0]>lo or self.lw[-1]<hi: raise ValueError("Insufficient optical-depth coverage")
        self.poly=self.polynomial(self.x)
        self.padding_fraction=float(np.mean([np.mean((self.x-np.log1p(v/C)<knots[3])|(self.x-np.log1p(v/C)>knots[-4])) for v in d["rv"]]))
    def polynomial(self,x):
        p=2*(x-self.oldlo)/(self.oldhi-self.oldlo)-1
        return np.stack((p,2*p*p-1))[:self.degree]
    def native(self,i,cal):
        e=self.edges[i]; e=e[np.isfinite(e)]
        z=np.log(e); p=(z-self.mid)/self.half
        return np.exp(z+(cal[0]+cal[1]*p)/C)
    def intrinsic(self,i,q,x,star=None):
        if star is None:
            xr=x-np.log1p(self.d["rv"][i]/C)
            star=self.star(np.clip(xr,self.knots[3],self.knots[-4]))
        tau=PchipInterpolator(self.lw,self.d["am"][i]*(np.exp(q[0])*self.dry+np.exp(q[1])*self.wet),extrapolate=False)(x)
        if not np.isfinite(tau).all(): raise ValueError("Optical-depth coverage")
        T=np.exp(-np.maximum(tau,0.))
        poly=self.poly if x is self.x else self.polynomial(x)
        return star*T*np.exp(q[2]+q[3:]@poly),T
    def integrate(self,f,e,R):
        sig=1/(R*SQ); radius=int(np.ceil(9*sig/self.dx))
        u=np.arange(-radius,radius+1)*self.dx/sig
        kernel=np.exp(-.5*u*u); kernel/=kernel.sum()
        smooth=fftconvolve(f,kernel,mode="same")
        # Integration in linear wavelength, on an oversampled model grid.
        # Cubic antiderivative is evaluated at actual corrected pixel edges.
        x0=self.mid
        anti=CubicSpline(self.x,smooth*np.exp(self.x-x0)).antiderivative()
        le=np.log(e)
        if le[0]-9*sig<self.x[0] or le[-1]+9*sig>self.x[-1]: raise ValueError("Insufficient convolution padding")
        return np.diff(anti(le))/np.diff(np.exp(le-x0))
    def predict(self,i,q,cal,star=None,components=False):
        e=self.native(i,cal); R=self.R0*np.exp(cal[2])
        f,T=self.intrinsic(i,q,self.x,star)
        y=self.integrate(f,e,R)
        if components: return y,self.integrate(T,e,R)
        return y
    def operator_checks(self,ids,q):
        rows=[]
        for i in ids:
            for cal in (np.zeros(3),np.array([1.2,-.8,np.log(.8)]),np.array([-2.2,1.3,np.log(1.2)])):
                e=self.native(i,cal); R=self.R0*np.exp(cal[2])
                f,_=self.intrinsic(i,q[i],self.x)
                K=detector_response(e,R,self.os,model_grid=self.x)[1]
                delta=(self.integrate(f,e,R)-K@f)*1e6
                rows.append(dict(exposure=int(i),calibration=cal.tolist(),comparison="sparse_native_same_grid",rms_ppm=float(np.sqrt(np.mean(delta**2))),max_ppm=float(np.max(abs(delta)))))
                if np.all(cal==0):
                    f0,_=self.intrinsic(i,q[i],self.oldx)
                    K0=detector_response(e,self.R0,self.os,model_grid=self.oldx)[1]
                    delta=(self.integrate(f,e,R)-K0@f0)*1e6
                    rows.append(dict(exposure=int(i),calibration=cal.tolist(),comparison="original_REAL01c_grid",rms_ppm=float(np.sqrt(np.mean(delta**2))),max_ppm=float(np.max(abs(delta)))))
        return rows
    def fit(self,i,score,q0,free,fixed=None,cal0=None):
        n=int(np.sum(np.isfinite(self.edges[i]))-1)
        valid=self.d["valid"][i,:n]; calpix=valid&~score[i,:n]; hold=valid&score[i,:n]
        if min(calpix.sum(),hold.sum())<10: raise ValueError("Insufficient calibration or scoring pixels")
        yy=self.y[i,:n]; wt=self.w[i,:n]
        free=np.asarray(free,int); fixed=np.zeros(3) if fixed is None else np.asarray(fixed,float).copy()
        initial=fixed.copy() if cal0 is None else np.asarray(cal0,float).copy()
        lo=np.r_[self.loq,CAL_LO[free]]; hi=np.r_[self.hiq,CAL_HI[free]]
        x0=np.clip(np.r_[q0,initial[free]],lo,hi)
        xr=self.x-np.log1p(self.d["rv"][i]/C)
        star=self.star(np.clip(xr,self.knots[3],self.knots[-4]))
        def unpack(v):
            c=fixed.copy(); c[free]=v[self.nq:]
            return v[:self.nq],c
        def residual(v):
            q,c=unpack(v)
            return ((self.predict(i,q,c,star)-yy)*wt)[calpix]
        # Absolute finite-difference steps avoid zero-relative-step issues
        # and subtraction noise in integrated pixel predictions.
        steps=np.r_[np.full(self.nq,1e-4),np.array([.002,.002,1e-4])[free]]
        def jac(v):
            cols=[]
            for j,h in enumerate(steps):
                a=v.copy(); b=v.copy()
                a[j]=min(v[j]+h,hi[j]); b[j]=max(v[j]-h,lo[j])
                cols.append((residual(a)-residual(b))/(a[j]-b[j]))
            return np.column_stack(cols)
        ans=least_squares(residual,x0,jac=jac,bounds=(lo,hi),x_scale="jac",ftol=1e-10,xtol=1e-10,gtol=1e-8,max_nfev=100)
        q,c=unpack(ans.x); pred,T=self.predict(i,q,c,star,components=True)
        r=(yy-pred)*wt
        grad=ans.jac.T@ans.fun
        boundlo=ans.x<=lo+1e-7; boundhi=ans.x>=hi-1e-7
        grad[(boundlo&(grad>0))|(boundhi&(grad<0))]=0.
        scaled=float(np.max(np.abs(grad)/np.maximum(np.linalg.norm(ans.jac,axis=0),1e-12)))
        rec=dict(i=int(i),night=int(self.d["seed"][i]),exposure=int(self.d["exposure"][i]),q=q.tolist(),
            calibration=c.tolist(),offset_kms=float(c[0]),stretch_kms=float(c[1]),resolution=float(self.R0*np.exp(c[2])),
            success=bool(ans.success and scaled<.05),optimizer_success=bool(ans.success),status=int(ans.status),
            scaled_projected_gradient=scaled,nfev=int(ans.nfev),
            nuisance_bounds=np.flatnonzero((boundlo|boundhi)[:self.nq]).tolist(),
            calibration_bounds=free[(boundlo|boundhi)[self.nq:]].tolist(),
            calibration_chi2_per_valid=float(np.mean(r[calpix]**2)),
            score_chi2=float(r[hold]@r[hold]),score_count=int(hold.sum()),
            score_squared_flux=float(np.sum((yy-pred)[hold]**2)))
        arr=dict(nominal_wavelength=(self.edges[i,:n]+self.edges[i,1:n+1])/2,
            corrected_wavelength=(self.native(i,c)[:-1]+self.native(i,c)[1:])/2,
            observed=yy,predicted=pred,telluric=T,hold=hold,valid=valid,standardized_residual=r)
        return rec,arr

def aggregate(rows):
    n=sum(r["score_count"] for r in rows)
    return dict(exposures=len(rows),successful=sum(r["success"] for r in rows),valid=n,
        chi2_per_valid=sum(r["score_chi2"] for r in rows)/n,
        rms_ppm=1e6*np.sqrt(sum(r["score_squared_flux"] for r in rows)/n),
        calibration_boundary_exposures=sum(bool(r["calibration_bounds"]) for r in rows))

def plots(M,results,summary,out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    modes=list(results)
    fig,ax=plt.subplots(2,1,figsize=(12,8),layout="constrained")
    names=[s["mode"] for s in summary]
    ax[0].bar(names,[s["balanced_score"] for s in summary]); ax[0].set_ylabel("Night-balanced held-out chi-square / pixel")
    for s in summary:
        ax[1].plot([r["night"] for r in s["by_night"]],[r["chi2_per_valid"] for r in s["by_night"]],".-",label=s["mode"])
    ax[1].set(xlabel="Night index",ylabel="Held-out chi-square / pixel"); ax[1].legend(ncol=2)
    ax[0].tick_params(axis="x",rotation=25)
    fig.savefig(out/"calibration_comparison.png",dpi=150); plt.close(fig)
    nights=np.unique(M.d["seed"])
    fig,ax=plt.subplots(3,len(nights),figsize=(15,10),squeeze=False,layout="constrained")
    for j,n in enumerate(nights):
        for mode in ("D2_offset","D3_offset_stretch","D5_resolution","D6_joint"):
            rr=[r for r in results[mode] if r["night"]==n]
            for k,key in enumerate(("offset_kms","stretch_kms","resolution")):
                ax[k,j].plot([r["exposure"] for r in rr],[r[key] for r in rr],".-",ms=3,label=mode)
                ax[k,j].set(xlabel="Source exposure index",ylabel=key,title=f"Night {n}" if k==0 else "")
        for k in range(3): ax[k,j].legend(fontsize=7)
    fig.savefig(out/"calibration_tracks.png",dpi=150); plt.close(fig)
    # Comparison uses identical validation exposures and score pixels.
    for n in nights:
        rr=[r for r in results["D0_nominal"] if r["night"]==n]; i=rr[len(rr)//2]["i"]
        data={}
        for mode in ("D0_nominal","D2_offset","D3_offset_stretch","D5_resolution","D6_joint"):
            with np.load(out/mode/f"exposure_{i:04d}"/"spectra.npz",allow_pickle=False) as z: data[mode]={k:z[k] for k in z.files}
        base=data["D0_nominal"]; w=base["nominal_wavelength"]
        x=np.linspace(M.knots[3],M.knots[-4],8*len(M.c)); st=M.star(x)
        stconv=gaussian_filter1d(st,1/(M.R0*SQ)/(x[1]-x[0]))
        for label,lims in (("full",(float(w.min()),float(w.max()))),("wiggles",(2267.8,2268.8)),("red_edge",(float(w.max()-.7),float(w.max())))):
            if lims[1]<w.min() or lims[0]>w.max(): continue
            fig,ax=plt.subplots(4,1,figsize=(14,10),sharex=True,layout="constrained")
            sw=np.exp(x)*(1+M.d["rv"][i]/C)
            ax[0].plot(sw,st,label="Fixed intrinsic star",lw=.7); ax[0].plot(sw,stconv,label="Nominal LSF broadened star",lw=1); ax[0].set(ylim=(0,2),ylabel="Stellar flux"); ax[0].legend()
            ax[1].plot(w,base["telluric"],label="Nominal",lw=.8); ax[1].plot(w,data["D6_joint"]["telluric"],label="Joint calibration",lw=.8); ax[1].set_ylabel("Pixel telluric transmission"); ax[1].legend()
            ax[2].plot(w,np.where(base["valid"],base["observed"],np.nan),color="k",label="Observed",lw=.8)
            for mode,z in data.items(): ax[2].plot(w,np.where(z["valid"],z["predicted"],np.nan),lw=.7,label=mode)
            ax[2].set_ylabel("Detector flux (normalized)"); ax[2].legend(ncol=3,fontsize=8)
            for mode in ("D0_nominal","D2_offset","D6_joint"):
                z=data[mode]; h=z["hold"]; ax[3].plot(w[h],z["standardized_residual"][h],".",ms=2,label=mode)
            ax[3].axhline(0,color="k",lw=.5); ax[3].set(xlim=lims,xlabel="Nominal observer vacuum nm",ylabel="Held-out residual / sigma"); ax[3].legend()
            fig.suptitle(f"Night {n} exposure {i} | fixed star, calibration-pixel nuisance fits")
            fig.savefig(out/f"night_{n}_{label}.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(len(nights),2,figsize=(15,9),squeeze=False,layout="constrained")
    for j,n in enumerate(nights):
        for k,mode in enumerate(("D0_nominal","D6_joint")):
            for t,r in enumerate([r for r in results[mode] if r["night"]==n]):
                with np.load(out/mode/f"exposure_{r['i']:04d}"/"spectra.npz",allow_pickle=False) as z:
                    h=z["hold"]; im=ax[j,k].scatter(z["nominal_wavelength"][h],np.full(h.sum(),t),c=z["standardized_residual"][h],s=2,vmin=-5,vmax=5,cmap="RdBu_r",rasterized=True)
            ax[j,k].set(title=f"Night {n}: {mode}",xlabel="Nominal vacuum nm",ylabel="Validation exposure")
            fig.colorbar(im,ax=ax[j,k],label="Residual / sigma")
    fig.savefig(out/"heldout_residual_comparison.png",dpi=150); plt.close(fig)

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True,help="Completed REAL01c directory")
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--training-per-night",type=int,default=5)
    p.add_argument("--resume",action="store_true"); a=p.parse_args(argv)
    if a.training_per_night<1: raise ValueError("Positive training sample size required")
    source=a.source.resolve(); out=a.output.resolve()
    if source==out or source in out.parents or out in source.parents: raise ValueError("Separate output required")
    settings=json.loads((source/"settings.json").read_text())
    sel=json.loads((source/"summary.json").read_text())["selected"]
    if not sel["eligible"] or sel["status"]!="stationarity_verified": raise ValueError("Require certified REAL01c winner")
    state=source/sel["name"]/"fit.npz"
    if sha(state)!=sel["fit_sha256"]: raise ValueError("Selected fit changed")
    old=Path(settings["source"]); manifest=old/"extraction_manifest.json"
    if sha(manifest)!=settings["manifest_sha256"]: raise ValueError("Source manifest changed")
    plan=json.loads(manifest.read_text()); cfg=plan["config"]; master=Path(plan["master"])
    if sha(master)!=plan["master_sha256"]: raise ValueError("Physical library changed")
    for path,digest in plan["input_sha256"].items():
        if sha(Path(path))!=digest: raise ValueError(f"Input changed: {path}")
    k=settings["segment"]; warm=old/f"selection_{k:02d}"/"selected_training.npz"
    if sha(warm)!=settings["warm_sha256"]: raise ValueError("Training normalization source changed")
    with np.load(warm,allow_pickle=False) as z: norm=float(z["normalization"])
    with np.load(state,allow_pickle=False) as z: knots,c,q=z["knots"],z["c"],z["q"]
    edges,d=load([Path(v) for v in plan["observations"]],cfg,k)
    oot=np.flatnonzero(d["weight"]==0)
    if edges.ndim==2: edges=edges[oot]
    d={k:v[oot] for k,v in d.items()}
    train,val,test,score=partitions(d["seed"],d["exposure"],d["weight"],d["y"].shape[1])
    for key,v in (("train",train),("validation",val),("reserved_test",test)):
        np.testing.assert_array_equal(settings[key],v)
    if len(q)!=len(d["seed"]): raise ValueError("Saved nuisance shape mismatch")
    M=Screen(edges,d,knots,c,norm,sel["spec"],master,cfg["oversampling"])
    nights=np.unique(d["seed"])
    sampled=[]
    for n in nights:
        ii=train[d["seed"][train]==n]
        sampled.extend(ii[np.unique(np.linspace(0,len(ii)-1,min(len(ii),a.training_per_night),dtype=int))].tolist())
    out.mkdir(parents=True,exist_ok=a.resume)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    meta=dict(version=1,source=str(source),source_summary_sha256=sha(source/"summary.json"),fit_sha256=sha(state),
        manifest_sha256=sha(manifest),source_settings_sha256=sha(source/"settings.json"),segment=k,selected_spec=sel["spec"],
        training_sample=sampled,validation=val.tolist(),bounds=[CAL_LO.tolist(),CAL_HI.tolist()],
        model_grid_points=len(M.x),stellar_padding_constant_fraction=M.padding_fraction,
        limitations="Conditional on REAL01c training-only star; no stellar refit. D1/D4 are training-sample medians, not joint optima. Log-linear wavelength-edge correction and Gaussian LSF. Constant stellar endpoint padding outside original spline domain. Reused validation partition, correlated pixel noise not calibrated. No planet.")
    if (out/"settings.json").exists():
        if json.loads((out/"settings.json").read_text())!=meta: raise ValueError("Resume settings changed")
    else: atomic_json(out/"settings.json",meta)
    checks=M.operator_checks([int(train[d["seed"][train]==n][0]) for n in nights],q)
    atomic_json(out/"operator_checks.json",checks)
    if max(r["rms_ppm"] for r in checks)>1 or max(r["max_ppm"] for r in checks)>5:
        raise RuntimeError("Fast detector quadrature failed 1 ppm RMS / 5 ppm max agreement check")
    print("Native quadrature checks passed",flush=True)
    def run(group,mode,i,free,fixed=None,cal0=None,q0=None):
        dest=out/group/f"exposure_{i:04d}"; dest.mkdir(parents=True,exist_ok=True)
        rp=dest/"result.json"; sp=dest/"spectra.npz"
        if rp.exists():
            rec=json.loads(rp.read_text())
            if sha(sp)!=rec["spectra_sha256"]: raise ValueError("Saved spectra changed")
            return rec
        if q0 is None:
            q0=np.median(q[train[d["seed"][train]==d["seed"][i]]],axis=0)
        rec,arr=M.fit(i,score,q0,free,fixed,cal0)
        np.savez_compressed(sp,**arr)
        rec.update(mode=mode,spectra_sha256=sha(sp)); atomic_json(rp,rec)
        print(json.dumps({key:v for key,v in rec.items() if key!="q"}),flush=True)
        return rec
    shared={}
    for n in nights:
        rr=[i for i in sampled if d["seed"][i]==n]; offsets=[]; resolutions=[]
        for i in rr:
            r=run("train_offset","D2_offset",i,(0,),q0=q[i])
            if r["success"]: offsets.append(r["offset_kms"])
            r=run("train_resolution","D5_resolution",i,(2,),q0=q[i])
            if r["success"]: resolutions.append(r["calibration"][2])
        if not offsets or not resolutions: raise RuntimeError(f"No successful training calibration for night {n}")
        shared[int(n)]=dict(offset_kms=float(np.median(offsets)),log_R_ratio=float(np.median(resolutions)),
            offset_success=len(offsets),resolution_success=len(resolutions),training_sample=len(rr))
    atomic_json(out/"night_calibration.json",shared)
    results={mode:[] for mode in ("D0_nominal","D1_night_offset","D2_offset","D3_offset_stretch","D4_night_resolution","D5_resolution","D6_joint")}
    for i in val:
        i=int(i); n=int(d["seed"][i]); r0=run("D0_nominal","D0_nominal",i,())
        results["D0_nominal"].append(r0)
        q0=np.asarray(r0["q"]); shared_n=shared[n]
        r1=run("D1_night_offset","D1_night_offset",i,(),fixed=[shared_n["offset_kms"],0,0],q0=q0)
        r2=run("D2_offset","D2_offset",i,(0,),cal0=[shared_n["offset_kms"],0,0],q0=q0)
        r3=run("D3_offset_stretch","D3_offset_stretch",i,(0,1),cal0=r2["calibration"],q0=r2["q"])
        r4=run("D4_night_resolution","D4_night_resolution",i,(),fixed=[0,0,shared_n["log_R_ratio"]],q0=q0)
        r5=run("D5_resolution","D5_resolution",i,(2,),cal0=[0,0,shared_n["log_R_ratio"]],q0=q0)
        r6=run("D6_joint","D6_joint",i,(0,1,2),cal0=[r3["calibration"][0],r3["calibration"][1],r5["calibration"][2]],q0=r3["q"])
        for r in (r1,r2,r3,r4,r5,r6): results[r["mode"]].append(r)
        atomic_json(out/"progress.json",results)
    summary=[]
    for mode,rows in results.items():
        by=[dict(night=int(n),**aggregate([r for r in rows if r["night"]==n])) for n in nights]
        summary.append(dict(mode=mode,pooled=aggregate(rows),by_night=by,balanced_score=float(np.mean([r["chi2_per_valid"] for r in by])),
            all_exposures_successful=all(r["success"] for r in rows)))
    atomic_json(out/"summary.json",dict(models=summary,night_calibration=shared,limitations=meta["limitations"]))
    plots(M,results,summary,out)
    print(json.dumps(summary,indent=2),flush=True)
    lock.close()

if __name__=="__main__": main()
