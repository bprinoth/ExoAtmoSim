"""Conditional RES02b screen: no stellar refit, fixed Gaussian LSF."""
import argparse,json,fcntl
from pathlib import Path
import numpy as np
from .observational_resolution import inputs
from .observational_calibration_screen import Screen,aggregate
from .observational_oot_diagnostics import atomic_json
from .observational_extract import sha

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--resolution-result",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--width",type=float,default=2.)
    p.add_argument("--resume",action="store_true")
    a=p.parse_args()
    edges,d,cfg,master,norm,spec,start,train,val,test,score,prov=inputs(a.source.resolve())
    root=a.resolution_result.resolve(); out=a.output.resolve()
    for r in (root,a.source.resolve()):
        if r==out or r in out.parents or out in r.parents: raise ValueError("Separate output required")
    settings=json.loads((root/"settings.json").read_text())
    for k,v in prov.items():
        if settings[k]!=v: raise ValueError("RES02 provenance differs")
    dest=root/f"width_{a.width:g}"
    rec=json.loads((dest/"result.json").read_text()); state=dest/"fit.npz"
    if not rec["eligible"] or rec["status"]!="stationarity_verified" or sha(state)!=rec["fit_sha256"]: raise ValueError("Require certified RES02 candidate")
    with np.load(state,allow_pickle=False) as f:
        knots,c,q=f["knots"],f["physical_coefficients"],f["q"]
    M=Screen(edges,d,knots,c,norm,spec,master,settings["oversampling"])
    out.mkdir(parents=True,exist_ok=a.resume)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    meta=dict(version=1,**prov,resolution_fit_sha256=sha(state),width=a.width,oversampling=settings["oversampling"],validation=val.tolist(),limitations="Fixed smoothed stellar spectrum, fixed R, reused validation; conditional calibration screen, not joint extraction. Screen uses original REAL01d nuisance acceptance (scaled gradient <0.05), not strict REAL01e certification.")
    sf=out/"settings.json"
    if sf.exists():
        if json.loads(sf.read_text())!=meta: raise ValueError("Resume settings changed")
    else: atomic_json(sf,meta)
    checks=M.operator_checks([int(train[d["seed"][train]==n][0]) for n in np.unique(d["seed"])],q)
    atomic_json(out/"operator_checks.json",checks)
    if max(r["rms_ppm"] for r in checks)>1 or max(r["max_ppm"] for r in checks)>5: raise RuntimeError("Quadrature consistency failed")
    modes=[("nominal",()),("offset",(0,)),("offset_stretch",(0,1))]
    results={name:[] for name,_ in modes}
    for i in val:
        i=int(i); q0=np.median(q[train[d["seed"][train]==d["seed"][i]]],axis=0); cal=np.zeros(3)
        for name,free in modes:
            folder=out/name/f"exposure_{i:04d}"; folder.mkdir(parents=True,exist_ok=True)
            rp=folder/"result.json"; sp=folder/"spectra.npz"
            if rp.exists():
                row=json.loads(rp.read_text())
                if sha(sp)!=row["spectra_sha256"]: raise ValueError("Checkpoint changed")
            else:
                row,arr=M.fit(i,score,q0,free,cal0=cal)
                np.savez_compressed(sp,**arr); row["spectra_sha256"]=sha(sp); atomic_json(rp,row)
            results[name].append(row)
            q0=np.asarray(row["q"]); cal=np.asarray(row["calibration"])
            print(name,json.dumps(row),flush=True)
        atomic_json(out/"progress.json",results)
    nights=np.unique(d["seed"]); summary=[]
    for name,rows in results.items():
        by=[dict(night=int(n),**aggregate([r for r in rows if r["night"]==n])) for n in nights]
        summary.append(dict(mode=name,pooled=aggregate(rows),by_night=by,balanced_score=float(np.mean([r["chi2_per_valid"] for r in by])),all_exposures_successful=all(r["success"] for r in rows)))
    atomic_json(out/"summary.json",dict(models=summary,limitations=meta["limitations"]))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,2,figsize=(12,5),layout="constrained")
    ax[0].bar([r["mode"] for r in summary],[r["balanced_score"] for r in summary]); ax[0].set_ylabel("Night-balanced held-out chi-square / pixel")
    for r in summary: ax[1].plot([n["night"] for n in r["by_night"]],[n["chi2_per_valid"] for n in r["by_night"]],".-",label=r["mode"])
    ax[1].legend(); ax[1].set(xlabel="Night",ylabel="Held-out chi-square / pixel"); fig.savefig(out/"comparison.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(2,len(nights),figsize=(14,6),squeeze=False,layout="constrained")
    for j,n in enumerate(nights):
        for name in ("offset","offset_stretch"):
            rr=[r for r in results[name] if r["night"]==n]
            for k,key in enumerate(("offset_kms","stretch_kms")):
                ax[k,j].plot([r["exposure"] for r in rr],[r[key] for r in rr],".-",label=name); ax[k,j].set(xlabel="Exposure",ylabel=key,title=f"Night {n}"); ax[k,j].legend()
    fig.savefig(out/"calibration_tracks.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(len(nights),3,figsize=(17,3*len(nights)),squeeze=False,layout="constrained")
    for j,n in enumerate(nights):
        for k,(name,_) in enumerate(modes):
            for t,r in enumerate([r for r in results[name] if r["night"]==n]):
                with np.load(out/name/f"exposure_{r['i']:04d}"/"spectra.npz") as f:
                    h=f["hold"]; im=ax[j,k].scatter(f["nominal_wavelength"][h],np.full(h.sum(),t),c=f["standardized_residual"][h],s=2,vmin=-5,vmax=5,cmap="RdBu_r")
            ax[j,k].set(title=f"Night {n}: {name}",xlabel="Nominal vacuum nm",ylabel="Validation exposure"); fig.colorbar(im,ax=ax[j,k])
    fig.savefig(out/"residual_maps.png",dpi=150); plt.close(fig)
    for n in nights:
        rr=[r for r in results["nominal"] if r["night"]==n]; i=rr[len(rr)//2]["i"]
        for label,lim in (("full",None),("wiggles",(2267.8,2268.8))):
            fig,ax=plt.subplots(4,1,figsize=(14,10),sharex=True,layout="constrained")
            x=np.linspace(knots[3],knots[-4],8*len(c))
            ax[0].plot(np.exp(x)*(1+d["rv"][i]/299792.458),M.star(x)); ax[0].set_ylabel("Fixed intrinsic star")
            for name,_ in modes:
                with np.load(out/name/f"exposure_{i:04d}"/"spectra.npz") as f:
                    w=f["nominal_wavelength"]; g=f["valid"]; h=f["hold"]
                    ax[1].plot(w[g],f["telluric"][g],label=name)
                    if name=="nominal": ax[2].plot(w[g],f["observed"][g],color="k",label="Observed")
                    ax[2].plot(w[g],f["predicted"][g],label=name)
                    ax[3].plot(w[h],f["standardized_residual"][h],".",ms=2,label=name)
            for k,y in enumerate(("Fixed intrinsic star","Pixel telluric transmission","Detector flux","Held-out residual / sigma")):
                ax[k].set_ylabel(y)
                if k: ax[k].legend()
            ax[3].set_xlabel("Nominal observer vacuum nm"); ax[3].set_xlim(lim if lim else (float(w.min()),float(w.max())))
            fig.savefig(out/f"night_{n}_{label}.png",dpi=150); plt.close(fig)
    lock.close()

if __name__=="__main__": main()
