"""PLANET04a: improve shared nuisance spectra before fitting a planet.

Uses existing strict joint-calibration solver with fixed resolving power,
positive stellar basis mixing, and training-only atmosphere corrections.
No transit flux or planetary template is used.
"""
import argparse,json,fcntl,gc
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline
from scipy.optimize import lsq_linear
from .observational_resolution import inputs,smooth_basis
from .observational_joint_calibration import Model,regularization,optimize,validation,atlas
from .observational_calibration_screen import CAL_LO,CAL_HI
from .observational_extract import sha
from .observational_oot_diagnostics import atomic_json
from .observational_planet_tests import save

class SmoothedModel(Model):
    def __init__(self,*args,width,**kwargs):
        super().__init__(*args,**kwargs)
        self.fixed_resolution=True
        self.mix=smooth_basis(SimpleNamespace(n=self.ns,knots=self.sk),width)
        self.B=[(b@self.mix).tocsr() for b in self.B]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--resolution-result",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--width",type=float,default=2.)
    p.add_argument("--telluric-spacing",type=float,default=3.)
    p.add_argument("--hybrid-sigmas",nargs="+",type=float,default=[.3,1.])
    p.add_argument("--iterations",type=int,default=40)
    p.add_argument("--resume",action="store_true")
    p.add_argument("--preflight-exposure",type=int,help="Fit just this OOT training index at initial physical model; no joint fit")
    a=p.parse_args()
    if a.width<0 or min([a.telluric_spacing]+a.hybrid_sigmas)<=0 or a.iterations<1: raise ValueError("Invalid settings")
    edges,d,cfg,master,norm,spec,_,train,val,test,score,prov=inputs(a.source.resolve())
    root=a.resolution_result.resolve(); out=a.output.resolve()
    for path in (root,a.source.resolve()):
        if path==out or path in out.parents or out in path.parents: raise ValueError("Separate output required")
    settings=json.loads((root/"settings.json").read_text())
    for k,v in prov.items():
        if settings[k]!=v: raise ValueError("RES02 provenance differs")
    dest=root/f"width_{a.width:g}"
    rec=json.loads((dest/"result.json").read_text()); state=dest/"fit.npz"
    if not rec["eligible"] or rec["status"]!="stationarity_verified" or sha(state)!=rec["fit_sha256"]: raise ValueError("Require certified RES02")
    with np.load(state,allow_pickle=False) as f:
        knots,c,latent,q0=f["knots"],f["physical_coefficients"],f["latent_coefficients"],f["q"]
    os=settings["oversampling"]
    out.mkdir(parents=True,exist_ok=a.resume)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    meta=dict(version=2,preflight_exposure=a.preflight_exposure,**prov,resolution_fit_sha256=sha(state),width=a.width,oversampling=os,telluric_spacing=a.telluric_spacing,
        hybrid_sigmas=a.hybrid_sigmas,iterations=a.iterations,train=train.tolist(),validation=val.tolist(),
        limitations="OOT only. Fixed R, free offset/stretch. Combined PCHIP library split by dry/wet fractions before positive shared opacity multipliers. Reused validation partition. Strict existing REAL01e local and shared certification unchanged. Stellar basis mixing approximate, not a hard band limit.")
    sf=out/"settings.json"
    if sf.exists():
        if json.loads(sf.read_text())!=meta: raise ValueError("Resume settings changed")
    else: atomic_json(sf,meta)
    records=[]; parent=None
    for name,mode,sigma in [("physical","physical",1.)]+[(f"hybrid_sigma_{s:g}","hybrid",s) for s in a.hybrid_sigmas]:
        folder=out/name; folder.mkdir(exist_ok=True)
        rp=folder/"result.json"; sp=folder/"fit.npz"
        if rp.exists():
            result=json.loads(rp.read_text())
            if sha(sp)!=result["fit_sha256"]: raise ValueError("Completed fit changed")
            records.append(result)
            if name=="physical" and result["eligible"]:
                with np.load(sp,allow_pickle=False) as f: parent=(f["stellar_knots"],f["z"],f["q"])
            continue
        try:
            M=SmoothedModel(edges,d,knots,c,norm,spec,master,os,mode,spec["spacing"],a.telluric_spacing,width=a.width)
            if parent is not None:
                np.testing.assert_array_equal(M.sk,parent[0])
                z=np.r_[parent[1][:M.ns],np.zeros(M.nt)]; q=parent[2].copy()
            else:
                x=np.linspace(M.sk[3],M.sk[-4],8*M.ns)
                B=BSpline.design_matrix(x,M.sk,3)@M.mix
                y=BSpline(knots,c,3)(np.clip(x,knots[3],knots[-4]))
                ans=lsq_linear(B,y,bounds=(1e-4,20.),tol=1e-12,lsmr_tol=1e-12,max_iter=200)
                if not ans.success: raise RuntimeError("Warm stellar reprojection failed")
                z=np.r_[np.log(ans.x),np.zeros(M.nt)]
                q=np.zeros((len(d["seed"]),M.nq+3)); q[:,:M.nq]=q0
            L,relative=regularization(M,train,spec["lam"],spec["anchor"],sigma,10.)
            print("Starting",name,M.ns,M.nt,flush=True)
            if a.preflight_exposure is not None:
                i=a.preflight_exposure
                if i not in train: raise ValueError("Preflight exposure must belong to OOT training partition")
                M.check_id=i
                qi,r,A,Q=M.row(i,z,q[i],design=True)
                result=dict(status="local_preflight_passed",exposure=i,chi2_per_pixel=float(r@r/len(r)),parameters=qi.tolist(),design_shape=list(A.shape))
                atomic_json(out/"preflight.json",result); print(json.dumps(result),flush=True)
                lock.close(); return
            z,q,h,status=optimize(M,train,z,q,L,folder,a.iterations,a.resume)
            physical=M.mix@np.exp(z[:M.ns])
            save(sp,z=z,q=q,stellar_knots=M.sk,telluric_knots=M.tk,physical_coefficients=physical,
                relative_support=relative,mode=np.asarray(mode),ns=M.ns,nt0=M.nt0)
            v,rows,spectra=validation(M,z,q,val,score,train)
            atomic_json(folder/"validation_exposures.json",rows)
            # Existing atlas plots unblurred coefficient basis; pass the
            # effective physical coefficients and undo mixing for display.
            M.B=[sparse.csr_matrix(BSpline.design_matrix(M.x-np.log1p(rv/299792.458),M.sk,3)) for rv in d["rv"]]
            zp=z.copy(); zp[:M.ns]=np.log(physical)
            atlas(M,zp,q,train,rows,spectra,relative,folder,status)
            active=int(np.sum((z<=M.zlo+1e-8)|(z>=M.zhi-1e-8)))
            local_bounds=int(np.sum((q[train,:-1]<=M.ql[:-1]+1e-7)|(q[train,:-1]>=M.qh[:-1]-1e-7)))
            vbound=sum(r["calibration_bounds"]+r["atmosphere_bounds"] for r in rows)
            result=dict(name=name,mode=mode,hybrid_sigma=sigma,status=status,validation=v,terminal=h[-1],
                shared_bound_count=active,training_nuisance_bound_count=local_bounds,validation_bound_count=vbound,
                fit_sha256=sha(sp),eligible=status=="stationarity_verified" and active==0 and local_bounds==0 and vbound==0)
            atomic_json(rp,result)
            if name=="physical" and result["eligible"]: parent=(M.sk.copy(),z.copy(),q.copy())
        except (RuntimeError,ValueError,np.linalg.LinAlgError) as exc:
            result=dict(name=name,mode=mode,status="failed",error=str(exc),eligible=False)
            atomic_json(folder/"failure.json",result)
            if a.preflight_exposure is not None:
                atomic_json(out/"preflight.json",result); raise
        records.append(result); atomic_json(out/"progress.json",records); print(json.dumps(result),flush=True)
        if "M" in locals(): del M
        gc.collect()
    good=[r for r in records if r["eligible"]]
    atomic_json(out/"summary.json",dict(candidates=records,selected=min(good,key=lambda r:r["validation"]["balanced"]) if good else None,limitations=meta["limitations"]))
    scored=[r for r in records if "validation" in r]
    if scored:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig,ax=plt.subplots(1,2,figsize=(13,5),layout="constrained")
        ax[0].bar([r["name"] for r in scored],[r["validation"]["balanced"] for r in scored]); ax[0].tick_params(axis="x",rotation=20); ax[0].set_ylabel("Night-balanced held-out chi-square / pixel")
        for r in scored: ax[1].plot([n["night"] for n in r["validation"]["by_night"]],[n["chi2_per_valid"] for n in r["validation"]["by_night"]],".-",label=r["name"])
        ax[1].legend(); ax[1].set(xlabel="Night",ylabel="Held-out chi-square / pixel")
        fig.savefig(out/"comparison.png",dpi=150); plt.close(fig)
    lock.close()

if __name__=="__main__": main()
