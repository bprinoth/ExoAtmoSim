"""OOT-only stellar representation selection, no truth or planetary spectrum.

Independent validation and test exposures; telluric columns on held-out
exposures are estimated on disjoint calibration pixels. Synthetic independent
pixel noise only; correlated real data need a different blocking/likelihood.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from .config import Config
from .native_campaign import digest
from .native_extraction import load_segment
from .native_joint import Joint
from .observing.conditions import read_observing_conditions
from .observing.native_orders import vacuum
from .observing.native_pixel_forward import C,pixel_edges
from .observing.native_predictive import partitions,heldout
from .observing.native_profile import optimize_profile


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--campaign",type=Path,required=True)
    p.add_argument("--master",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--seeds",type=int,nargs="+",default=[4,5])
    p.add_argument("--segment",type=int,default=16)
    p.add_argument("--window-nm",type=float,nargs=2,required=True)
    p.add_argument("--spacings",type=float,nargs="+")
    p.add_argument("--penalties",type=float,nargs="+",default=[100,10,1,.1,.01,.001])
    p.add_argument("--iterations",type=int,default=80)
    p.add_argument("--oversampling",type=float,default=80)
    p.add_argument("--tol",type=float,default=.005)
    a=p.parse_args()
    if not np.isfinite(a.penalties).all() or min(a.penalties)<=0 or a.iterations<1 or a.tol<=0:
        p.error("Invalid candidate settings")
    arrays={k:[] for k in ("y","sigma","valid","rv","am","seed","exposure")}
    edges=None; R=None; vsini=None
    for seed in sorted(a.seeds):
        root=a.campaign/f"seed_{seed:04d}"
        w,y,s,g,m=load_segment(root,"N5_noisy_planet",a.segment)
        if m["master_sha256"]!=digest(a.master): raise ValueError("Master mismatch")
        if digest(root/"source_config")!=m["source_config_sha256"]: raise ValueError("Config mismatch")
        v=Config.from_file(root/"source_config").get_float("vsini",0.)
        rv=np.atleast_1d(np.genfromtxt(root/"rv_kms.csv",names=True,delimiter=","))
        cond=read_observing_conditions(root/"observing_conditions.ecsv")
        if len(rv)!=len(y) or len(cond)!=len(y) or not np.array_equal(rv["source_exposure"],m["source_exposures"]) or not np.allclose(rv["mid_jd_utc"],cond["midpoint_jd_utc"],rtol=0,atol=1e-8): raise ValueError("Geometry mismatch")
        ix=np.flatnonzero((vacuum(w,m["wavelength_medium"])>=a.window_nm[0])&(vacuum(w,m["wavelength_medium"])<=a.window_nm[1]))
        if len(ix)<8 or np.any(np.diff(ix)!=1): raise ValueError("Invalid window")
        e=vacuum(pixel_edges(w),m["wavelength_medium"])[ix[0]:ix[-1]+2]
        if edges is None: edges=e; R=float(m["resolution"]); vsini=v
        elif not np.array_equal(e,edges) or R!=float(m["resolution"]) or v!=vsini: raise ValueError("Incompatible epochs")
        oot=np.flatnonzero(rv["transit_weight"]==0)
        for k,z in dict(y=y[oot][:,ix],sigma=s[oot][:,ix],valid=g[oot][:,ix],rv=rv["rvstar_observer_kms"][oot],am=np.asarray(cond["airmass"])[oot],seed=np.full(len(oot),seed),exposure=rv["source_exposure"][oot]).items(): arrays[k].append(z)
    d={k:np.concatenate(v) for k,v in arrays.items()}
    # Measured rotation informs candidate grid, not a stellar template.
    # Retain resolution-based fine candidates even for fast rotators.
    inst=C/R
    spacings=a.spacings if a.spacings is not None else sorted(set([round(inst/3,2),round(inst/2,2),round(min(inst,max(inst/2,vsini/4)),2)]))
    if not np.isfinite(spacings).all() or min(spacings)<=0: p.error("Invalid spacing")
    train,val,test,score=partitions(d["seed"],d["exposure"],np.zeros(len(d["seed"])),d["y"].shape[1])
    norm=float(np.median(d["y"][train][d["valid"][train]]))
    a.output.mkdir(parents=True,exist_ok=False)
    report=dict(vsini_kms=vsini,resolution=R,spacings=spacings,penalties=sorted(set(a.penalties),reverse=True),normalization=norm,train_ids=train.tolist(),validation_ids=val.tolist(),test_ids=test.tolist(),exposure_seed=d["seed"].tolist(),source_exposure=d["exposure"].tolist(),candidates=[],limitations="Within-epoch OOT exposure holdouts, independent synthetic pixel noise. No truth, planet model or in-transit flux used in fitting or selection. Candidate grid heuristic, not universal optimum.")
    def save():
        (a.output/"selection.json").write_text(json.dumps(report,indent=2))
    save()
    best=None
    for spacing in spacings:
        J=Joint(edges,R,d["rv"],d["y"],d["sigma"],d["valid"].copy(),d["am"],a.master,spacing,a.oversampling,1e-6)
        J.norm=norm; J.y=np.where(J.g,d["y"]/norm,0.)
        J.sig=np.maximum(d["sigma"]/norm,1e-6); J.w=np.zeros_like(J.y); J.w[J.g]=1/J.sig[J.g]
        sig=J.sig.copy(); weights=J.w.copy()
        c=np.ones(J.n); q=np.zeros((len(d["seed"]),2))
        parent=None
        for lam in report["penalties"]:
            rec=dict(spacing_kms=spacing,penalty=lam,parent_penalty=parent,coefficients=J.n,history=[])
            report["candidates"].append(rec)
            ci=c.copy(); qi=q.copy()
            try:
                stages=[(.01,max(lam,100.)),(.001,max(lam,100.)),(1e-6,max(lam,100.))] if parent is None else []
                if not stages or stages[-1][1]!=lam: stages.append((1e-6,lam))
                for floor,pen in stages:
                    J.sig=np.maximum(sig,floor); J.w=np.where(J.g,1/J.sig,0.)
                    ci,qi,h=optimize_profile(J,train,ci,qi,pen,a.iterations,"selection",tol=a.tol)
                    rec["history"].append(dict(floor=floor,penalty=pen,iterations=h))
                    if h[-1]["status"]!="stationarity_verified": raise RuntimeError("Uncertified continuation stage")
                J.sig=sig.copy(); J.w=weights.copy()
                if ci.min()<=1.01e-4 or ci.max()>=19.99: raise RuntimeError("Coefficient near boundary")
                # Only certified training fits may initialize a later candidate.
                c,q,parent=ci.copy(),qi.copy(),lam
                v,_=heldout(J,val,ci,qi,score)
                rec.update(status="stationarity_verified",validation=v)
                if best is None or v["chi2_per_valid"]<best[0]:
                    best=(v["chi2_per_valid"],spacing,lam,ci.copy(),qi.copy())
                    np.savez_compressed(a.output/"selected_training.npz",stellar_knots=J.knots,stellar_coefficients=ci,log_columns=qi,normalization=norm,spacing=spacing,penalty=lam)
            except (RuntimeError,ValueError,np.linalg.LinAlgError) as exc:
                rec.update(status="failed",error=str(exc))
            finally:
                J.sig=sig.copy(); J.w=weights.copy()
                save()
            print(json.dumps({k:v for k,v in rec.items() if k!="history"}),flush=True)
        del J
    if best is None: raise RuntimeError("No certified candidate")
    _,spacing,lam,c,q=best
    J=Joint(edges,R,d["rv"],d["y"],d["sigma"],d["valid"].copy(),d["am"],a.master,spacing,a.oversampling,1e-6)
    J.norm=norm; J.y=np.where(J.g,d["y"]/norm,0.)
    J.sig=np.maximum(d["sigma"]/norm,1e-6); J.w=np.zeros_like(J.y); J.w[J.g]=1/J.sig[J.g]
    result,_=heldout(J,test,c,q,score)
    report.update(selected_spacing_kms=spacing,selected_penalty=lam,heldout_test=result)
    save()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(8,5),layout="constrained")
    for spacing in spacings:
        rows=[r for r in report["candidates"] if r["spacing_kms"]==spacing and r["status"]=="stationarity_verified"]
        if rows: ax.plot([r["penalty"] for r in rows],[r["validation"]["chi2_per_valid"] for r in rows],"o-",label=f"{spacing:g} km/s")
    ax.set(xscale="log",xlabel="Stellar curvature penalty",ylabel="Validation chi-square / valid pixels")
    ax.legend(); fig.savefig(a.output/"selection.png",dpi=160); plt.close(fig)
    print(json.dumps(dict(selected_spacing_kms=best[1],selected_penalty=lam,heldout_test=result)),flush=True)

if __name__=="__main__": main()
