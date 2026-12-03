"""Optimize segment selection using OOT cross-validation, not an RM model.

Only OOT RVs enter the selection score. Transparency is a detector-wide
proxy, not a measure of contamination of individual stellar lines.
"""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from ..config import Config
from .extract import combine, write_csv, read_segment
from scipy.ndimage import gaussian_filter1d


def orbit(t, period, ecc, omega_deg, k_ms):
    w=np.deg2rad(omega_deg)
    f=np.pi/2-w
    E0=2*np.arctan2(np.sqrt(1-ecc)*np.sin(f/2),np.sqrt(1+ecc)*np.cos(f/2))
    M=(E0-ecc*np.sin(E0)+2*np.pi*t/period+np.pi)%(2*np.pi)-np.pi
    E=M.copy()
    for _ in range(100):
        step=(E-ecc*np.sin(E)-M)/(1-ecc*np.cos(E))
        E-=step
        if np.max(abs(step))<1e-12:break
    else:raise ValueError("Kepler solver did not converge")
    f=2*np.arctan2(np.sqrt(1+ecc)*np.sin(E/2),np.sqrt(1-ecc)*np.cos(E/2))
    return k_ms*(np.cos(f+w)+ecc*np.cos(w))


def stats(rr):
    v=np.array([r["residual"] for r in rr])
    e=np.array([r["error_ms"] for r in rr])
    scatter=np.std(v,ddof=1)
    floor=np.sqrt(max(0.,scatter**2-np.mean(e**2)))
    weights=1/(e**2+floor**2)
    return float(np.average(v,weights=weights)),float(floor),float(scatter),float(np.median(e))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True,help="Existing multi_master directory")
    p.add_argument("--config",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--min-coverage",type=float,default=.8)
    p.add_argument("--min-oot",type=int,default=8)
    p.add_argument("--night",type=Path,help="Native spectra for information-weighted telluric proxy")
    p.add_argument("--seed",type=int,default=42)
    args=p.parse_args()
    if not 0<args.min_coverage<=1 or args.min_oot<5:p.error("Invalid coverage or OOT minimum")
    cfg=Config.from_file(args.config)
    P,e,w,K=[cfg.get_float(k) for k in ("P","ecc","omega","K")]
    if e==0 and not np.isfinite(w):w=90.
    if not np.isfinite([P,e,w,K]).all() or P<=0 or not 0<=e<1 or K<0:raise ValueError("Invalid orbital parameters")
    settings=json.loads((args.input/"settings.json").read_text())
    tc=float(settings["mid_transit"])
    cfg_tc=cfg.get_float("Tc")
    expected=cfg_tc+round((tc-cfg_tc)/P)*P
    if abs(expected-tc)>1e-6 or abs(cfg.get_float("T14")-settings["duration_hours"])>1e-6:
        raise ValueError("Config timing differs from extraction; regenerate OOT master first")
    with (args.input/"segments.csv").open() as f:raw=list(csv.DictReader(f))
    rows=[]; all_epochs=sorted({int(r["native_index"]) for r in raw})
    oot_epochs=sorted({int(r["native_index"]) for r in raw if r["out_of_transit"].lower()=="true"})
    if len(oot_epochs)<args.min_oot+1:raise ValueError("Insufficient independent OOT epochs for selection")
    for r in raw:
        if r["included"].lower()!="true" or r["status"]!="ok":continue
        row=dict(r)
        for k in ("rv_ms","error_ms","bjd","transparent_fraction"): 
            try:row[k]=float(r[k])
            except (ValueError,TypeError):row[k]=np.nan
        if not np.isfinite([row["rv_ms"],row["error_ms"],row["bjd"]]).all() or row["error_ms"]<=0:continue
        row["exposure"]=int(r["native_index"]);row["native_index"]=row["exposure"]
        row["oot"]=r["out_of_transit"].lower()=="true"
        rows.append(row)
    if len({(r["segment"],r["exposure"]) for r in rows})!=len(rows):raise ValueError("Duplicate segment/epoch")
    orbital=orbit(np.array([r["bjd"]-tc for r in rows]),P,e,w,K*1000)
    for r,v in zip(rows,orbital):r["residual"]=r["rv_ms"]-v
    segments=sorted({r["segment"] for r in rows})
    groups={s:[r for r in rows if r["segment"]==s] for s in segments}
    # Estimate telluric overlap using smoothed OOT stellar spectra only.
    # This is an approximate information proxy, not the master likelihood Hessian.
    if args.night is not None:
        folders={int(p.name.split("_")[-1]):p for p in (args.night/"native").glob("exposure_*") if p.is_dir() and p.name.split("_")[-1].isdigit()}
        for r in rows:
            if not r["oot"]:continue
            wave,flux,sigma,mask,transmission,_,_=read_segment(folders[r["exposure"]]/(r["segment"]+".npz"),float(settings.get("transmission",0)))
            edge=int(settings.get("edge_pixels",0))
            if edge:mask[:edge]=False;mask[-edge:]=False
            good=np.flatnonzero(mask)
            if len(good)<100:raise ValueError("Insufficient pixels for telluric information proxy")
            # Differentiate only contiguous valid runs; never bridge masked gaps.
            numerator=denominator=0.
            for run in np.split(good,np.flatnonzero(np.diff(good)>1)+1):
                if len(run)<9:continue
                x=np.log(wave[run])
                if not (np.all(np.diff(x)>0) or np.all(np.diff(x)<0)):continue
                derivative=np.gradient(gaussian_filter1d(flux[run],2),x)
                info=(derivative/sigma[run])**2
                info=info[3:-3];trans=transmission[run][3:-3]
                numerator+=np.sum(info*np.clip(trans,0,1)**2)
                denominator+=np.sum(info)
            if not np.isfinite(denominator) or denominator<=0:raise ValueError("No spectral information")
            r["info_transparency"]=float(numerator/denominator)
    else:
        for r in rows:r["info_transparency"]=r["transparent_fraction"]
    def train(held=None):
        out={}
        for s,rr in groups.items():
            oo=[r for r in rr if r["oot"] and r["exposure"]!=held]
            if len(oo)<args.min_oot or len(rr)/len(all_epochs)<args.min_coverage:continue
            trans=[r["info_transparency"] for r in oo if np.isfinite(r["info_transparency"])]
            if len(trans)!=len(oo):continue
            offset,floor,scatter,err=stats(oo)
            out[s]=dict(offset=offset,floor=floor,scatter=scatter,error=err,
                        transparency=float(np.median(trans)),ratio=scatter/err,n_oot=len(oo))
        # Pairwise differences cancel any epoch-common stellar/calibration RV.
        # Fit nonnegative independent excess variances to pair variances.
        from scipy.optimize import lsq_linear
        ss=sorted(out);design=[];target=[]
        for j,a in enumerate(ss):
            aa={r["exposure"]:r for r in groups[a] if r["oot"] and r["exposure"]!=held}
            for k in range(j+1,len(ss)):
                b=ss[k];bb={r["exposure"]:r for r in groups[b] if r["oot"] and r["exposure"]!=held}
                ids=sorted(aa.keys()&bb.keys())
                if len(ids)<args.min_oot:continue
                diff=np.array([aa[i]["rv_ms"]-bb[i]["rv_ms"] for i in ids])
                noise=np.mean([aa[i]["error_ms"]**2+bb[i]["error_ms"]**2 for i in ids])
                row=np.zeros(len(ss));row[j]=row[k]=1
                design.append(row);target.append(np.var(diff,ddof=1)-noise)
        if len(ss)<3 or not design or np.linalg.matrix_rank(design)<len(ss):
            raise ValueError("Insufficient OOT pair overlap to identify segment noise")
        variance=lsq_linear(np.asarray(design),np.asarray(target),bounds=(0,np.inf)).x
        for s,v in zip(ss,variance):
            out[s]["raw_floor"]=out[s]["floor"]
            out[s]["floor"]=float(np.sqrt(v))
            out[s]["ratio"]=float(np.hypot(out[s]["error"],out[s]["floor"])/out[s]["error"])
        return out
    full=train()
    folds={i:train(i) for i in oot_epochs}
    def select(info,threshold,ratio):
        return sorted(s for s,q in info.items() if q["transparency"]>=threshold and q["ratio"]<=ratio)
    def score(threshold,ratio,weighted,power):
        residuals=[]
        counts=[]
        for i,info in folds.items():
            ss=select(info,threshold,ratio)
            rr=[r for s in ss for r in groups[s] if r["exposure"]==i and r["oot"]]
            if len(rr)<3:return np.inf,0,None
            v=np.array([r["residual"]-info[r["segment"]]["offset"] for r in rr])
            weight=np.array([max(.05,info[r["segment"]]["transparency"])**power/(r["error_ms"]**2+(info[r["segment"]]["floor"] if weighted else 0)**2) for r in rr])
            residuals.append(np.average(v,weights=weight));counts.append(len(rr))
        return float(np.sqrt(np.mean(np.square(residuals)))),min(counts),np.asarray(residuals)**2
    trials=[]
    for threshold in (0.,.5,.7,.85):
        for ratio in (1.5,2.,2.5,3.,4.,np.inf):
            for weighted in (False,True):
                chosen=select(full,threshold,ratio)
                if len(chosen)<3:continue
                for power in (0.,1.,2.):
                    rms,count,loss=score(threshold,ratio,weighted,power)
                    trials.append(dict(min_transparency=threshold,max_scatter_ratio=ratio,empirical_weighting=weighted,telluric_power=power,
                                       cv_rms_ms=rms,min_validation_segments=count,n_selected=len(chosen),loss=loss))
    valid=[r for r in trials if np.isfinite(r["cv_rms_ms"])]
    if not valid:raise ValueError("No candidate has adequate OOT validation coverage")
    minimum=min(valid,key=lambda r:r["cv_rms_ms"])
    # Paired one-standard-error heuristic: prefer retention when gains are uncertain.
    for trial in valid:
        delta=trial["loss"]-minimum["loss"]
        trial["paired_excess_mse"]=float(np.mean(delta))
        trial["paired_se_mse"]=float(np.std(delta,ddof=1)/np.sqrt(len(delta)))
    acceptable=[r for r in valid if r["paired_excess_mse"]<=r["paired_se_mse"]+1e-10]
    best=min(acceptable,key=lambda r:(-r["n_selected"],not r["empirical_weighting"],r["telluric_power"],r["cv_rms_ms"]))
    rng=np.random.default_rng(args.seed)
    losses=np.stack([r["loss"] for r in valid]);wins=np.zeros(len(valid),int)
    for _ in range(500):
        idx=rng.integers(0,len(oot_epochs),len(oot_epochs));wins[np.argmin(losses[:,idx].mean(axis=1))]+=1
    for trial,n in zip(valid,wins):trial["bootstrap_win_fraction"]=float(n/500)
    for trial in trials:trial.pop("loss")
    selected=select(full,best["min_transparency"],best["max_scatter_ratio"])
    args.output.mkdir(parents=True,exist_ok=False)
    write_csv(args.output/"optimizer_grid.csv",sorted(trials,key=lambda r:r["cv_rms_ms"]))
    quality=[]
    for s in segments:
        q=full.get(s,{})
        quality.append(dict(segment=s,selected=s in selected,coverage=len(groups[s])/len(all_epochs),fold_selection_fraction=float(np.mean([s in select(info,best["min_transparency"],best["max_scatter_ratio"]) for info in folds.values()])),**q))
    write_csv(args.output/"segment_quality.csv",quality)
    def reassemble(label,ss,weighted,power=0.):
        rr=[]
        for r in rows:
            if r["segment"] not in ss:continue
            q=dict(r);q["formal_error_ms"]=q["error_ms"]
            if weighted:q["error_ms"]=float(np.hypot(q["error_ms"],full[r["segment"]]["floor"]))
            if power:q["error_ms"]/=max(.05,full[r["segment"]]["transparency"])**(power/2)
            rr.append(q)
        if not rr:return None
        epochs,rv,err,cov,offsets=combine(rr,len(all_epochs))
        out=args.output/label;out.mkdir()
        times={r["exposure"]:r["bjd"] for r in rr}
        write_csv(out/"combined.csv",[dict(native_index=i,bjd=times[i],hours_from_mid=(times[i]-tc)*24,
                      rv_ms=v,error_ms=u,n_segments=sum(r["exposure"]==i for r in rr)) for i,v,u in zip(epochs,rv,err)])
        np.save(out/"covariance_ms2.npy",cov)
        (out/"selection.json").write_text(json.dumps(dict(segments=ss,empirical_weighting=weighted,telluric_power=power,offsets=offsets),indent=2))
        return epochs,rv,err
    baseline=reassemble("all_formal",segments,False)
    weighted=reassemble("all_empirical",sorted(full),True)
    optimized=reassemble("optimized",selected,best["empirical_weighting"],best["telluric_power"])
    for detector in sorted({s.split("_")[0] for s in selected}):
        reassemble(detector,[s for s in selected if s.startswith(detector+"_")],best["empirical_weighting"],best["telluric_power"])
    for s in selected:
        reassemble("without_"+s,[j for j in selected if j!=s],best["empirical_weighting"],best["telluric_power"])
    (args.output/"summary.json").write_text(json.dumps(dict(best=best,minimum_cv=minimum,selected=selected,oot_epochs=oot_epochs,telluric_metric="smoothed OOT observed gradient weighted T squared" if args.night else "pixel fraction fallback",
          warning="Selection CV is not independent validation: OOT spectra share master templates and the grid is optimized on these same epochs. Formal covariance omits shared systematics."),indent=2))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    times={r["exposure"]:r["bjd"] for r in rows}
    def display_series(result):
        epochs,v,u=result
        t=np.array([times[i]-tc for i in epochs])
        residual=v-orbit(t,P,e,w,K*1000)
        oot=np.isin(epochs,oot_epochs)
        if not np.any(oot):raise ValueError("No OOT points for plotting zero point")
        return t*24,residual-np.mean(residual[oot]),u
    def decorate(a):
        h=settings["duration_hours"]/2
        a.axvspan(-h,h,alpha=.10,color="tab:blue")
        for contact in (-h,0,h):a.axvline(contact,ls="--",color=".5",lw=.8)
        a.axhline(0,color=".6",lw=.7)
        a.set_ylabel("Orbit-subtracted RV [m/s]")
    datasets=[(baseline,"All formal"),(weighted,"Eligible empirical"),(optimized,"Optimized")]
    series=[(display_series(result),label) for result,label in datasets]
    fig,ax=plt.subplots(3,1,sharex=True,sharey=True,figsize=(10,9))
    for a,((t,v,u),label) in zip(ax,series):
        a.errorbar(t,v,yerr=u,fmt=".",label=f"{label} | median error {np.median(u):.1f} m/s")
        decorate(a);a.legend()
    ax[-1].set_xlabel("Hours from mid-transit")
    fig.tight_layout();fig.savefig(args.output/"comparison.png",dpi=150)
    limits=ax[0].get_ylim();plt.close(fig)
    fig,a=plt.subplots(figsize=(11,5))
    for (t,v,u),label in series:
        a.errorbar(t,v,yerr=u,fmt=".-",alpha=.65,lw=.7,label=label)
    decorate(a);a.set_ylim(limits);a.legend()
    a.set_xlabel("Hours from mid-transit")
    fig.tight_layout();fig.savefig(args.output/"overlay.png",dpi=150);plt.close(fig)
    detectors=[]
    for detector in sorted({s.split("_")[0] for s in selected}):
        folder=args.output/detector
        with (folder/"combined.csv").open() as f:rr=list(csv.DictReader(f))
        detectors.append((detector,display_series(([int(r["native_index"]) for r in rr],
            np.array([float(r["rv_ms"]) for r in rr]),np.array([float(r["error_ms"]) for r in rr])))))
    if detectors:
        fig,axes=plt.subplots(len(detectors),1,sharex=True,sharey=True,figsize=(10,3*len(detectors)),squeeze=False)
        ot,ov,ou=series[-1][0]
        for a,(label,(t,v,u)) in zip(axes[:,0],detectors):
            a.errorbar(t,v,yerr=u,fmt=".",label=label)
            a.plot(ot,ov,color="k",alpha=.55,lw=1,label="Optimized all detectors")
            decorate(a);a.legend()
        axes[-1,0].set_xlabel("Hours from mid-transit")
        fig.tight_layout();fig.savefig(args.output/"detectors.png",dpi=150);plt.close(fig)
    print("Selected:",selected,"CV RMS:",best["cv_rms_ms"],flush=True)


if __name__=="__main__":
    main()
