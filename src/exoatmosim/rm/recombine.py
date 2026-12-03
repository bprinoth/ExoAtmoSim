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
from .extract import combine, write_csv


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
    def train(held=None):
        out={}
        for s,rr in groups.items():
            oo=[r for r in rr if r["oot"] and r["exposure"]!=held]
            if len(oo)<args.min_oot or len(rr)/len(all_epochs)<args.min_coverage:continue
            trans=[r["transparent_fraction"] for r in oo if np.isfinite(r["transparent_fraction"])]
            if len(trans)!=len(oo):continue
            offset,floor,scatter,err=stats(oo)
            out[s]=dict(offset=offset,floor=floor,scatter=scatter,error=err,
                        transparency=float(np.median(trans)),ratio=scatter/err,n_oot=len(oo))
        return out
    full=train()
    folds={i:train(i) for i in oot_epochs}
    def select(info,threshold,ratio):
        return sorted(s for s,q in info.items() if q["transparency"]>=threshold and q["ratio"]<=ratio)
    def score(threshold,ratio,weighted):
        residuals=[]
        counts=[]
        for i,info in folds.items():
            ss=select(info,threshold,ratio)
            rr=[r for s in ss for r in groups[s] if r["exposure"]==i and r["oot"]]
            if len(rr)<3:return np.inf,0
            v=np.array([r["residual"]-info[r["segment"]]["offset"] for r in rr])
            weight=np.array([1/(r["error_ms"]**2+(info[r["segment"]]["floor"] if weighted else 0)**2) for r in rr])
            residuals.append(np.average(v,weights=weight));counts.append(len(rr))
        return float(np.sqrt(np.mean(np.square(residuals)))),min(counts)
    trials=[]
    for threshold in (0.,.5,.7,.8,.85,.9,.95):
        for ratio in (1.5,2.,2.5,3.,4.,np.inf):
            for weighted in (False,True):
                chosen=select(full,threshold,ratio)
                if len(chosen)<3:continue
                rms,count=score(threshold,ratio,weighted)
                trials.append(dict(min_transparency=threshold,max_scatter_ratio=ratio,empirical_weighting=weighted,
                                   cv_rms_ms=rms,min_validation_segments=count,n_selected=len(chosen)))
    valid=[r for r in trials if np.isfinite(r["cv_rms_ms"])]
    if not valid:raise ValueError("No candidate has adequate OOT validation coverage")
    best=min(valid,key=lambda r:(r["cv_rms_ms"],-r["n_selected"]))
    selected=select(full,best["min_transparency"],best["max_scatter_ratio"])
    args.output.mkdir(parents=True,exist_ok=False)
    write_csv(args.output/"optimizer_grid.csv",sorted(trials,key=lambda r:r["cv_rms_ms"]))
    quality=[]
    for s in segments:
        q=full.get(s,{})
        quality.append(dict(segment=s,selected=s in selected,coverage=len(groups[s])/len(all_epochs),**q))
    write_csv(args.output/"segment_quality.csv",quality)
    def reassemble(label,ss,weighted):
        rr=[]
        for r in rows:
            if r["segment"] not in ss:continue
            q=dict(r);q["formal_error_ms"]=q["error_ms"]
            if weighted:q["error_ms"]=float(np.hypot(q["error_ms"],full[r["segment"]]["floor"]))
            rr.append(q)
        if not rr:return None
        epochs,rv,err,cov,offsets=combine(rr,len(all_epochs))
        out=args.output/label;out.mkdir()
        times={r["exposure"]:r["bjd"] for r in rr}
        write_csv(out/"combined.csv",[dict(native_index=i,bjd=times[i],hours_from_mid=(times[i]-tc)*24,
                      rv_ms=v,error_ms=u,n_segments=sum(r["exposure"]==i for r in rr)) for i,v,u in zip(epochs,rv,err)])
        np.save(out/"covariance_ms2.npy",cov)
        (out/"selection.json").write_text(json.dumps(dict(segments=ss,empirical_weighting=weighted,offsets=offsets),indent=2))
        return epochs,rv,err
    baseline=reassemble("all_formal",segments,False)
    weighted=reassemble("all_empirical",sorted(full),True)
    optimized=reassemble("optimized",selected,best["empirical_weighting"])
    for detector in sorted({s.split("_")[0] for s in selected}):
        reassemble(detector,[s for s in selected if s.startswith(detector+"_")],best["empirical_weighting"])
    for s in selected:
        reassemble("without_"+s,[j for j in selected if j!=s],best["empirical_weighting"])
    (args.output/"summary.json").write_text(json.dumps(dict(best=best,selected=selected,oot_epochs=oot_epochs,
          warning="Selection CV is not independent validation: OOT spectra share master templates and the grid is optimized on these same epochs. Formal covariance omits shared systematics."),indent=2))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(3,1,sharex=True,figsize=(10,9))
    times={r["exposure"]:r["bjd"] for r in rows}
    for a,result,label in zip(ax,(baseline,weighted,optimized),("All formal","Eligible empirical","Optimized")):
        epochs,v,u=result
        t=np.array([times[i]-tc for i in epochs])
        orb=orbit(t,P,e,w,K*1000)
        oot=np.isin(epochs,oot_epochs)
        residual=v-orb;residual-=np.mean(residual[oot])
        a.errorbar(t*24,residual,yerr=u,fmt=".",label=label)
        h=settings["duration_hours"]/2;a.axvspan(-h,h,alpha=.12);a.axvline(-h,ls="--",color=".5");a.axvline(h,ls="--",color=".5")
        a.set_ylabel("Orbit-subtracted RV [m/s]");a.legend()
    ax[-1].set_xlabel("Hours from mid-transit")
    fig.tight_layout();fig.savefig(args.output/"comparison.png",dpi=150);plt.close(fig)
    print("Selected:",selected,"CV RMS:",best["cv_rms_ms"],flush=True)


if __name__=="__main__":
    main()
