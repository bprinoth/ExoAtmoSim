"""Run the empirical master RV diagnostic for all native detector segments.

Each segment is fitted independently with the existing master CLI. Combine
only identifiable fits; never reject an RV because of its value or RM shape.
"""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
from .timing import resolve_timing, select_references
from .extract import combine, write_csv, read_segment


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--night",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--references",type=int,nargs="+")
    p.add_argument("--config",type=Path,help="Planet config containing P, Tc, T14")
    p.add_argument("--mid-transit",type=float)
    p.add_argument("--duration-hours",type=float)
    p.add_argument("--oot-margin-minutes",type=float,default=5.)
    p.add_argument("--edge-pixels",type=int,default=100)
    p.add_argument("--clip-sigma",type=float,default=5.)
    p.add_argument("--clip-iterations",type=int,default=2)
    p.add_argument("--transmission",type=float,default=0.)
    p.add_argument("--clean-master",action="store_true")
    p.add_argument("--phoenix-wave",type=Path)
    p.add_argument("--phoenix-flux",type=Path)
    p.add_argument("--phoenix-vsini",type=float)
    p.add_argument("--phoenix-rv",type=float)
    p.add_argument("--clean-transmission",type=float,default=.85)
    p.add_argument("--clean-depth",type=float,default=.01)
    p.add_argument("--clean-fraction",type=float,default=.7)
    p.add_argument("--clean-penalty",type=float,default=3.)
    p.add_argument("--align-stellar",action="store_true")
    p.add_argument("--align-groups",type=int,choices=(0,3,4,5),default=0)
    p.add_argument("--validation-groups",type=int,choices=(0,3,4,5),default=0)
    p.add_argument("--skip-line-rvs",action="store_true")
    p.add_argument("--align-iterations",type=int,default=8)
    p.add_argument("--align-tolerance-ms",type=float,default=2.)
    p.add_argument("--exclude",nargs="*",default=[])
    args=p.parse_args()
    if args.clean_master:
        if args.config is not None:
            from ..config import Config
            cfg=Config.from_file(args.config)
            if args.phoenix_vsini is None:args.phoenix_vsini=cfg.get_float("vsini")
            if args.phoenix_rv is None:args.phoenix_rv=cfg.get_float("vsys")
        if args.phoenix_wave is None or args.phoenix_flux is None or args.phoenix_vsini is None or args.phoenix_rv is None:
            p.error("Clean mode needs PHOENIX wave, flux, vsini and systemic RV")
        if not args.phoenix_wave.is_file() or not args.phoenix_flux.is_file():
            p.error("PHOENIX file not found")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    meta=json.loads((args.night/"processing.json").read_text())["exposures"]
    folders={}
    for folder in (args.night/"native").glob("exposure_*"):
        suffix=folder.name.removeprefix("exposure_")
        if not suffix.isdecimal() or not folder.is_dir(): continue
        i=int(suffix)
        if i>=len(meta) or i in folders: raise ValueError(f"Invalid native index {i}")
        folders[i]=folder
    oot=resolve_timing(args,meta)
    # Auto mode selects usable OOT spectra independently for each segment.
    if args.references is not None:
        args.references=select_references(args.references,folders.keys(),oot)
    else:
        print("Candidate OOT indices:",[i for i in sorted(folders) if oot(i)],flush=True)
    segments=sorted({f.stem for folder in folders.values() for f in folder.glob("D*.npz")})
    if not segments: raise ValueError("No native segments")
    args.output.mkdir(parents=True,exist_ok=False)
    (args.output/"settings.json").write_text(json.dumps(vars(args),default=str,indent=2))
    rows=[]; summary=[]
    for segment in segments:
        print("Segment",segment,flush=True)
        out=args.output/segment
        cmd=[sys.executable,"-u","-m","exoatmosim.rm.master","--night",str(args.night),
             "--output",str(out),"--segment",segment]
        if args.clean_master:
            cmd.append("--clean-master")
            for key in ("phoenix_wave","phoenix_flux","phoenix_vsini","phoenix_rv","clean_transmission","clean_depth","clean_fraction","clean_penalty"):
                cmd.extend(["--"+key.replace("_","-"),str(getattr(args,key))])
        if args.skip_line_rvs:cmd.append("--skip-line-rvs")
        cmd.extend(["--validation-groups",str(args.validation_groups)])
        if args.align_stellar:
            cmd.extend(["--align-stellar","--align-groups",str(args.align_groups),"--align-iterations",str(args.align_iterations),
                        "--align-tolerance-ms",str(args.align_tolerance_ms)])
        if args.references is not None: cmd.extend(["--references",*map(str,args.references)])
        for key in ("mid_transit","duration_hours","oot_margin_minutes","edge_pixels",
                    "clip_sigma","clip_iterations","transmission"):
            cmd.extend(["--"+key.replace("_","-"),str(getattr(args,key))])
        with (args.output/(segment+".log")).open("w") as log:
            with subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,bufsize=1) as proc:
                try:
                    for line in proc.stdout:
                        log.write(line);log.flush()
                        print(f"[{segment}] {line}",end="",flush=True)
                    proc.wait()
                except KeyboardInterrupt:
                    proc.terminate()
                    proc.wait()
                    raise
                result=subprocess.CompletedProcess(cmd,proc.returncode)
        parsed={}
        if (out/"rv.csv").exists() and result.returncode==0:
            with (out/"rv.csv").open() as f:
                parsed={int(r["native_index"]):r for r in csv.DictReader(f)}
        for i,folder in sorted(folders.items()):
            r=dict(parsed.get(i,{"status":"failed","reason":"Missing fit; see segment log"}))
            r.update(segment=segment,exposure=i,native_index=i,bjd=meta[i]["bjd_tdb"],
                     out_of_transit=oot(i),hours_from_mid=(meta[i]["bjd_tdb"]-args.mid_transit)*24,
                     berv_kms=meta[i]["berv_kms"],airmass=meta[i].get("airmass",np.nan))
            try:
                w,f,s,m,t,drift,resolution=read_segment(folder/(segment+".npz"),args.transmission)
                r.update(drift_kms=drift,resolution=resolution,
                         transparent_fraction=float(np.mean(t>=.9)),retained_fraction=float(m.mean()))
            except (OSError,ValueError,KeyError,IndexError): pass
            for key in ("rv_ms","error_ms","chi2_red","pixels","clipped_pixels"):
                try:r[key]=float(r[key])
                except (KeyError,ValueError,TypeError):r[key]=np.nan
            r["included"]=bool(r["status"]=="ok" and np.isfinite(r["rv_ms"])
                               and np.isfinite(r["error_ms"]) and r["error_ms"]>0
                               and segment not in args.exclude)
            rows.append(r)
        rr=[r for r in rows if r["segment"]==segment]
        good=[r for r in rr if r["included"]]
        summary.append(dict(segment=segment,returncode=result.returncode,available=len(rr),
                            included=len(good),median_error_ms=float(np.median([r["error_ms"] for r in good])) if good else np.nan,
                            median_transparent_fraction=float(np.nanmedian([r.get("transparent_fraction",np.nan) for r in rr])),
                            median_pixels=float(np.median([r["pixels"] for r in good])) if good else np.nan))
        print(summary[-1],flush=True)
    write_csv(args.output/"segments.csv",rows)
    write_csv(args.output/"order_quality.csv",summary)
    included=[r for r in rows if r["included"]]
    if not included: raise ValueError("No usable RV fits; see segment logs")
    epochs,rv,err,cov,offsets=combine(included,len(meta))
    # combine() returns relative velocities; reconstruct the absolute gauge
    # from residual weighted mean before calculating cross-order disagreement.
    byepoch=dict(zip(epochs,rv))
    weights=np.array([1/r["error_ms"]**2 for r in included])
    zero=np.average([r["rv_ms"]-offsets[r["segment"]]-byepoch[r["exposure"]] for r in included],weights=weights)
    for r in rows:
        if r["segment"] in offsets and r["exposure"] in byepoch:
            r["aligned_rv_ms"]=r["rv_ms"]-offsets[r["segment"]]-zero
            r["cross_order_residual_ms"]=r["aligned_rv_ms"]-byepoch[r["exposure"]]
    write_csv(args.output/"segments.csv",rows)
    np.save(args.output/"covariance_ms2.npy",cov)
    (args.output/"offsets.json").write_text(json.dumps(dict(offsets=offsets,zero_ms=zero),indent=2))
    time=np.array([(meta[i]["bjd_tdb"]-args.mid_transit)*24 for i in epochs])
    combined=[]
    for i,t,v,e in zip(epochs,time,rv,err):
        rr=[r for r in included if r["exposure"]==i]
        residual=np.array([r["cross_order_residual_ms"] for r in rr])
        combined.append(dict(native_index=i,bjd=meta[i]["bjd_tdb"],hours_from_mid=t,
                             rv_ms=v,error_ms=e,n_segments=len(rr),
                             cross_order_rms_ms=float(np.sqrt(np.mean(residual**2)))))
    write_csv(args.output/"combined.csv",combined)
    def transit(ax):
        h=args.duration_hours/2
        ax.axvspan(-h,h,color="tab:blue",alpha=.10)
        for t in (-h,0,h):ax.axvline(t,ls="--",color=".45",lw=.8)
        ax.axhline(0,color=".65",lw=.6)
        ax.set_xlim(min(time)-.15,max(time)+.15)
    fig,ax=plt.subplots(2,1,sharex=True,figsize=(10,7))
    ax[0].errorbar(time,rv,yerr=err,fmt=".",color="k")
    ax[0].set_ylabel("Relative RV [m/s]")
    ax[1].plot(time,[r["n_segments"] for r in combined],".-")
    ax[1].set_ylabel("Usable segments"); ax[1].set_xlabel("Hours from mid-transit")
    for a in ax:transit(a)
    for t,label in [(-args.duration_hours/2,"Ingress"),(0,"Mid-transit"),(args.duration_hours/2,"Egress")]:
        ax[0].text(t,.98,label,transform=ax[0].get_xaxis_transform(),rotation=90,va="top",ha="right",clip_on=True)
    fig.tight_layout();fig.savefig(args.output/"combined.png",dpi=150);plt.close(fig)
    fig,axes=plt.subplots((len(segments)+2)//3,3,figsize=(14,3*((len(segments)+2)//3)),sharex=True,sharey=True,squeeze=False)
    for seg,ax in zip(segments,axes.flat):
        rr=[r for r in rows if r["segment"]==seg and np.isfinite(r.get("aligned_rv_ms",np.nan))]
        for use in (True,False):
            group=[r for r in rr if r["included"]==use]
            if group:ax.errorbar([r["hours_from_mid"] for r in group],[r["aligned_rv_ms"] for r in group],
                                  yerr=[r["error_ms"] for r in group],fmt=".",color="tab:blue" if use else "tab:orange",alpha=.8)
        ax.plot(time,rv,color="k",alpha=.55,lw=.8);transit(ax)
        ax.set_title(seg)
    for ax in list(axes.flat)[len(segments):]:ax.set_visible(False)
    fig.supxlabel("Hours from mid-transit");fig.supylabel("Relative RV [m/s]")
    fig.tight_layout();fig.savefig(args.output/"by_order.png",dpi=150);plt.close(fig)
    # Diagnostic heatmaps, never used to reject measurements.
    fig,axes=plt.subplots(4,1,figsize=(12,15),sharex=True)
    for ax,key,label in zip(axes,("cross_order_residual_ms","drift_kms","resolution","transparent_fraction"),
                            ("RV minus combined [m/s]","Telluric drift [km/s]","Resolution","Fraction T ≥ 0.9")):
        matrix=np.full((len(segments),len(epochs)),np.nan)
        for r in rows:
            if r["exposure"] in byepoch:
                matrix[segments.index(r["segment"]),epochs.index(r["exposure"])]=r.get(key,np.nan)
        im=ax.imshow(matrix,aspect="auto",interpolation="nearest")
        ax.set_yticks(range(len(segments)),segments,fontsize=7)
        fig.colorbar(im,ax=ax,label=label)
        ax.set_title(label)
    axes[-1].set_xticks(range(len(epochs)),epochs,rotation=90,fontsize=7)
    axes[-1].set_xlabel("Native exposure index")
    fig.tight_layout();fig.savefig(args.output/"cross_order.png",dpi=150);plt.close(fig)
    print(f"Combined {len(epochs)} epochs, {len(included)} fits; formal errors omit shared calibration/template covariance.",flush=True)


if __name__=="__main__":
    main()
