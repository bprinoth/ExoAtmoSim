"""Run native RV extraction: python -m exoatmosim.rm.extract --help."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from astropy.io import fits
from .rv import broaden, fit_rv

EXPERIMENTS = {
    "baseline": (False, 0., False),
    "A": (True, 0., False),
    "B": (True, .8, False),
    "C": (True, .9, False),
    "D": (True, .95, False),
    "E": (True, .9, True),
    "F": (True, .95, True),
}


def read_segment(path, threshold):
    with np.load(path, allow_pickle=False) as d:
        w = d["wavelength_nm"]
        f, s = d["masked_flux"], d["masked_sigma"]
        t = d["transmission"]
        n = len(d["species"])
        p = d["parameters"]
        drift, resolution = float(p[n+2]), float(p[n+3])*1e5
        mask = (d["science_keep_mask"].astype(bool) & np.isfinite(w)
                & (w>0) & np.isfinite(f) & np.isfinite(s) & (s>0)
                & np.isfinite(t) & (t>=threshold))
    if not np.isfinite([drift,resolution]).all() or resolution<=0:
        raise ValueError("Invalid telluric calibration")
    return w, f, s, mask, t, drift, resolution


def combine(rows, count):
    """Fit exposure RVs and constant segment offsets with a zero-mean RV gauge."""
    good = [r for r in rows if r["status"]=="ok"]
    if not good:
        raise ValueError("No successful fits")
    orders = sorted({r["segment"] for r in good})
    epochs = sorted({r["exposure"] for r in good})
    a = np.zeros((len(good), len(epochs)+len(orders)-1))
    v, e = [], []
    for i,r in enumerate(good):
        a[i,epochs.index(r["exposure"])] = 1
        j = orders.index(r["segment"])
        if j: a[i,len(epochs)+j-1] = 1
        v.append(r["rv_ms"]); e.append(r["error_ms"])
    e = np.asarray(e)
    aw = a/e[:,None]
    sol, _, rank, _ = np.linalg.lstsq(aw,np.asarray(v)/e,rcond=None)
    if rank != a.shape[1]:
        raise ValueError("Disconnected exposure/segment coverage")
    cov = np.linalg.inv(aw.T@aw)[:len(epochs),:len(epochs)]
    p = np.eye(len(epochs))-1/len(epochs)
    relative = p@sol[:len(epochs)]
    errors = np.sqrt(np.maximum(0,np.diag(p@cov@p.T)))
    offsets = dict(zip(orders,[0.,*sol[len(epochs):]]))
    return epochs, relative, errors, p@cov@p.T, offsets


def write_csv(path, rows):
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=fields)
        writer.writeheader(); writer.writerows(rows)


def run(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    root = args.night
    meta = json.loads((root/"processing.json").read_text())["exposures"]
    # The night writer enumerates its time-sorted metadata from zero.
    # Preserve that index even for partial nights; never compact missing folders.
    indexed = {}
    for folder in (root/"native").glob("exposure_*"):
        suffix = folder.name.removeprefix("exposure_")
        if folder.is_dir() and suffix.isdecimal():
            index = int(suffix)
            if index in indexed or index >= len(meta):
                raise ValueError(f"Unexpected or duplicate native exposure index: {folder}")
            indexed[index] = folder
    if not indexed:
        raise ValueError(f"No native exposure directories under {root/'native'}")
    missing = sorted(set(range(len(meta))) - indexed.keys())
    if missing:
        print(f"WARNING: {len(missing)}/{len(meta)} native exposures missing; "
              f"indices={missing}. Processing only available exposures.", flush=True)
    indices = sorted(indexed)
    folders = [indexed[i] for i in indices]
    meta = [meta[i] for i in indices]
    print(f"Found {len(folders)} native exposures (indices {indices[0]}–{indices[-1]})", flush=True)
    segments = sorted({p.stem for folder in folders for p in folder.glob("D*.npz")})
    if not segments: raise ValueError("No native segments found")
    wave = np.asarray(fits.getdata(args.wave),float).ravel()/10
    flux = np.asarray(fits.getdata(args.flux),float).ravel()
    if wave.shape != flux.shape: raise ValueError("PHOENIX arrays differ")
    comparisons=[]
    args.output.mkdir(parents=True,exist_ok=False)
    for name in args.experiments:
        variable, threshold, common = EXPERIMENTS[name]
        out=args.output/name; out.mkdir()
        rows=[]
        for segment in segments:
            data=[]
            for folder in folders:
                try: data.append(read_segment(folder/f"{segment}.npz",threshold))
                except (OSError,ValueError,KeyError): data.append(None)
            present=[d for d in data if d is not None]
            shared=None
            if common and len(present)==len(folders):
                if len({d[0].shape for d in present})==1:
                    shared=np.logical_and.reduce([d[3] for d in present])
            if present:
                lo=min(np.nanmin(d[0][d[0]>0]) for d in present)
                hi=max(np.nanmax(d[0][d[0]>0]) for d in present)
                select=(wave>lo*.999)&(wave<hi*1.001)
            for i,d in enumerate(data):
                m=meta[i]
                r=dict(exposure=i,native_index=indices[i],segment=segment,filename=m["filename"],
                       bjd=m["bjd_tdb"],berv_kms=m["berv_kms"],status="failed")
                try:
                    if d is None or (common and shared is None):
                        raise ValueError("Missing segment or common mask")
                    w,f,s,mask,t,drift,resolution=d
                    if shared is not None: mask=mask&shared
                    r.update(mask_fraction=float(mask.mean()),drift_kms=drift,
                             resolution=resolution,transmission_fraction=float(np.mean(t>=.9)))
                    template=broaden(wave[select],flux[select],args.vsini,
                                      resolution if variable else 100000.)
                    r.update(fit_rv(w,f,s,mask,template,berv=m["berv_kms"],
                                    drift=drift,guess=args.guess,degree=args.degree,
                                    min_pixels=args.min_pixels))
                    r["status"]="ok"
                except (ValueError, np.linalg.LinAlgError) as exc:
                    r["reason"]=str(exc)
                rows.append(r)
        write_csv(out/"segments.csv",rows)
        try:
            epochs, rv, err, cov, offsets=combine(rows,len(meta))
        except ValueError as exc:
            print(name,exc,flush=True); continue
        bjd=np.array([meta[i]["bjd_tdb"] for i in epochs])
        time=(bjd-bjd.min())*24
        write_csv(out/"combined.csv",[dict(exposure=i,native_index=indices[i],bjd=b,rv_ms=v,error_ms=e)
                                      for i,b,v,e in zip(epochs,bjd,rv,err)])
        np.save(out/"covariance_ms2.npy",cov)
        (out/"offsets.json").write_text(json.dumps(offsets,indent=2))
        fig,ax=plt.subplots()
        ax.errorbar(time,rv,yerr=err,fmt="o",ms=3)
        ax.set(xlabel="Hours from first exposure",ylabel="Relative RV [m/s]",title=name)
        fig.savefig(out/"combined.png",dpi=150); plt.close(fig)
        fig,axes=plt.subplots((len(segments)+2)//3,3,figsize=(12,3*((len(segments)+2)//3)),sharex=True,sharey=True,squeeze=False)
        for seg,ax in zip(segments,axes.flat):
            rr=[r for r in rows if r["segment"]==seg and r["status"]=="ok"]
            if rr:
                v=np.array([r["rv_ms"] for r in rr]); v-=v.mean()
                ax.errorbar([(r["bjd"]-bjd.min())*24 for r in rr],v,
                            yerr=[r["error_ms"] for r in rr],fmt=".",label="Segment")
                ax.plot(time,rv,alpha=.6)
            ax.set_title(f"{seg}: {len(rr)}/{len(meta)}")
        for ax in list(axes.flat)[len(segments):]: ax.set_visible(False)
        fig.supxlabel("Hours from first exposure"); fig.supylabel("Relative RV [m/s]")
        fig.tight_layout(); fig.savefig(out/"by_order.png",dpi=150); plt.close(fig)
        comparisons.append(dict(experiment=name,epochs=len(epochs),fits=sum(r["status"]=="ok" for r in rows),
                                scatter_ms=float(np.std(rv)),median_error_ms=float(np.median(err))))
        print(comparisons[-1],flush=True)
    if comparisons: write_csv(args.output/"comparison.csv",comparisons)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("night","wave","flux","output"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--vsini",type=float,required=True)
    p.add_argument("--guess",type=float,required=True)
    p.add_argument("--degree",type=int,default=2)
    p.add_argument("--min-pixels",type=int,default=100)
    p.add_argument("--experiments",nargs="+",choices=list(EXPERIMENTS),default=list(EXPERIMENTS))
    run(p.parse_args())


if __name__=="__main__":
    main()
