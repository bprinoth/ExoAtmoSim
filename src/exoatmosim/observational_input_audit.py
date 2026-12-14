"""Read-only input audit: look for evidence of prior telluric correction.

No shared stellar fit, no planet, no changes to observations. Local polynomial
continuum and signed library-depth regression are descriptive diagnostics,
not a physical atmospheric fit or proof of preprocessing provenance.
"""
import argparse,json
from pathlib import Path
import numpy as np
from astropy.io import fits
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter1d
from .observational_extract import load
from .observing.native_telluric import load_master
from .observing.native_linear import detector_response

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--segments",type=int,nargs="+",default=[0,4,16,20])
    a=p.parse_args()
    plan=json.loads((a.source/"extraction_manifest.json").read_text())
    roots=[Path(v) for v in plan["observations"]]; cfg=plan["config"]
    out=a.output.resolve()
    if any(out==r or r in out.parents for r in roots+[a.source.resolve()]): raise ValueError("Separate output required")
    out.mkdir(parents=True,exist_ok=False)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    provenance=[]
    for root in roots:
        entry=dict(night=root.name,metadata={})
        for name in ("manifest.json","processing.json"):
            f=root/name
            if f.exists():
                # Keep only matching metadata lines; no raw spectra copied.
                lines=f.read_text(errors="replace").splitlines()
                entry["metadata"][name]=[line[:1000] for line in lines if any(k in line.lower() for k in ("tellur","molecfit","correct","transmission","blaze","normaliz","resampl","product","pipeline"))][:100]
        entry["headers"]={}
        for k in a.segments:
            for name in (f"order_{k}.fits",f"wave_{k}.fits",f"sigma_{k}.fits"):
                f=root/name
                if f.exists():
                    with fits.open(f,memmap=True) as hdus:
                        entry["headers"][name]=[str(card)[:500] for h in hdus for card in h.header.cards if any(t in str(card).lower() for t in ("tellur","molecfit","correct","transmission","blaze","normaliz","resampl","product","pipeline","history","wavefram","wavemed","bunit"))][:100]
        provenance.append(entry)
    (out/"provenance.json").write_text(json.dumps(provenance,indent=2))
    records=[]
    for k in a.segments:
        edges,d=load(roots,cfg,k)
        fig,ax=plt.subplots(len(roots),3,figsize=(20,4*len(roots)),squeeze=False,layout="constrained")
        for n,root in enumerate(roots):
            ids=np.flatnonzero((d["seed"]==n)&(d["weight"]==0))
            if not len(ids): continue
            e=edges if edges.ndim==1 else edges[ids[0]]
            e=e[np.isfinite(e)]; N=len(e)-1
            wave=np.sqrt(e[:-1]*e[1:])
            R=cfg["resolution"]; os=cfg["oversampling"]
            sig=1/(R*np.sqrt(8*np.log(2)))
            x=np.linspace(np.log(e[0])-9*sig,np.log(e[-1])+9*sig,int(np.ceil((np.log(e[-1]/e[0])+18*sig)*R*os))+1)
            w,dry,wet,ref,names,meta=load_master(Path(plan["master"]),float(np.exp(x[0])),float(np.exp(x[-1])))
            dry=PchipInterpolator(np.log(w),dry)(x); wet=PchipInterpolator(np.log(w),wet)(x)
            K=detector_response(e,R,os,model_grid=x)[1]
            # Reference detector transmission including pixel integration.
            tr=K@np.exp(-dry-wet); td=K@np.exp(-dry); tw=K@np.exp(-wet)
            # Signed regression against reference absorption patterns, with
            # local continuum removed on a scale much wider than lines.
            def high(v):
                g=np.isfinite(v); den=gaussian_filter1d(g.astype(float),30)
                smooth=gaussian_filter1d(np.where(g,v,0.),30)/np.maximum(den,1e-12)
                return v-smooth
            D=high(-np.log(np.maximum(td,1e-8))); W=high(-np.log(np.maximum(tw,1e-8)))
            rows=[]; spectra=[]
            for i in ids:
                y=d["y"][i,:N]; g=d["valid"][i,:N]&(y>0)
                if g.sum()<20: continue
                logy=np.where(g,np.log(np.maximum(y,1e-30)),np.nan)
                v=-high(logy)
                use=g&np.isfinite(v)&(tr>.05)
                A=np.column_stack((D[use],W[use]))
                coef=np.linalg.lstsq(A,v[use],rcond=1e-10)[0]
                rows.append(dict(exposure=int(d["exposure"][i]),airmass=float(d["am"][i]),dry_proxy=float(coef[0]),wet_proxy=float(coef[1])))
                spectra.append(np.exp(-v))
            if not rows: continue
            med=np.nanmedian(np.stack(spectra),axis=0)
            ax[n,0].plot(wave,med,lw=.7,label="Median OOT, local continuum removed")
            ax[n,0].plot(wave,np.exp(high(np.log(np.maximum(tr,1e-8)))),lw=.8,label="Reference telluric, same filter")
            ax[n,0].set(title=root.name,ylabel="Relative flux",xlabel="Vacuum nm"); ax[n,0].legend(fontsize=8)
            ax[n,1].scatter([r["airmass"] for r in rows],[r["dry_proxy"] for r in rows],s=9,label="Dry")
            ax[n,1].scatter([r["airmass"] for r in rows],[r["wet_proxy"] for r in rows],s=9,label="Wet")
            ax[n,1].axhline(0,color="k",lw=.6); ax[n,1].set(xlabel="Airmass",ylabel="Signed absorption proxy"); ax[n,1].legend()
            ax[n,2].scatter(tr,med,s=4,alpha=.4); ax[n,2].set(xlabel="Reference detector transmission",ylabel="Median filtered observed flux")
            rec=dict(segment=k,night=root.name,oot_exposures=len(rows),reference_pwv_mm=ref,
                median_dry_proxy=float(np.median([r["dry_proxy"] for r in rows])),
                median_wet_proxy=float(np.median([r["wet_proxy"] for r in rows])),
                template_condition=float(np.linalg.cond(A)) if np.linalg.matrix_rank(A)==2 else None,
                exposures=rows)
            records.append(rec); print(json.dumps({key:v for key,v in rec.items() if key!="exposures"}),flush=True)
        fig.suptitle(f"Input telluric audit | segment {k} | descriptive, no stellar disentangling")
        fig.savefig(out/f"segment_{k:02d}_night_comparison.png",dpi=150); plt.close(fig)
        (out/"summary.json").write_text(json.dumps(dict(records=records,limitations="Signed regression on locally continuum-filtered log flux and reference detector transmission. Stellar lines, wavelength errors, saturation and nonlinear convolution can bias coefficients. Near-zero proxy alone is not proof of correction. Metadata and upstream product provenance are decisive."),indent=2,allow_nan=False))

if __name__=="__main__": main()
