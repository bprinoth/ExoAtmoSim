"""Plot existing JAX fitting products without rerunning inference."""
import argparse
import json
from pathlib import Path
import numpy as np

def plot_directory(folder):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    folder=Path(folder)
    report=json.loads((folder/"fit.json").read_text())
    for path in sorted(folder.glob("exposure_*.npz")):
        with np.load(path,allow_pickle=False) as d:
            w=d["wavelength_nm"]; y=d["flux"]; sigma=d["sigma"]
            train=d["train"]; hold=d["hold"]; mask=train|hold
            ref=d["reference"]; pred=d["prediction"]
        scale=np.median(y[mask])
        fig,axs=plt.subplots(3,1,figsize=(15,9),sharex=True,layout="constrained")
        def line(ax,v,label,**kw):
            ax.plot(w,np.where(mask,v,np.nan),label=label,**kw)
        for v,label in ((y,"Observed"),(ref,"SciPy"),(pred,"JAX")):
            line(axs[0],v/scale,label,lw=.8)
        axs[0].set_ylabel("Flux / median observed flux")
        for v,label in ((ref,"SciPy"),(pred,"JAX")):
            line(axs[1],(y-v)/sigma,label,lw=.7)
        axs[1].set_ylabel("Residual / sigma")
        line(axs[2],(y-pred)/scale*100,"JAX residual",lw=.7)
        axs[2].scatter(w[hold],((y-pred)/scale*100)[hold],s=5,label="Held-out pixels")
        axs[2].set(ylabel="Residual (% median flux)",xlabel="Vacuum pixel-midpoint wavelength (nm)")
        for ax in axs:
            ax.legend()
        for ax in axs[1:]: ax.axhline(0,color="gray",lw=.6)
        fig.suptitle(path.stem+" | shared stellar RV offset = "+format(report["shared_rv_offset"],".3f")+" km/s")
        fig.savefig(path.with_suffix(".png"),dpi=180); plt.close(fig)
    rows=report["results"]
    fig,ax=plt.subplots(figsize=(7,4),layout="constrained")
    x=np.arange(len(rows))
    ax.bar(x-.18,[r["reference_hold"] for r in rows],.36,label="SciPy")
    ax.bar(x+.18,[r["jax_hold"] for r in rows],.36,label="JAX")
    ax.set(xticks=x,xticklabels=[str(r["exposure"]) for r in rows],xlabel="Exposure",ylabel="Held-out residual RMS / sigma")
    ax.legend(); fig.savefig(folder/"fit_summary.png",dpi=180); plt.close(fig)

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    a=p.parse_args(argv)
    plot_directory(a.folder)

if __name__=="__main__":
    main()
