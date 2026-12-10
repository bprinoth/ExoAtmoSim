"""Native pixel diagnostic plots; no fitting or modification of saved data."""
import argparse
import json
from pathlib import Path
import numpy as np


def plot_stellar_pixels(path,wave,initial,star,support=None,label=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    wave=np.asarray(wave); initial=np.asarray(initial); star=np.asarray(star)
    support=np.ones(len(wave),bool) if support is None else np.asarray(support,bool)
    fig,ax=plt.subplots(figsize=(13,4),layout="constrained")
    ax.plot(wave[support],initial[support],".",ms=2,alpha=.55,label="OOT initialization")
    ax.plot(wave[support],star[support],".",ms=2,label="Joint stellar spectrum")
    if (~support).any():
        ax.plot(wave[~support],star[~support],".",ms=1.5,color="0.65",alpha=.6,label="Outside OOT information threshold")
    ax.set(xlabel="Stellar rest air wavelength (nm)",ylabel="Relative stellar flux",
           title=label+" | model grid; no marginal error bars")
    ax.legend(loc="best")
    fig.savefig(path,dpi=180); plt.close(fig)


def plot_exposure_pixels(path,d,label="",planet_component=None,planet_view="absorption"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x=np.asarray(d["wavelength_nm"]); y=np.asarray(d["input_flux"])
    sig=np.asarray(d["sigma"]); pred=np.asarray(d["prediction"])
    unit=float(np.median(y))
    if not np.isfinite(unit) or unit<=0:
        raise ValueError("Invalid display flux normalization")
    fig,ax=plt.subplots(6,1,figsize=(13,12),sharex=True,layout="constrained")
    ax[0].errorbar(x,y/unit,yerr=sig/unit,fmt=".",ms=2,elinewidth=.45,
                   alpha=.55,capsize=0,label="Input ± 1 sigma (stored noise model)")
    ax[0].plot(x,pred/unit,".",ms=1.6,label="Joint prediction")
    ax[0].set_ylabel("Flux / median"); ax[0].legend(loc="best")
    for a,key,name in zip(ax[1:4],("stellar","telluric","continuum"),
                         ("Stellar flux","Telluric T","Continuum factor")):
        a.plot(x,d[key],".",ms=2); a.set_ylabel(name)
    # Stored planet is the multiplicative, exposure-weighted transmission.
    # Positive absorption means lower transmission; never invert twice.
    absorption=1e6*(1-np.asarray(d["planet"]))
    if planet_view=="absorption":
        values=absorption
        ylabel="Planet absorption (ppm)"
        convention="Absorption upward"
    elif planet_view=="transmission":
        values=-absorption
        ylabel="Planet transmission\u000aoffset (ppm)"
        convention="Absorption downward"
    else:
        raise ValueError("Unknown planetary plotting convention")
    if planet_component=="differential":
        ylabel="Differential "+ylabel.lower()
        reference="relative to order baseline"
    else:
        reference="relative to unit transmission"
    ax[4].plot(x,values,".",ms=2,color="tab:purple")
    ax[4].axhline(0,color="0.5",lw=.7,ls="--")
    ax[4].set_ylabel(ylabel)
    ax[4].set_title("Fitted planetary template (exposure-weighted) | "+convention+
                    " | "+reference,fontsize=9,loc="left")
    ax[5].errorbar(x,(y-pred)/sig,yerr=np.ones(len(x)),fmt=".",ms=2,
                   elinewidth=.4,alpha=.55,capsize=0)
    ax[5].axhline(0,color="0.4",lw=.8)
    ax[5].set_ylabel("Residual / sigma")
    ax[5].set_xlabel("Observer-frame air wavelength (nm)")
    fig.suptitle(label+" | retained native pixels only; model uncertainty not included")
    fig.savefig(path,dpi=180); plt.close(fig)


def replot(folder,planet_view="absorption"):
    folder=Path(folder)
    report=json.loads((folder/"joint_profile.json").read_text())
    settings=json.loads((folder/"run_settings.json").read_text())
    out=folder/"pixel_diagnostics"; out.mkdir(exist_ok=True)
    for order,entry in report["orders"].items():
        profile=entry["profile"]
        if len(profile)!=len(settings["alpha_grid"]):
            print(f"Skipping incomplete order {order}"); continue
        j=min(range(len(profile)),key=lambda i:profile[i]["objective"])
        best=profile[j]
        fitdir=Path(settings["root"])/f"order_{order}"/settings["stellar_fit_name"]
        threshold=json.loads((fitdir/"fit.json").read_text())["settings"]["min_information_fraction"]
        with np.load(fitdir/"stellar.npz",allow_pickle=False) as f:
            wave=f["wavelength_nm"]; initial=f["flux"]; info=f["diagonal_information"]
        with np.load(folder/f"order_{order}_alpha_{j:03d}.npz",allow_pickle=False) as f:
            if not np.array_equal(f["wavelength_nm"],wave):
                raise ValueError("Stellar grid changed")
            star=f["flux"]
        label=f"Order {order}, alpha={best['alpha']:g}, converged={best['converged']}"
        plot_stellar_pixels(out/f"order_{order}_stellar.png",wave,initial,star,
                            info>threshold*info.max(),label)
        for tag in ("oot","transit"):
            stem=f"order_{order}_{tag}_components"
            src=folder/f"{stem}.npz"
            if not src.exists():
                print(f"Skipping missing {src}"); continue
            with np.load(src,allow_pickle=False) as f:
                d={k:f[k] for k in f.files}
            if float(d["alpha"])!=float(best["alpha"]):
                raise ValueError("Exposure diagnostics do not match best amplitude")
            plot_exposure_pixels(out/f"{stem}.png",d,label+" | "+tag+" | "+Path(str(d["path"])).name,
                                 planet_component=settings.get("recover_component","full"),planet_view=planet_view)
        print(f"Replotted order {order}: {out}",flush=True)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("folders",nargs="+",type=Path)
    p.add_argument("--planet-view",choices=("absorption","transmission"),default="absorption",
                   help="Absorption up (default) or transmission offset down; plotting only")
    a=p.parse_args(argv)
    for folder in a.folders: replot(folder,a.planet_view)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
