"""Controlled OOT star x Earth experiment for empirical stellar recovery.

Analytic absorption lines, independently sampled fine-grid Gaussian convolution,
and subpixel quadrature generate the observations. No line list or planet is
used. The inverse solver receives only terrestrial optical-depth bases, not
the true stellar spectrum or the true atmospheric column scales.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter1d
from .empirical_stellar import C


def generate(out, seed=42, snr=200., exposures_per_night=4, mismatch=False, validation_per_night=1):
    if exposures_per_night<2 or not 0<=validation_per_night<exposures_per_night or not np.isfinite(snr) or snr<=0:
        raise ValueError("Invalid synthetic settings")
    out.mkdir(parents=True,exist_ok=False)
    rng=np.random.default_rng(seed)
    # Velocity coordinate in km/s relative to 2450 nm. These are illustrative
    # epochs, not measured HD 1397 velocities or dates.
    ref=np.log(2450.)
    centers=np.sort(rng.uniform(-125,125,34))
    depths=rng.uniform(.025,.35,len(centers))
    widths=rng.uniform(.85,2.4,len(centers))
    tc=np.sort(rng.uniform(-125,125,28))
    td=rng.uniform(.15,2.6,len(tc))
    tw=rng.uniform(.65,1.8,len(tc))
    def star(v):
        return np.prod(1-depths[:,None]*np.exp(-.5*((v[None,:]-centers[:,None])/widths[:,None])**2),axis=0)
    def tau(v):
        lines=td[:,None]*np.exp(-.5*((v[None,:]-tc[:,None])/tw[:,None])**2)
        return np.stack((lines[::2].sum(axis=0),lines[1::2].sum(axis=0)))
    # Forward truth uses a different, finer grid and numerical quadrature.
    vfine=np.arange(-165.,165.001,.043)
    vfit=np.linspace(-160.,160.,3201)
    x=ref+vfit/C
    optical=tau(vfit)
    truth=[]
    for night,rv0 in enumerate((26.,32.,-12.)):
        label=f"night_{night+1}"
        for i in range(exposures_per_night):
            validation=i>=exposures_per_night-validation_per_night
            folder=(out/"validation"/label) if validation else out/label
            folder.mkdir(parents=True,exist_ok=True)
            rv=rv0+.4*(i-(exposures_per_night-1)/2)
            airmass=1.1+.18*i
            cols=np.array([.55+.27*i+.1*night,1.1-.12*i+.05*night])
            R=100000.+1000*(i%2)
            shift=.04*(i-1)
            # Distinct native pixel grids and a known low-order continuum.
            ve=np.linspace(-110.,110.,221)+.17*night+.06*i
            edges=ref+ve/C
            z=2*((ve[:-1]+ve[1:])/2-ve[0])/(ve[-1]-ve[0])-1
            design=np.polynomial.chebyshev.chebvander(z,2)
            continuum=np.array([.02*(i-1),.025*np.sin(i+night),.01*np.cos(i)])
            rest=vfine-C*np.log1p(rv/C)
            T=np.exp(-airmass*(cols@tau(vfine)))
            if mismatch:
                # Missing telluric line in the inverse library and a weak
                # asymmetric instrumental shoulder; no truth parameters passed.
                T*=np.exp(-.3*airmass*np.exp(-.5*((vfine-18.5)/.9)**2))
            high=star(rest)*T
            width=C/(2.35482*R)
            blur=gaussian_filter1d(high,width/.043,mode="nearest",truncate=6.)
            if mismatch:
                blur=.94*blur+.06*np.interp(vfine-1.6,vfine,blur)
            q=(np.arange(31)+.5)/31
            points=ve[:-1,None]+np.diff(ve)[:,None]*q[None,:]-shift
            clean=np.interp(points,vfine,blur).mean(axis=1)*np.exp(design@continuum)
            sigma=np.full(len(clean),1/snr)
            y=clean+rng.normal(0,sigma)
            # Frozen mask uses physical transmission at a nominal column state,
            # not true flux or residuals. Withhold blocks with varying phase.
            tr=gaussian_filter1d(np.exp(-airmass*tau(vfine).sum(axis=0)),width/.043,mode="nearest")
            good=np.interp((ve[1:]+ve[:-1])/2-shift,vfine,tr)>.15
            hold=good&(((np.arange(len(y))//8+i)%5)==0)
            train=good&~hold
            np.savez_compressed(folder/f"jax_{i:04d}.npz",x=x,tau=optical,edges=edges,
                y=y,sigma=sigma,train=train,hold=hold,airmass=airmass,columns=np.ones(2),
                free=np.arange(2),stellar_rv=rv,resolution=R,shift=shift,
                design=design,continuum=np.zeros(3),scale=1.,exposure=i,
                oot_verified=True,night=label,segment="synthetic",object="synthetic_star",
                setting="synthetic",wavelength_medium="vacuum",
                source_id=f"synthetic:{seed}:{snr}:{mismatch}:{night}:{i}")
            truth.append(dict(night=night+1,exposure=i,stellar_rv=rv,columns=cols.tolist(),
                              continuum=continuum.tolist(),resolution=R,shift=shift))
    vt=np.linspace(-220,220,8801)
    np.savez_compressed(out/"truth.npz",wavelength_nm=np.exp(ref+vt/C),flux=star(vt))
    (out/"truth.json").write_text(json.dumps(dict(seed=seed,snr=snr,mismatch=mismatch,
        validation_per_night=validation_per_night,exposures=truth,
        notes="All OOT, illustrative velocities, independent fine-grid generation; truth excluded from solver inputs."),indent=2))


def score(data, result):
    with np.load(data/"truth.npz") as t, np.load(result/"stellar.npz") as f:
        w=f["wavelength_nm"]; s=f["flux"]; info=f["diagonal_information"]
        true=np.interp(w,t["wavelength_nm"],t["flux"],left=np.nan,right=np.nan)
    good=(info>0.01*np.max(info))&np.isfinite(true)
    if not good.any(): raise ValueError("No adequately supported stellar truth")
    # Overall relative flux/continuum gauge is not fixed by spectra alone.
    norm=np.median(s[good])/np.median(true[good])
    residual=s/norm-true
    # Smooth continuum gauge is also degenerate with per-exposure continua.
    # Align a low-order function to truth for scoring ONLY, never for training.
    z=(np.log(w)-np.log(w).mean())/(np.ptp(np.log(w))/2)
    coeff=np.polynomial.chebyshev.chebfit(z[good],np.log(s[good]/true[good]),2)
    aligned=s/np.exp(np.polynomial.chebyshev.chebval(z,coeff))
    dv=C*np.diff(np.log(w)).mean()
    width=C/(2.35482*100000.*dv)
    blurred=gaussian_filter1d(aligned,width,mode="nearest")
    blurred_truth=gaussian_filter1d(true,width,mode="nearest")
    report=dict(supported_nodes=int(good.sum()),total_nodes=len(w),
        relative_flux_scale=float(norm),truth_rms=float(np.sqrt(np.mean(residual[good]**2))),
        flat_truth_rms=float(np.sqrt(np.mean((1-true[good])**2))),
        continuum_alignment_coefficients=coeff.tolist(),
        continuum_aligned_truth_rms=float(np.sqrt(np.mean((aligned[good]-true[good])**2))),
        continuum_aligned_R100000_rms=float(np.sqrt(np.mean((blurred[good]-blurred_truth[good])**2))),
        note="Truth-dependent scalar and degree-2 continuum alignments for diagnostic scoring only; not calibrated intrinsic resolution or stellar uncertainty.")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,1,figsize=(13,5),sharex=True,layout="constrained")
    ax[0].plot(w[good],true[good],label="Hidden truth",lw=1)
    ax[0].plot(w[good],aligned[good],label="Recovered (continuum aligned for scoring)",lw=.8)
    ax[0].legend(); ax[0].set_ylabel("Relative flux")
    ax[1].plot(w[good],(aligned-true)[good],lw=.8,label="Continuum aligned")
    ax[1].plot(w[good],(blurred-blurred_truth)[good],lw=.8,label="At R=100,000")
    ax[1].legend()
    ax[1].set(xlabel="Stellar-rest vacuum nm",ylabel="Recovered - truth")
    fig.savefig(result/"truth_comparison.png",dpi=150); plt.close(fig)
    (result/"truth_score.json").write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="command",required=True)
    g=sub.add_parser("generate"); g.add_argument("--output",required=True,type=Path)
    g.add_argument("--seed",type=int,default=42); g.add_argument("--snr",type=float,default=200.)
    g.add_argument("--exposures-per-night",type=int,default=4); g.add_argument("--mismatch",action="store_true")
    g.add_argument("--validation-per-night",type=int,default=1)
    s=sub.add_parser("score"); s.add_argument("data",type=Path); s.add_argument("result",type=Path)
    a=p.parse_args(argv)
    if a.command=="generate": generate(a.output,a.seed,a.snr,a.exposures_per_night,a.mismatch,a.validation_per_night)
    else: score(a.data,a.result)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
