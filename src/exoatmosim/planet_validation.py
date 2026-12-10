"""Synthetic-only controls for the legacy constant-SNR order simulator.

The simulator stores sigma = abs(noiseless_flux)/SNR. For positive flux,
this encodes the noiseless injection exactly up to storage precision.
Removing the known injected factor from this synthetic truth is NOT
predivision of measured observations. Never apply this to real spectra.
"""
import numpy as np


def synthetic_control(d,snr,mode,noise_seed,seed,order):
    if mode not in ("noiseless","null","null-noiseless","repeat"):
        raise ValueError("Unknown synthetic control")
    mask=d["mask"]
    sig=np.asarray(d["sigma"],float).copy()
    if not np.isfinite(sig[mask]).all() or np.any(sig[mask]<=0):
        raise ValueError("Invalid retained sigma")
    factor=1+np.asarray(d["planet_delta"],float)
    if not np.isfinite(factor[mask]).all() or np.any(factor[mask]<=0):
        raise ValueError("Invalid injected factor")
    truth=sig[mask]*snr
    if mode.startswith("null"):
        truth=truth/factor[mask]
        sig[mask]=truth/snr
    y=np.asarray(d["y"],float).copy()
    y[mask]=truth
    if mode in ("null","repeat"):
        rng=np.random.default_rng(np.random.SeedSequence([noise_seed,seed,order,int(d["exposure"])]))
        y[mask]+=sig[mask]*rng.standard_normal(mask.sum())
    d["y"]=y
    d["sigma"]=sig
    # Keep the original fixed pixel mask and nuisance initialization.
    # No stellar truth or planet model is estimated from these controls.


def split_planet_delta(d,p_wave,p_flux,order_bounds):
    """Additive split of the native transit perturbation into constant
    rest-frame order depth and differential lines. Baseline is the
    wavelength-weighted mean over a fixed order interval, independent of
    exposure masks, noise and velocity. Full = broad + differential.
    """
    lo,hi=map(float,order_bounds)
    if not p_wave[0]<=lo<hi<=p_wave[-1]:
        raise ValueError("Planet template lacks order baseline coverage")
    inside=(p_wave>lo)&(p_wave<hi)
    x=np.r_[lo,p_wave[inside],hi]
    y=np.interp(x,p_wave,p_flux)-1.
    integrate=getattr(np,"trapezoid",None)
    if integrate is None: integrate=np.trapz
    baseline=float(integrate(y,x)/(hi-lo))
    full=np.asarray(d["planet_delta"],float).copy()
    broad=np.full_like(full,float(d["transit_weight"])*baseline)
    return dict(full=full,broadband=broad,differential=full-broad,
                null=np.zeros_like(full)),baseline


def component_control(d,snr,components,injection,recovery,noisy,noise_seed,seed,order):
    """Reconstruct planet-free synthetic truth, inject selected component,
    then assign independent recovery component. Preserve native masks.
    """
    mask=d["mask"]
    sig=np.asarray(d["sigma"],float).copy()
    y=np.asarray(d["y"],float).copy()
    old=1+components["full"][mask]
    new=1+components[injection][mask]
    if np.any(old<=0) or np.any(new<=0) or np.any(sig[mask]<=0):
        raise ValueError("Invalid synthetic component or sigma")
    truth=sig[mask]*snr/old*new
    sig[mask]=truth/snr
    y[mask]=truth
    if noisy:
        rng=np.random.default_rng(np.random.SeedSequence([noise_seed,seed,order,int(d["exposure"])]))
        y[mask]+=sig[mask]*rng.standard_normal(mask.sum())
    d.update(y=y,sigma=sig,planet_delta=components[recovery].copy())
