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
