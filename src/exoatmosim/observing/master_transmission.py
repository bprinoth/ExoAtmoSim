"""Reference-profile RADIS/HITRAN master optical depths for simulated orders.

Uses the same Beer-Lambert convention as the joint retrieval: vertical
molecular optical depths, water scaled relative to reference PWV, dry gas
held at the reference atmosphere, then multiplied by airmass. No upstream
code copied. Wavelength conversion uses the existing local Edlen relation.
"""
import json
import hashlib
from pathlib import Path
import numpy as np
from .telluric_utils import air_to_vacuum_nm


def master_transmission(path, wavelength_air_nm, airmass, pwv_mm):
    import h5py
    path=Path(path).resolve()
    air=np.asarray(wavelength_air_nm,float)
    am=np.asarray(airmass,float); water=np.asarray(pwv_mm,float)
    if (air.ndim!=1 or len(air)<2 or np.any(np.diff(air)<=0)
        or am.ndim!=1 or water.shape!=am.shape or not len(am)
        or not np.isfinite(am).all() or np.any(am<1)
        or not np.isfinite(water).all() or np.any(water<=0)):
        raise ValueError("Invalid master wavelength/conditions arrays")
    vac=air_to_vacuum_nm(air)
    with h5py.File(path,"r") as h:
        meta=json.loads(h.attrs["metadata"])
        names=json.loads(h.attrs["species"])
        if (h.attrs.get("schema")!=1 or meta.get("master_schema")!=1
            or meta.get("medium")!="vacuum" or meta.get("frame")!="topocentric"):
            raise ValueError("Expected vacuum topocentric optical-depth master schema 1")
        w=h["wavelength_nm"]; depth=h["tau"]
        if depth.shape!=(len(names),len(w)) or len(set(names))!=len(names):
            raise ValueError("Invalid master species dimensions")
        if not w[0]<=vac[0]<vac[-1]<=w[-1]:
            raise ValueError("Master wavelength coverage insufficient")
        # Binary search only the required HDF5 slice.
        def search(value):
            lo,hi=0,len(w)
            while lo<hi:
                m=(lo+hi)//2
                if w[m]<value: lo=m+1
                else: hi=m
            return lo
        a=max(0,search(vac[0])-1); b=min(len(w),search(vac[-1])+1)
        wave=w[a:b]; tau=depth[:,a:b]
    if not np.isfinite(tau).all() or np.any(tau<0) or np.any(np.diff(wave)<=0):
        raise ValueError("Invalid master optical depths")
    ref=float(meta["reference_pwv_mm"])
    if not np.isfinite(ref) or ref<=0: raise ValueError("Invalid reference PWV")
    wet=np.array([n=="H2O" or n.startswith("H2O_group") for n in names])
    if not wet.any(): raise ValueError("No master water components")
    # Interpolate optical depth, not transmission.
    wet_tau=np.interp(vac,wave,tau[wet].sum(axis=0))
    dry_tau=np.interp(vac,wave,tau[~wet].sum(axis=0))
    T=np.exp(-am[:,None]*(dry_tau[None,:]+water[:,None]/ref*wet_tau[None,:]))
    provenance=dict(backend="master_reference",path=str(path),
        reference_profile_id=meta.get("reference_profile_id"),reference_pwv_mm=ref,
        reference_pressure_hpa=meta["profile"]["pressure_hpa"],
        reference_altitude_km=meta["profile"]["altitude_km"],
        species=names,medium="vacuum",frame="topocentric",
        dry_columns="fixed reference",water_columns="PWV/reference PWV",
        pressure_note="Reference pressure and line widths fixed; observing pressure metadata not used for optical-depth scaling.")
    sha=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""): sha.update(chunk)
    provenance["sha256"]=sha.hexdigest()
    return air,T,provenance
