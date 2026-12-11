"""Reference-profile telluric optical depths in vacuum topocentric wavelengths."""
import numpy as np
from scipy.interpolate import PchipInterpolator
from ..telluric_correction.optical_depth import read_library


def optical_depth_callable(wave,dry,wet,airmass,pwv_mm,reference_pwv_mm,method="pchip"):
    w=np.asarray(wave,float); d=np.asarray(dry,float); t=np.asarray(wet,float)
    if w.ndim!=1 or len(w)<4 or d.shape!=w.shape or t.shape!=w.shape or not np.isfinite(w).all() or np.any(w<=0) or np.any(np.diff(w)<=0):
        raise ValueError("Invalid master grid")
    if not np.isfinite(d).all() or not np.isfinite(t).all() or np.any(d<0) or np.any(t<0):
        raise ValueError("Invalid optical depth")
    if not np.isfinite([airmass,pwv_mm,reference_pwv_mm]).all() or airmass<1 or min(pwv_mm,reference_pwv_mm)<=0:
        raise ValueError("Invalid atmospheric conditions")
    x=np.log(w); tau=airmass*(d+pwv_mm/reference_pwv_mm*t)
    if method=="pchip": spline=PchipInterpolator(x,tau,extrapolate=False)
    elif method!="linear": raise ValueError("Unknown optical-depth interpolation")
    def evaluate(q):
        q=np.asarray(q,float)
        if not np.isfinite(q).all() or np.any(q<x[0]) or np.any(q>x[-1]): raise ValueError("Optical-depth coverage")
        v=spline(q) if method=="pchip" else np.interp(q,x,tau)
        if not np.isfinite(v).all() or np.any(v < -1e-12): raise ValueError("Invalid interpolated optical depth")
        return np.maximum(v,0.)
    return evaluate


def load_master(path,lo,hi):
    w,names,tau,meta=read_library(path,lo,hi)
    if meta.get("master_schema")!=1 or meta.get("medium")!="vacuum" or meta.get("frame")!="topocentric":
        raise ValueError("Expected vacuum topocentric master schema 1")
    if tau.shape!=(len(names),len(w)) or len(set(names))!=len(names) or not np.isfinite(tau).all() or np.any(tau<0):
        raise ValueError("Invalid master species")
    wet=np.array([n=="H2O" or n.startswith("H2O_group") for n in names])
    if not wet.any(): raise ValueError("No master water components")
    ref=float(meta["reference_pwv_mm"])
    if not np.isfinite(ref) or ref<=0: raise ValueError("Invalid reference PWV")
    return w,tau[~wet].sum(axis=0),tau[wet].sum(axis=0),ref,names,meta
