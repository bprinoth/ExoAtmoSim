"""Atmospheric adapters; all forward callables accept log vacuum wavelength."""
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from .native_telluric import load_master,optical_depth_callable
from .telluric_grid import grid_transmission,resolve_grid_file
from .telluric_utils import vacuum_to_air_nm


def atmosphere_factory(cfg,config_path,airmass,pwv,*,master=None):
    if not cfg.get_bool("tellurics",False): return None
    am=np.asarray(airmass,float); water=np.asarray(pwv,float)
    if master is None: master=cfg.get("master_telluric_library")
    if master:
        path=Path(master).expanduser()
        if not path.is_absolute(): path=Path(config_path).resolve().parent/path
        def factory(k,edges):
            w,d,t,ref,_,_=load_master(path,edges[0]-.5,edges[-1]+.5)
            return lambda i:optical_depth_callable(w,d,t,am[i],water[i],ref)
        return factory
    path=resolve_grid_file(cfg.get("observatory","paranal"),config_path=config_path)
    def factory(k,edges):
        # Evaluate the old atmospheric grid on the actual fine quadrature
        # points, never on the detector centers. Its own source resolution
        # and float32 transmission precision remain limitations.
        def exposure(i):
            def tau(x):
                _,T=grid_transmission(SimpleNamespace(airmass=am[i:i+1]),
                    vacuum_to_air_nm(np.exp(x)),pwv_mm=water[i:i+1],grid_file=path)
                return -np.log(np.clip(T[0].astype(float),1e-10,1.))
            return tau
        return exposure
    return factory
