"""Velocity grid and order-mask identities for joint CC."""
import hashlib
import json
import re
from pathlib import Path
import numpy as np

PRESETS = {"survey": (60.,40.,2.), "fine": (40.,20.,.5), "zoom": (15.,10.,.25)}

def identity(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(",",":"),allow_nan=False).encode()).hexdigest()[:16]

def make_grid(expected, preset="survey", kp_halfwidth=None, offset_halfwidth=None,
              step=None, kp_center=None, offset_center=0.):
    if preset not in PRESETS:
        raise ValueError("Unknown grid preset")
    defaults=PRESETS[preset]
    h,v,s=[float(x if x is not None else y) for x,y in zip((kp_halfwidth,offset_halfwidth,step),defaults)]
    center=float(expected if kp_center is None else kp_center)
    offset_center=float(offset_center)
    if not np.isfinite([center,offset_center,h,v,s]).all() or min(h,v,s)<=0 or center<0:
        raise ValueError("Invalid joint grid")
    nk,nv=h/s,v/s
    if not np.isfinite([nk,nv]).all() or (2*int(nk)+1)*(2*int(nv)+1)>20000:
        raise ValueError("Joint grid exceeds 20000 trials; narrow search or increase step")
    kp=center+s*np.arange(-int(nk),int(nk)+1)
    kp=kp[kp>=0]
    offsets=offset_center+s*np.arange(-int(nv),int(nv)+1)
    if len(kp)<2 or len(offsets)<2:
        raise ValueError("Grid requires at least two points per axis")
    spec=dict(kp=kp.tolist(),offsets=offsets.tolist())
    return kp,offsets,"grid_"+preset+"_"+identity(spec),dict(preset=preset,kp_center=center,offset_center=offset_center,kp_halfwidth=h,offset_halfwidth=v,step=s,**spec)

def load_mask(path, available):
    """JSON mask with exclude list of order_N or YYYY-MM-DD/order_N."""
    if path is None:
        return set(),"mask_all",dict(exclude=[])
    obj=json.loads(Path(path).read_text())
    if not isinstance(obj,dict) or set(obj)-{"exclude","description"} or not isinstance(obj.get("exclude"),list):
        raise ValueError("Mask must contain an exclude list and optional description")
    exclusions=obj["exclude"]
    if any(not isinstance(x,str) or not re.fullmatch(r"(?:\d{4}-\d{2}-\d{2}/)?order_\d+",x) for x in exclusions):
        raise ValueError("Invalid order exclusion")
    available=set(available)
    for x in exclusions:
        if not any(k==x or k.endswith("/"+x) for k in available):
            raise ValueError("Unknown order exclusion: "+x)
    selected={k for k in available if k in exclusions or k.split("/")[-1] in exclusions}
    for night in {k.split("/")[0] for k in available}:
        if not any(k.startswith(night+"/") and k not in selected for k in available):
            raise ValueError("Mask excludes every order for "+night)
    normalized=dict(exclude=sorted(set(exclusions)),description=obj.get("description",""))
    return selected,"mask_"+identity(sorted(selected)),normalized
