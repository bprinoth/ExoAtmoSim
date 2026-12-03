"""Transit timing and conservative OOT selection using native BJD TDB metadata."""
import numpy as np
from ..config import Config


def resolve_timing(args, meta):
    if not meta:
        raise ValueError("No exposure metadata")
    if args.config is not None:
        cfg=Config.from_file(args.config)
        period, tc, duration=[cfg.get_float(k) for k in ("P","Tc","T14")]
        if not np.isfinite([period,tc,duration]).all() or period<=0 or tc<2400000 or not 0<duration<24*period:
            raise ValueError("Invalid P [days], Tc [BJD TDB] or T14 [hours]")
        times=np.array([m["bjd_tdb"] for m in meta])
        center=tc+round((np.median(times)-tc)/period)*period
        if args.mid_transit is None: args.mid_transit=float(center)
        if args.duration_hours is None: args.duration_hours=duration
        if np.ptp(times)>=period/2:
            raise ValueError("Metadata span too wide for a single-transit fit")
    if args.mid_transit is None or args.duration_hours is None:
        raise ValueError("Supply --config or both --mid-transit and --duration-hours")
    if not np.isfinite([args.mid_transit,args.duration_hours,args.oot_margin_minutes]).all() or args.duration_hours<=0 or args.oot_margin_minutes<0:
        raise ValueError("Invalid transit timing")
    t1=args.mid_transit-args.duration_hours/48
    t4=args.mid_transit+args.duration_hours/48
    margin=args.oot_margin_minutes/1440
    def oot(i):
        m=meta[i]; t=float(m["bjd_tdb"]); exposure=float(m["exposure_s"])
        if not np.isfinite([t,exposure]).all() or exposure<=0:
            raise ValueError(f"Invalid exposure timing at index {i}")
        half=exposure/172800
        return t+half<=t1-margin or t-half>=t4+margin
    if not any(t1<=m["bjd_tdb"]<=t4 for m in meta):
        raise ValueError("No exposure midpoint in predicted transit; verify config epoch and night")
    return oot


def select_references(requested, available, oot):
    refs=sorted(set(requested)) if requested is not None else sorted(i for i in available if oot(i))
    if len(refs)<3:
        raise ValueError("Need at least three available out-of-transit references")
    if not set(refs)<=set(available) or not all(oot(i) for i in refs):
        raise ValueError("Requested references missing or overlap transit safety margin")
    return refs
