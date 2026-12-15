"""Create a new orbital manifest from an old observation-only manifest.
No simulation truth, no fit, no modification of existing outputs.
"""
import argparse,json
from pathlib import Path
import numpy as np
from .observational_extract import sha,system_config,metadata

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest",type=Path,required=True)
    p.add_argument("--config",type=Path,required=True,help="Original hashed physical config")
    p.add_argument("--output",type=Path,required=True,help="New directory for manifest only")
    a=p.parse_args()
    source=a.manifest.resolve(); out=a.output.resolve()
    if source.parent==out or source.parent in out.parents or out in source.parent.parents: raise ValueError("Separate output required")
    plan=json.loads(source.read_text()); old=plan["config"]
    if old.get("orbital_model","legacy_projected_conjunction_v1")!="legacy_projected_conjunction_v1": raise ValueError("Expected legacy manifest")
    if plan["orbit"]!="fixed": raise ValueError("Fixed orbit required")
    for path,digest in plan["input_sha256"].items():
        if sha(Path(path))!=digest: raise ValueError(f"Input changed: {path}")
    if plan["input_sha256"].get(str(a.config.resolve()))!=sha(a.config):
        raise ValueError("Config must be the original hashed extraction config")
    if sha(Path(plan["master"]))!=plan["master_sha256"]: raise ValueError("Master changed")
    new=system_config(a.config,old["planet"])
    keys=("period_days","eccentricity","inclination_deg","omega_deg","a_over_stellar_radius","radius_ratio","transit_epoch_jd","vsys_kms","transit_epoch_scale")
    for k in keys:
        if old[k]!=new[k]: raise ValueError(f"Physical config differs: {k}")
    cfg=dict(old,**{k:new[k] for k in ("orbital_model","stellar_k_kms","mass_ratio_star_to_planet","kp_kms","stellar_mass_solar","planet_mass_jupiter","semimajor_axis_au")})
    diagnostics=[]
    for path in plan["observations"]:
        r=Path(path); t,am,vs,vp,w=metadata(r,cfg); inside=w>0
        if not inside.any(): raise ValueError("No transit in migrated geometry")
        diagnostics.append(dict(path=path,exposures=len(t),oot=int((~inside).sum()),in_transit=int(inside.sum()),jd_utc_range=[float(t.min()),float(t.max())],planet_observer_rv_range_kms=[float(vp[inside].min()),float(vp[inside].max())],weight_sum=float(w.sum())))
    plan.update(config=cfg,output=str(out),geometry_diagnostics=diagnostics,
        migration_parent_sha256=sha(source),migration_parent=str(source),
        limitations="Manifest only; no extraction performed. rvtrace_v1 includes stellar reflex and per-night maximum occultation normalization. Existing time conventions retained.")
    out.mkdir(parents=True,exist_ok=False)
    (out/"extraction_manifest.json").write_text(json.dumps(plan,indent=2))
    print(json.dumps(dict(old_kp=old["kp_kms"],new_kp=cfg["kp_kms"],geometry=diagnostics),indent=2))
if __name__=="__main__": main()
