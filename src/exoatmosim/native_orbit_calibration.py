"""Independent detector noise calibration and post-fit ensemble diagnostics."""
import argparse
import json
from pathlib import Path
import numpy as np
from .native_orbit_uncertainty import profile_weights


def redraw(y,s,g,realization,seed,segment,variant):
    if variant not in ("N3_noisy_null","N5_noisy_planet"):
        raise ValueError("Invalid redraw variant")
    y=np.asarray(y,float); s=np.asarray(s,float); g=np.asarray(g,bool)
    if y.shape!=s.shape or y.shape!=g.shape or np.any(s[g]<=0):
        raise ValueError("Invalid detector arrays")
    rng=np.random.default_rng(np.random.SeedSequence(
        [0x4f524233,realization,seed,segment,3 if variant=="N3_noisy_null" else 5]))
    out=y.copy()
    out[g]+=s[g]*rng.standard_normal(y.shape)[g]
    return out


def summarize_profile(trials):
    t=sorted(trials,key=lambda v:v["kp_kms"])
    if len(t)<3 or any(v["status"]!="stationarity_verified" for v in t):
        return dict(status="incomplete",certified=sum(v["status"]=="stationarity_verified" for v in t),total=len(t))
    k=np.array([v["kp_kms"] for v in t]); o=np.array([v["objective"] for v in t])
    chi=np.array([v["chi2"] for v in t]); w=profile_weights(k,o)
    mean=float(w@k); std=float(np.sqrt(w@((k-mean)**2)))
    best=int(np.argmin(o))
    return dict(status="complete",certified=len(t),total=len(t),best_grid_kp_kms=float(k[best]),
        mean_kp_kms=mean,std_kp_kms=std,endpoint_mass=float(w[0]+w[-1]),
        boundary_minimum=best in (0,len(k)-1),
        objective_range=float(np.ptp(o)),detector_chi2_range=float(np.ptp(chi)),
        kp_grid=k.tolist(),delta_objective=(o-o.min()).tolist(),weights=w.tolist())


def aggregate(root,out,truth,expected):
    out.mkdir(parents=True,exist_ok=False)
    groups={}
    for label,variant in (("planet","N5_noisy_planet"),("null","N3_noisy_null")):
        rows=[]
        for i in range(expected):
            path=root/f"{label}_{i:03d}"/"calibration.json"
            if not path.exists():
                rows.append(dict(realization=i,status="missing")); continue
            r=json.loads(path.read_text())
            if r["realization"]!=i or r["variant"]!=variant: raise ValueError("Realization mismatch")
            rows.append(r)
        groups[label]=rows
    p=[r for r in groups["planet"] if r["status"]=="complete"]
    n=[r for r in groups["null"] if r["status"]=="complete"]
    # Flag truncation instead of silently reporting those profiles as calibrated.
    good=[r for r in p if not r["boundary_minimum"] and r["endpoint_mass"]<.01 and r["std_kp_kms"]>0]
    z=np.array([(r["mean_kp_kms"]-truth)/r["std_kp_kms"] for r in good])
    stats=dict(expected_per_group=expected,planet_complete=len(p),null_complete=len(n),
        planet_untruncated=len(good),planet_excluded=len(p)-len(good),reference_kp_kms=truth,
        bias_kms=float(np.mean([r["mean_kp_kms"]-truth for r in good])) if good else None,
        empirical_scatter_kms=float(np.std([r["mean_kp_kms"] for r in good],ddof=1)) if len(good)>1 else None,
        mean_profile_std_kms=float(np.mean([r["std_kp_kms"] for r in good])) if good else None,
        z_mean=float(z.mean()) if len(z) else None,z_std=float(z.std(ddof=1)) if len(z)>1 else None,
        within_one_std=int(np.sum(abs(z)<=1)),within_two_std=int(np.sum(abs(z)<=2)),
        limitations="Conditional on fixed simulation geometry and Gaussian noise. Profile weights not posterior probabilities. Coverage is descriptive for untruncated successful profiles; exclusions reported. Objective range is grid-dependent and not a detection statistic or false-alarm probability.")
    (out/"summary.json").write_text(json.dumps(dict(statistics=stats,**groups),indent=2))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,2,figsize=(12,8),layout="constrained")
    for group,a in ((p,ax[0,0]),(n,ax[0,1])):
        for r in group: a.plot(r["kp_grid"],r["delta_objective"],alpha=.6)
        a.set(xlabel="Kp [km/s]",ylabel="Delta penalized objective")
    ax[0,0].set_title("Planet profiles"); ax[0,1].set_title("Null profiles")
    ax[1,0].axhline(truth,ls="--",color=".4",label="Generating reference")
    for r in good: ax[1,0].errorbar(r["realization"],r["mean_kp_kms"],yerr=r["std_kp_kms"],fmt="o",color="C0")
    ax[1,0].set(xlabel="Realization",ylabel="Kp [km/s]"); ax[1,0].legend()
    for i,group in enumerate((p,n)):
        ax[1,1].scatter(np.full(len(group),i),[r["objective_range"] for r in group],alpha=.7)
    ax[1,1].set(xticks=[0,1],xticklabels=["Planet","Null"],ylabel="Objective range on common grid")
    fig.savefig(out/"ensemble.png",dpi=180); plt.close(fig)
    print(json.dumps(stats,indent=2))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--reference-kp",type=float,required=True)
    p.add_argument("--expected",type=int,default=10)
    a=p.parse_args()
    aggregate(a.root,a.output,a.reference_kp,a.expected)


if __name__=="__main__": main()
