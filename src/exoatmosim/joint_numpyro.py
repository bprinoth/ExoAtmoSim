"""Experimental posterior inference on portable native-pixel OOT datasets.

Inference uses NumPyro (Phan, Pradhan & Jankowiak 2019;
https://num.pyro.ai/en/stable/getting_started.html) and its NUTS sampler
(Hoffman & Gelman 2014, JMLR 15, 1593). JAX supplies differentiation.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from .joint_jax import forward,kernel_radius,C
import jax
import jax.numpy as jnp
import numpyro
import numpyro.distributions as dist
from numpyro.infer import MCMC,NUTS,init_to_value
from numpyro.diagnostics import summary

def load_data(folder):
    data=[]
    for path in sorted(folder.glob("jax_*.npz")):
        with np.load(path,allow_pickle=False) as f: d={k:f[k] for k in f.files}
        if not np.any(d["train"]) or not np.any(d["hold"]) or np.any(d["train"]&d["hold"]):
            raise ValueError("Invalid train/hold masks")
        mask=d["train"]|d["hold"]
        if not np.isfinite(d["y"][mask]).all() or not np.isfinite(d["sigma"][mask]).all() or np.any(d["sigma"][mask]<=0):
            raise ValueError("Invalid observed data")
        x=d["x"]; v=float(d["stellar_rv"])
        if np.exp(x[0])/(1+(v+2)/C)<d["stellar_wave"][0] or np.exp(x[-1])/(1+(v-2)/C)>d["stellar_wave"][-1]:
            raise ValueError("Insufficient stellar coverage")
        if x[0]>d["edges"][0]-5/C-5/(2.35482*float(d["resolution_bounds"][0])) or x[-1]<d["edges"][-1]+5/C+5/(2.35482*float(d["resolution_bounds"][0])):
            raise ValueError("Insufficient LSF padding")
        if data and (not np.array_equal(d["stellar_wave"],data[0]["stellar_wave"]) or not np.array_equal(d["stellar_flux"],data[0]["stellar_flux"])):
            raise ValueError("Stellar spectra differ")
        d["radius"]=kernel_radius(np.diff(x).mean(),float(d["resolution_bounds"][0]))
        d["id"]=str(int(d["exposure"]))
        d["ix"]=np.flatnonzero(d["train"])
        data.append(d)
    if not data or len({d["id"] for d in data})!=len(data): raise ValueError("Missing or duplicate exposures")
    return data

def predict(d,rv,water,resolution,shift,continuum):
    columns=jnp.asarray(d["columns"]).at[d["free"]].set(water)
    return forward(jnp.asarray(d["x"]),jnp.asarray(d["tau"]),jnp.asarray(d["stellar_wave"]),jnp.asarray(d["stellar_flux"]),jnp.asarray(d["edges"]),float(d["airmass"]),columns,float(d["stellar_rv"])+rv,resolution,shift,jnp.asarray(d["design"]),continuum,float(d["scale"]),radius=d["radius"])

def model(data):
    rv=numpyro.sample("stellar_rv_offset",dist.TruncatedNormal(0.,1.,low=-2.,high=2.))
    for d in data:
        s=d["id"]; n=len(d["free"])
        # Broad physical column priors, not centered on fits to these data.
        water=numpyro.sample("water_"+s,dist.TruncatedNormal(jnp.ones(n),2.,low=0.,high=30.).to_event(1))
        lo,hi=map(float,d["resolution_bounds"])
        resolution=numpyro.sample("resolution_"+s,dist.Uniform(lo/1e5,hi/1e5))*1e5
        shift=numpyro.sample("shift_"+s,dist.TruncatedNormal(0.,2.,low=-5.,high=5.))
        degree=len(d["continuum"])
        continuum=numpyro.sample("continuum_"+s,dist.Normal(jnp.zeros(degree),jnp.ones(degree)*.5).to_event(1))
        noise=numpyro.sample("noise_"+s,dist.LogNormal(0.,1.))
        pred=predict(d,rv,water,resolution,shift,continuum)
        ix=d["ix"]
        numpyro.sample("flux_"+s,dist.StudentT(4.,pred[ix],jnp.asarray(d["sigma"][ix])*noise).to_event(1),obs=jnp.asarray(d["y"][ix]))

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset",type=Path)
    p.add_argument("--initial-fit",type=Path,required=True,help="Directory containing joint_jax_fit fit.json")
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--warmup",type=int,default=500)
    p.add_argument("--samples",type=int,default=500)
    p.add_argument("--chains",type=int,default=2)
    p.add_argument("--seed",type=int,default=42)
    p.add_argument("--target-accept",type=float,default=.9)
    p.add_argument("--max-tree-depth",type=int,default=8)
    a=p.parse_args(argv)
    if min(a.warmup,a.samples,a.chains,a.max_tree_depth)<1 or not .5<a.target_accept<1: p.error("Invalid sampler settings")
    data=load_data(a.dataset)
    fit=json.loads((a.initial_fit/"fit.json").read_text())
    if not fit["success"]: raise ValueError("Initial optimization failed")
    rows={str(r["exposure"]):r for r in fit["results"]}
    if set(rows)!={d["id"] for d in data}: raise ValueError("Initial fit exposure mismatch")
    initial={"stellar_rv_offset":np.clip(fit["shared_rv_offset"],-1.99,1.99)}
    parity=[]
    for d in data:
        s=d["id"]; r=rows[s]; lo,hi=d["resolution_bounds"]
        water=np.asarray(r["columns"])[d["free"]]
        pred=np.asarray(predict(d,fit["shared_rv_offset"],water,r["resolution"],r["shift_kms"],np.asarray(r["continuum"])))
        with np.load(a.initial_fit/f"exposure_{int(s):04d}.npz",allow_pickle=False) as f:
            for k,dk in (("flux","y"),("sigma","sigma"),("train","train"),("hold","hold")):
                if not np.array_equal(f[k],d[dk]): raise ValueError("Initial fit data mismatch")
            mask=d["train"]|d["hold"]
            err=np.sqrt(np.mean(((pred[mask]-f["prediction"][mask])/d["sigma"][mask])**2))
        if not np.isfinite(err) or err>.01: raise ValueError("Initial fit parity failed")
        parity.append(float(err))
        initial.update({"water_"+s:np.clip(water,.001,29.999),"resolution_"+s:np.clip(r["resolution"],lo+100,hi-100)/1e5,"shift_"+s:np.clip(r["shift_kms"],-4.99,4.99),"continuum_"+s:np.asarray(r["continuum"]),"noise_"+s:2.})
    a.output.mkdir(parents=True,exist_ok=False)
    kernel=NUTS(lambda:model(data),init_strategy=init_to_value(values=initial),target_accept_prob=a.target_accept,max_tree_depth=a.max_tree_depth)
    sampler=MCMC(kernel,num_warmup=a.warmup,num_samples=a.samples,num_chains=a.chains,chain_method="sequential")
    sampler.run(jax.random.PRNGKey(a.seed),extra_fields=("diverging","num_steps","accept_prob"))
    samples={k:np.asarray(v) for k,v in sampler.get_samples(group_by_chain=True).items()}
    extra={k:np.asarray(v) for k,v in sampler.get_extra_fields(group_by_chain=True).items()}
    np.savez_compressed(a.output/"posterior.npz",**samples)
    np.savez_compressed(a.output/"sampler.npz",**extra)
    stats=summary(samples,group_by_chain=True) if a.samples>=4 else {}
    clean={k:{n:np.asarray(v).tolist() for n,v in s.items()} for k,s in stats.items()}
    report=dict(chains=a.chains,warmup=a.warmup,samples=a.samples,seed=a.seed,divergences=int(extra["diverging"].sum()),max_depth_hits=int(np.sum(extra["num_steps"]>=2**a.max_tree_depth-1)),mean_accept=float(extra["accept_prob"].mean()),initial_parity_sigma=parity,diagnostics=clean,priors="RV truncated N(0,1) [-2,2] km/s; water truncated N(1,2) [0,30]; R uniform exported bounds; shift truncated N(0,2) [-5,5]; log continuum N(0,.5); noise multiplier LogNormal(0,1); StudentT df=4",limitations="Fixed stellar broadening, independent pixel likelihood, empirical initial masks and fixed non-water columns, no planet, not calibrated detection evidence")
    (a.output/"summary.json").write_text(json.dumps(report,indent=2))
    from .joint_numpyro_plots import plot_results
    plot_results(data,samples,extra,a.output,a.seed)
    print("Divergences:",report["divergences"],"maximum tree depth hits:",report["max_depth_hits"],flush=True)
    sampler.print_summary()
    return 0

if __name__=="__main__":
    raise SystemExit(main())
