"""Diagnostics for the OOT NumPyro model."""
import numpy as np
from pathlib import Path

def plot_results(data,samples,extra,output,seed):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import jax
    import jax.numpy as jnp
    from .joint_numpyro import predict
    output=Path(output)
    labels=[]; arrays=[]
    for key,value in samples.items():
        v=np.asarray(value)
        for index in np.ndindex(v.shape[2:]):
            labels.append(key+("["+",".join(map(str,index))+"]" if index else ""))
            arrays.append(v[(slice(None),slice(None))+index])
    fig,axs=plt.subplots(len(labels),1,figsize=(11,max(5,1.3*len(labels))),squeeze=False,layout="constrained")
    for ax,label,v in zip(axs[:,0],labels,arrays):
        for chain in v: ax.plot(chain,lw=.5)
        ax.set_ylabel(label,fontsize=8)
    axs[-1,0].set_xlabel("Posterior draw")
    fig.savefig(output/"traces.png",dpi=140); plt.close(fig)
    # Compact corner plots: one exposure at a time plus shared stellar RV.
    for d in data:
        s=d["id"]
        keys=["stellar_rv_offset","water_"+s,"resolution_"+s,"shift_"+s,"noise_"+s]
        cols=[]; names=[]
        for k in keys:
            v=samples[k]
            if v.ndim==2:
                cols.append(v.ravel()); names.append(k.replace("_"+s,""))
            else:
                for i in range(v.shape[-1]):
                    cols.append(v[:,:,i].ravel()); names.append("water "+str(i))
        n=len(cols)
        fig,axs=plt.subplots(n,n,figsize=(2*n,2*n),squeeze=False,layout="constrained")
        for i in range(n):
            for j in range(n):
                ax=axs[i,j]
                if j>i: ax.axis("off"); continue
                if i==j: ax.hist(cols[i],bins=30,density=True)
                else: ax.scatter(cols[j],cols[i],s=2,alpha=.25)
                if i==n-1: ax.set_xlabel(names[j],fontsize=8)
                else: ax.set_xticklabels([])
                if j==0 and i>0: ax.set_ylabel(names[i],fontsize=8)
                elif j>0: ax.set_yticklabels([])
        fig.savefig(output/f"corner_{int(s):04d}.png",dpi=130); plt.close(fig)
        flat={k:v.reshape((-1,)+v.shape[2:]) for k,v in samples.items()}
        rng=np.random.default_rng(seed+int(s))
        ix=rng.choice(len(flat["stellar_rv_offset"]),size=min(100,len(flat["stellar_rv_offset"])),replace=False)
        fn=jax.jit(lambda rv,water,res,shift,cont:predict(d,rv,water,res*1e5,shift,cont))
        mu=np.array([np.asarray(fn(flat["stellar_rv_offset"][i],flat["water_"+s][i],flat["resolution_"+s][i],flat["shift_"+s][i],flat["continuum_"+s][i])) for i in ix])
        draws=mu+rng.standard_t(4,size=mu.shape)*d["sigma"][None,:]*flat["noise_"+s][ix,None]
        q=np.quantile(mu,[.025,.5,.975],axis=0)
        predictive=np.quantile(draws,[.025,.5,.975],axis=0)
        w=np.exp((d["edges"][1:]+d["edges"][:-1])/2); mask=d["train"]|d["hold"]
        scale=float(d["scale"]); y=d["y"]; sig=d["sigma"]
        np.savez_compressed(output/f"predictive_{int(s):04d}.npz",wavelength_nm=w,flux=y,sigma=sig,train=d["train"],hold=d["hold"],model_quantiles=q,predictive_quantiles=predictive,quantile_levels=[.025,.5,.975])
        fig,axs=plt.subplots(3,1,figsize=(15,9),sharex=True,layout="constrained")
        def masked(v): return np.where(mask,v,np.nan)
        axs[0].plot(w,masked(y/scale),label="Observed",lw=.7)
        axs[0].plot(w,masked(q[1]/scale),label="Posterior median",lw=.7)
        axs[0].fill_between(w,masked(q[0]/scale),masked(q[2]/scale),alpha=.4,label="95% model interval")
        axs[0].set_ylabel("Relative flux")
        axs[1].plot(w,masked((y-q[1])/sig),lw=.7,label="Residual / reported sigma")
        axs[1].scatter(w[d["hold"]],((y-q[1])/sig)[d["hold"]],s=4,label="Held out")
        axs[1].axhline(0,color="gray"); axs[1].set_ylabel("Standardized residual")
        axs[2].fill_between(w,masked((predictive[0]-q[1])/scale*100),masked((predictive[2]-q[1])/scale*100),alpha=.3,label="95% predictive interval")
        axs[2].plot(w,masked((y-q[1])/scale*100),lw=.6,label="Observed residual")
        axs[2].set(xlabel="Vacuum pixel-midpoint wavelength (nm)",ylabel="Residual (% median flux)")
        for ax in axs: ax.legend()
        fig.suptitle("Exposure "+s); fig.savefig(output/f"predictive_{int(s):04d}.png",dpi=160); plt.close(fig)
    fig,axs=plt.subplots(2,1,figsize=(10,5),layout="constrained")
    for steps,div in zip(extra["num_steps"],extra["diverging"]):
        axs[0].plot(steps,lw=.6)
        axs[1].plot(div.astype(int),lw=.6)
    axs[0].set_ylabel("Leapfrog steps"); axs[1].set(ylabel="Divergence",xlabel="Posterior draw")
    fig.savefig(output/"sampler_diagnostics.png",dpi=150); plt.close(fig)
