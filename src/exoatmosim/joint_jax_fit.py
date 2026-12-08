"""Continuous OOT joint fit using JAX derivatives and bounded SciPy least squares.

Optimization uses SciPy least_squares (https://docs.scipy.org/doc/scipy/)
with Jacobians from JAX (https://github.com/jax-ml/jax).
"""
import argparse
import json
from pathlib import Path
import numpy as np
from .joint_jax import forward,kernel_radius
import jax
import jax.numpy as jnp
from scipy.optimize import least_squares

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset",type=Path)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--rv-bounds",nargs=2,type=float,default=[-2.,2.])
    a=p.parse_args(argv)
    paths=sorted(a.dataset.glob("jax_*.npz"))
    if not paths: raise FileNotFoundError("No exported JAX datasets")
    if not -20<=a.rv_bounds[0]<a.rv_bounds[1]<=20: p.error("Invalid RV bounds")
    data=[]
    for path in paths:
        with np.load(path,allow_pickle=False) as f: data.append({k:f[k] for k in f.files})
    p0=[float(data[0]["rv_offset"])]; lo=[a.rv_bounds[0]]; hi=[a.rv_bounds[1]]
    models=[]; slices=[]; parity=[]
    for d in data:
        if float(d["rv_offset"])!=p0[0]: raise ValueError("Inconsistent initial shared RV")
        if not np.array_equal(d["stellar_wave"],data[0]["stellar_wave"]) or not np.array_equal(d["stellar_flux"],data[0]["stellar_flux"]): raise ValueError("Inconsistent shared stellar spectrum")
        x=d["x"]; dx=np.diff(x).mean()
        radius=kernel_radius(dx,float(d["resolution_bounds"][0]))
        restlo=np.exp(x[0])/(1+(float(d["stellar_rv"])+hi[0])/299792.458)
        resthi=np.exp(x[-1])/(1+(float(d["stellar_rv"])+lo[0])/299792.458)
        if restlo<d["stellar_wave"][0] or resthi>d["stellar_wave"][-1]: raise ValueError("Stellar coverage insufficient")
        free=d["free"]; n=len(free); start=len(p0)
        q=np.r_[d["columns"][free],d["resolution"]/1e5,d["shift"],d["continuum"]]
        lower=np.r_[np.zeros(n),d["resolution_bounds"][0]/1e5,-5.,-5.,np.full(len(d["continuum"])-1,-2.)]
        upper=np.r_[np.full(n,30.),d["resolution_bounds"][1]/1e5,5.,5.,np.full(len(d["continuum"])-1,2.)]
        p0.extend(q); lo.extend(lower); hi.extend(upper)
        sl=slice(start,len(p0)); slices.append(sl)
        def make_model(d,free,n,radius,sl):
            arrays={k:jnp.asarray(d[k]) for k in ("x","tau","stellar_wave","stellar_flux","edges","columns","design")}
            @jax.jit
            def model(p):
                q=p[sl]
                columns=arrays["columns"].at[free].set(q[:n])
                return forward(arrays["x"],arrays["tau"],arrays["stellar_wave"],arrays["stellar_flux"],arrays["edges"],float(d["airmass"]),columns,float(d["stellar_rv"])+p[0],q[n]*1e5,q[n+1],arrays["design"],q[n+2:],float(d["scale"]),radius=radius)
            return model
        models.append(make_model(d,free,n,radius,sl))
    p0=np.asarray(p0); lo=np.asarray(lo); hi=np.asarray(hi)
    if np.any(p0<lo-1e-8) or np.any(p0>hi+1e-8): raise ValueError("Reference solution outside requested bounds")
    p0=np.clip(p0,lo+1e-9,hi-1e-9)
    for d,m in zip(data,models):
        pred=np.asarray(m(p0)); mask=d["train"]|d["hold"]
        error=(pred[mask]-d["reference"][mask])/d["sigma"][mask]
        rms=float(np.sqrt(np.mean(error**2)))
        parity.append(dict(exposure=int(d["exposure"]),rms_sigma=rms,max_sigma=float(np.max(np.abs(error)))))
        if not np.isfinite(rms) or rms>.01: raise ValueError("JAX/SciPy real-data parity failed: "+str(parity[-1]))
    print("Real-data parity:",parity,flush=True)
    indices=[np.flatnonzero(d["train"]) for d in data]
    @jax.jit
    def residual(p):
        return jnp.concatenate([(m(p)[ix]-jnp.asarray(d["y"][ix]))/jnp.asarray(d["sigma"][ix]) for d,m,ix in zip(data,models,indices)])
    jac=jax.jacfwd(residual)
    fit=least_squares(lambda p:np.asarray(residual(p)),p0,jac=lambda p:np.asarray(jac(p)),bounds=(lo,hi),x_scale="jac",loss="soft_l1",f_scale=3.,max_nfev=150,verbose=1)
    a.output.mkdir(parents=True,exist_ok=False)
    results=[]
    for d,m,sl in zip(data,models,slices):
        pred=np.asarray(m(fit.x)); q=fit.x[sl]; n=len(d["free"])
        columns=d["columns"].copy(); columns[d["free"]]=q[:n]
        def rms(v,mask): return float(np.sqrt(np.mean(((v[mask]-d["y"][mask])/d["sigma"][mask])**2)))
        results.append(dict(exposure=int(d["exposure"]),resolution=float(q[n]*1e5),shift_kms=float(q[n+1]),columns=columns.tolist(),continuum=q[n+2:].tolist(),reference_hold=rms(d["reference"],d["hold"]),jax_hold=rms(pred,d["hold"]),reference_train=rms(d["reference"],d["train"]),jax_train=rms(pred,d["train"])))
        np.savez_compressed(a.output/f"exposure_{int(d['exposure']):04d}.npz",wavelength_nm=np.exp((d["edges"][1:]+d["edges"][:-1])/2),flux=d["y"],sigma=d["sigma"],train=d["train"],hold=d["hold"],reference=d["reference"],prediction=pred)
    report=dict(success=bool(fit.success),message=fit.message,shared_rv_offset=float(fit.x[0]),training_cost=float(fit.cost),parity=parity,results=results,limitations="Fixed stellar broadening, Gaussian LSF, robust training objective, no calibrated posterior or planet")
    (a.output/"fit.json").write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2),flush=True)
    from .joint_jax_plots import plot_directory
    plot_directory(a.output)
    return 0 if fit.success else 1

if __name__=="__main__":
    raise SystemExit(main())
