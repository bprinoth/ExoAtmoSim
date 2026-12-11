"""Post-extraction physical axis experiments for the original numerical injection.

Generate in the POSEIDON environment, score in the native inference environment.
No fitted or simulated detector data are modified. No opacity cache yet.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np


def axes():
    yield ("reference", 0., 0., 0.)
    for j, name in enumerate(("temperature", "CO", "H2O")):
        for v in ((-200., -100., 100., 200.) if j == 0 else (-.5, -.25, .25, .5)):
            p = [0., 0., 0.]
            p[j] = v
            yield (f"{name}_{v:+g}", *p)


def perturb(mixing, bulk, co, water):
    """Preserve supplied total at each layer, not a fictional normalized gas."""
    x = {k: np.array(v, float, copy=True) for k, v in mixing.items()}
    old = sum(x.values())
    reservoir = sum(x[k] for k in bulk)
    for k, v in (("CO", co), ("H2O", water)):
        if k not in x or k in bulk:
            raise ValueError(f"Missing non-bulk species {k}")
        x[k] *= 10**v
    target = reservoir + old - sum(x.values())
    if np.any(target < 0) or np.any(reservoir <= 0):
        raise ValueError("Perturbation exceeds available bulk reservoir")
    for k in bulk:
        x[k] *= target / reservoir
    np.testing.assert_allclose(sum(x.values()), old, atol=1e-12, rtol=1e-12)
    return x


def generate(a):
    from .config import Config
    from .atmosphere import Atmosphere
    from .profiles import AbundanceProfile
    from .poseidon import PoseidonTransmissionModel, Composition
    from .observing.native_orders import vacuum
    cfg = Config.from_file(a.original/"config")
    atm = Atmosphere.from_config(cfg, config_dir=a.original)
    ab = AbundanceProfile.from_file(a.original/"diagnostics/fastchem_abundances.dat",
        bulk_species=cfg["bulk_species"]).on_atmosphere(atm)
    model = PoseidonTransmissionModel.from_config(cfg, config_path=a.original/"config")
    saved = a.original/"diagnostics/poseidon_arrays"
    wl = np.load(saved/"wavelength_um.npy", allow_pickle=False)
    flux = np.load(saved/"transmission.npy", allow_pickle=False)
    with np.load(a.truth, allow_pickle=False) as f:
        vw = vacuum(f["wavelength_nm"], str(f["wavelength_medium"].item()))
        np.testing.assert_array_equal(f["flux"], flux)
    if vw.shape != wl.shape or np.max(abs(np.log(vw/(wl*1000))*299792.458)) > .01:
        raise ValueError("Original and injected wavelength grids do not match by index")
    # Use exactly the injection's converted coordinate for scoring, not a second conversion.
    with np.load(a.measurement, allow_pickle=False) as f:
        lo, hi = np.exp(f["planet_knots"][[3,-4]])
    keep = np.ones(len(wl), bool) if a.full_grid else ((vw >= lo-1) & (vw <= hi+1))
    w = wl[keep]; v = vw[keep]; ref = flux[keep]
    if v[0] >= lo or v[-1] <= hi:
        raise ValueError("Physical library does not cover spline domain")
    report = dict(reference_temperature_K=float(atm.temperature_k[0]),
        full_grid=a.full_grid, samples=len(w), reference_pressure_bar=cfg.get_float("P_ref_bar",1.),
        truth_sha256=hashlib.sha256(a.truth.read_bytes()).hexdigest(),
        measurement_sha256=hashlib.sha256(a.measurement.read_bytes()).hexdigest(),
        models=[], limitations="Original incomplete composition and coarse wavelength grid; fixed chemistry for temperature changes; bulk compensation preserves supplied sum; opacity interpolation follows existing adapter.")
    spectra=[]
    for name, dt, co, water in axes():
        print("Computing",name,flush=True)
        composition = perturb(ab.mixing_ratios, ab.bulk_species, co, water)
        temperature = atm.temperature_k+dt
        spectrum = model.compute_transmission(name="WASP189_RET05", config=cfg,
            atmosphere=Atmosphere(atm.pressure_bar,temperature),
            composition=Composition(composition),bulk_species=ab.bulk_species,wavelength_um=w)
        np.testing.assert_array_equal(spectrum.wavelength_um,w)
        y = np.asarray(spectrum.transmission)
        r=(y-ref)*1e6
        row=dict(name=name,delta_temperature_K=dt,delta_log_CO=co,delta_log_H2O=water,
                 rms_from_reference_ppm=float(np.sqrt(np.mean(r*r))),
                 structure_rms_ppm=float(np.std(r)),max_abs_ppm=float(np.max(abs(r))))
        report["models"].append(row)
        (a.output/"generation.json").write_text(json.dumps(report,indent=2))
        print(json.dumps(row),flush=True)
        if name=="reference" and row["max_abs_ppm"] > .01:
            raise RuntimeError("Reference reproduction failed: if using cropped grid, retry --full-grid")
        spectra.append(y)
        np.savez_compressed(a.output/"physical_models.npz",wavelength_vacuum_nm=v,
            raw_wavelength_um=w,flux=np.array(spectra),reference_flux=ref,
            parameters=np.array([[r[k] for k in ("delta_temperature_K","delta_log_CO","delta_log_H2O")] for r in report["models"]]),
            names=np.array([r["name"] for r in report["models"]]))


def score(a):
    from scipy.interpolate import BSpline
    from scipy.linalg import cho_factor, cho_solve
    from .retrieval_information import ScoreLikelihood
    from .observing.native_pixel_forward import interpolator
    gen=json.loads((a.output/"generation.json").read_text())
    if hashlib.sha256(a.measurement.read_bytes()).hexdigest()!=gen["measurement_sha256"]:
        raise ValueError("Measurement changed after model generation")
    with np.load(a.measurement,allow_pickle=False) as f:
        k=f["planet_knots"]; E=f["information"]; G=f["score_covariance"]
        s=f["score"]; sp=f["profile_score"]
        if f["coefficient_unit"].item()!="1000 ppm" or f["wavelength_coordinate"].item()!="log vacuum nm":
            raise ValueError("Unexpected measurement units")
    with np.load(a.output/"physical_models.npz",allow_pickle=False) as f:
        names=f["names"]; params=f["parameters"]; flux=f["flux"]; w=f["wavelength_vacuum_nm"]
    if list(names)!=[r[0] for r in axes()]:
        raise ValueError("Incomplete physical grid")
    x=np.linspace(k[3],k[-4],max(12000,len(s)*20))
    B=BSpline.design_matrix(x,k,3).tocsr()
    Y=np.column_stack([(1-interpolator(w,y)(x))*1000 for y in flux])
    C=cho_solve(cho_factor((B.T@B).toarray()),B.T@Y)
    error=(B@C-Y)*1000
    one=np.ones(len(s)); like=ScoreLikelihood(G,1e-8)
    A=like.W@E; z=like.W@s; u=A@one
    # Analytically profile one common free additive depth per model.
    b=u@(z[:,None]-A@C)/(u@u)
    residual=z[:,None]-A@C-u[:,None]*b
    h=residual[:,[0]]-residual
    ds=np.sum(h*h,axis=0)-2*residual[:,0]@h
    bp=(one@(sp[:,None]-E@C))/(one@E@one)
    D=C+one[:,None]*bp
    diff=D-D[:,[0]]
    dp=np.sum(diff*(E@diff),axis=0)+2*(E@D[:,0]-sp)@diff
    rows=[]
    for i,name in enumerate(names):
        rows.append(dict(name=str(name),parameters=params[i].tolist(),
            sampling_delta_vs_reference=float(ds[i]),profile_delta_vs_reference=float(dp[i]),
            sampling_offset_ppm=float(b[i]*1000),profile_offset_ppm=float(bp[i]*1000),
            spline_projection_rms_ppm=float(np.sqrt(np.mean(error[:,i]**2)))))
    # Central derivatives in normalized units (100 K, .25 dex, .25 dex).
    J=np.column_stack([(C[:,3]-C[:,2])/2,(C[:,7]-C[:,6])/2,(C[:,11]-C[:,10])/2])
    AJ=A@J; AJ-=u[:,None]*(u@AJ)/(u@u)
    F=AJ.T@AJ
    EJ=E@J
    Fp=J.T@EJ-np.outer(one@EJ,one@EJ)/(one@E@one)
    _,sv,Vt=np.linalg.svd(AJ,full_matrices=False)
    rank=int(np.sum(sv>sv[0]*1e-8)) if sv[0]>0 else 0
    result=dict(models=rows,rank=like.rank,physical_rank=rank,
        physical_singular_values=sv.tolist(),normalized_parameter_units=[100,.25,.25],
        sampling_fisher=F.tolist(),profile_fisher=Fp.tolist(),
        limitations="Axis-only grid, local finite differences, fixed orbit, free broadband offset, no stellar leakage correction; not a posterior or coverage test.")
    if rank==3:
        cov=(Vt.T/sv**2)@Vt
        sd=np.sqrt(np.diag(cov))
        result["local_sampling_sigma"]=(sd*np.array([100,.25,.25])).tolist()
        result["local_sampling_correlation"]=(cov/np.outer(sd,sd)).tolist()
    (a.output/"likelihood.json").write_text(json.dumps(result,indent=2))
    np.savez_compressed(a.output/"physical_coefficients.npz",coefficients=C,parameters=params,names=names,planet_knots=k)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,3,figsize=(14,7),layout="constrained")
    for j,label in enumerate(("Temperature [K]","log CO [dex]","log H2O [dex]")):
        ids=np.r_[0,np.arange(1+4*j,5+4*j)]
        ids=ids[np.argsort(params[ids,j])]
        ax[0,j].plot(params[ids,j],ds[ids],"o-",label="Sampling")
        ax[0,j].plot(params[ids,j],dp[ids],"s--",label="Local detector profile")
        ax[0,j].set(xlabel=label,ylabel="Delta objective vs reference")
        ax[0,j].legend()
        for i in ids:
            if i:
                ax[1,j].plot(np.exp(x),(Y[:,i]-Y[:,0])*1000,label=str(names[i]))
        ax[1,j].set(xlabel="Vacuum wavelength [nm]",ylabel="Intrinsic depth change [ppm]")
        ax[1,j].legend(fontsize=8)
    fig.savefig(a.output/"physical_likelihood.png",dpi=180)
    plt.close(fig)
    print(json.dumps(result,indent=2))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("generate","score"))
    p.add_argument("--original",type=Path)
    p.add_argument("--truth",type=Path)
    p.add_argument("--measurement",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--full-grid",action="store_true")
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    if a.mode=="generate":
        if a.original is None or a.truth is None: p.error("generate requires --original and --truth")
        generate(a)
    else: score(a)

if __name__=="__main__":
    main()
