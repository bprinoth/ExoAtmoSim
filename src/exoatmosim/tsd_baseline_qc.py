"""Diagnostic-only baseline reliability map from OOT scoring pixels.

Estimate excess standardized residual power by detector pixel and night,
then transport it using actual transit geometry and the squared, unprojected
planet design. This is a risk proxy, NOT a calibrated covariance or bias
estimate. No quality mask, likelihood, or extraction weights are modified.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline
from .tsd_planet import load_model,attach_baseline,geometry
from .observing.native_pixel_forward import C
from .observational_extract import sha
from .observational_oot_diagnostics import atomic_json
from .observational_planet_tests import save
from . import tsd_baseline

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("oot","correction","extraction","output"):
        p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args()
    settings=json.loads((a.extraction/"settings.json").read_text())
    M,c,theta,_,it,prov=load_model(a.oot,settings["stellar_spacing"])
    prov.update(attach_baseline(M,a.oot,settings["stellar_spacing"],prov,a.correction))
    for key,val in prov.items():
        if settings[key]!=val: raise ValueError(f"Extraction provenance mismatch {key}")
    report=json.loads((a.correction/"summary.json").read_text())
    with np.load(a.correction/"heldout_residuals.npz",allow_pickle=False) as f:
        ids=f["ids"]; mask=f["score_mask"]; residuals=[f["baseline"],f["corrected"]]
    np.testing.assert_array_equal(ids,report["test_ids"])
    if mask.shape!=residuals[0].shape or mask.shape!=residuals[1].shape: raise ValueError("Held-out residual shape mismatch")
    if not np.all(M.d["weight"][ids]==0): raise ValueError("Non-OOT residual inputs")
    with np.load(a.extraction/"actual"/"measurement.npz",allow_pickle=False) as f:
        k=f["knots"]; cc=f["coefficients"]
    if sha(a.extraction/"actual"/"measurement.npz")!=json.loads((a.extraction/"actual"/"summary.json").read_text())["measurement_sha256"]: raise ValueError("Measurement hash mismatch")
    with np.load(a.extraction/"actual"/"spectral_quality.npz",allow_pickle=False) as f:
        wave=f["wavelength_nm"]; keep=f["mask"]; sigma=f["sampling_sigma_ppm"]
    B=BSpline.design_matrix(np.clip(np.log(wave),k[3],k[-4]),k,3).tocsr()
    n=len(cc); total=np.zeros(n); covered=np.zeros(n); power=np.zeros((2,n))
    profiles={}; pernight={}
    # Pool adjacent detector samples within a fixed 5-pixel neighborhood.
    # Require at least 5 actual held-out samples in that neighborhood.
    for night in np.unique(M.d["seed"]):
        take=M.d["seed"][ids]==night
        count=mask[take].sum(axis=0)
        samples=np.convolve(count,np.ones(5),mode="same")
        valid=samples>=5
        raw=[]
        for r in residuals:
            v=np.convolve(np.sum(np.where(mask[take],r[take]**2,0),axis=0),np.ones(5),mode="same")
            raw.append(np.divide(v,samples,out=np.full_like(v,np.nan),where=valid))
        profiles[int(night)]=(samples,np.array(raw))
        h=np.zeros(n); hcov=np.zeros(n); risk=np.zeros((2,n))
        for i in it[M.d["seed"][it]==night]:
            q,_,_=tsd_baseline.local(M,i,c,theta[i],M.baseline_alpha)
            z,x,wt,f,gg=tsd_baseline.nodes(M,i,c,q,M.baseline_alpha)
            f+=M.baseline_alpha*gg
            nn=len(z)-1; g=M.d["valid"][i,:nn]
            if np.any(f[g]<=0) or not np.isfinite(f[g]).all(): raise ValueError("Invalid corrected baseline")
            P=BSpline.design_matrix(x.ravel()-np.log1p(M.d["vp"][i]/C),k,3).tocsr()
            W=sparse.csr_matrix(((wt*f*(-1e-3*M.d["weight"][i])).ravel(),(np.repeat(np.arange(nn),len(M.nodes)),np.arange(x.size))),shape=(nn,x.size))
            A=(W@P).multiply(M.w[i,:nn,None]).tocsr()[g]
            A2=A.power(2)
            h+=np.asarray(A2.sum(axis=0)).ravel()
            usable=valid[:nn][g]
            hcov+=np.asarray(A2[usable].sum(axis=0)).ravel()
            for j in range(2):
                excess=np.maximum(raw[j][:nn][g][usable]-1,0)
                risk[j]+=np.asarray(A2[usable].T@excess).ravel()
        total+=h; covered+=hcov; power+=risk
        pernight[int(night)]=dict(exposures=int(np.sum(M.d["seed"][it]==night)),detector_profile_coverage=float(valid.mean()))
        print("night",night,pernight[int(night)],flush=True)
    den=np.asarray(B@covered).ravel(); allinfo=np.asarray(B@total).ravel()
    coverage=np.divide(den,allinfo,out=np.zeros_like(den),where=allinfo>0)
    risk=np.array([np.sqrt(np.divide(B@v,den,out=np.full_like(den,np.nan),where=den>0)) for v in power])
    out=a.output.resolve()
    for r in (a.oot,a.correction,a.extraction):
        r=r.resolve()
        if out==r or r in out.parents or out in r.parents: raise ValueError("Separate QC output required")
    out.mkdir(parents=True,exist_ok=False)
    save(out/"baseline_reliability.npz",wavelength_nm=wave,quality_mask=keep,coverage=coverage,
        original_excess_rms_proxy=risk[0],corrected_excess_rms_proxy=risk[1],sampling_sigma_ppm=sigma)
    summary=dict(**prov,heldout_residuals_sha256=sha(a.correction/"heldout_residuals.npz"),
        by_night=pernight,retained_median_coverage=float(np.median(coverage[keep])),
        retained_median_excess_proxy=[float(np.nanmedian(v[keep])) for v in risk],
        limitations="Five-pixel detector-index pooling, minimum five scored samples, squared unprojected actual planet design as transport weights. Positive excess residual power above nominal unity, not a significance threshold or covariance. Can miss moving stellar features and correlated/systematic residuals; OOT-to-IT generalization not guaranteed. No masks or weights changed; no truth used.")
    atomic_json(out/"summary.json",summary)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(4,1,figsize=(14,10),sharex=True,layout="constrained")
    ax[0].plot(wave,B@cc*1000,lw=.8); ax[0].set_ylabel("Depth ppm")
    ax[1].plot(wave,risk[0],label="Original residual risk"); ax[1].plot(wave,risk[1],label="Corrected residual risk"); ax[1].legend(); ax[1].set_ylabel("Excess sigma proxy")
    ax[2].plot(wave,coverage); ax[2].set_ylabel("Reliability coverage")
    ax[3].plot(wave,sigma); ax[3].set(yscale="log",ylabel="Sampling sigma ppm",xlabel="Planet rest vacuum nm")
    for a1 in ax: a1.fill_between(wave,0,1,where=~keep,transform=a1.get_xaxis_transform(),color=".7",alpha=.18)
    fig.savefig(out/"baseline_reliability.png",dpi=150); plt.close(fig)
    fig,ax=plt.subplots(len(profiles),1,figsize=(14,3*len(profiles)),squeeze=False,layout="constrained")
    for a1,(night,(samples,raw)) in zip(ax[:,0],profiles.items()):
        a1.plot(np.sqrt(raw[0]),label="Original"); a1.plot(np.sqrt(raw[1]),label="Corrected"); a1.axhline(1,color=".5"); a1.legend(); a1.set(title=f"Night {night}",xlabel="Native detector pixel index",ylabel="Held-out RMS / sigma")
    fig.savefig(out/"detector_reliability.png",dpi=150); plt.close(fig)
    print(json.dumps(summary,indent=2))
if __name__=="__main__": main()
