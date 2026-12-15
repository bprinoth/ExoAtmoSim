"""Simulation-only post-extraction validation. No production imports of this module.
SIM02 compares the broadened physical truth through the saved response.
SIM03 uses saved noiseless null pixels and exact physical planet differences
as controls; the planet design uses only pixel-integrated null flux, not
planet truth. Same observed noise weights, spline gauge and prior.
"""
import argparse,json
from pathlib import Path
import numpy as np
from astropy.io import fits
from scipy.interpolate import BSpline
from scipy.ndimage import gaussian_filter1d
from scipy.linalg import eigh
from scipy import sparse
from .observational_extract import sha,metadata
from .observing.native_orders import vacuum
from .observing.native_pixel_forward import C,pixel_edges,interpolator
from .tsd_planet import load_model,geometry
from .observational_planet_tests import save,solve
from .observational_oot_diagnostics import atomic_json
from .tsd_quality import export

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("oot","extraction","campaign","output"): p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--seeds",type=int,nargs="+",required=True)
    p.add_argument("--reference",type=Path,help="Previous SIM02 comparison directory for fixed-mask paired comparison")
    a=p.parse_args()
    settings=json.loads((a.extraction/"settings.json").read_text())
    meta=json.loads((a.oot/"settings.json").read_text())
    if meta.get("source_kind")!="observation_manifest": raise ValueError("Require synthetic observation manifest")
    manifest=Path(meta["source"]); plan=json.loads(manifest.read_text())
    M,c,theta,oot,it,prov=load_model(a.oot,settings["stellar_spacing"])
    for key,val in prov.items():
        if settings[key]!=val: raise ValueError(f"Extraction provenance mismatch {key}")
    if "baseline_source" in settings:
        from .tsd_planet import attach_baseline
        correction=attach_baseline(M,a.oot,settings["stellar_spacing"],prov,Path(settings["baseline_source"]))
        for key,val in correction.items():
            if settings[key]!=val: raise ValueError(f"Correction provenance mismatch {key}")
        prov.update(correction)
    folder=a.extraction/"actual"; meas=folder/"measurement.npz"
    rec=json.loads((folder/"summary.json").read_text())
    if sha(meas)!=rec["measurement_sha256"]: raise ValueError("Measurement changed")
    with np.load(meas,allow_pickle=False) as f:
        k=f["knots"]; cc=f["coefficients"]; H=f["H"]; R=f["response"]; V=f["sampling_covariance"]; prior=f["prior"]
    with np.load(folder/"spectral_quality.npz",allow_pickle=False) as f:
        wave=f["wavelength_nm"]; keep=f["mask"]; sigma=f["sampling_sigma_ppm"]
    current_keep=keep.copy()
    reference=None
    if a.reference:
        with np.load(a.reference/"comparison.npz",allow_pickle=False) as f:
            np.testing.assert_array_equal(f["knots"],k)
            np.testing.assert_array_equal(f["wavelength_nm"],wave)
            keep=f["original_quality_mask"].copy()
            reference=f["observed_coefficients"]-f["expected"]
        if not keep.any(): raise ValueError("Empty reference mask")
    x=np.log(wave); B=BSpline.design_matrix(np.clip(x,k[3],k[-4]),k,3).toarray()
    n=len(cc); roots=[Path(v) for v in plan["observations"]]
    if len(roots)!=len(a.seeds): raise ValueError("Seed count mismatch")
    if len(it)!=rec["exposures"]: raise ValueError("Exposure selection changed")
    out=a.output.resolve()
    for r in [a.oot,a.extraction,a.campaign,*roots]:
        r=r.resolve()
        if out==r or r in out.parents or out in r.parents: raise ValueError("Separate validation directory required")
    truth_coeff=None; truth_grid=None; hc=np.zeros_like(H); scores=np.zeros((3,n)); nights={}; records=[]; plots=[]
    seg=meta["segment"]
    for night,(root,seed) in enumerate(zip(roots,a.seeds)):
        src=a.campaign/f"seed_{seed:04d}"; m=json.loads((src/"campaign_manifest.json").read_text())
        if m["master_sha256"]!=plan["master_sha256"] or sha(src/"source_config")!=m["source_config_sha256"]: raise ValueError("Generating provenance mismatch")
        if float(m["resolution"])!=float(plan["config"]["resolution"]): raise ValueError("Resolution mismatch")
        rv=np.atleast_1d(np.genfromtxt(src/"rv_kms.csv",delimiter=",",names=True))
        t,am,vs,vp,w=metadata(root,plan["config"])
        np.testing.assert_allclose(t,rv["mid_jd_utc"],rtol=0,atol=1e-8)
        np.testing.assert_allclose(vs,rv["rvstar_observer_kms"],rtol=0,atol=1e-4)
        np.testing.assert_allclose(vp,rv["rvplanet_observer_kms"],rtol=0,atol=1e-4)
        np.testing.assert_allclose(w,rv["transit_weight"],rtol=0,atol=1e-6)
        np.testing.assert_array_equal(w>0,rv["transit_weight"]>0)
        rawwave=fits.getdata(src/"N4_planet"/f"wave_{seg}.fits")
        if rawwave.ndim==1: rawwave=np.broadcast_to(rawwave,(len(t),len(rawwave)))
        null=fits.getdata(src/"truth"/f"N2_joint_null_noiseless_{seg}.fits")/M.norm
        physical=fits.getdata(src/"truth"/f"N4_planet_noiseless_{seg}.fits")/M.norm
        if null.shape!=physical.shape or null.shape!=rawwave.shape or len(null)!=len(t): raise ValueError("Truth shape mismatch")
        with np.load(src/"truth"/"planet_intrinsic.npz",allow_pickle=False) as f:
            pw=vacuum(f["wavelength_nm"],str(f["wavelength_medium"])); pf=f["flux"]
        # Uniform log grid at original forward oversampling, padded beyond
        # empirical domain before instrumental convolution. Positive depth.
        res=float(m["resolution"]); sig=1/(res*np.sqrt(8*np.log(2))); lo=k[3]-10*sig; hi=k[-4]+10*sig
        gx=np.linspace(lo,hi,int(np.ceil((hi-lo)*res*m["forward_oversampling"]))+1)
        depth=gaussian_filter1d(1-interpolator(pw,pf)(gx),sig/(gx[1]-gx[0]),mode="nearest",truncate=8.)
        target=np.interp(x,gx,depth)*1000 # coefficient units = 1000 ppm
        tc=np.linalg.lstsq(B,target,rcond=None)[0]; tc-=tc.mean()
        if truth_coeff is None: truth_coeff=tc; truth_grid=target
        else: np.testing.assert_allclose(tc,truth_coeff,atol=1e-6,rtol=1e-6)
        hn=np.zeros_like(H); sn=np.zeros_like(scores); rows=[]
        for i in it[M.d["seed"][it]==night]:
            j=int(M.d["exposure"][i]); nn=len(M.geometry[i])-1
            g=M.d["valid"][i,:nn]; ww=M.w[i,:nn][g]
            e=vacuum(pixel_edges(rawwave[j]),m["wavelength_medium"])
            np.testing.assert_allclose(np.log(e),M.geometry[i]+M.mid,rtol=0,atol=1e-12)
            q=np.zeros(M.nq+2); z,xx,wt=geometry(M,i,q)
            base=null[j]; y=M.y[i,:nn]; exact=physical[j]
            if len(base)!=nn: raise ValueError("Native pixel count mismatch")
            # Exact pixel baseline times pixel-averaged resolved depth:
            # independent control, no subpixel star/telluric information.
            P=BSpline.design_matrix(xx.ravel()-np.log1p(vp[j]/C),k,3).tocsr()
            W=sparse.csr_matrix((wt.ravel(),(np.repeat(np.arange(nn),len(M.nodes)),np.arange(xx.size))),shape=(nn,xx.size))
            A=(W@P)[g].multiply((-1e-3*w[j]*base[g]*ww)[:,None]).tocsr()
            # Same constant-depth gauge: project per-exposure scalar
            # throughput only. All other baseline nuisance quantities known.
            q0=base[g]*ww; q0=q0/np.linalg.norm(q0)
            X=np.asarray(A.T@q0).ravel()
            h=(A.T@A).toarray()-np.outer(X,X)
            residuals=np.stack([(y-base)[g]*ww,(exact-base)[g]*ww,(y-exact)[g]*ww])
            ss=np.stack([np.asarray(A.T@(r-q0*(q0@r))).ravel() for r in residuals])
            hn+=h; sn+=ss
            rows.append((np.exp((z[1:]+z[:-1])/2+M.mid),g,y,base,exact,(y-exact)*M.w[i,:nn],(exact-base)*M.w[i,:nn],float(vp[j])))
        hc+=hn; scores+=sn; nights[night]=hn
        plots.append(rows)
        records.append(dict(seed=seed,exposures=len(rows),manifest_sha256=sha(src/"campaign_manifest.json"),noise_rms_sigma=float(np.sqrt(np.mean(np.concatenate([r[5][r[1]] for r in rows])**2)))))
        print(json.dumps(records[-1]),flush=True)
    observed,RC,VC=solve(hc,scores[0],prior); noiseless,_,_=solve(hc,scores[1],prior); noise,_,_=solve(hc,scores[2],prior)
    np.testing.assert_allclose(observed,noiseless+noise,rtol=1e-6,atol=1e-8)
    expected=R@truth_coeff; expected_control=RC@truth_coeff
    # Compare each result against its own response; the control has fewer
    # nuisance directions and a different response than the real extraction.
    def metrics(v):
        z=(B@v)*1000
        return dict(full_rms_ppm=float(np.sqrt(np.mean(z*z))),retained_rms_ppm=float(np.sqrt(np.mean(z[keep]**2))),retained_mean_ppm=float(np.mean(z[keep])))
    out.mkdir(parents=True,exist_ok=False)
    save(out/"comparison.npz",knots=k,truth_coefficients=truth_coeff,truth_unprojected=truth_grid,
        observed_coefficients=cc,expected=expected,control_observed=observed,control_noiseless=noiseless,
        control_noise=noise,control_expected=expected_control,control_H=hc,control_response=RC,control_covariance=VC,
        wavelength_nm=wave,original_quality_mask=keep,current_quality_mask=current_keep)
    export(k,observed,hc,prior,RC,VC,out,nights)
    report=dict(provenance=prov,measurement_sha256=sha(meas),seeds=records,
        physical_recovery=metrics(cc-expected),exact_baseline_noisy=metrics(observed-expected_control),
        exact_baseline_noiseless=metrics(noiseless-expected_control),exact_baseline_noise_only=metrics(noise),
        spline_representation_rms_ppm=float(np.sqrt(np.mean((B@truth_coeff-(truth_grid-(truth_grid-B@truth_coeff).mean()))**2))*1000),
        limitations="Validation only. Exact baseline control uses pixel-constant null flux times pixel-averaged planet depth, not the original subpixel TSD design; only scalar throughput projected, other nuisance fixed. Different information response, not an exact paired decomposition of baseline contamination. Original QC mask used for all reported retained comparisons. No full uncertainty coverage or real-data inference.")
    if reference is not None:
        old=metrics(reference); new=metrics(cc-expected)
        report["paired_comparison"]=dict(reference=str(a.reference.resolve()),reference_sha256=sha(a.reference/"comparison.npz"),
            previous=old,corrected=new,retained_fraction=float(keep.mean()),
            corrected_current_mask_fraction=float(current_keep.mean()),
            retained_rms_reduction_fraction=1-new["retained_rms_ppm"]/old["retained_rms_ppm"])
    atomic_json(out/"summary.json",report)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(4,1,figsize=(15,11),sharex=True,layout="constrained")
    for a1,got,want,label in zip(ax[:3],(cc,observed,noiseless),(expected,expected_control,expected_control),("Blind physical recovery","Exact baseline + original noise","Exact baseline noiseless")):
        a1.plot(wave,B@want*1000,label="Response transported truth")
        a1.plot(wave,B@got*1000,label=label,alpha=.8); a1.legend(); a1.set_ylabel("Depth ppm")
    for v,label in ((cc-expected,"Blind error"),(observed-expected_control,"Exact baseline noisy error"),(noiseless-expected_control,"Exact baseline noiseless error")):
        ax[3].plot(wave,B@v*1000,label=label)
    ax[3].legend(); ax[3].set(xlabel="Planet rest vacuum nm",ylabel="Error ppm")
    for a1 in ax: a1.fill_between(wave,0,1,where=~keep,transform=a1.get_xaxis_transform(),color=".7",alpha=.18)
    fig.savefig(out/"physical_truth_comparison.png",dpi=160); plt.close(fig)
    fig,ax=plt.subplots(len(plots),3,figsize=(16,4*len(plots)),squeeze=False,layout="constrained")
    for j,rows in enumerate(plots):
        wave0,g,y,base,exact,*_=rows[len(rows)//2]
        for z,label in ((y,"Observed"),(base,"Exact null"),(exact,"Exact planet")): ax[j,0].plot(wave0[g],z[g],label=label)
        ax[j,0].legend(); ax[j,0].set_xlabel("Observer vacuum nm")
        for t,r in enumerate(rows):
            ww,g,*_=r
            for col,data in ((1,r[5]),(2,r[6])):
                im=ax[j,col].scatter(ww[g]/(1+r[7]/C),np.full(g.sum(),t),c=data[g],s=1,cmap="RdBu_r",vmin=-5,vmax=5)
        for col,label in ((1,"Observed minus exact planet"),(2,"Exact planet minus exact null")):
            ax[j,col].set(title=label,xlabel="Planet rest vacuum nm",ylabel="Exposure"); fig.colorbar(im,ax=ax[j,col],label="Detector sigma")
    fig.savefig(out/"exact_baseline_atlas.png",dpi=150); plt.close(fig)
    print(json.dumps(report,indent=2))
if __name__=="__main__": main()
