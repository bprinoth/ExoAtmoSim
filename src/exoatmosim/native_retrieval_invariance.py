"""RET01/02: compare regularization choices on a common score-space basis."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline
from scipy.linalg import cho_factor, cho_solve
from .retrieval_information import score_coordinates, ScoreLikelihood, transport
from .observing.native_orders import vacuum
from .observing.native_pixel_forward import interpolator, C


def load(path):
    meta=json.loads((path.parent/"summary.json").read_text())
    if meta["status"]!="stationarity_verified": raise ValueError(f"Uncertified: {path}")
    with np.load(path,allow_pickle=False) as f:
        d=f["planet_coefficients_ppm"]/1000
        E=f["information"]; P=f["planet_precision"]; N=f["detector_noise_covariance"]; A=f["response"]
        s,G,M=score_coordinates(d,E,P,N,A)
        return dict(path=str(path),d=d,E=E,P=P,N=N,A=A,s=s,G=G,knots=f["planet_knots"],
                    seed=f["exposure_seed"],exposure=f["source_exposure"],valid=f["valid"],
                    stellar_knots=f["stellar_knots"],variant=meta["variant"],stellar_penalty=meta["stellar_penalty"],smooth=meta["planet_smooth"],anchor=meta["planet_anchor"])


def analyze(paths,out,truth_file=None):
    rows=[load(p) for p in paths]; base=rows[0]; n=len(base["d"])
    for r in rows[1:]:
        for key in ("knots","seed","exposure","valid","stellar_knots"):
            np.testing.assert_array_equal(r[key],base[key],err_msg=key)
        for key in ("variant","stellar_penalty"):
            if r[key]!=base[key]: raise ValueError(f"Mismatch: {key}")
    knots=base["knots"]; x=np.linspace(knots[3],knots[-4],max(12000,n*20))
    B=BSpline.design_matrix(x,knots,3).tocsr()
    fac=cho_factor((B.T@B).toarray())
    # Generic test model, independent of recovered noise. Optional truth is
    # read only for post-fit scoring; null data remain null.
    if truth_file is None:
        shape=sum(.6*np.exp(-4*np.log(2)*((x-c)*C/w)**2) for c,w in zip(np.linspace(x[0]+.2*np.ptp(x),x[-1]-.2*np.ptp(x),9),[3,4,5,7,10,3,4,5,7]))
    else:
        with np.load(truth_file,allow_pickle=False) as f:
            fn=interpolator(vacuum(f["wavelength_nm"],str(f["wavelength_medium"].item())),f["flux"])
            shape=(1-fn(x))*1000
    shape-=shape.mean()
    c=cho_solve(fac,B.T@shape)
    design=np.column_stack((np.ones(n),c))
    amplitudes=np.linspace(-2,3,101)
    out.mkdir(parents=True,exist_ok=False)
    D=np.diff(np.eye(n),n=2,axis=0)
    priors=[(1,.01),(.01,.01),(.001,.001),(.0001,.0001)]
    report=[]; curves=[]; spectra=[]
    for cutoff in (1e-6,1e-8,1e-10):
        L=ScoreLikelihood(base["G"],cutoff)
        def evaluate(s,E):
            beta,cov=L.fit_linear(s,E,design)
            X=L.W@E@design; y=L.W@s
            # Profile a broadband constant at each amplitude.
            offset=(X[:,0]@(y[:,None]-X[:,1,None]*amplitudes))/ (X[:,0]@X[:,0])
            models=design@np.vstack((offset,amplitudes))
            delta=L.delta_chi2(s,E,models,design@beta)
            return beta,cov,delta
        b,V,ref=evaluate(base["s"],base["E"])
        for sm,an in priors:
            P=sm*(D.T@D)+an*np.eye(n)
            d,A,N=transport(base["s"],base["E"],P,base["G"])
            s,G,_=score_coordinates(d,base["E"],P,N,A)
            beta,cov,curve=evaluate(s,base["E"])
            rec=dict(kind="frozen",cutoff=cutoff,rank=L.rank,smooth=sm,anchor=an,
                amplitude=float(beta[1]),amplitude_sigma=float(np.sqrt(cov[1,1])),
                max_delta_chi2_difference=float(np.max(abs(curve-ref))),
                relative_score_noise_difference=float(np.linalg.norm(G-base["G"])/np.linalg.norm(base["G"])))
            report.append(rec)
            if cutoff==1e-8: curves.append((f"Frozen {sm:g}/{an:g}",curve)); spectra.append((f"{sm:g}/{an:g}",B@d*1000))
        for r in rows:
            beta,cov,curve=evaluate(r["s"],r["E"])
            # Common baseline whitening is deliberate: this diagnostic
            # isolates changes in local score/response, not covariance rank.
            own=ScoreLikelihood(r["G"],cutoff)
            own_beta,own_cov=own.fit_linear(r["s"],r["E"],design)
            report.append(dict(kind="independent_refit",path=r["path"],cutoff=cutoff,rank=L.rank,
                amplitude=float(beta[1]),amplitude_sigma_common_metric=float(np.sqrt(cov[1,1])),
                own_rank=own.rank,own_amplitude=float(own_beta[1]),own_amplitude_sigma=float(np.sqrt(own_cov[1,1])),
                max_delta_chi2_difference=float(np.max(abs(curve-ref))),
                smooth=r["smooth"],anchor=r["anchor"],
                relative_information_difference=float(np.linalg.norm(r["E"]-base["E"])/np.linalg.norm(base["E"])),
                relative_score_noise_difference=float(np.linalg.norm(r["G"]-base["G"])/np.linalg.norm(base["G"]))))
            if cutoff==1e-8: curves.append((Path(r["path"]).parent.name,curve))
    (out/"summary.json").write_text(json.dumps(dict(results=report,inputs=[dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in paths],test_shape="analytic Gaussian lines" if truth_file is None else str(truth_file),
        limitations="Fixed local linear response, no stellar leakage correction, fixed orbit and stellar prior. Common baseline whitening for refit comparison is a diagnostic, not their individual likelihood. Frozen transport is algebraic, not independent validation. No display mask applied to coefficient likelihood. Generic or post-fit truth shape with free broadband offset; no physical retrieval."),indent=2))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(3,1,figsize=(11,10),layout="constrained")
    for name,y in spectra: ax[0].plot(np.exp(x),y,label=name,lw=.8)
    # Full spectrum retained; separate central feature diagnostic is not a likelihood mask.
    ax[0].margins(y=.08)
    ax[0].set(xlabel="Rest vacuum wavelength [nm]",ylabel="Depth [ppm]",title="Different regularizations, same frozen score")
    ax[0].legend()
    for name,y in curves:
        a=ax[1] if name.startswith("Frozen") else ax[2]
        a.plot(amplitudes,y,label=name)
    for a,title in zip(ax[1:],["Frozen local invariance","Independent refits: common metric diagnostic"]):
        a.set(xlabel="Test shape amplitude",ylabel="Profile delta chi-square",title=title); a.legend()
    fig.savefig(out/"invariance.png",dpi=180); plt.close(fig)
    print(json.dumps(report,indent=2))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fits",type=Path,nargs="+",required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--truth",type=Path)
    a=p.parse_args()
    analyze(a.fits,a.output,a.truth)


if __name__=="__main__": main()
