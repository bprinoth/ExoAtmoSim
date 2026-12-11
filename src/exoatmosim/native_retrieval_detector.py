"""Post-fit fixed-orbit detector profile benchmark. Never used for extraction.

The direct objective retains the stellar penalty but removes the planet
penalty. Its local curvature need not equal the score sampling metric
when stellar shrinkage or detector variance floors are present.
"""
import json
import hashlib
import numpy as np
from scipy.interpolate import BSpline
from scipy.linalg import cho_factor, cho_solve
from .observing.native_profile import penalty
from .observing.native_planet_information import assemble
from .observing.native_pixel_forward import interpolator
from .observing.native_orders import vacuum
from .retrieval_information import score_coordinates, ScoreLikelihood


def settings(a):
    if a.kp_grid is not None or a.orbital_checkpoints is not None or a.noise_realization is not None or a.retrieval_truth is None:
        raise ValueError("Require fixed-orbit checkpoint and post-fit test shape")
    root=a.retrieval_checkpoint
    m=json.loads((root/"summary.json").read_text())
    if (root/"fit_settings.json").exists():
        f=json.loads((root/"fit_settings.json").read_text())
    else:
        if not a.retrieval_legacy_settings:
            raise ValueError("Legacy checkpoint: supply --retrieval-legacy-settings with original --segment, --window-nm, --oversampling and --seeds, or use a newer checkpoint")
        with np.load(root/"planet_blind.npz",allow_pickle=False) as saved:
            np.testing.assert_array_equal(np.unique(saved["exposure_seed"]),sorted(a.seeds))
        f=dict(variant=m["variant"],segment=a.segment,window_nm=a.window_nm,seeds=a.seeds,
               stellar_spacing_kms=m["stellar_spacing_kms"],stellar_penalty=m["stellar_penalty"],
               planet_spacing_kms=m["planet_spacing_kms"],tolerance=m["tolerance"],oversampling=a.oversampling)
        print("Legacy settings supplied by caller; detector reconstruction checks required",flush=True)
    if m["status"]!="stationarity_verified" or m["variant"] not in ("N4_planet","N5_noisy_planet"):
        raise ValueError("Require certified planet-present fit")
    for key in ("variant","segment","window_nm","seeds"):
        setattr(a,key,f[key])
    a.stellar_spacing=f["stellar_spacing_kms"]
    a.stellar_penalty=f["stellar_penalty"]
    a.planet_spacing=f["planet_spacing_kms"]
    a.planet_smooth=m["planet_smooth"]
    a.planet_anchor=m["planet_anchor"]
    a.oversampling=f.get("oversampling",a.oversampling)
    a.tol=f["tolerance"]
    return a


def constrained_profile(J,u,q,basis,weight,Rs,shape,alpha,b0,tol=.005,iterations=12):
    """Free stellar log coefficients and broadband depth at fixed amplitude."""
    ns=len(u); z=np.r_[u,b0]; q=q.copy()
    for i in range(iterations+1):
        depth=z[-1]+alpha*shape
        chi,q,H,g,_=assemble(J,z[:ns],depth,q,basis,weight)
        value=float(chi+z[:ns]@Rs@z[:ns])
        grad=np.r_[g[:ns]+Rs@z[:ns],g[ns:].sum()]
        M=np.empty((ns+1,ns+1))
        M[:ns,:ns]=H[:ns,:ns]+Rs
        M[:ns,-1]=H[:ns,ns:].sum(axis=1)
        M[-1,:ns]=M[:ns,-1]
        M[-1,-1]=H[ns:,ns:].sum()
        scale=np.sqrt(np.maximum(np.diag(M),1e-12))
        step=-cho_solve(cho_factor(M/scale[:,None]/scale[None,:]),grad/scale)/scale
        dec=float(-grad@step)
        if 0<=dec<tol:
            return dict(status="stationarity_verified",objective=value,chi2=float(chi),
                        broadband_ppm=float(z[-1]*1000),decrease=dec,updates=i)
        if i==iterations: break
        for j in range(20):
            v=z+step*2.**(-j)
            if np.max(abs(v[:ns]-z[:ns]))>1 or np.min(v[:ns])<np.log(1e-4) or np.max(v[:ns])>np.log(20): continue
            try:
                trial,qn,_,_,_=assemble(J,v[:ns],v[-1]+alpha*shape,q,basis,weight,False)
            except ValueError:
                continue
            if trial+v[:ns]@Rs@v[:ns]<value:
                z,q=v,qn
                break
        else: break
    return dict(status="not_certified",objective=value,chi2=float(chi),decrease=dec,updates=i)


def compare(J,d,knots,basis,a):
    path=a.retrieval_checkpoint/"planet_blind.npz"
    with np.load(path,allow_pickle=False) as f:
        for key,v in dict(planet_knots=knots,stellar_knots=J.knots,valid=J.g,exposure_seed=d["seed"],source_exposure=d["exposure"],transit_weight=d["weight"]).items():
            np.testing.assert_array_equal(f[key],v,err_msg=key)
        depth=f["planet_coefficients_ppm"]/1000
        u=np.log(f["stellar_coefficients"]); q=f["log_columns"]
        E=f["information"]; P=f["planet_precision"]; N=f["detector_noise_covariance"]; A=f["response"]
        s,G,_=score_coordinates(depth,E,P,N,A)
        residual=f["residual_ppm"]
    L=penalty(J,a.stellar_penalty,int(J.g.sum()))
    Rs=(L.T@L).toarray()
    chi,qn,H,g,noise=assemble(J,u,depth,q,basis,d["weight"])
    pred=np.stack([J.K@((J.B[i]@np.exp(u))*J.transmission(i,qn[i])*(1-1e-3*d["weight"][i]*(basis(i)@depth))) for i in range(len(q))])
    np.testing.assert_allclose((pred-J.y)[J.g]*1e6,residual[J.g],atol=.1,rtol=1e-5)
    ns=len(u)
    U=cho_solve(cho_factor(H[:ns,:ns]+Rs),H[:ns,ns:])
    Echeck=H[ns:,ns:]-H[ns:,:ns]@U
    np.testing.assert_allclose(E,Echeck,rtol=1e-4,atol=1e-5*max(1.,np.max(abs(E))))
    # True local gradient, including residual stationarity error, gives
    # a distinct quadratic approximation to the penalized detector profile.
    gp=g[ns:]-U.T@(g[:ns]+Rs@u)
    score_profile=E@depth-gp
    x=np.linspace(knots[3],knots[-4],max(12000,len(depth)*20))
    B=BSpline.design_matrix(x,knots,3).tocsr()
    with np.load(a.retrieval_truth,allow_pickle=False) as f:
        fn=interpolator(vacuum(f["wavelength_nm"],str(f["wavelength_medium"].item())),f["flux"])
        shape=(1-fn(x))*1000
    shape-=shape.mean()
    c=cho_solve(cho_factor((B.T@B).toarray()),B.T@shape)
    X=np.column_stack((np.ones(len(c)),c))
    like=ScoreLikelihood(G,1e-8)
    beta,V=like.fit_linear(s,E,X)
    profile_beta=np.linalg.solve(X.T@E@X,X.T@score_profile)
    profile_cov=np.linalg.inv(X.T@E@X)
    sigma=float(np.sqrt(V[1,1]))
    grid=beta[1]+sigma*np.linspace(-3,3,7)
    grid=np.unique(np.r_[grid,1.,profile_beta[1]])
    results=[]
    for alpha in grid:
        # Same independent initialization at each amplitude.
        r=constrained_profile(J,u,q,basis,d["weight"],Rs,c,alpha,profile_beta[0],tol=a.tol)
        r["amplitude"]=float(alpha)
        r["sampling_delta_chi2"]=float((alpha-beta[1])**2/V[1,1])
        r["local_profile_delta_chi2"]=float((alpha-profile_beta[1])**2/profile_cov[1,1])
        results.append(r); print(json.dumps(r),flush=True)
    good=[r for r in results if r["status"]=="stationarity_verified"]
    if good:
        minimum=min(r["objective"] for r in good)
        for r in good: r["direct_delta_objective"]=r["objective"]-minimum
    np.savez_compressed(a.output/"measurement.npz",planet_knots=knots,score=s,score_covariance=G,
        information=E,planet_precision=P,response=A,detector_noise_covariance=N,
        empirical_coefficients=depth,profile_score=score_profile,test_shape=c,
        stellar_penalty=np.array(a.stellar_penalty),coefficient_unit=np.array("1000 ppm"),
        wavelength_coordinate=np.array("log vacuum nm"),schema_version=np.array(1))
    report=dict(sampling_amplitude=float(beta[1]),sampling_sigma=sigma,
        local_profile_amplitude=float(profile_beta[1]),local_profile_sigma=float(np.sqrt(profile_cov[1,1])),
        certified=len(good),total=len(results),trials=results,source=str(path),
        source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        legacy_settings=not (a.retrieval_checkpoint/"fit_settings.json").exists(),
        limitations="Fixed generating orbit, fixed stellar regularization, spline-projected truth shape only after extraction. Direct penalized profile is not marginalized likelihood; sampling score covariance is distinct from profile curvature. No stellar leakage correction or orbital uncertainty. Portable product is provisional.")
    (a.output/"summary.json").write_text(json.dumps(report,indent=2))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(8,5),layout="constrained")
    for key,label in (("sampling_delta_chi2","Sampling score"),("local_profile_delta_chi2","Local detector profile"),("direct_delta_objective","Nonlinear detector profile")):
        v=[r.get(key,np.nan) for r in results]
        if np.isfinite(v).any(): ax.plot(grid,np.asarray(v)-np.nanmin(v),"o-",label=label)
    ax.axvline(1,color=".4",ls="--",label="Injected amplitude")
    ax.set(xlabel="Atmospheric structure amplitude",ylabel="Difference from grid minimum"); ax.legend()
    fig.savefig(a.output/"detector_comparison.png",dpi=180); plt.close(fig)
    print(json.dumps(report,indent=2))
