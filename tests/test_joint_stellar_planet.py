import numpy as np
from exoatmosim.joint_stellar_planet import native_row,solve


def make_rows(injected):
    wave=np.linspace(2440,2441,80)
    star=1-.18*np.exp(-((wave-2440.5)/.04)**2)
    rows=[]
    for i in range(8):
        rest=wave[1:-1]
        delta=-.02*np.exp(-((rest-2440.2-.08*i)/.025)**2) if i>=3 else np.zeros(len(rest))
        y=star[1:-1]*(1+injected*delta)
        d=dict(rest=rest,free=np.array([],int),tau_native=np.zeros((1,len(rest))),
               columns=np.ones(1),airmass=1.,design=np.ones((len(rest),1)),
               scale=1.,y=y,sigma=np.full(len(rest),.002),planet_delta=delta,path=str(i))
        rows.append(native_row(d,wave,np.ones(len(rest),bool)))
    return rows,star


def test_injection_and_null_profile():
    for injected in (0.,1.):
        rows,star=make_rows(injected)
        _,right,_,ok=solve(rows,star,injected,1.,.3,iterations=25)
        assert ok
        _,wrong,_,ok=solve(rows,star,1-injected,1.,.3,iterations=25)
        assert ok
        assert wrong-right>20


def test_preconditioned_projection_parity():
    from scipy.sparse.linalg import lsmr
    from exoatmosim.empirical_stellar import regularizer
    from exoatmosim.joint_stellar_planet import linearize, nuisance
    rows,star=make_rows(1.)
    n=len(star)
    L=regularizer(n,1.,.3)
    op,r,unscale=linearize(rows,star,0.,L,.3,False)
    rng=np.random.default_rng(42)
    x=rng.normal(size=n)
    y=rng.normal(size=op.shape[0])
    np.testing.assert_allclose(y@op.matvec(x),x@op.rmatvec(y),rtol=1e-10,atol=1e-10)
    blocks=[]
    for row in rows:
        rr=nuisance(row,star,0.)
        pred=rr+row["y"]/row["sigma"]
        coeff=row["factor"]*np.exp(row["X"]@row["q"])/row["sigma"]
        A=row["S"].toarray()*coeff[:,None]
        J=pred[:,None]*row["X"]
        Q=np.linalg.svd(J,full_matrices=False)[0]
        blocks.append(A-Q@(Q.T@A))
    dense=np.vstack(blocks+[L.toarray()])
    expected=np.linalg.lstsq(dense,-r,rcond=None)[0]
    sol=lsmr(op,-r,atol=1e-12,btol=1e-12,maxiter=2000)
    actual=unscale(sol[0])
    np.testing.assert_allclose(actual,expected,rtol=1e-6,atol=1e-8)


def test_fixed_continuum_uses_physical_flux():
    from exoatmosim.joint_stellar_planet import configure_continuum, nuisance
    for flux_unit in (1e-8,1.,1e8):
        rows,star=make_rows(1.)
        for i,row in enumerate(rows):
            scale=flux_unit*(.7+.05*i)
            row["factor"]*=scale
            row["scale"]=scale
            row["y"]*=flux_unit
            row["sigma"]*=flux_unit
        common=configure_continuum(rows,"fixed",reference_star=star)
        np.testing.assert_allclose(common,flux_unit,rtol=1e-12)
        for row in rows:
            assert row["X"].shape[1]==0
            np.testing.assert_allclose(nuisance(row,star,1.),0.,atol=1e-10)



def test_log_gauge_prior_projection():
    from scipy.sparse.linalg import lsmr
    from exoatmosim.empirical_stellar import regularizer
    from exoatmosim.joint_stellar_planet import configure_continuum,linearize,nuisance,objective_parts
    rows,star=make_rows(1.)
    configure_continuum(rows,"constrained",.5,.1)
    n=len(star); L=regularizer(n,1.,.3)
    gauge=np.ones(n)/n
    op,r,unscale=linearize(rows,star,0.,L,.3,False,log_space=True,gauge=gauge)
    rng=np.random.default_rng(42)
    x=rng.normal(size=n); y=rng.normal(size=op.shape[0])
    np.testing.assert_allclose(y@op.matvec(x),x@op.rmatvec(y),rtol=1e-10,atol=1e-10)
    assert abs(gauge@unscale(x))<1e-10
    # Compare against a dense constrained least-squares system in log flux.
    from scipy.linalg import null_space
    Z=null_space(gauge[None,:])
    blocks=[]
    for row in rows:
        rr=nuisance(row,star,0.)
        m=len(row["y"])
        pred=rr[:m]+row["y"]/row["sigma"]
        coeff=row["factor"]*np.exp(row["X"]@row["q"])/row["sigma"]
        A=row["S"].toarray()*coeff[:,None]*star[None,:]
        prior=row["prior"]; ix=prior>0
        A=np.vstack((A,np.zeros((int(ix.sum()),n))))
        J=np.vstack((pred[:,None]*row["X"],np.diag(prior)[ix]))
        Q=np.linalg.svd(J,full_matrices=False)[0]
        blocks.append(A-Q@(Q.T@A))
    dense=np.vstack(blocks+[L.toarray()])
    expected=Z@np.linalg.lstsq(dense@Z,-r,rcond=None)[0]
    sol=lsmr(op,-r,atol=1e-12,btol=1e-12,maxiter=2000)
    np.testing.assert_allclose(unscale(sol[0]),expected,rtol=1e-6,atol=1e-8)
    parts=objective_parts(rows,star,0.,L,.3,True,refit=False)
    assert parts["continuum_penalty"]>=0
    assert parts["chi2_transit"]>0


def test_component_injections():
    from exoatmosim.planet_validation import split_planet_delta,component_control
    pw=np.linspace(2440.,2441.,101)
    pf=1-.005-.001*np.exp(-((pw-2440.5)/.03)**2)
    weight=.7
    delta=weight*(pf-1)
    mask=np.arange(len(pw))%3!=0
    star=np.linspace(.7,1.,len(pw))
    original=star*(1+delta)
    for injection in ("full","broadband","differential","null"):
        d=dict(planet_delta=delta.copy(),transit_weight=weight,mask=mask,
               sigma=original/100.,y=original.copy(),exposure=3)
        c,b=split_planet_delta(d,pw,pf,(pw[0],pw[-1]))
        np.testing.assert_allclose(c["broadband"]+c["differential"],c["full"])
        component_control(d,100.,c,injection,"differential",False,1001,4,1)
        np.testing.assert_allclose(d["y"][mask],star[mask]*(1+c[injection][mask]))
        np.testing.assert_allclose(d["sigma"][mask],d["y"][mask]/100.)
        np.testing.assert_array_equal(d["planet_delta"],c["differential"])
        np.testing.assert_array_equal(d["mask"],mask)
        np.testing.assert_array_equal(d["y"][~mask],original[~mask])


def test_exposure_diagnostic_prediction(tmp_path):
    from exoatmosim.joint_stellar_planet import plot_diagnostics
    rows,star=make_rows(1.)
    wave=np.linspace(2440,2441,len(star))
    plot_diagnostics(tmp_path,1,wave,star,star,rows,1.,True)
    for tag in ("oot","transit"):
        assert (tmp_path/f"order_1_{tag}_components.png").is_file()
        with np.load(tmp_path/f"order_1_{tag}_components.npz") as f:
            np.testing.assert_allclose(f["prediction"],f["input_flux"],atol=1e-12)
            np.testing.assert_allclose(f["telluric"],1.)
