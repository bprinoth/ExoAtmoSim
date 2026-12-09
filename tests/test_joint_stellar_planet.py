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
