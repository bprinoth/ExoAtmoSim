import numpy as np
from scipy import sparse
from exoatmosim.template_free_planet import solve_spectrum, projected_system, dense_profile


def rows_for(depth, continuum=False):
    n=len(depth); rows=[]
    for w in (.3,.7,1.):
        x=np.linspace(-1,1,n)
        X=np.ones((n,1)) if continuum else np.empty((n,0))
        q=np.zeros(X.shape[1])
        factor=np.linspace(.7,1.,n)
        y=factor*(1-w*depth*1e-6)
        rows.append(dict(B=sparse.eye(n,format="csr"),S=sparse.eye(n,format="csr"),
            X=X,q=q,lo=np.full(len(q),-10.),hi=np.full(len(q),10.),
            prior=np.ones(len(q)),factor=factor,y=y,sigma=np.full(n,1e-5),
            weight=w,delta=np.zeros(n),path="synthetic",n=0))
    return rows


def test_signed_recovery_and_null():
    d=np.array([0.,-50.,100.,-30.,40.,0.])
    for target in (d,np.zeros_like(d)):
        r=solve_spectrum(rows_for(target),np.ones(len(d)),len(d),1e5,1e5,tol=1e-9)
        assert r["converged"]
        np.testing.assert_allclose(r["depth"],target,atol=.01)
        np.testing.assert_allclose(r["response"]@target,r["depth"],atol=.01)
        np.testing.assert_allclose(r["covariance"],r["covariance"].T,atol=1e-10)


def test_projected_curvature_matches_dense_reference():
    n=6; rows=rows_for(np.zeros(n),True)
    H,b,blocks,obj=projected_system(rows,np.ones(n),np.zeros(n))
    direct=np.zeros((n,n))
    for r in rows:
        base=r["factor"]/r["sigma"]
        A=np.diag(-r["weight"]*1e-6*base)
        J=base[:,None]*r["X"]
        direct+=A.T@A-A.T@J@np.linalg.solve(J.T@J+np.eye(1),J.T@A)
    np.testing.assert_allclose(dense_profile(H,blocks),direct,atol=1e-12)
    np.testing.assert_allclose(b,0,atol=1e-10)
    assert obj<1e-15
