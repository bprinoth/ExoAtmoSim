import numpy as np
from exoatmosim import native_retrieval_detector as mod


def test_constrained_profile_linear(monkeypatch):
    rng=np.random.default_rng(42)
    X=rng.normal(size=(30,5))
    y=rng.normal(size=30)
    shape=np.array([-.4,.1,.3])
    Rs=np.eye(2)*.2
    alpha=.7
    def assemble(J,u,d,q,basis,weight,design=True):
        r=X@np.r_[u,d]-y
        return float(r@r),q,X.T@X,X.T@r,X.T@X
    monkeypatch.setattr(mod,"assemble",assemble)
    result=mod.constrained_profile(None,np.zeros(2),np.zeros((1,2)),None,
                                   np.ones(1),Rs,shape,alpha,0.,tol=1e-10)
    Z=np.column_stack((X[:,:2],X[:,2:].sum(axis=1)))
    target=y-X[:,2:]@(alpha*shape)
    R=np.diag([.2,.2,0.])
    z=np.linalg.solve(Z.T@Z+R,Z.T@target)
    expected=np.sum((Z@z-target)**2)+z@R@z
    assert result["status"]=="stationarity_verified"
    np.testing.assert_allclose(result["objective"],expected,rtol=1e-10)
    np.testing.assert_allclose(result["broadband_ppm"],z[-1]*1000)
