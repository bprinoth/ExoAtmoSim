import numpy as np
from exoatmosim.retrieval_information import score_coordinates, ScoreLikelihood, transport


def test_frozen_prior_invariance():
    rng=np.random.default_rng(42)
    X=rng.normal(size=(30,8))
    E=X.T@X
    G=E.copy()
    score=X.T@rng.normal(size=30)
    model=rng.normal(size=8)
    L=ScoreLikelihood(G)
    expected=L.chi2(score,E,model)
    for strength in (1e-4,1.,1e4):
        P=strength*np.eye(8)
        d,A,N=transport(score,E,P,G)
        s,g,_=score_coordinates(d,E,P,N,A)
        np.testing.assert_allclose(s,score,rtol=1e-10)
        np.testing.assert_allclose(g,G,rtol=1e-10,atol=1e-10)
        np.testing.assert_allclose(L.chi2(s,E,model),expected,rtol=1e-10)
        r=d-A@model
        np.testing.assert_allclose(r@np.linalg.solve(N,r),expected,rtol=1e-10)


def test_delta_and_linear_fit():
    E=np.diag([2.,3.,4.]); G=E.copy()
    design=np.array([[1.,-1.],[1.,0.],[1.,1.]])
    beta=np.array([2.,.5]); s=E@design@beta
    L=ScoreLikelihood(G)
    b,V=L.fit_linear(s,E,design)
    np.testing.assert_allclose(b,beta)
    models=design@np.array([[2.,2.],[0.,1.]])
    np.testing.assert_allclose(L.delta_chi2(s,E,models,design@b),
                               [L.chi2(s,E,m) for m in models.T])


def test_common_rank_for_singular_noise():
    G=np.diag([1.,.1,1e-12])
    L=ScoreLikelihood(G,1e-8)
    assert L.rank==2
