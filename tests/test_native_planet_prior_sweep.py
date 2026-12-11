import numpy as np
from scipy import sparse
from exoatmosim.native_planet_prior_sweep import sweep_matrices,variance


def test_prior_transfer():
    rng=np.random.default_rng(42)
    A=rng.normal(size=(25,6))
    E=A.T@A
    G=A.T@np.diag(np.linspace(.5,1.,25))@A
    K=rng.normal(size=(6,4))
    P0=np.eye(6)*2
    P=np.eye(6)*.01
    C0=np.linalg.inv(E+P0)
    C=np.linalg.inv(E+P)
    cov,response,noise,leak=sweep_matrices(E,P0,C0@G@C0,C0@K,P)
    np.testing.assert_allclose(cov,C,atol=1e-12)
    np.testing.assert_allclose(response,C@E,atol=1e-12)
    np.testing.assert_allclose(noise,C@G@C,atol=1e-12)
    np.testing.assert_allclose(leak,C@K,atol=1e-12)


def test_variance():
    rng=np.random.default_rng(13)
    B=rng.normal(size=(10,4))
    A=rng.normal(size=(4,4))
    V=A@A.T
    np.testing.assert_allclose(variance(sparse.csr_matrix(B),V),np.diag(B@V@B.T))
