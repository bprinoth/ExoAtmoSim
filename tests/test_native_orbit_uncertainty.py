import numpy as np
import pytest
from exoatmosim.native_orbit_uncertainty import profile_weights, mixture_moments


def test_irregular_grid_quadrature():
    w=profile_weights([0,1,3],[0,0,0])
    np.testing.assert_allclose(w,[1/6,1/2,1/3])


def test_profile_weights_shift_invariant():
    k=[190,194,195,196,200]
    a=np.array([20.,2.,0.,1.,18.])
    np.testing.assert_allclose(profile_weights(k,a),profile_weights(k,a+170000))


def test_total_covariance_with_correlated_spectra():
    m=np.array([[1.,2.],[3.,4.]])
    c=np.array([np.eye(2),3*np.eye(2)])
    mean,within,between=mixture_moments([.5,.5],m,c)
    np.testing.assert_allclose(mean,[2,3])
    np.testing.assert_allclose(within,2*np.eye(2))
    np.testing.assert_allclose(between,np.ones((2,2)))


def test_identical_spectra_have_no_orbit_spread():
    mean,within,between=mixture_moments([.2,.8],[[1.,2.],[1.,2.]],
                                      [np.eye(2),np.eye(2)])
    np.testing.assert_allclose(between,0,atol=1e-14)


def test_invalid_grid_rejected():
    with pytest.raises(ValueError):
        profile_weights([1,1,2],[0,0,0])
