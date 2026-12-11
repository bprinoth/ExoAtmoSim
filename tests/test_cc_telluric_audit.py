import numpy as np
import pytest
from exoatmosim.cc_telluric_audit import native_brackets,correlation

@pytest.mark.parametrize("reverse",[False,True])
def test_brackets(reverse):
    w=np.array([1000.,1001.,1002.,1003.])
    if reverse: w=w[::-1]
    left,right=native_brackets(w,np.array([1000.,1001.5,1003.]))
    np.testing.assert_allclose(w[left],[1000.,1001.,1003.])
    np.testing.assert_allclose(w[right],[1000.,1002.,1003.])

def test_no_gap_bridge():
    with pytest.raises(ValueError):
        native_brackets(np.array([1000.,np.nan,1002.]),np.array([1001.]))

def test_exact_roundtrip():
    w=np.array([1000.,1001.,1002.])
    left,right=native_brackets(w,np.array([1001.+1e-12]))
    assert left[0]==right[0]==1

def test_corr():
    x=np.arange(5.)[:,None]
    np.testing.assert_allclose(correlation(x,-x),[-1.])
    np.testing.assert_allclose(correlation(x,np.ones_like(x)),[0.])
