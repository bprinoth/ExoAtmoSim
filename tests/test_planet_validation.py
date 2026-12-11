import numpy as np
from exoatmosim.planet_validation import synthetic_control

def example():
    return dict(mask=np.array([True,True,False]),sigma=np.array([.009,.008,0.]),
                y=np.array([.91,.79,0.]),planet_delta=np.array([-.1,-.2,0.]),exposure=7)

def test_noiseless():
    d=example()
    synthetic_control(d,100,"noiseless",42,4,0)
    np.testing.assert_allclose(d["y"],[.9,.8,0.])
    np.testing.assert_allclose(d["sigma"],[.009,.008,0.])

def test_null_noiseless():
    d=example()
    synthetic_control(d,100,"null-noiseless",42,4,0)
    np.testing.assert_allclose(d["y"],[1.,1.,0.])
    np.testing.assert_allclose(d["sigma"],[.01,.01,0.])

def test_independent_noise_and_frozen_mask():
    a,b,c=example(),example(),example()
    synthetic_control(a,100,"null",42,4,0)
    synthetic_control(b,100,"null",42,4,0)
    synthetic_control(c,100,"null",43,4,0)
    np.testing.assert_array_equal(a["y"],b["y"])
    assert not np.array_equal(a["y"],c["y"])
    np.testing.assert_array_equal(a["mask"],[True,True,False])
