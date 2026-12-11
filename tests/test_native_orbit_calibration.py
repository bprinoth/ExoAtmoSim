import numpy as np
from exoatmosim.native_orbit_calibration import redraw, summarize_profile


def test_redraw_reproducible_independent_and_masked():
    y=np.ones((20,100)); s=np.full_like(y,.01); g=np.ones_like(y,bool)
    g[:,0]=False
    a=redraw(y,s,g,0,2,18,"N5_noisy_planet")
    np.testing.assert_array_equal(a,redraw(y,s,g,0,2,18,"N5_noisy_planet"))
    np.testing.assert_array_equal(a[:,0],y[:,0])
    for args in [(1,2,18,"N5_noisy_planet"),(0,3,18,"N5_noisy_planet"),
                 (0,2,19,"N5_noisy_planet"),(0,2,18,"N3_noisy_null")]:
        b=redraw(y,s,g,*args)
        assert not np.array_equal(a,b)
        assert abs(np.corrcoef(a[g]-y[g],b[g]-y[g])[0,1])<.1
    assert .009<np.std((a-y)[g])<.011
    np.testing.assert_array_equal(y,1.)


def test_profile_summary():
    t=[dict(kp_kms=k,objective=(k-195)**2,chi2=(k-195)**2,
            status="stationarity_verified") for k in range(190,201)]
    r=summarize_profile(t)
    assert r["status"]=="complete"
    assert abs(r["mean_kp_kms"]-195)<1e-10
    assert abs(r["std_kp_kms"]-1)<.001
    assert not r["boundary_minimum"]


def test_incomplete_profiles_not_interpolated():
    t=[dict(kp_kms=k,status="failed" if k==2 else "stationarity_verified") for k in (1,2,3)]
    assert summarize_profile(t)["status"]=="incomplete"
