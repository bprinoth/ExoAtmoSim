import numpy as np
from exoatmosim.native_spectral_quality import spectral_support, export_quality


def fixture():
    x=np.linspace(7.5,7.51,41)
    knots=np.r_[np.repeat(x[0],3),x,np.repeat(x[-1],3)]
    w=np.exp(np.linspace(x[0],x[-1],301))
    n=len(knots)-4
    return w,knots,np.eye(n),np.full(len(w),100.)


def test_uniform_support_keeps_edges():
    w,k,A,s=fixture()
    q,ref=spectral_support(w,k,A,s)
    assert q["spectral_mask"].all()
    assert ref==100.


def test_adaptive_internal_gap_and_uncertainty():
    w,k,A,s=fixture()
    A[18:23,:]=0
    s[50:60]=500
    q,_=spectral_support(w,k,A,s)
    assert q["spectral_mask"][[0,-1]].all()
    assert not q["spectral_mask"][50:60].any()
    assert np.all(q["spectral_mask_flags"][50:60]&4)
    assert np.any(q["spectral_mask_flags"]&2)


def test_no_support_is_not_silently_retained():
    w,k,A,s=fixture()
    q,ref=spectral_support(w,k,A*0,s)
    assert ref is None
    assert not q["spectral_mask"].any()


def test_export_preserves_original_depth_and_ignores_line_amplitude(tmp_path):
    w,k,A,s=fixture()
    s[10]=500
    d=np.full(len(w),4000.)
    d[100]=12000.
    f=dict(planet_wavelength_nm=w,planet_knots=k,response=A,
           planet_depth_ppm=d,local_sigma_ppm=s,detector_sigma_ppm=s)
    before=d.copy()
    report=export_quality(f,tmp_path)
    np.testing.assert_array_equal(d,before)
    with np.load(tmp_path/"spectral_quality.npz") as q:
        assert q["spectral_mask"][100]
        assert not q["spectral_mask"][10]
    assert report["retained"]==len(w)-1
    assert (tmp_path/"planet_features.png").is_file()
