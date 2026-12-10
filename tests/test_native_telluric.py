import numpy as np
import pytest
from exoatmosim.observing.native_telluric import optical_depth_callable,load_master
from exoatmosim.telluric_correction.optical_depth import write_library


def test_scaling_and_coverage():
    w=np.linspace(2400,2401,101)
    d=np.full_like(w,.1); t=np.full_like(w,.2)
    for method in ("pchip","linear"):
        fn=optical_depth_callable(w,d,t,1.5,4.,2.,method)
        np.testing.assert_allclose(fn(np.log(w)),.75,atol=1e-14)
        with pytest.raises(ValueError,match="coverage"): fn(np.log([2399.]))
    with pytest.raises(ValueError): optical_depth_callable(w,d,-t,1.,2.,2.)


def test_master_species(tmp_path):
    w=np.linspace(2400,2401,101)
    path=tmp_path/"master.h5"
    write_library(path,w,["CO2","H2O_group1","H2O_group2"],
        np.stack([np.ones_like(w)*k for k in (.1,.2,.3)]),
        dict(master_schema=1,medium="vacuum",frame="topocentric",reference_pwv_mm=2.))
    x,d,t,ref,names,meta=load_master(path,2400.1,2400.9)
    np.testing.assert_allclose(d,.1); np.testing.assert_allclose(t,.5)
    assert ref==2.
    assert x[0]<=2400.1 and x[-1]>=2400.9


def test_nonnegative_interpolation():
    w=np.linspace(2400,2401,101)
    t=np.zeros_like(w); t[50]=100.
    q=np.linspace(np.log(w[0]),np.log(w[-1]),10001)
    y=optical_depth_callable(w,np.zeros_like(w),t,1.,1.,1.)(q)
    assert np.min(y)>=0 and np.max(y)<=100.+1e-10
