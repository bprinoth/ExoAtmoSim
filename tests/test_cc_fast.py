import numpy as np
import pytest
pytest.importorskip("numba")
from exoatmosim.cc_joint import order_ab
from exoatmosim.cc_fast import order_ab_fast

@pytest.mark.parametrize("rank",[1,4])
def test_fast_matches_reference(rank):
    rng=np.random.default_rng(42)
    wave=np.linspace(2.28,2.32,8001)
    depth=rng.normal(size=len(wave))*.001
    wl=np.linspace(2.29,2.31,97)
    phi=np.linspace(-.2,.2,16)
    berv=np.linspace(3,4,16)
    weight=np.linspace(0,1,16);weight[:3]=0;weight[-3:]=0
    sigma=rng.uniform(.005,.02,(16,len(wl)))
    residual=rng.normal(size=sigma.shape)*sigma
    U=rng.normal(size=(16,rank));U[:,0]=1
    U,_=np.linalg.qr(U);B=U@U.T
    args=(wave,depth,wl,residual,sigma,B,phi,berv,weight,.2,1.3,5.,np.array([80.,100.,120.]),np.array([-4.,0.,4.]))
    expected=order_ab(*args)
    actual=order_ab_fast(*args)
    for a,b in zip(actual,expected):
        np.testing.assert_allclose(a,b,rtol=1e-8,atol=1e-10)
