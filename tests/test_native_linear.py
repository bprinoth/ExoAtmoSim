import numpy as np
from scipy.interpolate import BSpline
from exoatmosim.observing.native_linear import detector_response,stellar_knots,stellar_design
from exoatmosim.observing.native_pixel_forward import C,forward,pixel_edges


def test_native_sparse_response():
    x0=np.log(2429.)
    for R,spacing in ((50000,2.),(100000,1.),(150000,.6)):
        w=np.exp(x0+np.arange(-20,20,spacing)/C)
        edges=pixel_edges(w)
        x,K=detector_response(edges,R,80)
        np.testing.assert_allclose(K@np.ones(len(x)),1,atol=2e-15,rtol=0)
        rv=3.1
        knots=stellar_knots(x,[-5.,rv],.75)
        c=1-.5*np.exp(-.5*((knots[2:-2]-x0)*C/1.1)**2)
        # Greville abscissae, including padded edge coefficients
        c=1-.5*np.exp(-.5*((np.array([np.mean(knots[i+1:i+4]) for i in range(len(knots)-4)])-x0)*C/1.1)**2)
        def tau(x): return .8*np.exp(-.5*((x-x0)*C/.7)**2)
        for t in (None,tau):
            A=stellar_design(x,K,knots,rv,t(x) if t else None)
            f=BSpline(knots,c,3,extrapolate=False)
            ref=forward(edges,f,t,rv_star=rv,resolution=R,oversampling=160)
            np.testing.assert_allclose(A@c,ref,atol=1e-6,rtol=0)
            z=np.arange(len(w),dtype=float)
            np.testing.assert_allclose(z@(A@c),(A.T@z)@c,rtol=1e-12)
