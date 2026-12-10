import numpy as np
from scipy import sparse
from exoatmosim.observing.native_planet_information import information,planet_basis,row
from exoatmosim import native_joint as nj
from exoatmosim.observing.native_pixel_forward import C,pixel_edges


def test_information_matches_dense_inverse():
    rng=np.random.default_rng(42)
    A=rng.normal(size=(30,7))
    H=A.T@A
    R=np.diag(np.linspace(.1,2,7))
    ns=4
    noise=A.T@np.diag(np.linspace(.5,1,30))@A
    f=information(H,R,noise,ns)
    inv=np.linalg.inv(H+R)
    np.testing.assert_allclose(f["covariance"],inv[ns:,ns:],atol=1e-12)
    np.testing.assert_allclose(f["detector_noise_covariance"],(inv@noise@inv)[ns:,ns:],atol=1e-12)
    np.testing.assert_allclose(f["response"],(inv@H)[ns:,ns:],atol=1e-12)
    np.testing.assert_allclose(f["stellar_leakage"],(inv@H)[ns:,:ns],atol=1e-12)


def test_native_planet_derivative_and_oot(monkeypatch):
    x0=np.log(2429.)
    x=x0+np.linspace(-100,100,4001)/C
    w=np.exp(x)
    dry=.8*np.exp(-.5*((x-x0)*C/1.5)**2)
    wet=.6*np.exp(-.5*((x-x0)*C/1.2-5.)**2)
    monkeypatch.setattr(nj,"load_master",lambda *a:(w,dry,wet,2.,[],{}))
    edges=pixel_edges(np.exp(x0+np.arange(-20,21,1.)/C))
    rv=np.array([-5.,5.]); am=np.array([1.2,1.5])
    y=np.ones((2,41)); sig=np.full_like(y,.01); valid=np.ones_like(y,dtype=bool)
    J=nj.Joint(edges,100000.,rv,y,sig,valid,am,None,1.,40.,1e-6)
    weight=np.array([0.,.8]); knots,B=planet_basis(J,rv,weight,1.5)
    d=np.zeros(len(knots)-4); u=np.zeros(J.n); q=np.zeros(2)
    for i in range(2):
        J.y[i]=J.predict(i,np.exp(u),q)
        qi,r,A,Q=row(J,i,u,d,q,B(i),weight[i])
        if i==0: assert A[:,J.n:].nnz==0
        else:
            k=len(d)//2
            expected=-1e-3*weight[i]*(J.K@(J.transmission(i,qi)*B(i)[:,k].toarray().ravel()))*J.w[i]
            np.testing.assert_allclose(A[:,J.n+k].toarray().ravel(),expected,atol=1e-12)
