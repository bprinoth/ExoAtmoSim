import numpy as np
from scipy import sparse
from exoatmosim.observing.native_profile import projected_operator, optimize_profile, local
from exoatmosim import native_joint as nj
from exoatmosim.observing.native_pixel_forward import C,pixel_edges


def test_projected_adjoint_and_preconditioner():
    rng=np.random.default_rng(42)
    A=sparse.csr_matrix(rng.normal(size=(30,7)))
    Q=np.linalg.qr(rng.normal(size=(30,2)))[0]
    L=sparse.eye(7,format="csr")*.2
    u=rng.normal(size=7); r=rng.normal(size=30)
    op,res,unscale=projected_operator([A],[sparse.csr_matrix(Q)],[r],L,u,.01)
    v=rng.normal(size=7); w=rng.normal(size=op.shape[0])
    np.testing.assert_allclose(w@(op@v),v@(op.rmatvec(w)),atol=1e-10)
    z=unscale(v)
    np.testing.assert_allclose((op@v)[:30],A@z-Q@(Q.T@(A@z)),atol=1e-10)


def test_native_profile_descent(monkeypatch):
    x0=np.log(2429.)
    x=x0+np.linspace(-100,100,4001)/C
    w=np.exp(x)
    dry=.8*np.exp(-.5*((x-x0)*C/1.5)**2)
    wet=.6*np.exp(-.5*((x-x0)*C/1.2-5.)**2)
    monkeypatch.setattr(nj,"load_master",lambda *a:(w,dry,wet,2.,[],{}))
    edges=pixel_edges(np.exp(x0+np.arange(-20,21,1.)/C))
    rv=np.array([-5.,0.,5.]); am=np.array([1.2,1.3,1.5])
    y=np.ones((3,41)); sig=np.full_like(y,.01); valid=np.ones_like(y,dtype=bool)
    J=nj.Joint(edges,100000.,rv,y,sig,valid,am,None,1.,40.,1e-6)
    c=np.ones(J.n); c[J.n//2]=.75
    q=np.log([[1.,.8],[.9,1.2],[1.2,1.1]])
    for i in range(3): J.y[i]=J.predict(i,c,q[i])
    u=np.zeros(J.n); q0=np.zeros_like(q)
    initial=sum(np.sum(local(J,i,u,q0[i])[1]**2) for i in range(3))
    out,atm,h=optimize_profile(J,np.arange(3),np.ones(J.n),q0,1e-5,20,"test")
    final=sum(np.sum(((J.predict(i,out,atm[i])-J.y[i])*J.w[i])**2) for i in range(3))
    assert np.all(out>0)
    assert final<initial*.01
    vals=[r["objective"] for r in h if "objective" in r]
    assert np.all(np.diff(vals)<=1e-10)
