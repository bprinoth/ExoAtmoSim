import numpy as np
from scipy import sparse
from exoatmosim.observing.native_joint_solver import schur_step,optimize_joint,local_blocks,objective
from exoatmosim import native_joint as nj
from exoatmosim.observing.native_pixel_forward import C,pixel_edges


def test_schur_matches_dense():
    rng=np.random.default_rng(42)
    A=rng.normal(size=(30,5))
    V=rng.normal(size=(30,2))
    r=rng.normal(size=30)
    H=A.T@A+np.eye(5)
    L=V.T@V
    X=A.T@V
    g=A.T@r
    b=V.T@r
    damping=.01
    du,dq=schur_step(sparse.csr_matrix(H),g,[(0,X,L,b)],damping)
    full=np.block([[H,X],[X.T,L]])
    full+=damping*np.diag(np.diag(full))
    expected=np.linalg.solve(full,-np.r_[g,b])
    np.testing.assert_allclose(np.r_[du,dq[0]],expected,atol=1e-10)


def test_positive_joint_descent(monkeypatch):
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
    u=np.log(c)
    r,A,V=local_blocks(J,1,u,q[1])
    h=1e-5
    k=J.n//2
    z=np.zeros(J.n); z[k]=h
    fd=(J.predict(1,np.exp(u+z),q[1])-J.predict(1,np.exp(u-z),q[1]))*J.w[1]/(2*h)
    np.testing.assert_allclose(A[:,k].toarray().ravel(),fd,atol=1e-7)
    ids=np.arange(3)
    initial=objective(J,ids,np.zeros(J.n),np.zeros_like(q),1e-5)
    out,atm,history=optimize_joint(J,ids,np.ones(J.n),np.zeros_like(q),1e-5,20,"test")
    assert np.all(out>0)
    assert objective(J,ids,np.log(out),atm,1e-5)<initial*1e-3
    vals=[h["objective"] for h in history]
    assert np.all(np.diff(vals)<=1e-12)
