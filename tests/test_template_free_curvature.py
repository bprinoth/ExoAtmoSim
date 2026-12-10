import numpy as np
from scipy import sparse
from scipy.linalg import null_space
from exoatmosim.template_free_curvature import joint_curvature
from exoatmosim.empirical_stellar import regularizer


def test_joint_curvature_dense_reference():
    n=5; star=np.ones(n); depth=np.zeros(n)
    rows=[]; oot=[]
    for w in (0.,.4,1.):
        X=np.ones((n,1))
        r=dict(S=sparse.eye(n,format="csr"),X=X,q=np.zeros(1),
               lo=np.array([-10.]),hi=np.array([10.]),prior=np.array([2.]),
               factor=np.ones(n),y=np.ones(n),sigma=np.full(n,1e-3),
               delta=np.zeros(n),path="toy")
        if w:
            r.update(B=sparse.eye(n,format="csr"),weight=w); rows.append(r)
        else: oot.append(r)
    R=np.eye(n)*1e-5
    got=joint_curvature(oot,rows,star,depth,np.ones(n,bool),2.,.3,R)
    Z=null_space(np.ones((1,n)))
    # Full dense Jacobian includes all three exposure nuisance parameters.
    J=np.zeros((3*n,n-1+n+3))
    for k,w in enumerate((0.,.4,1.)):
        ix=slice(k*n,(k+1)*n)
        J[ix,:n-1]=1000*Z
        J[ix,n-1:2*n-1]=-w*.001*np.eye(n)
        J[ix,2*n-1+k]=1000
    L=regularizer(n,2.,.3)
    reg=np.zeros((J.shape[1],J.shape[1]))
    reg[:n-1,:n-1]=Z.T@(L.T@L)@Z
    reg[n-1:2*n-1,n-1:2*n-1]=R
    reg[2*n-1:,2*n-1:]=4*np.eye(3)
    H=J.T@J
    cov=np.linalg.inv(H+reg)
    ix=slice(n-1,2*n-1)
    np.testing.assert_allclose(got["covariance"],cov[ix,ix],rtol=1e-7,atol=1e-6)
    np.testing.assert_allclose(got["detector_noise_covariance"],(cov@H@cov)[ix,ix],rtol=1e-6,atol=1e-5)
    np.testing.assert_allclose(got["response"],(cov@(H+reg-np.pad(R,((n-1,3),(n-1,3)))))[ix,ix],rtol=1e-6,atol=1e-6)
    assert got["joint_predicted_decrease"]<1e-10
