"""Small synthetic regression check. No real data, telluric library or network."""
import tempfile
from pathlib import Path
from unittest.mock import patch
import numpy as np
from scipy import sparse
from .native_joint import Joint
from .observing.native_profile import local, penalty
from .observing.native_planet_information import row, planet_basis, assemble, information
from .observational_component_plots import save_components

def main():
    # Three distinct native detector grids, including unequal pixel counts.
    native=[np.linspace(2300.,2300.6,61),np.linspace(2300.015,2300.64,65),
            np.linspace(2300.035,2300.59,59)]
    width=max(len(e)-1 for e in native)
    edges=np.stack([np.pad(e,(0,width+1-len(e)),constant_values=np.nan) for e in native])
    valid=np.arange(width)[None,:]<np.array([len(e)-1 for e in native])[:,None]
    wave=np.linspace(2299.,2302.,18001)
    dry=.45*np.exp(-.5*((wave-2300.18)/.018)**2)
    wet=.6*np.exp(-.5*((wave-2300.43)/.024)**2)
    # Synthetic optical depths only, not a physical atmosphere library.
    with patch("exoatmosim.native_joint.load_master",return_value=(wave,dry,wet,1.,None,None)):
        J=Joint(edges,100000.,np.array([-4.,0.,6.]),np.ones(valid.shape),
                np.full(valid.shape,.005),valid,np.array([1.2,1.5,1.8]),
                None,1.5,20,1e-6)
    J.fit_throughput=True
    c=np.exp(.1*np.sin(np.linspace(0,8,J.n)))
    c/=np.exp(np.log(c).mean())
    q=np.log(np.array([[.9,1.3,.4],[1.1,.7,1.25],[.8,1.6,1.7]]))
    for i in range(len(q)):
        K=J.detector(i)
        assert K.shape==(width,len(J.x))
        np.testing.assert_allclose((K@np.ones(len(J.x)))[valid[i]],1.,atol=1e-12,rtol=0)
        np.testing.assert_array_equal((K@np.ones(len(J.x)))[~valid[i]],0.)
        J.y[i]=J.predict(i,c,q[i])
        qi,r,A,Q=local(J,i,np.log(c),np.zeros(3))
        np.testing.assert_allclose(qi,q[i],atol=2e-6,rtol=0)
        assert np.linalg.norm(r)<1e-6 and Q.shape[1]==3
        v=A@np.ones(J.n)
        assert np.linalg.norm(v-Q@(Q.T@v))<1e-8*np.linalg.norm(v)
        np.testing.assert_allclose(J.predict(i,c*np.exp(.3),q[i]-np.array([0.,0.,.3])),J.y[i],atol=1e-12,rtol=0)
    print("PASS: native operators, throughput recovery, and stellar scale gauge")
    weight=np.array([0.,1.,.6])
    knots,basis=planet_basis(J,np.array([-2.,3.,7.]),weight,1.5)
    n=len(knots)-4
    depth=np.zeros(n)
    for i in (1,2):
        qi,r,A,Q=row(J,i,np.log(c),depth,np.zeros(3),basis(i),weight[i])
        np.testing.assert_allclose(qi,q[i],atol=2e-6,rtol=0)
        v=A@np.r_[np.zeros(J.n),np.ones(n)]
        assert np.linalg.norm(v-Q@(Q.T@v))<1e-8*np.linalg.norm(v)
        # A nonconstant perturbation retains detector information.
        v=A@np.r_[np.zeros(J.n),np.sin(np.linspace(0,15,n))]
        assert np.linalg.norm(v-Q@(Q.T@v))>1e-4*np.linalg.norm(v)
    print("PASS: constant planet depth projected out at flat spectrum; differential mode retained")
    depth=.12*np.sin(np.linspace(0,15,n))
    for i in range(len(q)):
        J.y[i]=J.detector(i)@((J.B[i]@c)*J.transmission(i,q[i])*(1-1e-3*weight[i]*(basis(i)@depth)))
    cost,qn,H,g,G=assemble(J,np.log(c),depth,np.zeros_like(q),basis,weight)
    np.testing.assert_allclose(qn,q,atol=2e-6,rtol=0)
    assert cost<1e-10
    L=penalty(J,1.,int(valid.sum()))
    R=sparse.block_diag((L.T@L,.01*sparse.eye(n))).toarray()
    inf=information(H,R,G,J.n)
    assert np.isfinite(inf["covariance"]).all()
    assert np.isfinite(inf["detector_noise_covariance"]).all()
    print("PASS: joint projected curvature and sampling covariance")
    with tempfile.TemporaryDirectory() as tmp:
        pred=np.stack([J.detector(i)@((J.B[i]@c)*J.transmission(i,q[i])*(1-1e-3*weight[i]*(basis(i)@depth))) for i in range(len(q))])
        save_components(J,c,q,dict(seed=np.arange(3),exposure=np.zeros(3,int)),Path(tmp),
                        ids=np.arange(3),status="synthetic",pred=pred)
        assert all((Path(tmp)/name).is_file() for name in ("components.png","detector_residuals.png","component_diagnostics.npz"))
    J.fit_throughput=False
    np.testing.assert_allclose(J.transmission(0,q[0,:2]),np.exp(-J.tau(0,q[0,:2])))
    assert J.nuisance_size==2
    print("PASS: local plotting and legacy two-column mode")

if __name__=="__main__":
    main()
