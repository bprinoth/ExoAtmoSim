import numpy as np
from exoatmosim import native_joint as nj
from exoatmosim.observing.native_pixel_forward import C,pixel_edges


def test_joint_blocks(monkeypatch):
    x0=np.log(2429.)
    x=x0+np.linspace(-100,100,4001)/C
    w=np.exp(x)
    dry=.8*np.exp(-.5*((x-x0)*C/1.5)**2)
    wet=.6*np.exp(-.5*((x-x0)*C/1.2-5.)**2)
    monkeypatch.setattr(nj,"load_master",lambda *a:(w,dry,wet,2.,[],{}))
    edges=pixel_edges(np.exp(x0+np.arange(-20,21,1.)/C))
    rv=np.array([-5.,5.]); am=np.array([1.2,1.5])
    y=np.ones((2,41)); sig=np.full_like(y,.01); valid=np.ones_like(y,dtype=bool)
    valid[0,0]=False; y[0,0]=np.nan
    J=nj.Joint(edges,100000.,rv,y,sig,valid,am,None,1.,40.,1e-6)
    c=np.ones(J.n); q=np.log([[1.,.8],[1.2,1.1]])
    for i in range(2):
        J.y[i]=J.predict(i,c,q[i])
        np.testing.assert_allclose(J.atmosphere(i,c,np.zeros(2)),q[i],atol=1e-6)
    got=J.linear(np.arange(2),q,1e-6)
    for i in range(2):
        np.testing.assert_allclose(J.predict(i,got,q[i]),J.y[i],atol=1e-6)
