import numpy as np
from exoatmosim.cc_joint import order_ab, project_setup, remove_basis, statistic

def test_projection():
    sigma=np.array([[1.,2.],[2.,1.],[1.,1.]])
    B=np.ones((3,3))/3
    Q=project_setup(sigma,B)
    np.testing.assert_allclose(remove_basis((np.ones_like(sigma)/sigma).T,Q),0,atol=1e-12)

def test_injection_and_combination():
    wave=np.linspace(2.29,2.31,10001); depth=np.exp(-((wave-2.3)/.000025)**2)
    wl=np.linspace(2.298,2.302,301); phi=np.linspace(-.15,.15,9); weight=np.array([0,1,1,1,1,1,1,1,0.]); omega=np.pi/2; ecc=.2
    kp=np.array([80.,100.,120.]); offsets=np.array([-5.,0.,5.]); B=np.ones((9,9))/9
    As=[]; Bs=[]
    for berv,s in [(10.,.02),(-20.,.03),(5.,.04)]:
        b=np.full(9,berv); rv=-100*(np.cos(phi+omega)+ecc*np.cos(omega))-b
        model=-np.interp(wl[None,:]/(1+rv[:,None]/299792.458),wave,depth)*weight[:,None]
        sigma=np.full_like(model,s); residual=2*model+0.1
        a,i=order_ab(wave,depth,wl,residual,sigma,B,phi,b,weight,ecc,omega,0.,kp,offsets)
        As.append(a); Bs.append(i)
    A=sum(As); I=sum(Bs); z=statistic(A,I)
    assert np.unravel_index(np.argmax(z),z.shape)==(1,1)
    np.testing.assert_allclose(A[1,1]/I[1,1],2.,rtol=1e-9)
    np.testing.assert_allclose(z[1,1]**2,sum(statistic(a,i)[1,1]**2 for a,i in zip(As,Bs)))
