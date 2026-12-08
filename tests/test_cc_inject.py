import numpy as np
from exoatmosim.cc_inject import cartesian_rv, fractional_signal
from exoatmosim.cc import true_anomaly

def test_cartesian_sign():
    tc=2459000.
    times=tc+np.linspace(-.1,.1,11)
    for omega in np.deg2rad([0,90,180,270,43]):
        e=.2; kp=100.; period=10.
        rv=cartesian_rv(times,tc,period,e,omega,kp)
        f=true_anomaly(times,tc,period,e,omega)
        np.testing.assert_allclose(rv,-kp*(np.cos(f+omega)+e*np.cos(omega)),atol=1e-5)
        assert rv[-1]>rv[0]
        np.testing.assert_allclose(rv[5],-kp*e*np.cos(omega),atol=1e-5)

def test_positive_redshift_and_oot():
    wave=np.linspace(2.29,2.31,20001)
    depth=np.exp(-((wave-2.3)/.00001)**2)
    wl=np.linspace(2.299,2.301,2001)
    out=fractional_signal(wave,depth,wl,np.array([30.,30.,-30.]),np.array([0.,1.,1.]))
    assert np.all(out[0]==0)
    assert wl[np.argmax(out[1])]>2.3
    assert wl[np.argmax(out[2])]<2.3
