import numpy as np
import pytest
from exoatmosim.cc_real import stack_ccf, load_order


def test_eccentric_stack_recovers_injected_offset_and_ignores_outside_transit():
    rv=np.arange(-400.,401.)
    kp=np.arange(80.,181.)
    offsets=np.arange(-30.,31.)
    phi=np.array([.1,.4,.7,1.,1.3,1.6])
    berv=np.linspace(12,14,len(phi))
    weights=np.array([0.,.5,1.,1.,.5,0.])
    ecc,omega,systemic=.35,.8,21.
    trail=-130*(np.cos(phi+omega)+ecc*np.cos(omega))+systemic+7-berv
    ccf=np.exp(-.5*((rv[None,:]-trail[:,None])/2)**2)
    ccf[weights==0]=1000*np.exp(-.5*((rv-200)/2)**2)
    m=stack_ccf(ccf,rv,kp,offsets,phi,berv,weights,ecc,omega,systemic)
    i,j=np.unravel_index(m.argmax(),m.shape)
    assert abs(kp[i]-130)<=1 and abs(offsets[j]-7)<=1


def test_reject_out_of_range_rv():
    with pytest.raises(ValueError,match='does not cover'):
        stack_ccf(np.ones((1,3)),[-1,0,1],[100],[0],[0],[0],[1],.2,0,0)


def test_raw_hdf5_schema(tmp_path):
    h5py=pytest.importorskip('h5py')
    p=tmp_path/'order_0.h5'
    with h5py.File(p,'w') as h:
        h.attrs.update(data_kind='real_observation',wavelength_medium='vacuum',wavelength_frame='topocentric',wavelength_unit='um')
        for k,v in dict(flux=np.ones((1,3,20)),sigma=np.full((1,3,20),.01),wl_grid=np.linspace(2.1,2.2,20)[None,:],V_bary=[1.,2.,3.],mjd_utc=[60000.,60001.,60002.],bjd_tdb=[2460000.5,2460001.5,2460002.5]).items(): h[k]=v
    d=load_order(p)
    np.testing.assert_array_equal(d['sigma'],.01)
    with h5py.File(p,'r+') as h: h.attrs['wavelength_medium']='air'
    with pytest.raises(ValueError,match='vacuum'): load_order(p)


def test_real_orbit_uses_midpoint_bjd_and_requires_oot():
    from exoatmosim.cc_real import orbit
    from exoatmosim.config import Config
    tc=2460000.5
    cfg=Config.from_mapping(dict(Tc=tc,Tc_scale='BJD_TDB',P=3.,ecc=.2,omega=90.,inclination=90.,aRstar=10.,RpRstar=.1))
    phi,light,weight,ecc,w=orbit(cfg,tc+np.array([-.2,0.,.2]),np.full(3,60.))
    np.testing.assert_allclose(weight,[0,1,0])
    np.testing.assert_allclose(light,[1,.99,1],atol=1e-8)
    assert abs(phi[1])<1e-9
    with pytest.raises(ValueError,match='both in-transit'):
        orbit(cfg,tc+np.array([-.001,0.,.001]),np.full(3,60.))
    cfg.set('Tc_scale','UTC')
    with pytest.raises(ValueError,match='BJD_TDB'):
        orbit(cfg,np.array([tc]),np.array([60.]))


def test_real_template_inverts_writer_relation(tmp_path):
    fits=pytest.importorskip('astropy.io.fits')
    from exoatmosim.wavelengths import vactoair
    from exoatmosim.cc_real import template_vacuum
    p=tmp_path/'H2O.fits'
    vac=np.linspace(2000.,2500.,100)
    depth=np.linspace(.01,.02,100)
    fits.HDUList([fits.PrimaryHDU(),fits.ImageHDU(vactoair(vac)),fits.ImageHDU(depth)]).writeto(p)
    w,d=template_vacuum(p)
    np.testing.assert_allclose(w,vac/1000,rtol=1e-12)
    np.testing.assert_allclose(d,depth-np.median(depth))
