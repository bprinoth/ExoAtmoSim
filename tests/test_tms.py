import numpy as np
from exoatmosim.tms import C_KMS, recover_order, interpolate


def test_recover_shifted_planet_line():
    wave = np.linspace(759.8, 760.2, 4001)
    star_rv = np.array([3., 3., 3., 3., 3.])
    planet_rv = np.array([-20., -10., 0., 10., 20.])
    weight = np.array([0., .5, 1., .5, 0.])
    flux = []
    for s, p, w in zip(star_rv, planet_rv, weight):
        star = 1. - .3*np.exp(-((wave/(1+s/C_KMS)-760.04)/.005)**2)
        depth = .002*np.exp(-((wave/(1+p/C_KMS)-760.)/.004)**2)
        flux.append(1e6*star*(1-w*depth))
    flux = np.array(flux)
    target = wave[(wave>759.95)&(wave<760.05)]
    n,p = recover_order(wave,flux,np.full_like(flux,10.),star_rv,planet_rv,weight,target)
    d = n/p
    assert abs(target[np.argmax(d)]-760.) < .0003
    np.testing.assert_allclose(d.max(),.002,rtol=.02)


def test_interpolation_no_extrapolation():
    f,v = interpolate(np.array([1.,2.]),np.array([2.,4.]),np.ones(2),np.array([.5,1.5,2.5]))
    np.testing.assert_allclose(f,[np.nan,3.,np.nan],equal_nan=True)
    np.testing.assert_allclose(v,[np.nan,.5,np.nan],equal_nan=True)


def test_diagnostics_do_not_change_recovery():
    wave = np.linspace(759.8,760.2,1001)
    flux = np.ones((4,len(wave)))*1e6
    flux[1:3] *= .997
    noise = np.ones_like(flux)*10.
    rv = np.zeros(4)
    weight = np.array([0.,1.,1.,0.])
    target = wave[100:-100]
    diagnostics = {}
    a,b = recover_order(wave,flux,noise,rv,rv,weight,target)
    c,d = recover_order(wave,flux,noise,rv,rv,weight,target,
                        diagnostics=diagnostics)
    np.testing.assert_array_equal(a,c)
    np.testing.assert_array_equal(b,d)
    np.testing.assert_allclose(diagnostics['master'],1e6)
    np.testing.assert_allclose(diagnostics['stellar_residual'][0],0.,atol=1e-12)
    np.testing.assert_allclose(diagnostics['planet_residual'][1],.003,atol=1e-12)
    assert np.isnan(diagnostics['planet_residual'][0]).all()


def test_model_overlay_and_diagnostic_plots(tmp_path):
    import matplotlib
    matplotlib.use('Agg')
    from astropy.io import fits
    from exoatmosim.tms_plots import plot_diagnostics, plot_model_comparison, model_on_grid
    wave = np.linspace(759.8,760.2,1001)
    target = wave[100:-100]
    depth = .003 + .0001*np.exp(-((wave-760.)/.005)**2)
    model = tmp_path/'planet.fits'
    fits.HDUList([fits.PrimaryHDU(),fits.ImageHDU(wave),
                  fits.ImageHDU(1-depth)]).writeto(model)
    sampled = model_on_grid(model,target,300000.)
    assert .003 < sampled.max() <= depth.max()+1e-12
    assert abs(target[np.argmax(sampled)]-760.) < .001
    flux = np.ones((4,len(wave)))*1e6
    flux[1:3] *= (1-depth)
    diagnostics = {}
    recover_order(wave,flux,np.ones_like(flux)*10.,np.zeros(4),np.zeros(4),
                  np.array([0.,1.,1.,0.]),target,diagnostics=diagnostics)
    plot_diagnostics(tmp_path,diagnostics,0)
    plot_model_comparison(tmp_path,model,target,sampled,np.ones_like(target)*1e-5,300000.)
    for name in ('master_out_of_transit','stellar_alignment','stellar_division',
                 'planet_rest_frame','velocity_and_transit_weight'):
        assert (tmp_path/'diagnostics'/f'{name}.png').stat().st_size>0
    for name in ('model_comparison_absolute.png','model_comparison_differential.png',
                 'model_comparison.csv'):
        assert (tmp_path/name).stat().st_size>0


def test_cubic_improves_stellar_null():
    from exoatmosim.tms import interpolate_cubic
    wave = np.exp(np.linspace(np.log(759.8),np.log(760.2),1201))
    rv = np.array([-0.8,-0.4,0.,0.4,0.8])
    flux = np.array([1e6*(1-.5*np.exp(-((wave/(1+v/C_KMS)-760.)/.002)**2))
                     for v in rv])
    target = wave[100:-100]
    weight = np.array([0.,1.,1.,1.,0.])
    n,p = recover_order(wave,flux,np.full_like(flux,10.),rv,rv,weight,target)
    import exoatmosim.tms as tms
    from unittest.mock import patch
    with patch.object(tms,'interpolate_cubic',tms.interpolate):
        a,b = recover_order(wave,flux,np.full_like(flux,10.),rv,rv,weight,target)
    assert np.nanstd(n/p) < np.nanstd(a/b)
    f,v = interpolate_cubic(wave,flux[0],np.ones_like(wave),wave[100:-100])
    np.testing.assert_allclose(f,flux[0,100:-100])
    np.testing.assert_allclose(v,1.)


def test_weighted_display_binning():
    from exoatmosim.tms_plots import bin_spectrum
    wave = np.arange(5.)+760
    depth = np.array([1.,3.,np.nan,5.,7.])
    sigma = np.array([1.,2.,1.,1.,2.])
    model = depth*2
    b = bin_spectrum(wave,depth,sigma,model,2)
    np.testing.assert_allclose(b[:,0],[760.2,763.,764.])
    np.testing.assert_allclose(b[:,1],[1.4,5.,7.])
    np.testing.assert_allclose(b[:,2],[1/np.sqrt(1.25),1.,2.])
    np.testing.assert_allclose(b[:,3],2*b[:,1])
    np.testing.assert_array_equal(b[:,4],[2,1,1])


def test_binning_common_vacuum_axis():
    from exoatmosim.tms_plots import bin_spectrum
    from tayph.operations import airtovac
    air = np.linspace(766.35,766.75,401)
    vacuum = airtovac(air)
    depth = np.exp(-((air-766.487)/.003)**2)
    b = bin_spectrum(vacuum,depth,np.ones_like(depth),depth,5)
    np.testing.assert_array_equal(b[:,1],b[:,3])
    assert abs(b[np.argmax(b[:,1]),0]-airtovac(np.array([766.487]))[0])<.003
