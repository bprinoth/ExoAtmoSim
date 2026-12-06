"""Direct transmission spectroscopy of existing VIOLA observations.

Wavelengths are air nm, velocities km/s, absorption depth positive.
No injected planet model or noiseless stellar flux is used for recovery.
"""
from pathlib import Path
import contextlib
import csv
import io
import json
import shutil
import tempfile
from types import SimpleNamespace
import numpy as np

C_KMS = 299792.458


def recover_orbit(run, n):
    """Reconstruct exactly the observer-frame shifts used for injection."""
    from .config import Config
    from .independent_crires import staged_orbital_config, velocity_values_kms
    from .observing.scheduling import observation_window_hours
    from .observing.spectral_processing import observer_frame_velocities
    from .rvtrace import RVTraceEstimator
    cfg = Config.from_file(run / 'config')
    with (run / 'diagnostics' / 'observation_schedule.csv').open() as f:
        rows = list(csv.DictReader(f))
    if len(rows) != n:
        raise ValueError('Schedule and exposure count differ')
    # Scheduler starts at center minus half the requested window, not
    # half the span of completed exposures (which may leave trailing slack).
    center = float(rows[0]['start_jd_utc']) + observation_window_hours(cfg)/48.
    staged = staged_orbital_config(cfg, SimpleNamespace(
        mode='Tobs' if 'Tobs' in cfg else 'max_altitude', center_jd_utc=center))
    with tempfile.TemporaryDirectory() as td:
        p = Path(td)
        (p/'config').write_text(staged.to_text())
        shutil.copyfile(run/'obs_times', p/'obs_times')
        with contextlib.redirect_stdout(io.StringIO()):
            est = RVTraceEstimator(str(p), cfg.get('observatory', 'paranal'))
            star, planet = observer_frame_velocities(
                velocity_values_kms(est.RVstar), velocity_values_kms(est.RVplanet),
                cfg.get_float('vsys', 0.), velocity_values_kms(est.berv))
            depth = np.clip(1.-np.asarray(est.transit,float),0.,1.)
    if depth.shape != (n,) or not np.isfinite(depth).all() or depth.max() <= 0:
        raise ValueError('Invalid transit geometry')
    return star, planet, depth/depth.max()


def interpolate(wave, flux, variance, target):
    """Linear interpolation; propagate diagonal variances, never extrapolate."""
    j = np.searchsorted(wave, target, side='right') - 1
    inside = (target >= wave[0]) & (target <= wave[-1])
    j = np.clip(j, 0, len(wave)-2)
    a = (target-wave[j])/(wave[j+1]-wave[j])
    f = (1-a)*flux[j]+a*flux[j+1]
    v = (1-a)**2*variance[j]+a**2*variance[j+1]
    valid = inside & np.isfinite(f) & np.isfinite(v) & (v > 0)
    return np.where(valid,f,np.nan), np.where(valid,v,np.nan)


def interpolate_cubic(wave, flux, variance, target):
    """Local four-point cubic on log wavelength, with diagonal noise propagation.

    Fall back to linear interpolation at boundaries or missing stencil pixels.
    No extrapolation. Signed interpolation weights are squared for variance.
    """
    f, v = interpolate(wave, flux, variance, target)
    if len(wave) < 4:
        return f, v
    x, t = np.log(wave), np.log(target)
    j = np.searchsorted(x, t, side='right') - 1
    inside = (j >= 1) & (j < len(x)-2)
    idx = np.clip(j-1, 0, len(x)-4)[:,None] + np.arange(4)
    nodes = x[idx]
    coefficients = np.ones_like(nodes)
    for k in range(4):
        for l in range(4):
            if k != l:
                coefficients[:,k] *= (t-nodes[:,l])/(nodes[:,k]-nodes[:,l])
    values, variances = flux[idx], variance[idx]
    good = inside & np.all(np.isfinite(values)&np.isfinite(variances)&(variances>0),axis=1)
    f[good] = np.sum(coefficients[good]*values[good],axis=1)
    v[good] = np.sum(coefficients[good]**2*variances[good],axis=1)
    return f,v


def recover_order(wave, flux, noise, star_rv, planet_rv, transit_weight, target, *, diagnostics=None):
    """Return weighted depth numerator and precision on planet rest grid.

    Master out-of-transit spectrum is built from noisy observations only.
    Fit depth through zero with known transit weights, retaining partial phases.
    """
    wave, flux, noise = map(lambda a: np.asarray(a,float),(wave,flux,noise))
    star_rv, planet_rv, transit_weight = map(lambda a: np.asarray(a,float),
                                               (star_rv,planet_rv,transit_weight))
    target = np.asarray(target,float)
    if (wave.ndim != 1 or len(wave)<2 or np.any(np.diff(wave)<=0)
        or flux.shape != (len(star_rv),len(wave)) or noise.shape != flux.shape
        or planet_rv.shape != star_rv.shape or transit_weight.shape != star_rv.shape
        or not np.isfinite(np.r_[wave,star_rv,planet_rv,transit_weight]).all()):
        raise ValueError('Invalid wavelength, flux or orbit dimensions')
    outside = transit_weight <= 0
    if not outside.any() or not (~outside).any():
        raise ValueError('Need both in-transit and out-of-transit exposures')
    # Mask unusable / saturated pixels rather than dividing by zero.
    variance = np.where(np.isfinite(noise)&(noise>0),noise**2,np.nan)
    fstar, vstar = [], []
    for i, v in enumerate(star_rv):
        f, var = interpolate_cubic(wave,flux[i],variance[i],wave*(1+v/C_KMS))
        fstar.append(f); vstar.append(var)
    fstar, vstar = np.asarray(fstar), np.asarray(vstar)
    valid = np.isfinite(fstar[outside]) & np.isfinite(vstar[outside]) & (vstar[outside]>0)
    inv = np.divide(1.,vstar[outside],out=np.zeros_like(vstar[outside]),where=valid)
    precision = inv.sum(axis=0)
    master = np.divide(np.sum(np.where(valid,fstar[outside],0.)*inv,axis=0),
                       precision,out=np.full(len(wave),np.nan),where=precision>0)
    master_var = np.divide(1.,precision,out=np.full(len(wave),np.nan),where=precision>0)
    if diagnostics is not None:
        crop = (wave >= target[0]) & (wave <= target[-1])
        diagnostics.update(wave=wave[crop], master=master[crop],
                           master_sigma=np.sqrt(master_var[crop]),
                           stellar_flux=fstar[:,crop], outside=outside,
                           weight=transit_weight.copy(), star_rv=star_rv.copy(),
                           planet_rv=planet_rv.copy(), target=target.copy(),
                           stellar_residual=np.full((len(star_rv),crop.sum()),np.nan),
                           planet_residual=np.full((len(star_rv),len(target)),np.nan))
        good = np.isfinite(master)&(master>0)&(master>5*np.sqrt(master_var))
        diagnostics['stellar_residual'][:] = 1-np.divide(fstar[:,crop],master[crop],
            out=np.full((len(star_rv),crop.sum()),np.nan),where=good[crop])
    numerator, denominator = np.zeros(len(target)),np.zeros(len(target))
    for i in np.flatnonzero(~outside):
        good = np.isfinite(master)&(master>0)&(master>5*np.sqrt(master_var))
        ratio = np.divide(fstar[i],master,out=np.full(len(wave),np.nan),where=good)
        var = np.full(len(wave),np.nan)
        var[good] = (vstar[i,good]/master[good]**2 +
                     fstar[i,good]**2*master_var[good]/master[good]**4)
        # Exact relative Doppler factor for the injection convention.
        factor = (1+planet_rv[i]/C_KMS)/(1+star_rv[i]/C_KMS)
        d, v = interpolate_cubic(wave,1-ratio,var,target*factor)
        if diagnostics is not None:
            diagnostics['planet_residual'][i] = d
        valid = np.isfinite(d)&np.isfinite(v)&(v>0)
        w = transit_weight[i]
        numerator[valid] += w*d[valid]/v[valid]
        denominator[valid] += w*w/v[valid]
    return numerator, denominator


def find_injected_model(run, planet_name):
    """Find the original three-HDU planet spectrum even in renamed folders."""
    from astropy.io import fits
    expected = run / f'{planet_name}.fits'
    if expected.is_file():
        return expected
    candidates = []
    for path in sorted(run.glob('*.fits')):
        with fits.open(path, memmap=True) as hd:
            if len(hd) != 3:
                continue
            wave, factor = hd[1].data, hd[2].data
            if (wave is not None and factor is not None and wave.ndim == 1
                    and wave.shape == factor.shape and len(wave) > 2
                    and np.isfinite(wave).all() and np.all(np.diff(wave)>0)
                    and np.isfinite(factor).all() and np.all((factor>=0)&(factor<=1))):
                candidates.append(path)
    if len(candidates)>1:
        raise ValueError(f'Ambiguous injected planetary FITS in {run}: {candidates}')
    return candidates[0] if candidates else expected


def transmission_spectrum(config, *, seeds=(0,), wl_range, overwrite=False):
    """Stack exposure and transit spectra in a common planet rest frame."""
    from astropy.io import fits
    from .workflow import _locations
    from .config import Config
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    low, high = map(float,wl_range)
    if not np.isfinite([low,high]).all() or not 0<low<high:
        raise ValueError('Specify increasing wavelength bounds in air nm')
    if not seeds or len(set(seeds)) != len(seeds) or min(seeds)<0:
        raise ValueError('Specify distinct nonnegative seeds')
    cfg_path, first, planet_name = _locations(config,seeds[0])
    cfg = Config.from_file(cfg_path)
    instrument = cfg['instrument'].upper()
    if not instrument.startswith('VIOLA_'):
        raise ValueError('Initial TMS implementation supports VIOLA only')
    if cfg.get_bool('tellurics',False):
        print('[WARNING] Tellurics are not removed by stellar division; residuals may mimic planetary lines')
    # Use the actual observed sampling, restricted to requested wavelength range.
    wave = np.asarray(fits.getdata(first/'wave_0.fits'),float)
    wave = wave[0] if wave.ndim==2 else wave
    target = wave[(wave>=low)&(wave<=high)]
    if len(target)<2:
        raise ValueError('Requested wavelength range does not overlap observation')
    out = first.parent.parent.parent/'transmission'/instrument/f'{low:g}-{high:g}nm'/('seeds_'+'_'.join(map(str,seeds)))
    if out.exists() and not overwrite:
        raise FileExistsError(f'{out} exists; use --overwrite')
    total_n,total_p = np.zeros(len(target)),np.zeros(len(target))
    diagnostics = {}
    validation = {}
    for seed in seeds:
        _,run,_ = _locations(config,seed)
        if Config.from_file(run/'config').to_text()!=cfg.to_text():
            raise ValueError(f'Configuration mismatch: {run}')
        with fits.open(run/'wave_0.fits') as hd:
            w = np.asarray(hd[0].data,float)
            if hd[0].header.get('WAVEMED','AIR').upper()!='AIR':
                raise ValueError('TMS expects air wavelengths in nm')
        if w.ndim==2:
            if not np.allclose(w,w[0],rtol=0,atol=1e-8):
                raise ValueError('Exposure-dependent wavelength grids unsupported')
            w=w[0]
        if w.shape!=wave.shape or not np.allclose(w,wave,rtol=0,atol=1e-8):
            raise ValueError(f'Inconsistent wavelength grid: {run}')
        # Crop before float conversion; retain sufficient margin for both RV shifts.
        with fits.open(run/'order_0.fits',memmap=True) as hd:
            star,planet,weight=recover_orbit(run,hd[0].data.shape[0])
            pad = (3*max(np.max(np.abs(star)),np.max(np.abs(planet)))/C_KMS
                   * w[-1] + 8*np.max(np.diff(w)))
            a,b = np.searchsorted(w,[target[0]-pad,target[-1]+pad])
            section = slice(max(0,a-1),min(len(w),b+1))
            flux = np.asarray(hd[0].data[:,section],float)
        with fits.open(run/'noise_0.fits',memmap=True) as hd:
            noise = np.asarray(hd[0].data[:,section],float)
        w = w[section]
        n,p=recover_order(w,flux,noise,star,planet,weight,target,
                          diagnostics=diagnostics if seed == seeds[0] else None)
        total_n+=n; total_p+=p
        # First-seed controls use the exact same recovery and uncertainty weights.
        # Never substitute these noiseless inputs for the science result.
        if seed == seeds[0]:
            for label, filename in (('stellar_null','stellar_flux_0.fits'),
                                    ('noiseless_planet','model_flux_0.fits')):
                path = run/filename
                if not path.is_file():
                    print(f'[TMS] Control skipped: missing {path}')
                    continue
                with fits.open(path,memmap=True) as hd:
                    control = np.asarray(hd[0].data[:,section],float)
                cn,cp = recover_order(w,control,noise,star,planet,weight,target)
                validation[label] = np.divide(cn,cp,out=np.full(len(target),np.nan),where=cp>0)
                del control
        print(f'[TMS] seed {seed}: {np.count_nonzero(weight>0)} in-transit exposures')
    valid=total_p>0
    if not valid.any():
        raise ValueError('No valid recovered wavelengths')
    depth=np.divide(total_n,total_p,out=np.full(len(target),np.nan),where=valid)
    sigma=np.sqrt(np.divide(1.,total_p,out=np.full(len(target),np.nan),where=valid))
    out.mkdir(parents=True,exist_ok=True)
    table=fits.BinTableHDU.from_columns([
        fits.Column(name='wavelength_air_nm',format='D',unit='nm',array=target),
        fits.Column(name='depth',format='D',array=depth),
        fits.Column(name='sigma_diagonal',format='D',array=sigma),
        fits.Column(name='precision',format='D',array=total_p)])
    table.writeto(out/'transmission.fits',overwrite=overwrite)
    np.savetxt(out/'transmission.csv',np.column_stack((target,depth,sigma)),
               delimiter=',',header='wavelength_air_nm,depth,sigma_diagonal',comments='')
    fig,ax=plt.subplots(figsize=(11,4))
    ax.plot(target,depth*1e6,lw=.6)
    ax.set(xlabel='Planet rest wavelength (air nm)',ylabel='Absorption depth (ppm)')
    fig.tight_layout(); fig.savefig(out/'transmission.png',dpi=180); plt.close(fig)
    from .tms_plots import plot_diagnostics, plot_model_comparison, plot_validation
    plot_diagnostics(out, diagnostics, seeds[0])
    model_path = find_injected_model(first, planet_name)
    print(f'[TMS] Injected model: {model_path}')
    model_status = plot_model_comparison(out, model_path, target,
                                         depth, sigma, cfg.get_float('resolution'),
                                         oxygen_template=first/'templates'/'O2.fits')
    plot_validation(out, target, depth, validation, model_path, cfg.get_float('resolution'), seeds[0])
    (out/'manifest.json').write_text(json.dumps(dict(instrument=instrument,seeds=list(seeds),
        wavelength_range_nm=[low,high],diagnostic_seed=seeds[0],model_overlay=model_status,
        injected_model_path=str(model_path),validation_controls=list(validation),tellurics=cfg.get_bool('tellurics',False),
        method='noisy out-of-transit master in stellar frame; weighted planet-frame depth',
        interpolation='local cubic in log wavelength; linear at missing stencil or edges',
        uncertainty='diagonal approximation; interpolation and shared master covariance omitted'),indent=2))
    return out
