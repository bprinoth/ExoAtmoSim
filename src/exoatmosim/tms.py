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


def recover_orbit(run, n, *, audit=None):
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
    weight = depth/depth.max()
    from .cc import read_observation_berv
    recorded = read_observation_berv(run)
    scheduler = np.array([float(row['berv_kms']) for row in rows])
    legacy = velocity_values_kms(est.berv)
    if any(v.shape != (n,) or not np.isfinite(v).all() for v in (recorded,scheduler,legacy)):
        raise ValueError('Invalid BERV audit arrays')
    if not np.allclose(recorded,scheduler,rtol=0,atol=1e-7):
        raise ValueError('obs_times BERV disagrees with observation schedule')
    saved = run/'diagnostics'/'rv_kms.csv'
    source = 'legacy estimator reconstruction'
    if saved.is_file():
        table = np.atleast_1d(np.genfromtxt(saved,delimiter=',',names=True))
        if len(table)!=n or not np.allclose(table['mid_jd_utc'],
                  [float(row['mid_jd_utc']) for row in rows],rtol=0,atol=1e-8):
            raise ValueError('Saved injection velocities do not match schedule')
        saved_star, saved_planet = observer_frame_velocities(
            table['rvstar_orbit_kms'],table['rvplanet_orbit_kms'],
            cfg.get_float('vsys',0.),table['berv_kms'])
        if not (np.allclose(saved_star,table['rvstar_observer_kms'],rtol=0,atol=1e-9)
                and np.allclose(saved_planet,table['rvplanet_observer_kms'],rtol=0,atol=1e-9)):
            raise ValueError('Saved observer velocities violate injection convention')
        star,planet,weight = saved_star,saved_planet,table['transit_weight']
        if not np.isfinite(weight).all() or np.any((weight<0)|(weight>1)):
            raise ValueError('Invalid saved transit weights')
        source = 'saved injection velocities'
        used = table['berv_kms']
    else:
        used = legacy
    if audit is not None:
        audit.update(mid_jd_utc=np.array([float(row['mid_jd_utc']) for row in rows]),
                     scheduler_berv_kms=scheduler,obs_times_berv_kms=recorded,
                     estimator_berv_kms=legacy,injection_berv_kms=used,
                     star_observer_kms=star,planet_observer_kms=planet,
                     transit_weight=weight,source=source)
    return star, planet, weight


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


def fit_stellar_reference(wave, flux, variance, star_rv, outside):
    """Fit a cubic B-spline directly to native OOT samples in log rest wavelength.

    One knot interval per detector sample: finer evaluation is possible without
    pretending that the noisy observations constrain arbitrary subpixel structure.
    The banded normal equations retain the local spline coefficient covariance.
    """
    from scipy.interpolate import BSpline
    from scipy.sparse import vstack
    from scipy.linalg import cholesky_banded, cho_solve_banded
    x = np.log(wave)
    step = np.median(np.diff(x))
    origin = x[0]
    native = (x[None,:] - np.log1p(star_rv[:,None]/C_KMS)-origin)/step
    # Restrict the fitted domain to the common OOT coverage. Never extrapolate.
    lo = int(np.ceil(native[outside,0].max()))
    hi = int(np.floor(native[outside,-1].min()))
    if hi-lo < 4:
        raise ValueError('Insufficient common out-of-transit stellar coverage')
    knots = np.r_[np.repeat(float(lo),4),np.arange(lo+1,hi,dtype=float),np.repeat(float(hi),4)]
    blocks, rhs = [], []
    for i in np.flatnonzero(outside):
        q = native[i]
        good = ((q>=lo)&(q<=hi)&np.isfinite(flux[i])&
                np.isfinite(variance[i])&(variance[i]>0))
        if not good.any():
            continue
        scale = 1/np.sqrt(variance[i,good])
        blocks.append(BSpline.design_matrix(q[good],knots,3).multiply(scale[:,None]).tocsr())
        rhs.append(flux[i,good]*scale)
    if not blocks:
        raise ValueError('No valid out-of-transit stellar samples')
    design = vstack(blocks,format='csr')
    normal = (design.T @ design).tocsc()
    ncoef = normal.shape[0]
    band = np.zeros((4,ncoef))
    for k in range(4):
        band[k,:ncoef-k] = normal.diagonal(-k)
    try:
        chol = cholesky_banded(band,lower=True)
    except np.linalg.LinAlgError as exc:
        raise ValueError('Stellar reference fit is singular; check OOT coverage and masked pixels') from exc
    coeff = cho_solve_banded((chol,True),design.T @ np.concatenate(rhs))
    # Selected inverse of the banded Cholesky factor (Takahashi recursion).
    # Only covariance entries within the spline's four-coefficient stencil
    # are required for prediction variances.
    cov = np.zeros_like(chol)
    for i in range(ncoef-1,-1,-1):
        m = min(3,ncoef-1-i)
        for j in range(i+m,i-1,-1):
            value = (1./chol[0,i]**2 if i==j else 0.)
            for k in range(i+1,i+m+1):
                value -= chol[k-i,i]/chol[0,i]*cov[abs(k-j),min(k,j)]
            cov[j-i,i] = value
    def evaluate(q):
        q = np.asarray(q,float)
        good = np.isfinite(q)&(q>=lo)&(q<=hi)
        f = np.full(q.shape,np.nan)
        var = np.full(q.shape,np.nan)
        if good.any():
            mat = BSpline.design_matrix(q[good],knots,3)
            f[good] = mat @ coeff
            idx = mat.indices.reshape(-1,4)
            weights = mat.data.reshape(-1,4)
            vv = np.zeros(len(idx))
            for a in range(4):
                for b in range(4):
                    ia,ib = idx[:,a],idx[:,b]
                    vv += weights[:,a]*weights[:,b]*cov[np.abs(ia-ib),np.minimum(ia,ib)]
            var[good] = vv
        return f,var
    return native, evaluate, origin, step


def recover_order(wave, flux, noise, star_rv, planet_rv, transit_weight, target, *, diagnostics=None):
    """Fit OOT reference in stellar frame, divide on native pixels, shift once."""
    wave, flux, noise = map(lambda a: np.asarray(a,float),(wave,flux,noise))
    star_rv, planet_rv, transit_weight = map(lambda a: np.asarray(a,float),
                                               (star_rv,planet_rv,transit_weight))
    target = np.asarray(target,float)
    if (wave.ndim != 1 or len(wave)<8 or np.any(wave<=0) or np.any(np.diff(wave)<=0)
        or flux.shape != (len(star_rv),len(wave)) or noise.shape != flux.shape
        or planet_rv.shape != star_rv.shape or transit_weight.shape != star_rv.shape
        or not np.isfinite(np.r_[wave,star_rv,planet_rv,transit_weight,target]).all()
        or np.any((transit_weight<0)|(transit_weight>1))):
        raise ValueError('Invalid wavelength, flux or orbit dimensions')
    outside = transit_weight <= 0
    if not outside.any() or not (~outside).any():
        raise ValueError('Need both in-transit and out-of-transit exposures')
    variance = np.where(np.isfinite(noise)&(noise>0),noise**2,np.nan)
    native, evaluate, origin, step = fit_stellar_reference(wave,flux,variance,star_rv,outside)
    numerator, denominator = np.zeros(len(target)),np.zeros(len(target))
    if diagnostics is not None:
        master, master_var = evaluate((np.log(target)-origin)/step)
        diagnostics.update(wave=target.copy(), master=master,
                           master_sigma=np.sqrt(master_var),
                           stellar_flux=np.full((len(star_rv),len(target)),np.nan),
                           outside=outside, weight=transit_weight.copy(),
                           star_rv=star_rv.copy(),planet_rv=planet_rv.copy(),target=target.copy(),
                           stellar_residual=np.full((len(star_rv),len(target)),np.nan),
                           planet_residual=np.full((len(star_rv),len(target)),np.nan))
    for i in range(len(star_rv)):
        if outside[i] and diagnostics is None:
            continue
        master, master_var = evaluate(native[i])
        good = np.isfinite(master)&np.isfinite(master_var)&(master_var>=0)&(master>5*np.sqrt(np.maximum(master_var,0)))&(master>0)
        ratio = np.divide(flux[i],master,out=np.full(len(wave),np.nan),where=good)
        var = np.full(len(wave),np.nan)
        var[good] = (variance[i,good]/master[good]**2 +
                     flux[i,good]**2*master_var[good]/master[good]**4)
        if diagnostics is not None:
            q = target*(1+star_rv[i]/C_KMS)
            diagnostics['stellar_flux'][i],_ = interpolate_cubic(wave,flux[i],variance[i],q)
            diagnostics['stellar_residual'][i],_ = interpolate_cubic(wave,1-ratio,var,q)
        if outside[i]:
            continue
        d,v = interpolate_cubic(wave,1-ratio,var,target*(1+planet_rv[i]/C_KMS))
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


def transmission_spectrum(config, *, seeds=(0,), wl_range, overwrite=False,
                          zoom=None, bin_pixels=1, wavelength_medium='vacuum'):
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
    if not isinstance(bin_pixels,int) or bin_pixels<1:
        raise ValueError('bin_pixels must be a positive integer')
    if wavelength_medium not in ('air','vacuum'):
        raise ValueError('wavelength_medium must be air or vacuum')
    if zoom is not None and (len(zoom)!=2 or not np.isfinite(zoom).all() or zoom[0]>=zoom[1]):
        raise ValueError('Zoom requires increasing finite bounds')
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
    if zoom is not None:
        display = target
        if wavelength_medium == 'vacuum':
            from tayph.operations import airtovac
            display = airtovac(target)
        if not display[0]<=zoom[0]<zoom[1]<=display[-1]:
            raise ValueError('Zoom outside recovered wavelength range in selected medium')
    ordered_seeds = sorted(seeds)
    if len(ordered_seeds) == 1:
        seed_name = f'seeds_{ordered_seeds[0]}'
    elif ordered_seeds[-1] - ordered_seeds[0] + 1 == len(ordered_seeds):
        seed_name = f'seeds_{ordered_seeds[0]}-{ordered_seeds[-1]}'
    else:
        # Preserve the exact selection for non-consecutive seeds to avoid collisions.
        seed_name = 'seeds_' + '_'.join(map(str, ordered_seeds))
    out = first.parent.parent.parent/'transmission'/instrument/f'{low:g}-{high:g}nm'/seed_name
    if out.exists() and not overwrite:
        raise FileExistsError(f'{out} exists; use --overwrite')
    total_n,total_p = np.zeros(len(target)),np.zeros(len(target))
    diagnostics = {}
    validation = {}
    velocity_audit = {}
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
            star,planet,weight=recover_orbit(run,hd[0].data.shape[0],
                audit=velocity_audit if seed == seeds[0] else None)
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
    if bin_pixels > 1 or zoom is not None:
        from .tms_plots import plot_binned_products, model_on_grid
        model = (model_on_grid(model_path,target,cfg.get_float('resolution'))
                 if model_path.is_file() else np.full_like(target,np.nan))
        plot_binned_products(out,target,depth,sigma,model,bin_pixels=bin_pixels,
                             zoom=zoom,wavelength_medium=wavelength_medium)
    plot_validation(out, target, depth, validation, model_path, cfg.get_float('resolution'), seeds[0])
    from .tms_plots import plot_velocity_audit
    plot_velocity_audit(out, velocity_audit)
    (out/'manifest.json').write_text(json.dumps(dict(instrument=instrument,seeds=list(seeds),
        wavelength_range_nm=[low,high],native_wavelength_medium='air',
        binned_wavelength_medium=wavelength_medium,bin_pixels=bin_pixels,zoom_nm=zoom,diagnostic_seed=seeds[0],model_overlay=model_status,
        velocity_source=velocity_audit['source'],injected_model_path=str(model_path),validation_controls=list(validation),tellurics=cfg.get_bool('tellurics',False),
        method='native OOT cubic spline stellar reference; native-pixel division; single planet-frame shift',
        interpolation='local cubic in log wavelength; linear at missing stencil or edges',
        stellar_reference='weighted cubic B-spline with one knot interval per detector sample',
        uncertainty='local spline prediction covariance included; residual interpolation and shared-reference correlations omitted'),indent=2))
    return out
