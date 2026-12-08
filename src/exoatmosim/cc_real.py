"""Experimental real-night CC, using POSEIDON SYSREM and weighted RV stacking.

Legacy preparation uses the POSEIDON high-resolution API
(https://github.com/MartianColonist/POSEIDON) and the existing eccentric fork
(https://github.com/bprinoth/POSEIDON/tree/feature/eccentric-cc). The RV
stacking convention is inherited from that fork. SYSREM: Tamuz et al. (2005).
"""
from pathlib import Path
import hashlib
import json
import tempfile
import shutil
import numpy as np


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_order(path):
    import h5py
    with h5py.File(path, 'r') as h:
        for key, value in {'data_kind':'real_observation', 'wavelength_medium':'vacuum',
                           'wavelength_frame':'topocentric', 'wavelength_unit':'um'}.items():
            if h.attrs.get(key) != value:
                raise ValueError(f'{path}: expected {key}={value}')
        d = {k: np.asarray(h[k], float) for k in ('flux','wl_grid','sigma','V_bary','mjd_utc','bjd_tdb')}
    f, w, s = d['flux'], d['wl_grid'], d['sigma']
    if f.ndim != 3 or f.shape[0] != 1 or s.shape != f.shape or w.shape != (1, f.shape[2]):
        raise ValueError(f'{path}: incompatible array shapes')
    if f.shape[2] < 20 or not all(np.isfinite(v).all() for v in d.values()):
        raise ValueError(f'{path}: insufficient pixels or nonfinite data')
    if np.any(f <= 0) or np.any(s <= 0) or np.any(w <= 0) or np.any(np.diff(w[0]) <= 0):
        raise ValueError(f'{path}: invalid flux, sigma or wavelength grid')
    for key in ('V_bary','mjd_utc','bjd_tdb'):
        if d[key].shape != (f.shape[1],):
            raise ValueError(f'{path}: invalid {key} shape')
    if np.any(np.diff(d['bjd_tdb']) <= 0) or np.any(np.diff(d['mjd_utc']) <= 0):
        raise ValueError(f'{path}: nonchronological times')
    return d


def orbit(cfg, times, duration):
    from .cc import true_anomaly
    from .observing.geometry import occulted_fraction
    if cfg.get('Tc_scale','').upper() != 'BJD_TDB':
        raise ValueError('Verify the ephemeris and explicitly set Tc_scale BJD_TDB in the planet config')
    tc, period, e, omega, inc, a, rp = [cfg.get_float(k) for k in ('Tc','P','ecc','omega','inclination','aRstar','RpRstar')]
    if not np.isfinite([tc,period,e,omega,inc,a,rp]).all() or not (tc>2400000 and period>0 and 0<=e<1 and 0<inc<180 and a>0 and 0<rp<1):
        raise ValueError('Invalid real-night orbital parameters')
    w, i = np.deg2rad([omega,inc])
    phi = true_anomaly(times,tc,period,e,w)
    # Same conjunction/geometry convention as RVTraceEstimator. Uniform stellar disk.
    # Integrate geometric overlap over exposure duration, keeping midpoint RV for CC.
    depth = np.zeros_like(times)
    for q in (np.arange(9)+.5)/9-.5:
        f = true_anomaly(times+q*duration/86400,tc,period,e,w)
        r = a*(1-e*e)/(1+e*np.cos(f))
        x = r*np.cos(f+w)
        y = r*np.sin(f+w)*np.cos(i)
        z = r*np.sin(f+w)*np.sin(i)
        depth += np.array([occulted_fraction(d,rp,zz) for d,zz in zip(np.hypot(x,y),z)])/9
    depth = np.clip(depth,0,1)
    if not np.any(depth>0) or not np.any(depth==0):
        raise ValueError('Need both in-transit and fully out-of-transit exposures; check ephemeris')
    return phi, 1-depth, depth/depth.max(), e, w


def stack_ccf(ccf, rv, kp, offsets, phi, berv, weight, ecc, omega, systemic):
    """Stellar omega convention of the existing POSEIDON eccentric CC fork."""
    ccf, rv, kp, offsets, phi, berv, weight = map(np.asarray,(ccf,rv,kp,offsets,phi,berv,weight))
    if ccf.shape != (len(phi),len(rv)) or berv.shape != phi.shape or weight.shape != phi.shape:
        raise ValueError('Incompatible CCF/geometry shapes')
    if not all(np.isfinite(x).all() for x in (ccf,rv,kp,offsets,phi,berv,weight)) or not np.isfinite([ecc,omega,systemic]).all():
        raise ValueError('Nonfinite CCF/geometry')
    if np.any(weight<0) or not np.any(weight>0) or np.any(np.diff(rv)<=0):
        raise ValueError('Invalid CCF weights or RV axis')
    result = np.zeros((len(kp),len(offsets)))
    for j in np.flatnonzero(weight>0):
        trail = -kp[:,None]*(np.cos(phi[j]+omega)+ecc*np.cos(omega))+systemic+offsets[None,:]-berv[j]
        if trail.min()<rv[0] or trail.max()>rv[-1]:
            raise ValueError('RV grid does not cover search trail')
        result += weight[j]*np.interp(trail,rv,ccf[j])
    return result


def template_vacuum(path):
    from astropy.io import fits
    from .wavelengths import vactoair
    with fits.open(path) as h:
        air = np.asarray(h[1].data,float).ravel()
        depth = np.asarray(h[2].data,float).ravel()
    if air.size<3 or depth.shape!=air.shape or not np.isfinite(depth).all() or not np.isfinite(air).all() or np.any(air<=0) or np.any(np.diff(air)<=0):
        raise ValueError(f'Invalid template: {path}')
    # Invert the exact relation used by spectrum_fits.py, not a different dispersion law.
    vac = air*1.00028
    for _ in range(6):
        vac *= air/vactoair(vac)
    return vac/1000, depth-np.median(depth)


def run_real(config, *, night, seed=42, sysrem=5, species=(), prepare_only=False, cc_only=False, overwrite=False, observation_root=None):
    from datetime import date
    from .config import Config
    from .workflow import _locations
    from .backend_paths import configure_backend_path, configure_poseidon_environment
    from .cc import expected_planet_kp
    from astropy.io import fits
    if date.fromisoformat(night).isoformat()!=night or sysrem<0 or (prepare_only and cc_only):
        raise ValueError('Invalid night or preparation settings')
    if not species or any(not x or x in ('.','..') or '/' in x or '\\' in x for x in species):
        raise ValueError('Invalid species')
    config, model, _ = _locations(config,seed)
    cfg = Config.from_file(config)
    configure_poseidon_environment(cfg)
    configure_backend_path(cfg,key='poseidon_path',package='POSEIDON',config_dir=config.parent)
    from POSEIDON.high_res import prepare_high_res_data, read_high_res_data, cross_correlate
    import inspect
    if not {'dp','V_bary'} <= (set(inspect.signature(cross_correlate).parameters)|set(inspect.signature(prepare_high_res_data).parameters)):
        raise RuntimeError('Expected the eccentric POSEIDON fork with V_bary preparation support')
    obs = (Path(observation_root) if observation_root is not None else config.parent/'observations')/night
    paths = sorted(obs.glob('poseidon_raw/order_*.h5'),key=lambda p:int(p.stem.split('_')[-1]))
    if not paths:
        raise FileNotFoundError(f'No POSEIDON raw orders in {obs}')
    names = [p.stem for p in paths]
    ref = load_order(paths[0])
    rows = [line.split() for line in (obs/'obs_times').read_text().splitlines() if line.strip() and not line.lstrip().startswith('#')]
    if len(rows)!=len(ref['bjd_tdb']) or any(len(row)<5 for row in rows):
        raise ValueError('obs_times does not match HDF5')
    duration = np.array([float(row[2]) for row in rows])
    if not np.isfinite(duration).all() or np.any(duration<=0):
        raise ValueError('Invalid exposure durations')
    if not np.allclose([float(row[0]) for row in rows],ref['mjd_utc'],rtol=0,atol=1e-8) or not np.allclose([float(row[4]) for row in rows],ref['V_bary'],rtol=0,atol=1e-6):
        raise ValueError('obs_times and HDF5 timing/BERV disagree')
    phi, light, weight, ecc, omega = orbit(cfg,ref['bjd_tdb'],duration)
    print(f'[CC] {len(paths)} orders, {len(phi)} exposures, {np.count_nonzero(weight)} in transit, {np.count_nonzero(weight==0)} out of transit')
    systemic = cfg.get_float('vsys')
    expected = expected_planet_kp(config)
    if not np.isfinite([systemic,expected]).all():
        raise ValueError('Nonfinite systemic velocity or expected Kp')
    out = obs/'cc'/f'sysrem_{sysrem}'
    prepared = out/'prepared'
    metadata = dict(schema=1,night=night,seed=seed,sysrem=sysrem,config_sha256=digest(config),obs_times_sha256=digest(obs/'obs_times'),orders={p.name:digest(p) for p in paths}, backend_sha256=digest(inspect.getfile(prepare_high_res_data)),phase_kind='true_anomaly_radians',time_scale='BJD_TDB',weight_kind='uniform_disk_exposure_averaged_overlap',wavelength_frame='vacuum_topocentric',uncertainties='measured diagonal sigma; divided by out-of-transit median; covariance not propagated')
    if not cc_only:
        if prepared.exists() and not overwrite:
            raise FileExistsError(f'{prepared} exists; use --cc-only or --overwrite')
        out.mkdir(parents=True,exist_ok=True)
        stage = Path(tempfile.mkdtemp(prefix='.prepare-',dir=out))
        try:
            for path,name in zip(paths,names):
                d=load_order(path)
                for key in ('mjd_utc','bjd_tdb','V_bary'):
                    if not np.array_equal(d[key],ref[key]):
                        raise ValueError(f'{path}: inconsistent {key}')
                (stage/name).mkdir()
                # Already masked by tellcorr; do not interpolate further or replace measured sigma.
                prepare_high_res_data(str(stage),name,'transmission','sysrem',d['flux'].copy(),d['wl_grid'],phi,d['sigma'].copy(),transit_weight=light,V_bary=ref['V_bary'],sysrem_niter=sysrem)
                check=read_high_res_data(str(stage),names=[name])[name]
                for key in ('residuals','uncertainties'):
                    if check[key].shape!=d['flux'].shape or not np.isfinite(check[key]).all():
                        raise ValueError(f'{name}: invalid prepared {key}')
                if np.any(check['uncertainties']<=0):
                    raise ValueError(f'{name}: nonpositive prepared sigma')
            shutil.copyfile(config,stage/'config')
            (stage/'preparation.json').write_text(json.dumps(metadata,indent=2))
            np.savetxt(stage/'orbit.csv',np.column_stack([ref['bjd_tdb'],phi,ref['V_bary'],light,weight,-expected*(np.cos(phi+omega)+ecc*np.cos(omega))+systemic-ref['V_bary']]),delimiter=',',header='bjd_tdb,true_anomaly_rad,berv_kms,transit_flux,signal_weight,expected_topocentric_rv_kms',comments='')
            if prepared.exists():
                old=Path(tempfile.mkdtemp(prefix='.old-',dir=out)); old.rmdir(); prepared.rename(old)
                try: stage.rename(prepared)
                except Exception: old.rename(prepared); raise
                shutil.rmtree(old)
            else: stage.rename(prepared)
        finally:
            if stage.exists(): shutil.rmtree(stage)
    if json.loads((prepared/'preparation.json').read_text())!=metadata:
        raise ValueError('Prepared data provenance differs; rerun preparation with --overwrite')
    if prepare_only: return prepared
    kp=np.arange(-300.,301.,1.); offsets=np.arange(-200.,201.,1.)
    limit=int(np.ceil(max(abs(kp))*(1+ecc)+abs(systemic)+max(abs(offsets))+max(abs(ref['V_bary']))))+2
    rv=np.arange(-limit,limit+1.,1.)
    from .cc_plots import plot_phase_rv,plot_kp_vsys
    for molecule in species:
        target=out/molecule
        if target.exists() and not overwrite: raise FileExistsError(f'{target} exists')
        template=model/'templates'/f'{molecule}.fits'
        if digest(model/'config')!=digest(config):
            raise ValueError('Template config differs from planet config; regenerate templates with current config')
        wave,depth=template_vacuum(template)
        total=np.zeros((len(phi),len(rv))); used=[]
        for name,path in zip(names,paths):
            d=read_high_res_data(str(prepared),names=[name])[name]
            lo,hi=d['wl_grid'].min(),d['wl_grid'].max()
            if lo/(1+rv[-1]/299792.458)<wave[0] or hi/(1+rv[0]/299792.458)>wave[-1]:
                print(f'[CC] Skipping {name}: template does not cover full Doppler grid'); continue
            # Empty Kp axis requests only the existing POSEIDON phase-RV CCF.
            _, ccf=cross_correlate(str(prepared),np.array([]),offsets,rv,wave,depth,d)
            if ccf.shape!=total.shape or not np.isfinite(ccf).all(): raise ValueError(f'Invalid CCF: {name}')
            total+=ccf; used.append(name)
        if not used: raise ValueError(f'No orders covered by template {molecule}')
        kpmap=stack_ccf(total,rv,kp,offsets,phi,ref['V_bary'],weight,ecc,omega,systemic)
        target.mkdir(parents=True,exist_ok=True)
        for filename,array in [('phase_rv',total),('kp_vsys',kpmap),('rv_axis',rv),('kp_axis',kp),('vsys_axis',offsets)]:
            fits.writeto(target/(filename+'.fits'),array,overwrite=overwrite)
        plot_phase_rv(phi,rv,total,target/'phase_rv.png')
        plot_kp_vsys(kp,offsets,kpmap,target/'kp_vsys.png',molecule=molecule,kp_expected=expected)
        (target/'cc.json').write_text(json.dumps(dict(metadata,template_sha256=digest(template),used_orders=used,vsys_axis='offset from configured vsys',systemic_kms=systemic,kp_expected_kms=expected,stack='transit-depth-weighted sum; unfiltered template; exploratory'),indent=2))
    return out
