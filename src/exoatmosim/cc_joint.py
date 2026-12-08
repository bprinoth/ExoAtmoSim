"""Joint real-night matched filter, conditional on the fitted SYSREM basis.

Method credit: SYSREM (Tamuz et al. 2005) and model filtering in Gibson
et al. (2022). The projection is supplied by the POSEIDON high-resolution
API (https://github.com/MartianColonist/POSEIDON); this module constructs
the local weighted matched filter conditional on that projection.
"""
from pathlib import Path
import json
import numpy as np
from .cc_real import run_real, digest, template_vacuum

C = 299792.458


def project_setup(sigma, B):
    """Recover temporal basis from POSEIDON's projection; whiten per pixel."""
    u, s, _ = np.linalg.svd(B, full_matrices=False)
    U = u[:, s > max(s[0]*1e-10, 1e-12)]
    if U.shape[1] >= len(s):
        raise ValueError('SYSREM basis exhausts temporal degrees of freedom')
    # (pixel, exposure, basis); QR on each pixel's whitened design matrix.
    Q, _ = np.linalg.qr(U[None,:,:] / sigma.T[:,:,None], mode='reduced')
    return Q


def remove_basis(x, Q):
    # x: (..., pixel, exposure), Q: (pixel, exposure, basis)
    return x - np.einsum('ptr,...pr->...pt', Q, np.einsum('ptr,...pt->...pr', Q,x))


def order_ab(wave, depth, wl, residual, sigma, B, phi, berv, weight, ecc, omega, systemic, kp, offsets, chunk=8):
    """Evaluate exact Doppler trail per grid point, conditional linear filtering."""
    Q = project_setup(sigma,B)
    data = remove_basis((residual/sigma).T,Q)
    shape = (len(kp),len(offsets))
    A = np.zeros(np.prod(shape)); I = A.copy()
    k,v = np.meshgrid(kp,offsets,indexing='ij')
    k,v = k.ravel(),v.ravel()
    g = np.cos(phi+omega)+ecc*np.cos(omega)
    # Subtract a fixed per-order continuum before applying transit weights.
    baseline = np.median(np.interp(wl,wave,depth))
    for start in range(0,len(k),chunk):
        sl = slice(start,start+chunk)
        rv = -k[sl,None]*g[None,:]+systemic+v[sl,None]-berv[None,:]
        rest = wl[None,None,:]/(1+rv[:,:,None]/C)
        if rest.min()<wave[0] or rest.max()>wave[-1]:
            raise ValueError('Template does not cover trial Doppler wavelengths')
        model = -(np.interp(rest,wave,depth)-baseline)*weight[None,:,None]
        model = remove_basis((model/sigma[None,:,:]).transpose(0,2,1),Q)
        A[sl] = np.einsum('bpt,pt->b',model,data)
        I[sl] = np.einsum('bpt,bpt->b',model,model)
    return A.reshape(shape),I.reshape(shape)


def statistic(A,B):
    return np.divide(A,np.sqrt(B),out=np.full_like(A,np.nan),where=B>0)


def run_joint(config, *, nights, seed, sysrem, species, prepare_only=False, cc_only=False, overwrite=False,
              kp_halfwidth=None, offset_halfwidth=None, step=None, grid='survey',
              kp_center=None, offset_center=0., order_mask=None, refresh_prepared=False,
              engine='reference', threads=None, observation_root=None):
    from .workflow import _locations
    from .config import Config
    from .cc import expected_planet_kp
    from astropy.io import fits
    import h5py
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    if prepare_only and cc_only: raise ValueError('Mutually exclusive preparation options')
    if not species: raise ValueError('Specify at least one species')
    if len(set(nights))!=len(nights) or len(nights)<2:
        raise ValueError('Specify at least two distinct nights')
    config, model, _ = _locations(config,seed)
    cfg = Config.from_file(config)
    expected = expected_planet_kp(config)
    systemic = cfg.get_float('vsys'); ecc=cfg.get_float('ecc'); omega=np.deg2rad(cfg.get_float('omega'))
    if engine not in ('reference','numba'): raise ValueError('Unknown CC engine')
    if engine == 'numba':
        from .cc_fast import order_ab_fast
        from numba import set_num_threads, get_num_threads
        if threads is not None: set_num_threads(threads)
        calculate = order_ab_fast
        print(f'[joint] Numba threads: {get_num_threads()}', flush=True)
    else:
        if threads is not None: raise ValueError('threads requires numba engine')
        calculate = order_ab
    from .cc_grid import make_grid, load_mask
    kp, offsets, grid_id, grid_spec = make_grid(expected, grid, kp_halfwidth,
                                               offset_halfwidth, step, kp_center, offset_center)
    nights = sorted(nights)
    print(f'[joint] {grid_id}: {len(kp)} x {len(offsets)} trials', flush=True)
    observation_root = Path(observation_root) if observation_root is not None else config.parent/'observations'
    roots=[]
    # Reuse the single-night preparation and its provenance validation. In cc-only mode
    # verify inputs directly below rather than invoking the old unfiltered CC.
    for night in nights:
        from datetime import date
        if date.fromisoformat(night).isoformat()!=night: raise ValueError('Invalid night')
        prep=observation_root/night/'cc'/f'sysrem_{sysrem}'/'prepared'
        if not cc_only:
            if not prep.exists() or refresh_prepared:
                run_real(config,night=night,seed=seed,sysrem=sysrem,species=species,prepare_only=True,overwrite=refresh_prepared,observation_root=observation_root)
        meta=json.loads((prep/'preparation.json').read_text())
        obs=observation_root/night
        if any(meta.get(k)!=v for k,v in dict(night=night,seed=seed,sysrem=sysrem,config_sha256=digest(config),obs_times_sha256=digest(obs/'obs_times')).items()):
            raise ValueError(f'Stale preparation: {prep}; prepare again with --overwrite')
        raw={p.name:digest(p) for p in (obs/'poseidon_raw').glob('order_*.h5')}
        if raw!=meta['orders']: raise ValueError(f'Raw data changed: {night}')
        roots.append((night,prep,meta))
    available = [f'{night}/{Path(filename).stem}' for night, prep, meta in roots for filename in meta['orders']]
    excluded, mask_id, mask_spec = load_mask(order_mask, available)
    if prepare_only: return observation_root
    if digest(model/'config')!=digest(config): raise ValueError('Template configuration differs; regenerate templates')
    out=observation_root/'cc_joint'/('_'.join(nights))/f'sysrem_{sysrem}'/f'seed_{seed:04d}'
    out = out / grid_id / mask_id
    for molecule in species:
        if not molecule or molecule in ('.','..') or '/' in molecule or '\\' in molecule: raise ValueError('Invalid molecule')
        template=model/'templates'/f'{molecule}.fits'
        wave,depth=template_vacuum(template)
        target=out/molecule
        if target.exists() and not overwrite: raise FileExistsError(target)
        # Stage a complete result so reruns cannot leave stale order contributions.
        import tempfile
        import shutil
        out.mkdir(parents=True, exist_ok=True)
        final_target = target
        target = Path(tempfile.mkdtemp(prefix=f'.{molecule}-', dir=out))
        results=[]; used={}
        for night,prep,meta in roots:
            orbit=np.atleast_1d(np.genfromtxt(prep/'orbit.csv',delimiter=',',names=True))
            phi=orbit['true_anomaly_rad']; berv=orbit['berv_kms']
            # Absolute geometric depth relative to a full transit, common scale across nights.
            weight=(1-orbit['transit_flux'])/cfg.get_float('RpRstar')**2
            A=np.zeros((len(kp),len(offsets))); B=A.copy(); used[night]=[]
            for filename in sorted(meta['orders']):
                name=Path(filename).stem
                if f'{night}/{name}' in excluded:
                    continue
                with h5py.File(prep/name/'data_processed.hdf5','r') as h:
                    wl=h['wl_grid'][0]; residual=h['residuals'][0]; sigma=h['uncertainties'][0]; basis=h['Bs'][0]
                    if not np.allclose(h['phi'][:],phi,rtol=0,atol=1e-10): raise ValueError('Prepared phase mismatch')
                    if not np.allclose(h['V_bary'][:],berv,rtol=0,atol=1e-9) or not np.allclose(h['transit_weight'][:],orbit['transit_flux'],rtol=0,atol=1e-12): raise ValueError('Prepared BERV or transit curve mismatch')
                if residual.shape!=sigma.shape or residual.shape!=(len(phi),len(wl)) or basis.shape!=(len(phi),len(phi)) or not all(np.isfinite(x).all() for x in (wl,residual,sigma,basis)) or np.any(sigma<=0): raise ValueError(f'Invalid prepared arrays {night}/{name}')
                g=np.cos(phi+omega)+ecc*np.cos(omega)
                corners=np.array([-k*g+systemic+v-berv for k in (kp[0],kp[-1]) for v in (offsets[0],offsets[-1])])
                if wl.min()/(1+corners.max()/C)<wave[0] or wl.max()/(1+corners.min()/C)>wave[-1]:
                    print(f'[joint] skipping {night}/{name}: insufficient template coverage'); continue
                print(f'[joint] {molecule} {night} {name}',flush=True)
                a,b=calculate(wave,depth,wl,residual,sigma,basis,phi,berv,weight,ecc,omega,systemic,kp,offsets)
                A+=a; B+=b; used[night].append(name)
                order_out=target/'orders'/night
                order_out.mkdir(parents=True,exist_ok=True)
                fits.writeto(order_out/f'{name}_A.fits',a,overwrite=overwrite)
                fits.writeto(order_out/f'{name}_B.fits',b,overwrite=overwrite)
            if not used[night] or not np.any(B>0): raise ValueError(f'No informative orders for {night}')
            results.append((night,A,B))
        def save(label,A,B):
            z=statistic(A,B)
            for name,array in [('A',A),('B',B),('matched_z',z),('amplitude',np.divide(A,B,out=np.full_like(A,np.nan),where=B>0))]:
                fits.writeto(target/f'{label}_{name}.fits',array,overwrite=overwrite)
            return z
        totalA=sum(x[1] for x in results); totalB=sum(x[2] for x in results)
        maps=[(n,save(n,a,b)) for n,a,b in results]
        maps.append(('Combined',save('joint',totalA,totalB)))
        for n,a,b in results: save('without_'+n,totalA-a,np.maximum(totalB-b,0))
        for name,array in [('kp_axis',kp),('vsys_axis',offsets)]: fits.writeto(target/f'{name}.fits',array,overwrite=overwrite)
        fig,axes=plt.subplots(1,len(maps),figsize=(4*len(maps),4),squeeze=False,layout='constrained')
        bound=max(np.nanmax(np.abs(z)) for _,z in maps) or 1
        for ax,(n,z) in zip(axes[0],maps):
            im=ax.pcolormesh(offsets,kp,z,shading='auto',cmap='RdBu_r',vmin=-bound,vmax=bound)
            ax.axvline(0,color='k',ls=':'); ax.axhline(expected,color='k',ls=':'); ax.set(title=n,xlabel='Residual Vsys (km/s)',ylabel='Kp (km/s)')
        fig.colorbar(im,ax=axes.ravel().tolist(),label='Nominal matched-filter Z (not calibrated significance)')
        fig.savefig(target/'joint.png',dpi=180); plt.close(fig)
        (target/'joint.json').write_text(json.dumps(dict(nights=nights,seed=seed,sysrem=sysrem,template_sha256=digest(template),config_sha256=digest(config),used_orders=used,method='fixed SYSREM temporal basis, per-pixel whitened projection of data and model; geometric absolute transit weights; common amplitude',limitations='diagonal noise, fitted basis treated as fixed, midpoint RV, no instrumental convolution added here; injection calibration required',kp_expected=expected,systemic_kms=systemic,engine=engine,threads=threads,grid_id=grid_id,grid=grid_spec,mask_id=mask_id,order_mask=mask_spec,excluded_orders=sorted(excluded),preparation_sha256={n:digest(p/'preparation.json') for n,p,_ in roots}),indent=2))
        if final_target.exists():
            if not overwrite: raise FileExistsError(final_target)
            # Keep the prior complete run rather than deleting it.
            from uuid import uuid4
            final_target.rename(out / ('.backup-'+molecule+'-'+uuid4().hex))
        target.rename(final_target)
    return out
