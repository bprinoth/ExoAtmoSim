"""Deliberately strong spectral injection for velocity and recovery tests."""
import argparse
import json
import re
import shutil
import tempfile
from pathlib import Path
import numpy as np

C = 299792.458

def cartesian_rv(times, tc, period, e, omega, kp):
    """Positive recession, planetary omega, edge-on conjunction epoch.

    Independent eccentric-anomaly bisection and numerical derivative of
    Cartesian z (positive toward observer). Kp includes inclination.
    """
    from scipy.optimize import brentq
    if not np.isfinite([tc,period,e,omega,kp]).all() or period<=0 or not 0<=e<1 or kp<=0:
        raise ValueError("Invalid injection orbit")
    f0=np.pi/2-omega
    E0=np.arctan2(np.sqrt(1-e*e)*np.sin(f0),e+np.cos(f0))
    M0=E0-e*np.sin(E0)
    n=2*np.pi/(period*86400)
    # a_p sin(i) in km, not the relative star-planet semimajor axis.
    a=kp*np.sqrt(1-e*e)/n
    seconds=(np.asarray(times,float)-tc)*86400
    def z(t):
        M=(M0+n*t+np.pi)%(2*np.pi)-np.pi
        E=np.array([brentq(lambda x:x-e*np.sin(x)-m,-np.pi,np.pi,xtol=1e-14) for m in M])
        return a*((np.cos(E)-e)*np.sin(omega)+np.sqrt(1-e*e)*np.sin(E)*np.cos(omega))
    dt=1.
    return -(z(seconds+dt)-z(seconds-dt))/(2*dt)

def fractional_signal(wave,depth,wl,rv,weight):
    """Forward-shift wavelength axis, independently of recovery interpolation."""
    continuum=np.median(np.interp(wl,wave,depth))
    out=np.zeros((len(rv),len(wl)))
    for t in np.flatnonzero(weight>0):
        shifted=wave*(1+rv[t]/C)
        if wl.min()<shifted[0] or wl.max()>shifted[-1]:
            raise ValueError("Template does not cover injected wavelengths")
        out[t]=weight[t]*(np.interp(wl,shifted,depth)-continuum)
    return out

def inject(config, nights, seed, species, vsys, amplitude, label):
    import h5py
    from .workflow import _locations
    from .config import Config
    from .cc import expected_planet_kp
    from .cc_real import load_order, orbit, template_vacuum, digest
    from datetime import date
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*",label) or not re.fullmatch(r"[A-Za-z0-9_+-]+",species):
        raise ValueError("Invalid injection label or species")
    if len(set(nights))!=len(nights) or len(nights)<2 or any(date.fromisoformat(n).isoformat()!=n for n in nights):
        raise ValueError("Need distinct observing nights")
    if not np.isfinite([vsys,amplitude]).all() or amplitude<=0:
        raise ValueError("Invalid injection parameters")
    config,model,_=_locations(config,seed)
    cfg=Config.from_file(config)
    template=model/'templates'/f'{species}.fits'
    if digest(model/'config')!=digest(config):
        raise ValueError("Template configuration differs")
    wave,depth=template_vacuum(template)
    kp=expected_planet_kp(config)
    root=config.parent/'injections'/label
    if root.exists():
        raise FileExistsError(root)
    root.parent.mkdir(parents=True,exist_ok=True)
    stage=Path(tempfile.mkdtemp(prefix='.inject-',dir=root.parent))
    meta=dict(nights=sorted(nights),seed=seed,species=species,absolute_vsys=vsys,
              residual_vsys=vsys-cfg.get_float('vsys'),kp=kp,requested_amplitude=amplitude,
              config_sha256=digest(config),template_sha256=digest(template),orders={},
              velocity_method='Cartesian z derivative, planetary omega, edge-on Tc; subtract exported Astropy BERV',
              geometry_method='shared exposure-averaged geometric transit weights; not independently validated',
              injection_method='multiply flux and sigma by identical factor; differential template relative to order median')
    try:
        # First pass determines a single safe amplitude across all nights/orders.
        jobs=[]; maximum=0.
        for night in sorted(nights):
            source=config.parent/'observations'/night
            dest=stage/'observations'/night
            (dest/'poseidon_raw').mkdir(parents=True)
            shutil.copyfile(source/'obs_times',dest/'obs_times')
            paths=sorted((source/'poseidon_raw').glob('order_*.h5'))
            if not paths: raise FileNotFoundError(source/'poseidon_raw')
            ref=load_order(paths[0])
            rows=[r.split() for r in (source/'obs_times').read_text().splitlines() if r.strip() and not r.lstrip().startswith('#')]
            duration=np.array([float(r[2]) for r in rows])
            if len(duration)!=len(ref['bjd_tdb']): raise ValueError("Exposure metadata mismatch")
            _,light,_,e,w=orbit(cfg,ref['bjd_tdb'],duration)
            weight=(1-light)/cfg.get_float('RpRstar')**2
            rv=cartesian_rv(ref['bjd_tdb'],cfg.get_float('Tc'),cfg.get_float('P'),e,w,kp)+vsys-ref['V_bary']
            np.savetxt(dest/'injection_rv.csv',np.column_stack([ref['bjd_tdb'],ref['V_bary'],rv,weight]),delimiter=',',header='bjd_tdb,berv_kms,injected_topocentric_rv_kms,weight',comments='')
            for p in paths:
                d=load_order(p)
                for key in ('mjd_utc','bjd_tdb','V_bary'):
                    if not np.array_equal(d[key],ref[key]): raise ValueError("Inconsistent exposure metadata")
                signal=fractional_signal(wave,depth,d['wl_grid'][0],rv,weight)
                maximum=max(maximum,float(np.max(np.abs(signal))))
                jobs.append((night,p,dest,rv,weight))
        if maximum<=0: raise ValueError("No differential signal")
        # No clipping or per-order scaling: limit maximum fractional perturbation to 30%.
        actual=min(amplitude,.30/maximum)
        meta.update(actual_amplitude=actual,max_fractional_perturbation=actual*maximum)
        print(f'[inject] requested {amplitude:g}x; actual {actual:g}x; max perturbation {actual*maximum:.3f}',flush=True)
        for night,p,dest,rv,weight in jobs:
            d=load_order(p)
            signal=fractional_signal(wave,depth,d['wl_grid'][0],rv,weight)
            factor=1-actual*signal
            target=dest/'poseidon_raw'/p.name
            shutil.copyfile(p,target)
            with h5py.File(target,'r+') as h:
                h['flux'][...]=d['flux']*factor[None,:,:]
                h['sigma'][...]=d['sigma']*factor[None,:,:]
                h.attrs['injection_label']=label
                h.attrs['injection_amplitude']=actual
            meta['orders'][night+'/'+p.name]=dict(original_sha256=digest(p),injected_sha256=digest(target),maximum_fractional_perturbation=float(np.max(np.abs(1-factor))))
            if p==next(x[1] for x in jobs if x[0]==night):
                import matplotlib
                matplotlib.use('Agg')
                import matplotlib.pyplot as plt
                fig,ax=plt.subplots(figsize=(11,4))
                im=ax.pcolormesh(d['wl_grid'][0],np.arange(len(rv)),factor-1,shading='auto',cmap='RdBu_r')
                ax.set(xlabel='Vacuum topocentric wavelength (um)',ylabel='Exposure',title=f'{night} {p.stem}: injected / original - 1')
                fig.colorbar(im,ax=ax,label='Fractional perturbation')
                fig.savefig(dest/'injection_preview.png',dpi=150)
                plt.close(fig)
        (stage/'injection.json').write_text(json.dumps(meta,indent=2))
        stage.rename(root)
    finally:
        if stage.exists(): shutil.rmtree(stage)
    return root

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('config',type=Path)
    p.add_argument('--night',nargs='+',required=True)
    p.add_argument('--seed',type=int,default=0)
    p.add_argument('--species',default='H2O')
    p.add_argument('--vsys',type=float,help='Absolute barycentric systemic RV in km/s')
    p.add_argument('--amplitude',type=float,default=100.)
    p.add_argument('--label',required=True)
    p.add_argument('--recover',action='store_true',help='Recover an existing isolated injection')
    p.add_argument('--sysrem',nargs='+',type=int,default=[0,1,2,3])
    p.add_argument('--step',type=float,default=.5)
    p.add_argument('--order-mask',type=Path)
    p.add_argument('--threads',type=int,default=4)
    a=p.parse_args(argv)
    if not a.recover:
        if a.vsys is None: p.error('--vsys is required to inject')
        print(inject(a.config,a.night,a.seed,a.species,a.vsys,a.amplitude,a.label))
    else:
        from .cc_joint import run_joint
        from .cc_real import digest
        from .workflow import _locations
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*",a.label): p.error('Invalid label')
        config,model,_=_locations(a.config,a.seed)
        root=config.parent/'injections'/a.label
        meta=json.loads((root/'injection.json').read_text())
        if (meta['nights']!=sorted(a.night) or meta['seed']!=a.seed or meta['species']!=a.species
            or meta['config_sha256']!=digest(config)
            or meta['template_sha256']!=digest(model/'templates'/f'{a.species}.fits')):
            raise ValueError('Injection provenance mismatch')
        for key,entry in meta['orders'].items():
            night,name=key.split('/')
            if digest(root/'observations'/night/'poseidon_raw'/name)!=entry['injected_sha256']:
                raise ValueError('Injected data changed: '+key)
        for n in a.sysrem:
            if n<0: p.error('SYSREM must be nonnegative')
            result=run_joint(config,nights=a.night,seed=a.seed,sysrem=n,species=[a.species],
                grid='fine',kp_halfwidth=30.,offset_halfwidth=20.,step=a.step,
                offset_center=meta['residual_vsys'],order_mask=a.order_mask,
                engine='numba',threads=a.threads,observation_root=root/'observations')
            print(f'[recovery] SYSREM {n}: {result}',flush=True)
    return 0

if __name__=='__main__':
    main()
