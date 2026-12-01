"""Offline transition inventory from RADIS local HITRAN HDF5 caches.

Sticks are reference-temperature line strengths, not fitted line depths.
Pressure-shift estimates and Voigt rankings are diagnostic approximations.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.special import voigt_profile

C=299792.458
FIELDS=('wav','int','iso','El','airbrd','selbrd','Tdpair','Pshft')

def local_paths(molecule,config):
    d=json.loads(Path(config).read_text())
    registry=d.get('database',d)
    entry=registry.get('HITRAN-'+molecule)
    if entry is None:
        raise ValueError(f'HITRAN-{molecule} not registered in {config}; available entries: {sorted(registry)}; supply --database explicitly')
    paths=entry['path']
    return [Path(p).expanduser() for p in ([paths] if isinstance(paths,str) else paths)]

def read_lines(paths,lo,hi):
    import pandas as pd
    import h5py
    frames=[]
    for path in paths:
        if not path.is_file():
            raise FileNotFoundError(path)
        # RADIS may use columnar HDF5 or pandas/PyTables storage.
        with h5py.File(path,'r') as h:
            groups=[]
            def visit(name,obj):
                if isinstance(obj,h5py.Group) and all(k in obj and isinstance(obj[k],h5py.Dataset) for k in FIELDS):
                    groups.append(name)
            visit('',h)
            h.visititems(visit)
            for name in groups:
                g=h[name] if name else h
                w=g['wav'][:]
                select=np.flatnonzero((w>=lo)&(w<=hi))
                columns=list(FIELDS)+[k for k in ('ierr','iref','id') if k in g]
                frames.append(pd.DataFrame({k:g[k][select] for k in columns}))
        if groups:
            continue
        with pd.HDFStore(path,mode='r') as store:
            keys=store.keys()
            found=False
            for key in keys:
                try:
                    df=store.select(key,where=[f'wav >= {lo}',f'wav <= {hi}'])
                except (ValueError,TypeError,KeyError):
                    df=store.get(key)
                if not set(FIELDS).issubset(df.columns):
                    continue
                found=True
                frames.append(df.loc[df.wav.between(lo,hi)].copy())
            if not found:
                raise ValueError(f'Unsupported local HITRAN layout: {path}; HDF keys={keys}')
    if not frames:
        raise ValueError('No readable line tables')
    df=pd.concat(frames,ignore_index=True)
    for k in FIELDS:
        df[k]=pd.to_numeric(df[k],errors='raise')
    if not np.all(np.isfinite(df[list(FIELDS)].to_numpy())):
        raise ValueError('Nonfinite HITRAN parameters')
    if (df['int']<0).any() or (df.airbrd<0).any():
        raise ValueError('Invalid HITRAN parameters')
    return df.sort_values('wav').reset_index(drop=True)

def rank_lines(df,center,pressure_atm=.735,temperature_K=270.,resolution=114000.):
    """Approximate relative contributions at a reference atmosphere.

    Uses S296, not temperature-rescaled strengths or vertical columns.
    Gaussian width includes instrumental and approximate CH4 thermal width.
    """
    df=df.copy()
    wn=1e7/center
    shifted=df.wav+df.Pshft*pressure_atm
    gamma=pressure_atm*df.airbrd*(296./temperature_K)**df.Tdpair
    thermal=np.sqrt(1.380649e-23*temperature_K/(16.04*1.66053906660e-27))/1000
    sigma=df.wav*np.hypot(C/(2.35482*resolution),thermal)/C
    df['vacuum_nm']=1e7/df.wav
    df['shifted_nm_reference']=1e7/shifted
    df['velocity_kms']=C*np.log(df.shifted_nm_reference/center)
    df['gamma_reference_cm1']=gamma
    df['proxy_at_center']=df['int']*voigt_profile(wn-shifted,sigma,gamma)
    total=df.proxy_at_center.sum()
    df['proxy_fraction']=df.proxy_at_center/total if total>0 else 0.
    return df.sort_values('proxy_at_center',ascending=False)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--benchmark',type=Path,required=True,help='M2.npz from A1 or A3b')
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--database',type=Path,nargs='+',help='Explicit local HITRAN HDF5 files')
    p.add_argument('--config',type=Path,default=Path.home()/'radis.json')
    p.add_argument('--center',type=float,nargs='+',default=[2160.931,2172.564,2172.861])
    p.add_argument('--window-nm',type=float,default=.1)
    p.add_argument('--margin-cm1',type=float,default=25.)
    p.add_argument('--top',type=int,default=15)
    a=p.parse_args()
    if min(a.center)<=a.window_nm or min(a.window_nm,a.margin_cm1,a.top)<=0:
        p.error('Invalid diagnostic settings')
    paths=a.database or local_paths('CH4',a.config)
    lo=1e7/(max(a.center)+a.window_nm)-a.margin_cm1
    hi=1e7/(min(a.center)-a.window_nm)+a.margin_cm1
    df=read_lines(paths,lo,hi)
    if 'id' in df and not (df.id==6).all():
        raise ValueError('Expected methane HITRAN molecule ID 6')
    if df.empty:
        raise ValueError('No methane transitions in selected range')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    a.output.mkdir(parents=True,exist_ok=True)
    summaries=[]
    with np.load(a.benchmark,allow_pickle=False) as d:
        w=d['wavelength_nm']
        flux=d['flux']; continuum=d['continuum']; residual=d['standardized_residual']
        tr=d['transmission']
        names=d['species'].tolist()
        methane=d['species_transmission'][names.index('CH4')]
        mask_valid=np.isfinite(residual)&np.isfinite(continuum)&(continuum>0)
        for center in a.center:
            lines=rank_lines(df,center)
            # Retain all candidate transitions, including remote wings.
            lines.to_csv(a.output/f'CH4_{center:.3f}_all.csv',index=False)
            top=lines.head(a.top)
            top.to_csv(a.output/f'CH4_{center:.3f}_ranked.csv',index=False)
            m=mask_valid&(np.abs(w-center)<=a.window_nm)
            v=C*np.log(w[m]/center)
            fig,ax=plt.subplots(3,1,figsize=(10,8),sharex=True)
            ax[0].plot(v,flux[m]/continuum[m],'.-',label='Observation')
            ax[0].plot(v,tr[m],label='Full atmosphere')
            ax[0].plot(v,methane[m],'--',label='CH4 only')
            ax[0].legend()
            ax[0].set_ylabel('Relative flux')
            ax[1].plot(v,residual[m],'.-')
            ax[1].axhspan(-1,1,color='gray',alpha=.2)
            ax[1].set_ylabel('Residual / sigma')
            near=lines.loc[np.abs(lines.shifted_nm_reference-center)<=a.window_nm]
            ax[2].vlines(near.velocity_kms,0,near['int'],alpha=.7)
            ax[2].set_ylabel('S296 [cm/molecule]')
            ax[2].set_xlabel('Relative velocity [km/s]')
            ax[2].set_xlim(C*np.log((center-a.window_nm)/center),C*np.log((center+a.window_nm)/center))
            fig.suptitle(f'CH4 {center:.3f} nm; sticks use reference pressure shifts')
            fig.tight_layout()
            fig.savefig(a.output/f'CH4_{center:.3f}.png',dpi=180)
            plt.close(fig)
            summaries.append(dict(center_nm=center,n_pixels=int(m.sum()),
                 rms=float(np.sqrt(np.mean(residual[m]**2))) if m.any() else None,
                 n_candidates=len(lines),n_local=len(near),
                 top_proxy_fraction=float(top.proxy_fraction.sum()),
                 strongest=top[list(FIELDS)+['vacuum_nm','shifted_nm_reference','proxy_fraction']].to_dict('records')))
    (a.output/'summary.json').write_text(json.dumps(dict(database=[str(x) for x in paths],
        benchmark=str(a.benchmark),reference_pressure_atm=.735,reference_temperature_K=270.,
        reference_resolution=114000,ranking='S296 times approximate Voigt at window center',
        uncertainty_fields_available=[k for k in ('ierr','iref') if k in df],windows=summaries),indent=2))
    print(f'Saved CH4 diagnostics to {a.output}; no downloads or RADIS calculations')

if __name__=='__main__':
    main()
