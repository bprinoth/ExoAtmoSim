"""Controlled CH4 spectroscopy sensitivity, without changing source libraries.

Recompute CH4 only, with identical RADIS settings; cache each layer/variant.
Check the full unmodified methane spectrum and saved M2 model before scanning.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import h5py
from scipy.ndimage import gaussian_filter1d
from scipy.interpolate import BSpline
from .precompute import digest, atomic_save
from .optical_depth import read_library
from .transitions import local_paths

C=299792.458
GRID={'int':[.9,.95,1.05,1.1],
      'airbrd':[.8,.9,1.1,1.2],
      'Pshft':[0.,.5,1.5,2.],
      'Tdpair':[-.2,-.1,.1,.2]}

def forward(wave,tau,columns,w,valid,scale,coeff,spacing,airmass,shift,resolution):
    x=np.log(wave)
    lo,hi=np.exp(x[[0,-1]])
    knots=np.r_[np.repeat(lo,4),np.arange(lo+spacing,hi,spacing),np.repeat(hi,4)]
    cont=BSpline(knots,coeff,3)(np.clip(wave,lo,hi))
    high=cont*np.exp(-airmass*np.sum(columns[:,None]*tau,axis=0))
    dx=np.diff(x)
    blur=gaussian_filter1d(high,1/(2.35482*resolution*dx.mean()),mode='nearest',truncate=5.)
    integral=np.r_[0.,np.cumsum((blur[1:]+blur[:-1])*dx/2)]
    positive=np.isfinite(w)&(w>0)
    z=np.log(w[positive])
    edges=np.r_[z[0]-(z[1]-z[0])/2,(z[:-1]+z[1:])/2,z[-1]+(z[-1]-z[-2])/2]
    mapped=edges-shift/C
    if mapped.min()<x[0] or mapped.max()>x[-1]:
        raise ValueError('Insufficient padding')
    out=np.full(w.shape,np.nan)
    out[valid]=(np.diff(np.interp(mapped,x,integral))/np.diff(mapped))[valid[positive]]*scale
    return out

def methane_spectrum(factory, layers, wave, settings, cache, key_extra):
    total=np.zeros(len(wave))
    for i,layer in enumerate(layers):
        p,t,l=(float(layer[k]) for k in ('pressure_bar','temperature_K','thickness_m'))
        q=float(layer['vmr']['CH4'])
        if q==0:
            continue
        key=cache/(digest(dict(schema=1,settings=settings,layer=[p,t,l,q],variant=key_extra))+'.npy')
        if key.exists():
            a=np.load(key,allow_pickle=False)
        else:
            print(f'{key_extra}: layer {i+1}/{len(layers)}',flush=True)
            spec=factory.eq_spectrum(Tgas=t,pressure=p,mole_fraction=q,path_length=l*100)
            wn,k=spec.get('abscoeff',wunit='cm-1',Iunit='cm-1')
            idx=np.argsort(wn)
            target=1e7/wave
            if target.min()<wn.min() or target.max()>wn.max():
                raise ValueError('Incomplete RADIS coverage')
            a=np.interp(target,wn[idx],k[idx])*l*100
            if not np.all(np.isfinite(a)) or np.any(a< -1e-10):
                raise ValueError('Invalid methane optical depth')
            a=np.maximum(a,0)
            atomic_save(key,a)
        if a.shape!=wave.shape or not np.all(np.isfinite(a)) or np.any(a<0):
            raise ValueError(f'Invalid cache {key}')
        total+=a
    return total

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--library',type=Path,required=True)
    p.add_argument('--benchmark',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--airmass',type=float,required=True)
    p.add_argument('--spacing',type=float,default=1.)
    p.add_argument('--center',type=float,default=2172.564)
    p.add_argument('--wavenumber',type=float,default=4602.8554)
    p.add_argument('--isotope',type=int,default=1)
    p.add_argument('--parameters',nargs='+',choices=list(GRID),default=list(GRID))
    p.add_argument('--window-nm',type=float,default=.1)
    p.add_argument('--baseline-only',action='store_true')
    a=p.parse_args()
    import radis
    from radis import SpectrumFactory
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    with h5py.File(a.library,'r') as h:
        meta=json.loads(h.attrs['metadata'])
        fullwave=h['wavelength_nm'][:]
        fullnames=json.loads(h.attrs['species'])
        original=h['tau'][fullnames.index('CH4')]
    settings=meta['settings']
    if radis.__version__!=settings['radis_version']:
        raise ValueError('RADIS version differs from original library')
    paths=local_paths('CH4',Path.home()/'radis.json')
    # Cache identity includes local database file identities, not just its name.
    identity=[dict(path=str(x.resolve()),size=x.stat().st_size,mtime_ns=x.stat().st_mtime_ns) for x in paths]
    a.output.mkdir(parents=True,exist_ok=True)
    cache=a.library.parent/'.ch4_sensitivity_cache'
    cache.mkdir(exist_ok=True)
    cache_settings=dict(settings=settings,database=identity)
    layers=meta['profile']['layers']
    with np.load(a.benchmark,allow_pickle=False) as d:
        w=d['wavelength_nm']; flux=d['flux']; sigma=d['sigma']
        valid=np.isfinite(d['model'])
        train=d['train_mask']; hold=d['validation_mask']
        names=d['species'].tolist(); par=d['parameters']
        coeff=d['spline_coefficients']; saved=d['model']
    positive=np.isfinite(w)&(w>0)
    wave,library_names,tau,_=read_library(a.library,w[positive].min()-.25,w[positive].max()+.25)
    tau=tau[[library_names.index(n) for n in names]]
    j=names.index('CH4'); n=len(names)
    scale=np.median(flux[train])
    def predict(t):
        return forward(wave,t,par[:n],w,valid,scale,coeff,a.spacing,a.airmass,par[n+2],par[n+3]*100000)
    base=predict(tau)
    replay=float(np.max(np.abs((base[valid]-saved[valid])/sigma[valid])))
    if replay>1e-3:
        raise ValueError(f'Saved M2 model replay mismatch: {replay:.4g} sigma; check inputs')
    sf=SpectrumFactory(wmin=1e7/settings['hi']-1,wmax=1e7/settings['lo']+1,
        wunit='cm-1',species='CH4',isotope='all',pressure=1.,Tref=296,
        mole_fraction=1e-6,path_length=1.,diluent='air',medium='vacuum',
        wstep=settings['wavenumber_step_cm'],cutoff=settings['cutoff'],
        truncation=settings['truncation'],neighbour_lines=settings['neighbour_lines'],
        verbose=False)
    sf.fetch_databank('hitran')
    frame=sf.df0
    if not hasattr(frame,'loc'):
        raise TypeError('Expected pandas RADIS dataframe')
    selected=(np.abs(frame.wav-a.wavenumber)<0.00006)&(frame.iso==a.isotope)
    if selected.sum()!=1:
        raise ValueError(f'Expected exactly one transition, found {selected.sum()}; inspect ranked CSV')
    row=frame.loc[selected].iloc[0]
    line={k:float(row[k]) for k in ('wav','iso','int','airbrd','Pshft','Tdpair','El')}
    baseline=methane_spectrum(sf,layers,fullwave,cache_settings,cache,{'baseline':True})
    # Require agreement in detector space before testing differential changes.
    idx=np.searchsorted(fullwave,wave)
    if not np.array_equal(fullwave[idx],wave):
        raise ValueError('Library grid mismatch')
    trial=tau.copy()
    trial[j]=baseline[idx]
    replay_ch4=float(np.max(np.abs((predict(trial)[valid]-base[valid])/sigma[valid])))
    print(f'Baseline replay: {replay:.3g} sigma; CH4 recalculation: {replay_ch4:.3g} sigma')
    if replay_ch4>.05:
        raise ValueError('Unmodified CH4 differs from original library by >0.05 sigma; stop before perturbations')
    local=valid&(np.abs(w-a.center)<=a.window_nm)
    if not local.any():
        raise ValueError('No valid local pixels')
    def metrics(model):
        r=(flux-model)/sigma
        def rms(m):
            return float(np.sqrt(np.mean(r[m]**2))) if m.any() else None
        return dict(local_rms=rms(local),local_train_rms=rms(local&train),
                    local_holdout_rms=rms(local&hold),train_rms=rms(train),validation_rms=rms(hold))
    summary=dict(line=line,center_nm=a.center,baseline_replay_sigma=replay,
                 methane_replay_sigma=replay_ch4,baseline=metrics(base),variants=[])
    if not a.baseline_only:
        for field in a.parameters:
            fig,ax=plt.subplots(2,1,figsize=(10,6),sharex=True)
            ax[0].plot(w[local],flux[local]/scale,'k.',label='Data')
            ax[0].plot(w[local],base[local]/scale,label='Baseline')
            ax[1].plot(w[local],((flux-base)/sigma)[local],label='Baseline')
            for value in GRID[field]:
                # Recompute methane only. The original HITRAN file is never edited.
                old=float(row[field])
                try:
                    sf.df0.loc[selected,field]=old+value if field=='Tdpair' else old*value
                    modified=methane_spectrum(sf,layers,fullwave,cache_settings,cache,
                                               dict(line=line,field=field,value=value))
                finally:
                    sf.df0.loc[selected,field]=old
                trial=tau.copy()
                trial[j]+=(modified-baseline)[idx]
                if np.any(trial[j]<-1e-10):
                    raise ValueError('Negative differential methane optical depth')
                trial[j]=np.maximum(trial[j],0)
                model=predict(trial)
                summary['variants'].append(dict(parameter=field,value=value,**metrics(model)))
                ax[0].plot(w[local],model[local]/scale,label=str(value))
                ax[1].plot(w[local],((flux-model)/sigma)[local],label=str(value))
                np.savez_compressed(a.output/f'{field}_{value}.npz',wavelength_nm=w,model=model,
                                    standardized_residual=(flux-model)/sigma)
                (a.output/'summary.json').write_text(json.dumps(summary,indent=2))
            ax[0].legend(ncol=3)
            ax[0].set_ylabel('Relative flux')
            ax[1].axhspan(-1,1,color='gray',alpha=.15)
            ax[1].set_ylabel('Residual / sigma')
            ax[1].set_xlabel('Vacuum wavelength [nm]')
            fig.tight_layout()
            fig.savefig(a.output/f'{field}.png',dpi=180)
            plt.close(fig)
    (a.output/'summary.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2))

if __name__=='__main__':
    main()
