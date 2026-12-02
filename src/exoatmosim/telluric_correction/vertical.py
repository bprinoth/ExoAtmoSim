"""Regroup existing H2O layer caches without running radiative transfer."""
import argparse
import json
from pathlib import Path
import numpy as np
import h5py
from .precompute import digest
from .optical_depth import write_library

def regroup(source, output, boundaries, cache_dir=None, allow_empty=False):
    source, output = Path(source), Path(output)
    boundaries = np.asarray(boundaries,float)
    if boundaries.ndim != 1 or not len(boundaries) or not np.all(np.isfinite(boundaries)) or np.any(np.diff(boundaries)<=0):
        raise ValueError('Expected increasing finite altitude boundaries')
    with h5py.File(source,'r') as h:
        if h.attrs['schema'] != 1:
            raise ValueError('Unknown library schema')
        meta=json.loads(h.attrs['metadata'])
        names=json.loads(h.attrs['species'])
        wave=h['wavelength_nm'][:]
        tau=h['tau'][:]
    settings=meta['settings']
    profile=meta['profile']
    if meta['fingerprint'] != digest(dict(settings=settings,profile=profile)):
        raise ValueError('Source library fingerprint mismatch')
    empty_water='H2O' in meta.get('empty_species',[])
    if 'H2O' not in names or (empty_water and not allow_empty):
        raise ValueError('No water optical depths available')
    cache=Path(cache_dir) if cache_dir else source.parent/'.layer_cache'
    groups=np.zeros((len(boundaries)+1,len(wave)))
    counts=np.zeros(len(groups),int)
    pwv=np.zeros(len(groups))
    for layer in profile['layers']:
        p,t,l=(float(layer[k]) for k in ('pressure_bar','temperature_K','thickness_m'))
        q=float(layer['vmr']['H2O'])
        if q==0:
            continue
        i=np.searchsorted(boundaries,float(layer['altitude_km']),side='right')
        key=cache/(digest(dict(settings=settings,molecule='H2O',pressure_bar=p,
                              temperature_K=t,thickness_m=l,vmr=q))+'.npy')
        if not empty_water:
            if not key.is_file():
                raise FileNotFoundError(f'Missing cached water layer: {key}; rerun original precompute')
            a=np.load(key,allow_pickle=False)
            if a.shape!=wave.shape or not np.all(np.isfinite(a)) or np.any(a<0):
                raise ValueError(f'Invalid cached layer: {key}')
            groups[i]+=a
        counts[i]+=1
        pwv[i]+=p*1e5/(1.380649e-23*t)*l*q*2.9915076e-26
    j=names.index('H2O')
    if not np.allclose(groups.sum(axis=0),tau[j],rtol=1e-10,atol=1e-12):
        raise ValueError('Regrouped water does not reproduce original library')
    if np.any(counts==0) or np.any(pwv<=0) or (not allow_empty and np.any(np.max(groups,axis=1)==0)):
        raise ValueError('Empty water group')
    labels=[f'H2O_group{i+1}' for i in range(len(groups))]
    info=dict(meta)
    info.pop('fingerprint',None)
    info.update(source_fingerprint=meta['fingerprint'],water_boundaries_km=boundaries.tolist(),
                water_groups=[dict(name=name,n_layers=int(n),reference_pwv_mm=float(v))
                              for name,n,v in zip(labels,counts,pwv)])
    write_library(output,wave,names[:j]+labels+names[j+1:],
                  np.concatenate((tau[:j],groups,tau[j+1:])),info)
    print(json.dumps(info['water_groups'],indent=2))
    print(f'Saved {output}; no RADIS calculations')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--boundaries-km',type=float,nargs='+',required=True)
    p.add_argument('--cache-dir',type=Path)
    a=p.parse_args()
    regroup(a.source,a.output,a.boundaries_km,a.cache_dir)

if __name__=='__main__':
    main()
