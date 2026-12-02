"""Build a portable vacuum optical-depth master at fixed pressure and temperature.

Tiles are computed with overlap, then sampled onto one uniform log grid.
The reference water column is a normalization, not an observed PWV.
"""
import argparse
import copy
import json
import os
from pathlib import Path
import tempfile
import h5py
import numpy as np
from .precompute import precompute, digest
from .vertical import regroup
from .optical_depth import read_library

SAMPLING=3000000
REFERENCE_PWV=1.0

def reference_profile(profile):
    p=copy.deepcopy(profile)
    pwv=float(p['pwv_mm'])
    if not np.isfinite(pwv) or pwv<=0:
        raise ValueError('Invalid reference PWV')
    for layer in p['layers']:
        if 'H2O' in layer['vmr']:
            layer['vmr']['H2O']*=REFERENCE_PWV/pwv
    p['pwv_mm']=REFERENCE_PWV
    # Paths are not physical parameters. Round only to suppress arithmetic
    # roundoff from normalizing identical vertical water distributions.
    p.pop('source',None)
    for layer in p['layers']:
        if 'H2O' in layer['vmr']:
            layer['vmr']['H2O']=float(format(layer['vmr']['H2O'],'.12g'))
    return p

def compatible(meta, profile):
    return (meta.get('master_schema')==1
            and meta.get('sampling')==SAMPLING
            and meta.get('reference_profile_id')==digest(reference_profile(profile)))

def read_for_profile(path,lo,hi,profile):
    wave,names,tau,meta=read_library(path,lo,hi)
    if meta.get('master_schema')==1:
        if not compatible(meta,profile):
            raise ValueError('Master pressure/temperature/composition profile differs')
        ratio=float(profile['pwv_mm'])/float(meta['reference_pwv_mm'])
        for i,name in enumerate(names):
            if name=='H2O' or name.startswith('H2O_group'):
                tau[i]*=ratio
    return wave,names,tau,meta

def build(profile,output,lo=300.,hi=2600.,tile_nm=25.,database_tag='hitran-default'):
    if not 0<lo<hi or tile_nm<=0:
        raise ValueError('Invalid master wavelength limits')
    profile=reference_profile(profile)
    output=Path(output)
    output.parent.mkdir(parents=True,exist_ok=True)
    if output.exists():
        raise FileExistsError(output)
    # Keep tile caches outside the normal library catalog.
    tiles=output.parent/'.master_tiles'/digest(dict(profile=profile,lo=lo,hi=hi,
             tile_nm=tile_nm,sampling=SAMPLING,database_tag=database_tag))[:24]
    tiles.mkdir(parents=True,exist_ok=True)
    boundaries=[round(float(profile['altitude_km'])+2.,9)]
    n=int(np.ceil(SAMPLING*np.log(hi/lo)))+1
    wave=np.exp(np.linspace(np.log(lo),np.log(hi),n))
    wave[0]=lo; wave[-1]=hi
    edges=np.r_[np.arange(lo,hi,tile_nm),hi]
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        temp=Path(tmp)/'master.h5'
        with h5py.File(temp,'x') as h:
            h.attrs['schema']=1
            h.create_dataset('wavelength_nm',data=wave)
            data=None
            for i,(left,right) in enumerate(zip(edges[:-1],edges[1:])):
                print(f'Master tile {i+1}/{len(edges)-1}: {left:g}-{right:g} nm',flush=True)
                source=tiles/f'tile_{i:04d}.h5'
                # 1 nm overlap exceeds the detector convolution padding; RADIS
                # additionally includes neighbouring lines in wavenumber space.
                precompute(profile,source,float(left-1.),float(right+1.),
                           sampling=SAMPLING,database_tag=database_tag)
                grouped=source.with_name(source.stem+'_A1.h5')
                if not grouped.exists():
                    regroup(source,grouped,boundaries)
                a=np.searchsorted(wave,left,'left')
                b=n if i==len(edges)-2 else np.searchsorted(wave,right,'left')
                if a==b:
                    continue
                w,names,tau,meta=read_library(grouped,float(wave[a]),float(wave[b-1]))
                if data is None:
                    h.attrs['species']=json.dumps(names)
                    data=h.create_dataset('tau',shape=(len(names),n),dtype='f8',
                            chunks=(1,min(16384,n)),compression='gzip',shuffle=True)
                    expected=names
                if names!=expected:
                    raise ValueError('Inconsistent molecular groups across tiles')
                for j in range(len(names)):
                    data[j,a:b]=np.interp(wave[a:b],w,tau[j])
            h.attrs['metadata']=json.dumps(dict(master_schema=1,medium='vacuum',
                frame='topocentric',sampling=SAMPLING,profile=profile,
                reference_profile_id=digest(profile),reference_pwv_mm=REFERENCE_PWV,
                water_boundaries_km=boundaries,database_tag=database_tag,
                tile_nm=tile_nm,lo_nm=lo,hi_nm=hi))
        os.link(temp,output)
    print(f'Saved master library: {output}',flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--profile',type=Path,required=True,help='Existing measured nightly profile JSON')
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--lo',type=float,default=300.)
    p.add_argument('--hi',type=float,default=2600.)
    p.add_argument('--tile-nm',type=float,default=25.)
    p.add_argument('--database-tag',default='hitran-default')
    a=p.parse_args()
    build(json.loads(a.profile.read_text()),a.output,a.lo,a.hi,a.tile_nm,a.database_tag)

if __name__=='__main__':
    main()
