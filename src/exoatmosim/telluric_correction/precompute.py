"""Offline line-by-line calculation from explicit vertical atmospheric slabs.

Line-by-line spectra are computed through the RADIS API
(Pannier & Laux 2019, https://doi.org/10.1016/j.jqsrt.2018.09.027;
https://radis.readthedocs.io/), using HITRAN molecular data
(https://hitran.org/). Cite RADIS and the actual HITRAN edition and
individual line-list references used. Database terms remain applicable.
"""
import argparse
import json
import hashlib
import os
import tempfile
import h5py
from pathlib import Path
import numpy as np
from .optical_depth import write_library

def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()

def atomic_save(path, values):
    with tempfile.NamedTemporaryFile(dir=path.parent, suffix='.npy', delete=False) as f:
        temp = Path(f.name)
        try:
            np.save(f, values, allow_pickle=False)
            f.flush()
            os.fsync(f.fileno())
        except BaseException:
            temp.unlink(missing_ok=True)
            raise
    try:
        os.replace(temp, path)
    finally:
        temp.unlink(missing_ok=True)

def precompute(profile, output, lo, hi, sampling=3000000, cache_dir=None,
               rebuild=False, database_tag='hitran-default', wave_grid=None):
    import radis
    from radis.misc.warning import EmptyDatabaseError
    if not 0 < lo < hi or sampling < 1000000:
        raise ValueError('Invalid wavelength range or sampling')
    layers = profile['layers']
    species = profile['species']
    if not layers or not species:
        raise ValueError('Empty atmosphere')
    n = int(np.ceil(sampling*np.log(hi/lo)))+1
    wave = np.exp(np.linspace(np.log(lo),np.log(hi),n))
    if wave_grid is not None:
        wave=np.asarray(wave_grid,float)
        if (wave.ndim!=1 or len(wave)<3 or not np.isfinite(wave).all() or
                np.any(np.diff(wave)<=0) or not np.isclose(wave[0],lo,rtol=0,atol=1e-9) or
                not np.isclose(wave[-1],hi,rtol=0,atol=1e-9)):
            raise ValueError('Invalid explicit master wavelength grid')
        dx=np.diff(np.log(wave))
        if not np.allclose(dx,dx.mean(),rtol=1e-5,atol=1e-12):
            raise ValueError('Master grid must be uniformly log spaced')
        n=len(wave)
    # Work in wavenumber during line calculation; oversample the output grid.
    step = 1e7/hi/sampling/2
    output = Path(output)
    settings = dict(cache_schema=1, lo=lo, hi=hi, sampling=sampling,
                    radis_version=radis.__version__, database_tag=database_tag,
                    databank='hitran', isotope='all', diluent='air',
                    medium='vacuum', cutoff=0, truncation=25, neighbour_lines=25,
                    wavenumber_step_cm=step)
    if wave_grid is not None:
        settings['grid_sha256']=hashlib.sha256(wave.astype('<f8',copy=False).tobytes()).hexdigest()
    fingerprint = digest(dict(settings=settings, profile=profile))
    if output.exists() and not rebuild:
        with h5py.File(output, 'r') as h:
            metadata = json.loads(h.attrs['metadata'])
            if (h.attrs['schema'] != 1 or metadata.get('fingerprint') != fingerprint
                    or h['tau'].shape != (len(species), n)
                    or not np.array_equal(h['wavelength_nm'][:], wave)
                    or json.loads(h.attrs['species']) != list(species)):
                raise ValueError(f'Existing library {output} does not match request; use another output or --rebuild')
            values = h['tau'][:]
            if not np.all(np.isfinite(values)) or np.any(values < 0):
                raise ValueError('Existing library has invalid optical depths')
        print(f'Reusing complete library: {output}', flush=True)
        return
    cache = Path(cache_dir) if cache_dir is not None else output.parent / '.layer_cache'
    cache.mkdir(parents=True, exist_ok=True)
    stats = dict(computed=0, reused=0)
    tau = np.zeros((len(species),n))
    empty_species = []
    for j,molecule in enumerate(species):
        empty_key = cache / (digest(dict(settings=settings, molecule=molecule, empty=True)) + '.npy')
        if empty_key.exists() and not rebuild:
            marker = np.load(empty_key, allow_pickle=False)
            if marker.shape != (0,):
                raise ValueError(f'Invalid empty-species marker {empty_key}')
            empty_species.append(molecule)
            print(f'{molecule}: reusing cached empty line range', flush=True)
            continue
        for i,layer in enumerate(layers):
            p,t,l = (float(layer[k]) for k in ('pressure_bar','temperature_K','thickness_m'))
            q = float(layer['vmr'][molecule])
            if not np.all(np.isfinite([p,t,l,q])) or min(p,t,l)<=0 or not 0<=q<1:
                raise ValueError(f'Invalid layer {i}, {molecule}')
            if q==0:
                continue
            key = cache / (digest(dict(settings=settings, molecule=molecule,
                                      pressure_bar=p, temperature_K=t,
                                      thickness_m=l, vmr=q)) + '.npy')
            if key.exists() and not rebuild:
                contribution = np.load(key, allow_pickle=False)
                if contribution.shape != (n,) or not np.all(np.isfinite(contribution)) or np.any(contribution < 0):
                    raise ValueError(f'Invalid cached layer {key}; use --rebuild')
                tau[j] += contribution
                stats['reused'] += 1
                print(f'{molecule} layer {i+1}/{len(layers)}: cached', flush=True)
                continue
            print(f'{molecule} layer {i+1}/{len(layers)}: calculating', flush=True)
            try:
                spec = radis.calc_spectrum(wmin=1e7/hi-1, wmax=1e7/lo+1,
                    wunit='cm-1', species=molecule, isotope='all',
                    pressure=p, Tgas=t, mole_fraction=q, path_length=l*100,
                    databank='hitran', diluent='air', medium='vacuum',
                    wstep=step, cutoff=0, truncation=25, neighbour_lines=25)
            except EmptyDatabaseError as exc:
                # Only handle the explicit no-lines-in-range case, not failed downloads.
                if 'has no lines on range' not in str(exc) or i > 0 and np.any(tau[j]):
                    raise
                print(f'{molecule}: {exc}; zero optical depth for this library range', flush=True)
                empty_species.append(molecule)
                atomic_save(empty_key, np.empty(0))
                break
            wn,k = spec.get('abscoeff', wunit='cm-1', Iunit='cm-1')
            idx=np.argsort(wn)
            target=1e7/wave
            if target.min()<wn.min() or target.max()>wn.max():
                raise RuntimeError('RADIS wavelength coverage incomplete')
            contribution=np.interp(target,wn[idx],k[idx])*l*100
            if not np.all(np.isfinite(contribution)) or np.min(contribution)<-1e-10:
                raise RuntimeError('Invalid RADIS optical depth')
            contribution = np.maximum(contribution,0)
            atomic_save(key, contribution)
            stats['computed'] += 1
            tau[j] += contribution
    # Publish only a fully written library; preserve an old one until replacement.
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        temporary = Path(tmp) / 'library.h5'
        write_library(temporary,wave,species,tau,dict(medium='vacuum',frame='topocentric',
        geometry='vertical slabs',profile=profile,radis_version=radis.__version__,
        databank='hitran',sampling=sampling,wavenumber_step_cm=step,
        truncation_cm=25,cutoff=0,empty_species=empty_species,
        fingerprint=fingerprint,settings=settings,cache_stats=stats))
        os.replace(temporary, output)
    print(f"Layers computed: {stats['computed']}; reused: {stats['reused']}", flush=True)
    
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--profile',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--lo',type=float,required=True)
    p.add_argument('--hi',type=float,required=True)
    p.add_argument('--sampling',type=int,default=3000000)
    p.add_argument('--cache-dir',type=Path,default=None)
    p.add_argument('--rebuild',action='store_true',help='Recompute all layers and replace output')
    p.add_argument('--database-tag',default='hitran-default',help='Change when local HITRAN data change')
    a=p.parse_args()
    precompute(json.loads(a.profile.read_text()),a.output,a.lo,a.hi,a.sampling,a.cache_dir,a.rebuild,a.database_tag)

if __name__=='__main__':
    main()
