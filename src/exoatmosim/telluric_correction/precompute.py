"""Offline line-by-line calculation from explicit vertical atmospheric slabs."""
import argparse
import json
from pathlib import Path
import numpy as np
from .optical_depth import write_library

def precompute(profile, output, lo, hi, sampling=3000000):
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
    # Work in wavenumber during line calculation; oversample the output grid.
    step = 1e7/hi/sampling/2
    tau = np.zeros((len(species),n))
    empty_species = []
    for j,molecule in enumerate(species):
        for i,layer in enumerate(layers):
            p,t,l = (float(layer[k]) for k in ('pressure_bar','temperature_K','thickness_m'))
            q = float(layer['vmr'][molecule])
            if not np.all(np.isfinite([p,t,l,q])) or min(p,t,l)<=0 or not 0<=q<1:
                raise ValueError(f'Invalid layer {i}, {molecule}')
            if q==0:
                continue
            print(f'{molecule} layer {i+1}/{len(layers)}', flush=True)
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
                break
            wn,k = spec.get('abscoeff', wunit='cm-1', Iunit='cm-1')
            idx=np.argsort(wn)
            target=1e7/wave
            if target.min()<wn.min() or target.max()>wn.max():
                raise RuntimeError('RADIS wavelength coverage incomplete')
            contribution=np.interp(target,wn[idx],k[idx])*l*100
            if not np.all(np.isfinite(contribution)) or np.min(contribution)<-1e-10:
                raise RuntimeError('Invalid RADIS optical depth')
            tau[j]+=np.maximum(contribution,0)
    write_library(output,wave,species,tau,dict(medium='vacuum',frame='topocentric',
        geometry='vertical slabs',profile=profile,radis_version=radis.__version__,
        databank='hitran',sampling=sampling,wavenumber_step_cm=step,
        truncation_cm=25,cutoff=0,empty_species=empty_species))
    
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--profile',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--lo',type=float,required=True)
    p.add_argument('--hi',type=float,required=True)
    p.add_argument('--sampling',type=int,default=3000000)
    a=p.parse_args()
    precompute(json.loads(a.profile.read_text()),a.output,a.lo,a.hi,a.sampling)

if __name__=='__main__':
    main()
