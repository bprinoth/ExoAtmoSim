"""Versioned cache of unconvolved vertical molecular optical depths."""
from pathlib import Path
import json
import numpy as np
import h5py

def write_library(path, wavelength_nm, species, tau, metadata):
    w = np.asarray(wavelength_nm, float)
    tau = np.asarray(tau, float)
    if w.ndim != 1 or len(w) < 3 or not np.all(np.isfinite(w)) or np.any(w <= 0) or np.any(np.diff(w) <= 0):
        raise ValueError('Invalid wavelength grid')
    if tau.shape != (len(species), len(w)) or not np.all(np.isfinite(tau)) or np.any(tau < 0):
        raise ValueError('Invalid optical depths')
    if len(set(species)) != len(species):
        raise ValueError('Duplicate species')
    if metadata.get('medium') != 'vacuum' or metadata.get('frame') != 'topocentric':
        raise ValueError('Expected vacuum, topocentric wavelengths')
    with h5py.File(Path(path), 'x') as h:
        h.attrs['schema'] = 1
        h.attrs['metadata'] = json.dumps(metadata)
        h.attrs['species'] = json.dumps(list(species))
        h.create_dataset('wavelength_nm', data=w)
        h.create_dataset('tau', data=tau, chunks=(1, min(16384,len(w))), compression='gzip', shuffle=True)

def read_library(path, lo, hi):
    with h5py.File(path, 'r') as h:
        if h.attrs['schema'] != 1:
            raise ValueError('Unknown library schema')
        w = h['wavelength_nm']
        if not w[0] <= lo < hi <= w[-1]:
            raise ValueError('Requested wavelength coverage unavailable')
        # Binary search the HDF5 dataset without loading the master grid.
        def search(value):
            left,right=0,len(w)
            while left<right:
                mid=(left+right)//2
                if w[mid]<value:
                    left=mid+1
                else:
                    right=mid
            return left
        a = max(0, search(lo)-1)
        b = min(len(w), search(hi)+1)
        return w[a:b], json.loads(h.attrs['species']), h['tau'][:,a:b], json.loads(h.attrs['metadata'])
