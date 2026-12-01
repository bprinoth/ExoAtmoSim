import json
import tempfile
import unittest
from pathlib import Path
import h5py
import numpy as np
from exoatmosim.telluric_correction.precompute import digest
from exoatmosim.telluric_correction.optical_depth import write_library
from exoatmosim.telluric_correction.vertical import regroup

class VerticalTests(unittest.TestCase):
    def test_regroup(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            cache=root/'.layer_cache'
            cache.mkdir()
            w=np.linspace(2158,2174,100)
            settings={'cache_schema':1,'sampling':3000000}
            layers=[]
            contributions=[]
            for i,h in enumerate((3.635,5.635,7.635,9.635)):
                p=.7-i*.1
                t=270.
                l=2000.
                q=.001/(i+1)
                layer=dict(altitude_km=h,pressure_bar=p,temperature_K=t,thickness_m=l,vmr={'H2O':q})
                layers.append(layer)
                contribution=np.exp(-((w-(2160+i))/0.3)**2)*(i+1)
                contributions.append(contribution)
                key=cache/(digest(dict(settings=settings,molecule='H2O',pressure_bar=p,
                       temperature_K=t,thickness_m=l,vmr=q))+'.npy')
                np.save(key,contribution)
            profile=dict(species=['H2O','CO2'],layers=layers)
            total=np.sum(contributions,axis=0)
            source=root/'original.h5'
            output=root/'grouped.h5'
            write_library(source,w,['H2O','CO2'],np.array([total,total*.1]),
                          dict(medium='vacuum',frame='topocentric',settings=settings,
                               profile=profile,fingerprint=digest(dict(settings=settings,profile=profile))))
            regroup(source,output,[4.635,8.635])
            with h5py.File(output) as h:
                names=json.loads(h.attrs['species'])
                meta=json.loads(h.attrs['metadata'])
                self.assertEqual(names,['H2O_group1','H2O_group2','H2O_group3','CO2'])
                self.assertEqual([g['n_layers'] for g in meta['water_groups']],[1,2,1])
                np.testing.assert_allclose(h['tau'][:3].sum(axis=0),total)
                np.testing.assert_allclose(h['tau'][3],total*.1)
            key.unlink()
            with self.assertRaises(FileNotFoundError):
                regroup(source,root/'missing.h5',[4.635])
            self.assertFalse((root/'missing.h5').exists())
