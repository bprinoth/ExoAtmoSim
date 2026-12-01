import tempfile
import unittest
from pathlib import Path
import h5py
import numpy as np
from exoatmosim.telluric_correction.transitions import read_lines, rank_lines

class TransitionTests(unittest.TestCase):
    def test_local_inventory(self):
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)/'methane.h5'
            center=2172.564
            wn=1e7/center
            with h5py.File(path,'w') as h:
                g=h.create_group('lines')
                for k,v in dict(wav=[wn,wn+.2,wn+100],
                    iso=[1,1,1],int=[1e-22,1e-24,1e-20],
                    El=[100.,500.,200.],airbrd=[.05,.05,.05],
                    selbrd=[.1,.1,.1],Tdpair=[.7,.7,.7],
                    Pshft=[0.,.01,0.],id=[6,6,6]).items():
                    g.create_dataset(k,data=v)
            lines=read_lines([path],wn-1,wn+1)
            self.assertEqual(len(lines),2)
            ranked=rank_lines(lines,center)
            self.assertAlmostEqual(ranked.iloc[0].vacuum_nm,center)
            self.assertAlmostEqual(ranked.proxy_fraction.sum(),1.)
            self.assertGreater(ranked.iloc[0].proxy_fraction,.9)
            self.assertLess(ranked.iloc[1].shifted_nm_reference,ranked.iloc[1].vacuum_nm)
