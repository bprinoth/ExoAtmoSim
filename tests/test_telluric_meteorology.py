import tempfile
import unittest
from pathlib import Path
import numpy as np
from exoatmosim.telluric_correction.meteorology import hybrid

class MeteorologyTests(unittest.TestCase):
    def test_hybrid(self):
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)/'reference.atm'
            z=np.arange(0.,121.,5.)
            fields=dict(HGT=z,PRE=1013*np.exp(-z/7),TEM=np.full_like(z,240.),
                        H2O=5000*np.exp(-z/2)+3,CO2=np.full_like(z,400.),
                        CH4=np.full_like(z,1.8),CO=np.full_like(z,.1),N2O=np.full_like(z,.3))
            path.write_text(str(len(z))+'\n'+''.join('*'+k+'\n'+' '.join(map(str,v))+'\n' for k,v in fields.items())+'*END\n')
            height=np.array([1.,3.,5.,8.,12.,18.,25.,32.,40.,48.])
            pressure=1013*np.exp(-height/7)
            g=9.80665*6371000*(height*1000)/(6371000+height*1000)
            t=np.full_like(height,250.)
            q=.004*np.exp(-height/2)+1e-6
            for dz in (2.,1.,.5):
                profile=hybrid(path,pressure,g,t,q,dz_km=dz)
                layers=profile['layers']
                pwv=sum(a['pressure_bar']*1e5/(1.380649e-23*a['temperature_K'])
                        *a['thickness_m']*a['vmr']['H2O']*2.9915076e-26 for a in layers)
                self.assertAlmostEqual(pwv,1.27,places=10)
                self.assertAlmostEqual(sum(a['thickness_m'] for a in layers),(120-2.635)*1000)
                self.assertTrue(all(a['altitude_km']>2.635 for a in layers))
                self.assertTrue(np.all(np.diff([a['pressure_bar'] for a in layers])<0))
