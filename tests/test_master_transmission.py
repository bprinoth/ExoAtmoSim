import json
import numpy as np
import pytest
from exoatmosim.observing.master_transmission import master_transmission
from exoatmosim.observing.telluric_utils import air_to_vacuum_nm


def test_master_transmission(tmp_path):
    h5py=pytest.importorskip("h5py")
    path=tmp_path/"master.h5"
    air=np.linspace(2440,2456,40)
    vac=air_to_vacuum_nm(air)
    wave=np.linspace(vac[0]-.1,vac[-1]+.1,1000)
    with h5py.File(path,"w") as h:
        h.attrs["schema"]=1
        h.attrs["species"]=json.dumps(["H2O_group1","H2O_group2","CO2"])
        h.attrs["metadata"]=json.dumps(dict(master_schema=1,medium="vacuum",
            frame="topocentric",reference_pwv_mm=1.,profile=dict(pressure_hpa=740.,altitude_km=2.6)))
        h["wavelength_nm"]=wave
        h["tau"]=np.stack([np.full(len(wave),v) for v in (.2,.3,.1)])
    w,T,meta=master_transmission(path,air,[1.,2.],[1.,3.])
    np.testing.assert_array_equal(w,air)
    np.testing.assert_allclose(T,np.broadcast_to(np.exp(-np.array([.6,3.2]))[:,None],T.shape))
    assert meta["backend"]=="master_reference"
    assert len(meta["sha256"])==64
    with pytest.raises(ValueError,match="coverage"):
        master_transmission(path,air+100,[1.],[1.])
