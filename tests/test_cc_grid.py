import json
import numpy as np
import pytest
from exoatmosim.cc_grid import make_grid,load_mask

def test_grid_presets():
    for preset,shape in [('survey',(61,41)),('fine',(161,81)),('zoom',(121,81))]:
        k,v,key,spec=make_grid(105.9,preset)
        assert (len(k),len(v))==shape
        assert np.isclose(k[len(k)//2],105.9)
        assert v[len(v)//2]==0
        assert key==make_grid(105.9,preset)[2]
        assert key!=make_grid(105.9,preset,offset_center=-4)[2]
    with pytest.raises(ValueError):
        make_grid(105.9,'survey',step=.5)

def test_mask(tmp_path):
    p=tmp_path/'mask.json'
    p.write_text(json.dumps({'exclude':['order_0','2025-07-24/order_1']}))
    available=[f'{n}/order_{i}' for n in ('2025-07-24','2025-08-16') for i in range(3)]
    excluded,key,_=load_mask(p,available)
    assert excluded=={'2025-07-24/order_0','2025-08-16/order_0','2025-07-24/order_1'}
    p.write_text(json.dumps({'exclude':['order_99']}))
    with pytest.raises(ValueError):
        load_mask(p,available)
