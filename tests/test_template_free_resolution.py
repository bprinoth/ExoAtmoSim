import json
from types import SimpleNamespace
import numpy as np
from exoatmosim.template_free_benchmark import C,make_lines,evaluate,resolution_report


def test_cropped_line_report(tmp_path):
    lines=make_lines((2422.,2471.),100000,"isolated",4817)
    grid=np.exp(np.linspace(np.log(2426.),np.log(2440.),1800))
    truth=evaluate(grid,lines)
    # Exercise NumPy zero-dimensional scalar metadata as loaded from NPZ.
    lines["resolution"]=np.array(lines["resolution"])
    resolution_report(grid,truth,truth,truth,lines,tmp_path)
    report=json.loads((tmp_path/"line_widths.json").read_text())
    assert 0<len(report["records"])<9
    for r in report["records"]:
        np.testing.assert_allclose(r["recovered_fit"]["fwhm_kms"],
                                   r["injected_fwhm_kms"],rtol=.001)
        assert r["sampled_truth_fit"] is not None


def test_resolution_blind_arguments(tmp_path,monkeypatch):
    from exoatmosim import template_free_blind as blind
    data=tmp_path/"data"; data.mkdir()
    (data/"dataset.json").write_text(json.dumps(dict(seeds=[4,5],orders=[6])))
    seen=[]
    monkeypatch.setattr(blind,"fit_main",lambda args: seen.extend(args) or 0)
    assert blind.fit(SimpleNamespace(data=data,output=tmp_path/"out",
        smooth_ppm=1000.,anchor_ppm=10000.,dv=1.,
        stellar_window_nm=[2426.,2440.],diagnostic_weight_scale=10.,
        direct_joint=True))==0
    assert "--direct-joint" in seen
    assert "--stellar-window-nm" in seen
    assert "--diagnostic-weight-scale" in seen
    assert "--truth" not in seen and "--component" not in seen
