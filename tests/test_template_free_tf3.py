import numpy as np
from scipy import sparse
from types import SimpleNamespace
from exoatmosim.template_free_curvature import refine_joint
from exoatmosim.template_free_predict import score_heldout


def row(n,w,star,depth):
    r=dict(S=sparse.eye(n,format="csr"),X=np.ones((n,1)),
           q=np.zeros(1),lo=np.array([-10.]),hi=np.array([10.]),
           prior=np.array([2.]),factor=np.ones(n),sigma=np.full(n,1e-4),
           y=star*(1-w*depth*1e-6),delta=np.zeros(n),path="toy",
           native_pixel=np.arange(n),epoch=4,exposure=1)
    if w: r.update(B=sparse.eye(n,format="csr"),weight=w)
    return r


def test_simultaneous_polishing():
    n=8; z=np.linspace(-.001,.001,n); star=np.exp(z)
    depth=100*np.sin(np.arange(n))
    oot=[row(n,0.,star,depth)]
    rows=[row(n,w,star,depth) for w in (.4,1.)]
    s,d,r,h,ok=refine_joint(oot,rows,np.ones(n),np.zeros(n),np.ones(n,bool),
                           .1,.1,np.eye(n)*1e-8,tol=1e-7)
    assert ok
    assert r["joint_predicted_decrease"]<1e-7
    assert abs(np.log(s).mean())<1e-12
    assert np.all(np.diff([v["objective"] for v in h])<=0)


def test_heldout_does_not_fit_scoring_pixels():
    n=320; star=np.ones(n); depth=np.zeros(n)
    r=row(n,1.,star,depth)
    a=score_heldout([r],star,depth)
    assert a["chi2"]<1e-15
    mask=(r["native_pixel"]//16)%5==0
    r["y"][mask]+=3*r["sigma"][mask]
    b=score_heldout([r],star,depth)
    np.testing.assert_allclose(b["mean_chi2"],9.)


def test_blind_entrypoint_no_truth_argument(tmp_path,monkeypatch):
    from exoatmosim import template_free_blind as blind
    import json
    data=tmp_path/"data"; data.mkdir()
    (data/"dataset.json").write_text(json.dumps(dict(seeds=[4,5],orders=[6])))
    seen=[]
    monkeypatch.setattr(blind,"fit_main",lambda args: seen.extend(args) or 0)
    assert blind.fit(SimpleNamespace(data=data,output=tmp_path/"out",
                      smooth_ppm=300.,anchor_ppm=1000.,holdout_stride=5))==0
    assert "--component" not in seen and "--truth" not in seen
    assert "--holdout-stride" in seen
