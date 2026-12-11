import numpy as np
from types import SimpleNamespace
from exoatmosim.observing import native_predictive as p


def test_partitions():
    seed=np.repeat([4,5],40)
    exp=np.tile(np.arange(40),2)
    weight=np.tile(np.r_[np.zeros(20),np.ones(20)],2)
    tr,va,te,score=p.partitions(seed,exp,weight,48)
    assert len(tr)==24 and len(va)==8 and len(te)==8
    assert len(np.unique(np.r_[tr,va,te]))==40
    assert np.all(weight[np.r_[tr,va,te]]==0)
    assert np.all(score.sum(axis=1)==12)


def test_heldout_calibration_does_not_read_score_pixels(monkeypatch):
    J=SimpleNamespace(g=np.ones((2,48),bool),w=np.ones((2,48)),
        y=np.zeros((2,48)))
    score=np.tile(np.arange(48)%4==0,(2,1))
    original=J.g.copy()
    J.predict=lambda i,c,q: np.zeros(48)
    def local(j,i,u,q,fit):
        assert not np.any(j.g[i]&score[i])
        assert np.all(j.w[i,score[i]]==0)
        return q,None,None,None
    monkeypatch.setattr(p,"local",local)
    J.y[score]=2.
    result,q=p.heldout(J,np.arange(2),np.ones(3),np.zeros((2,2)),score)
    assert result["chi2_per_valid"]==4.
    assert result["valid"]==24
    np.testing.assert_array_equal(J.g,original)
    np.testing.assert_array_equal(J.w,np.ones((2,48)))
