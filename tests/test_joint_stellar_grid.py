from exoatmosim.joint_stellar_grid import rank_trials
import pytest

def test_rank_training_only():
    rows=[dict(success=True,training_cost=3,holdout=1),dict(success=True,training_cost=2,holdout=9),dict(success=False,training_cost=0),dict(success=True,training_cost=float("nan"))]
    assert rank_trials(rows)==[rows[1],rows[0]]

def test_no_converged():
    with pytest.raises(RuntimeError):
        rank_trials([dict(success=False,training_cost=0)])
