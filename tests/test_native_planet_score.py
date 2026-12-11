import numpy as np
from exoatmosim.native_planet_score import whitened


def test_whitened_diagonal():
    rows=whitened(np.array([2.,3.,4.]),np.diag([4.,9.,16.]))
    for row in rows:
        assert row["rank"]==3
        np.testing.assert_allclose(row["chi2_per_mode"],1.)


def test_whitened_rank_deficient():
    rows=whitened(np.array([2.,3.,0.]),np.diag([4.,9.,0.]))
    for row in rows:
        assert row["rank"]==2
        np.testing.assert_allclose(row["chi2"],2.)
