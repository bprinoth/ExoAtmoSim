import numpy as np
from exoatmosim.stellar_forward_benchmark import (
    analytic_reference, metrics, sample_error, run_cases,
)


def test_constant_and_linear_reference():
    q=np.linspace(-10.,10.,513)
    for method in ("linear","cubic"):
        e=sample_error(lambda x: 1.+.001*x,q,-10.,10.,.6,method,.25)
        assert np.max(np.abs(e))<1e-12


def test_analytic_interpolation_convergence():
    q=np.linspace(-40.,40.,4001)
    records,_=run_cases(analytic_reference,q,[1.,.6,.3,.15,.075])
    for method in ("linear","cubic"):
        rms=[r["rms_ppm"] for r in records if r["method"]==method and r["grid_phase"]=="pooled"]
        assert np.all(np.diff(rms)<0)
    fine={r["method"]:r["rms_ppm"] for r in records
          if r["dv_kms"]==.075 and r["grid_phase"]=="pooled"}
    assert fine["cubic"]<fine["linear"]
    assert fine["cubic"]<1.


def test_metrics_units():
    got=metrics(np.array([-1e-6,1e-6]))
    assert got["rms_ppm"]==1.
    assert got["max_abs_ppm"]==1.
    assert got["mean_ppm"]==0.
