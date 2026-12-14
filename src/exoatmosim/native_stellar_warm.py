"""Transfer a certified OOT training fit as numerical initialization only."""
import json
import hashlib
import numpy as np
from scipy.interpolate import BSpline
from scipy.sparse.linalg import lsqr

def initialize(J,d,oot,root,spacing,penalty,bounded=False):
    report=json.loads((root/"selection.json").read_text())
    if (report["selected_spacing_kms"],report["selected_penalty"])!=(spacing,penalty):
        raise ValueError("Selected hyperparameters mismatch")
    winner=[r for r in report["candidates"] if (r["spacing_kms"],r["penalty"])==(spacing,penalty) and r["status"]=="stationarity_verified"]
    if len(winner)!=1 or "heldout_test" not in report: raise ValueError("Uncertified selection")
    path=root/"selected_training.npz"
    with np.load(path,allow_pickle=False) as f:
        k=f["stellar_knots"]; c0=f["stellar_coefficients"]; q0=f["log_columns"]; norm=float(f["normalization"])
        if (float(f["spacing"]),float(f["penalty"]))!=(spacing,penalty): raise ValueError("Saved hyperparameters mismatch")
    np.testing.assert_array_equal(report["exposure_seed"],d["seed"][oot])
    np.testing.assert_array_equal(report["source_exposure"],d["exposure"][oot])
    if q0.shape!=(len(oot),J.nuisance_size) or not np.isfinite(q0).all() or not np.isfinite(c0).all() or not np.isfinite(norm) or norm<=0 or J.norm<=0:
        raise ValueError("Invalid training solution")
    ratio=norm/J.norm
    if np.array_equal(k,J.knots):
        c=c0*ratio; rms=0.; method="identical knots"
    else:
        # Extend only outside the old padded spline domain with its endpoint
        # value; refit the new basis on a dense log-wavelength grid.
        x=np.linspace(J.knots[3],J.knots[-4],max(1000,8*J.n))
        y=BSpline(k,c0,3,extrapolate=False)(np.clip(x,k[3],k[-4]))*ratio
        B=BSpline.design_matrix(x,J.knots,3)
        fit=lsqr(B,y,atol=1e-12,btol=1e-12,iter_lim=10*J.n)
        if fit[1] not in (1,2,4,5): raise RuntimeError("Warm spline transfer failed")
        c=fit[0]; rms=float(np.sqrt(np.mean((B@c-y)**2))); method="spline reprojection"
    # For scalar throughput, changing normalization can be absorbed exactly
    # by throughput rather than scaling the stellar coefficients.
    transfer_shift=0.; constrained=False
    if bounded and J.fit_throughput:
        transfer_shift=float(np.log(ratio))
        if np.array_equal(k,J.knots): c=c0.copy(); rms=0.
        else:
            from scipy.optimize import lsq_linear
            fit=lsq_linear(B,y/ratio,bounds=(1e-4,20.),tol=1e-12,lsmr_tol=1e-12,max_iter=200)
            if not fit.success: raise RuntimeError("Bounded warm spline transfer failed")
            c=fit.x; rms=float(np.sqrt(np.mean((B@c-y/ratio)**2))); constrained=True
        method="throughput normalization transfer; "+method
    if not np.isfinite(c).all() or c.min()<1e-4 or c.max()>20 or (not bounded and (c.min()<=1e-4 or c.max()>=20)): raise ValueError("Warm coefficients outside original bounds")
    q=np.zeros((len(d["seed"]),J.nuisance_size))
    train=np.asarray(report["train_ids"],int)
    q[oot[train]]=q0[train]
    if bounded and J.fit_throughput:
        q[:,2]+=transfer_shift
        lo,hi=J.nuisance_bounds
        if np.any(q<lo) or np.any(q>hi): raise ValueError('Transferred nuisance outside bounds')
    return c,q,dict(method=method,throughput_log_shift=transfer_shift,bounded_reprojection=constrained,normalization_ratio=ratio,transfer_rms_normalized_flux=rms,training_exposures=len(train),minimum_coefficient=float(c.min()),maximum_coefficient=float(c.max()),source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),source=str(root))
