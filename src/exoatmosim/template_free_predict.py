"""Truth-independent predictive validation; not a marginalized likelihood."""
import numpy as np
from .joint_stellar_planet import nuisance


def score_heldout(rows,star,depth):
    records=[]
    for r in rows:
        # Fixed blocks on original detector indices, not compressed mask.
        test=(r["native_pixel"]//16)%5==0
        train=~test
        if test.sum()<20 or train.sum()<30: raise ValueError("Insufficient held-out calibration/scoring pixels")
        cal=dict(r)
        for key in ("S","B","X","factor","y","sigma"):
            cal[key]=r[key][train]
        cal["q"]=r["q"].copy()
        cal["delta"]=-r["weight"]*(cal["B"]@depth)*1e-6
        nuisance(cal,star,1.)
        delta=-r["weight"]*(r["B"][test]@depth)*1e-6
        pred=(r["S"][test]@star)*(1+delta)*r["factor"][test]*np.exp(r["X"][test]@cal["q"])
        res=(pred-r["y"][test])/r["sigma"][test]
        records.append(dict(epoch=int(r["epoch"]),exposure=int(r["exposure"]),
            n=int(test.sum()),chi2=float(res@res)))
    n=sum(v["n"] for v in records); chi2=sum(v["chi2"] for v in records)
    return dict(n_pixels=n,n_exposures=len(records),chi2=chi2,mean_chi2=chi2/n,
                rms_sigma=float(np.sqrt(chi2/n)),records=records,
                limitations="Point prediction; held-out nuisance fit on separate native pixel blocks; no predictive covariance.")
