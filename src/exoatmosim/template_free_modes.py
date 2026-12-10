"""Diagnose locally constrained combinations of free planet nodes.

The profiled information retains stellar and nuisance priors. No truth
input, no inversion of poorly constrained modes, no selection of priors.
"""
import numpy as np
from scipy.linalg import eigvalsh


def mode_summary(information):
    K=np.asarray(information,float)
    if K.ndim!=2 or K.shape[0]!=K.shape[1]: raise ValueError("Square information required")
    lam=eigvalsh((K+K.T)*.5)
    scale=max(float(lam[-1]),np.finfo(float).tiny)
    if lam[0]<-1e-8*scale: raise ValueError("Materially negative profiled information eigenvalue")
    positive=np.maximum(lam,0.)
    # Thresholds refer to normalized Euclidean spectral modes, not pixels.
    counts={str(s):int(np.count_nonzero(positive>=1/s**2)) for s in (100,300,600,1000,3000)}
    return positive,dict(n_nodes=len(lam),numerical_rank=int(np.count_nonzero(lam>scale*1e-10)),
        relative_rank_threshold=1e-10,negative_minimum=float(lam[0]),
        modes_with_curvature_sigma_at_most_ppm=counts,
        limitations="Local profiled information excluding planet prior; stellar/nuisance priors retained. Mode amplitudes use unit Euclidean norm; counts are not independent line detections.")
