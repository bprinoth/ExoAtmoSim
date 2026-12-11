"""Fixed-local spectral likelihood in unregularized score coordinates.

All coefficient vectors in units of 1000 ppm. This is a local compressed
sampling likelihood, not an extraction posterior or a detector likelihood.
"""
import numpy as np
from scipy.linalg import eigh, cho_factor, cho_solve


def sym(a):
    return (a+a.T)/2


def score_coordinates(depth, E, P, noise, response):
    """Undo only the planetary regularization, not stellar nuisance profiling."""
    d=np.asarray(depth,float); E=np.asarray(E,float); P=np.asarray(P,float)
    N=np.asarray(noise,float); A=np.asarray(response,float)
    n=len(d)
    if d.shape!=(n,) or any(x.shape!=(n,n) for x in (E,P,N,A)):
        raise ValueError("Coefficient or matrix dimension mismatch")
    if not all(np.isfinite(x).all() for x in (d,E,P,N,A)):
        raise ValueError("Nonfinite extraction product")
    M=sym(E+P)
    cho_factor(M)
    np.testing.assert_allclose(M@A,E,rtol=1e-6,atol=1e-8*max(1.,np.max(abs(E))))
    return M@d,sym(M@N@M.T),M


class ScoreLikelihood:
    """Fixed score-space whitening. Discard low noise modes once, not per prior."""
    def __init__(self,G,cutoff=1e-8):
        if not 0<cutoff<1: raise ValueError("Invalid cutoff")
        e,U=eigh(sym(np.asarray(G,float)))
        if e[-1]<=0 or e[0]<-1e-8*e[-1]: raise ValueError("Invalid score covariance")
        keep=e>cutoff*e[-1]
        self.W=U[:,keep].T/np.sqrt(e[keep])[:,None]
        self.rank=int(keep.sum())
        self.cutoff=cutoff

    def chi2(self,score,E,model):
        r=self.W@(score-E@model)
        return float(r@r)

    def delta_chi2(self,score,E,models,reference):
        # Difference of quadratic forms without subtracting large constants.
        r=self.W@(score-E@reference)
        h=self.W@E@(np.asarray(models)-reference[:,None])
        return np.sum(h*h,axis=0)-2*r@h

    def fit_linear(self,score,E,design):
        X=self.W@E@design
        y=self.W@score
        beta,_,rank,_=np.linalg.lstsq(X,y,rcond=None)
        if rank!=X.shape[1]: raise ValueError("Unidentifiable linear model")
        cov=cho_solve(cho_factor(X.T@X),np.eye(rank))
        return beta,cov


def transport(score,E,P,G):
    """Construct an alternative extraction under exactly frozen information."""
    M=sym(E+P)
    f=cho_factor(M)
    A=cho_solve(f,E)
    d=cho_solve(f,score)
    inv=cho_solve(f,np.eye(len(E)))
    N=sym(inv@G@inv.T)
    return d,A,N
