"""Exact Doppler interpolation and low-rank contraction for joint CC.

Q is orthonormal in whitened pixel space. The numerator uses already
projected data; information is the norm minus the projected coefficients.

Numerical acceleration uses Numba (https://numba.pydata.org/).
The low-rank contraction is the optimized local counterpart of cc_joint.py;
see that module for legacy SYSREM/model-filtering method credits.
"""
import numpy as np
from numba import njit, prange

C = 299792.458

@njit(parallel=True, cache=True)
def kernel(wave, depth, wl, inv_sigma, Q, data, g, berv, weight,
           systemic, kp, offsets, baseline):
    nt, npix = inv_sigma.shape
    rank = Q.shape[2]
    n = len(kp)*len(offsets)
    A = np.zeros(n)
    B = np.zeros(n)
    for i in prange(n):
        k = kp[i//len(offsets)]
        v = offsets[i%len(offsets)]
        coef = np.zeros((npix, rank))
        a = 0.
        norm = 0.
        for t in range(nt):
            if weight[t] == 0:
                continue
            rv = -k*g[t]+systemic+v-berv[t]
            row = np.interp(wl/(1+rv/C), wave, depth)
            for p in range(npix):
                m = -(row[p]-baseline)*weight[t]*inv_sigma[t,p]
                a += m*data[t,p]
                norm += m*m
                for r in range(rank):
                    coef[p,r] += Q[t,p,r]*m
        info = norm-np.sum(coef*coef)
        # Near complete cancellation, explicitly compute the residual norm
        # rather than dividing by a roundoff-dominated difference.
        if info <= 1e-8*norm:
            info = 0.
            for t in range(nt):
                rv = -k*g[t]+systemic+v-berv[t]
                row = np.interp(wl/(1+rv/C), wave, depth)
                for p in range(npix):
                    m = -(row[p]-baseline)*weight[t]*inv_sigma[t,p]
                    for r in range(rank):
                        m -= Q[t,p,r]*coef[p,r]
                    info += m*m
        A[i] = a
        B[i] = info
    return A.reshape((len(kp),len(offsets))), B.reshape((len(kp),len(offsets)))

def order_ab_fast(wave,depth,wl,residual,sigma,B,phi,berv,weight,ecc,omega,
                  systemic,kp,offsets):
    from .cc_joint import project_setup, remove_basis
    wave,depth,wl,residual,sigma,B,phi,berv,weight,kp,offsets = [
        np.ascontiguousarray(x,dtype=np.float64) for x in
        (wave,depth,wl,residual,sigma,B,phi,berv,weight,kp,offsets)]
    if not all(np.isfinite(x).all() for x in (wave,depth,wl,residual,sigma,B,phi,berv,weight,kp,offsets)) or np.any(sigma<=0):
        raise ValueError("Invalid fast CC inputs")
    if len(wave)<2 or np.any(np.diff(wave)<=0) or not len(kp) or not len(offsets):
        raise ValueError("Invalid fast CC axes")
    g=np.cos(phi+omega)+ecc*np.cos(omega)
    corners=np.array([-k*g+systemic+v-berv for k in (kp.min(),kp.max()) for v in (offsets.min(),offsets.max())])
    if wl.min()/(1+corners.max()/C)<wave[0] or wl.max()/(1+corners.min()/C)>wave[-1]:
        raise ValueError("Template does not cover trial Doppler wavelengths")
    Q=project_setup(sigma,B)
    data=remove_basis((residual/sigma).T,Q)
    baseline=np.median(np.interp(wl,wave,depth))
    return kernel(wave,depth,wl,1/sigma,np.ascontiguousarray(Q.transpose(1,0,2)),
                  np.ascontiguousarray(data.T),g,berv,weight,systemic,kp,offsets,baseline)
