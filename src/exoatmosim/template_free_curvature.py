"""Local joint Gauss-Newton information for the free planetary spectrum.

No injection files or spectral templates are accepted. Stellar coordinates
are log flux, planet coordinates ppm. Nuisance priors enter curvature;
detector-only covariance is propagated separately. Dense pilot per order.
"""
import numpy as np
from scipy import sparse
from scipy.linalg import cho_factor, cho_solve
from .empirical_stellar import regularizer
from .joint_stellar_planet import nuisance


def gauge_solve(factor,gauge,rhs):
    """Solve positive definite system on gauge.T x = 0."""
    u=cho_solve(factor,gauge)
    x=cho_solve(factor,rhs)
    return x-u[:,None]*(gauge@x)[None,:]/(gauge@u) if x.ndim==2 else x-u*(gauge@x)/(gauge@u)


def joint_curvature(oot,rows,star,depth,support,stellar_smooth,stellar_anchor,planet_precision):
    ns=len(star); np_=len(depth); n=ns+np_
    if n>11000: raise ValueError("Dense joint pilot limited to 11000 total nodes")
    H=sparse.csr_matrix((n,n)); Vblocks=[]; Wblocks=[]
    gradient=np.zeros(n)
    for r in oot+rows:
        transit="B" in r
        r["delta"]=-r["weight"]*(r["B"]@depth)*1e-6 if transit else np.zeros(len(r["y"]))
        res=nuisance(r,star,1.)
        multiplier=r["factor"]*np.exp(r["X"]@r["q"])/r["sigma"]
        st=r["S"]@star
        pred=st*multiplier*(1+r["delta"])
        As=r["S"].multiply(star[None,:]).multiply((multiplier*(1+r["delta"]))[:,None])
        Ap=r["B"].multiply((-1e-6*r["weight"]*st*multiplier)[:,None]) if transit else sparse.csr_matrix((len(st),np_))
        A=sparse.hstack((As,Ap),format="csr")
        prior=r["prior"]; pen=prior>0
        J=np.vstack((pred[:,None]*r["X"],np.diag(prior)[pen]))
        free=(r["q"]>r["lo"]+1e-7)&(r["q"]<r["hi"]-1e-7)
        J=J[:,free]; m=len(st)
        H+=A.T@A
        gradient+=A.T@res[:m]
        if J.shape[1]:
            U,s,_=np.linalg.svd(J,full_matrices=False)
            Q=U[:,s>s[0]*1e-10] if s[0]>0 else U[:,:0]
            V=np.asarray(A.T@Q[:m])
            gradient-=V@(Q.T@res)
            Vblocks.append(V)
            # Detector noise excludes the nuisance-prior pseudo-observations.
            Wblocks.append(V@Q[m:].T)
    print("  assembling joint projected normal matrix",flush=True)
    K=H.toarray()
    for i in range(0,len(Vblocks),32):
        V=np.concatenate(Vblocks[i:i+32],axis=1)
        K-=V@V.T
    del Vblocks,H
    L=regularizer(ns,stellar_smooth,stellar_anchor)
    Rs=(L.T@L).toarray()
    S=K[:ns,:ns].copy(); S+=Rs
    C=K[:ns,ns:].copy()
    P=K[ns:,ns:].copy()
    fac=cho_factor(S,check_finite=True)
    gauge=np.asarray(support,float); gauge/=gauge.sum()
    U=gauge_solve(fac,gauge,C)
    eff=P-C.T@U; eff=(eff+eff.T)*.5
    R=np.asarray(planet_precision)
    pf=cho_factor(eff+R,check_finite=True)
    cov=cho_solve(pf,np.eye(np_))
    response=cov@eff
    # Influence on planet from profiled joint gradient noise:
    # T = [-U.T, I], and Cov(g) = K - sum(W W.T).
    # Stellar regularization is not random detector noise.
    noise=eff-U.T@Rs@U
    for i in range(0,len(Wblocks),32):
        W=np.concatenate(Wblocks[i:i+32],axis=1)
        Z=W[ns:]-U.T@W[:ns]
        noise-=Z@Z.T
    noise=cov@noise@cov
    # Local stationarity check includes both regularizer gradients.
    gs=gradient[:ns]+Rs@np.log(star)
    gp=gradient[ns:]+R@depth
    us=gauge_solve(fac,gauge,gs)
    reduced=gp-C.T@us
    step=cho_solve(pf,reduced)
    decrease=float(gs@us+reduced@step)
    print(f"  joint undamped predicted decrease={decrease:.9g}",flush=True)
    # Sensitivity to an injected stellar log-flux perturbation, rather than
    # assuming the stellar penalty is an independent noise source.
    stellar_leakage=cov@(U.T@Rs)
    # Local profiled quadratic excluding only the planetary prior. Stellar
    # and exposure nuisance regularization remain part of the profile.
    profile_score=(eff+R)@depth-reduced
    return dict(planet_profile_score=profile_score,stellar_step=-us+U@step,planet_step=-step,information=eff,covariance=cov,response=response,
                detector_noise_covariance=(noise+noise.T)*.5,
                stellar_leakage=stellar_leakage,
                joint_predicted_decrease=decrease,
                conditional_information=P)


def refine_joint(oot,rows,star,depth,support,stellar_smooth,stellar_anchor,R,
                 tol=.0005,iterations=6):
    """Simultaneous gauge-preserving GN polishing with actual cost line search."""
    L=regularizer(len(star),stellar_smooth,stellar_anchor)
    def objective(s,d):
        z=L@np.log(s)
        val=float(z@z+d@R@d)
        for row in oot+rows:
            row["delta"]=-row["weight"]*(row["B"]@d)*1e-6 if "B" in row else np.zeros(len(row["y"]))
            res=nuisance(row,s,1.)
            val+=float(res@res)
        return val
    history=[]
    for i in range(iterations+1):
        result=joint_curvature(oot,rows,star,depth,support,stellar_smooth,stellar_anchor,R)
        ds=result.pop("stellar_step"); dp=result.pop("planet_step")
        pred=result["joint_predicted_decrease"]
        cost=objective(star,depth)
        record=dict(iteration=i,objective=cost,predicted_decrease=pred)
        history.append(record)
        print("  simultaneous",record,flush=True)
        if 0<=pred<tol:
            return star,depth,result,history,True
        if i==iterations: return star,depth,result,history,False
        oldq=[row["q"].copy() for row in oot+rows]
        for k in range(12):
            t=2.**(-k)
            if np.max(np.abs(t*ds))>2: continue
            trial=star*np.exp(t*ds); d=depth+t*dp
            if trial.min()<1e-6 or trial.max()>100 or np.max(np.abs(d))>1e5: continue
            for row,q in zip(oot+rows,oldq): row["q"]=q.copy()
            value=objective(trial,d)
            if value<cost and cost-value>.01*(2*t-t*t)*pred:
                star,depth=trial,d
                record.update(accepted_scale=t,actual_decrease=cost-value)
                break
        else: raise RuntimeError("Simultaneous refinement line search failed")
        del result
