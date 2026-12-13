"""Native joint local information, in log stellar and 1000 ppm planet units.

Signed planet depths; no planetary template. Dense per-window pilot.
Atmospheric nuisance projection follows native_profile / TF curvature.
"""
import numpy as np
from scipy import sparse
from scipy.linalg import cho_factor, cho_solve
from scipy.interpolate import BSpline
from scipy.optimize import least_squares
from .native_linear import stellar_knots
from .native_pixel_forward import C

UNIT=1e-3


def planet_basis(J,rv,weight,spacing):
    knots=stellar_knots(J.x,rv[weight>0],spacing)
    n=len(knots)-4
    def basis(i):
        if weight[i]==0:
            return sparse.csr_matrix((len(J.x),n))
        return sparse.csr_matrix(BSpline.design_matrix(J.x-np.log1p(rv[i]/C),knots,3,extrapolate=False))
    return knots,basis


def row(J,i,u,d,q,B,w,design=True):
    c=np.exp(u)
    star=J.B[i]@c
    factor=1-UNIT*w*(B@d)
    if np.min(factor)<=0: raise ValueError("Nonpositive planet transmission")
    base=star*factor
    g=J.g[i]; wt=J.w[i,g]; K=J.detector(i)[g]; y=J.y[i,g]
    def residual(v):
        return (K@(base*J.transmission(i,v))-y)*wt
    def jac(v):
        h=1e-5
        cols=[]
        for k,z in enumerate(np.eye(len(v))):
            t=J.transmission(i,v) if k==2 else (J.transmission(i,v+h*z)-J.transmission(i,v-h*z))/(2*h)
            cols.append((K@(base*t))*wt)
        return np.column_stack(cols)
    lo,hi=J.nuisance_bounds
    ans=least_squares(residual,q,jac=jac,bounds=(lo,hi),x_scale="jac",
        ftol=1e-10,xtol=1e-10,gtol=1e-8,max_nfev=100)
    if not ans.success: raise RuntimeError(f"Atmosphere {i}: {ans.message}")
    q=ans.x; r=ans.fun
    if J.fit_throughput and min(q[2]-lo[2],hi[2]-q[2])<1e-7:
        raise RuntimeError("Scalar throughput at numerical bound")
    if not design: return q,r,None,None
    T=J.transmission(i,q)
    As=(K@J.B[i].multiply((T*factor)[:,None]).tocsr()).multiply(c[None,:])
    Ap=K@B.multiply((-UNIT*w*star*T)[:,None]).tocsr()
    A=sparse.hstack((As,Ap),format="csr").multiply(wt[:,None]).tocsr()
    V=jac(q)[:,(q>lo+1e-7)&(q<hi-1e-7)]
    if V.shape[1]:
        U,s,_=np.linalg.svd(V,full_matrices=False)
        Q=U[:,s>max(1e-12,s[0]*1e-10)]
    else: Q=np.empty((len(r),0))
    return q,r,A,Q


def assemble(J,u,d,q,basis,weight,design=True,ids=None):
    n=len(u)+len(d); H=sparse.csr_matrix((n,n)); grad=np.zeros(n)
    q=q.copy(); cost=0.; cross=[]; noise=sparse.csr_matrix((n,n)); corrections=[]
    # Effective uncertainties may be floored; propagate the actual supplied
    # detector sigma separately from the weighting model.
    for i in (range(len(weight)) if ids is None else ids):
        q[i],r,A,Q=row(J,i,u,d,q[i],basis(i),weight[i],design)
        cost+=float(r@r)
        if not design: continue
        H+=A.T@A
        V=np.asarray(A.T@Q)
        grad+=np.asarray(A.T@r).ravel()-V@(Q.T@r)
        cross.append(V)
        if hasattr(J,"raw_sigma"):
            ratio=(J.raw_sigma[i,J.g[i]]*J.w[i,J.g[i]])**2
        else: ratio=np.ones(len(r))
        # Cov(A^T P r) = A^T P diag(ratio) P A.
        noise+=A.T@A.multiply(ratio[:,None]).tocsr()
        W=np.asarray(A.T@(ratio[:,None]*Q))
        corrections.append((V,W,Q.T@(ratio[:,None]*Q)))
    if not design: return cost,q,None,None,None
    H=H.toarray(); noise=noise.toarray()
    for k in range(0,len(cross),32):
        V=np.concatenate(cross[k:k+32],axis=1)
        H-=V@V.T
        W=np.concatenate([v[1] for v in corrections[k:k+32]],axis=1)
        noise-=W@V.T+V@W.T
        Z=np.concatenate([v[0]@np.linalg.cholesky(v[2]+np.eye(v[2].shape[0])*1e-15) for v in corrections[k:k+32]],axis=1)
        noise+=Z@Z.T
    return cost,q,(H+H.T)/2,grad,(noise+noise.T)/2


def information(H,R,noise,ns):
    """Same Schur convention as TF curvature; distinguish prior and noise."""
    S=H[:ns,:ns]+R[:ns,:ns]
    X=H[:ns,ns:]
    U=cho_solve(cho_factor(S),X)
    E=H[ns:,ns:]-X.T@U; E=(E+E.T)/2
    P=R[ns:,ns:]
    cov=cho_solve(cho_factor(E+P),np.eye(len(P)))
    T=np.hstack((-U.T,np.eye(len(P))))
    nc=cov@(T@noise@T.T)@cov
    response=cov@E
    leakage=cov@U.T@R[:ns,:ns]
    scov=cho_solve(cho_factor(S),np.eye(ns))
    return dict(information=E,conditional_information=H[ns:,ns:],covariance=cov,
        detector_noise_covariance=(nc+nc.T)/2,response=response,
        stellar_leakage=leakage,stellar_information=H[:ns,:ns],
        stellar_only_covariance=scov,stellar_only_response=scov@H[:ns,:ns],
        stellar_joint_covariance=scov+U@cov@U.T)


def conditional_planet_start(J,c,d,q,basis,weight,R,ids=None,iterations=5):
    """Warm start only: profile atmosphere and update planet at fixed OOT star.

    The same joint objective is used; final refinement frees all coefficients.
    """
    u=np.log(c); ns=len(u); history=[]
    for j in range(iterations):
        cost,q,H,g,_=assemble(J,u,d,q,basis,weight,ids=ids)
        z=np.r_[u,d]; cost+=float(z@R@z)
        grad=(g+R@z)[ns:]
        M=(H+R)[ns:,ns:]
        step=-cho_solve(cho_factor(M),grad)
        predicted=float(-grad@step)
        rec=dict(iteration=j,objective=cost,predicted_decrease=predicted)
        history.append(rec)
        if predicted<=1e-10: break
        for k in range(12):
            a=2.**(-k); v=d+a*step
            if np.max(np.abs(v))>100: continue
            trial,qn,_,_,_=assemble(J,u,v,q,basis,weight,False,ids=ids)
            zz=np.r_[u,v]; trial+=float(zz@R@zz)
            if trial<cost:
                d,q=v,qn
                rec.update(actual_decrease=cost-trial,accepted_scale=a)
                break
        else: break
        print(dict(stage="conditional_planet_start",**rec),flush=True)
    return d,q,history


def damping_scale(M,ns):
    """Floor the numerical metric separately in each parameter block.

    Weakly observed padded coefficients must not be almost undamped merely
    because their own curvature is tiny. Does not enter the objective.
    """
    diag=np.maximum(np.diag(M),1e-12)
    out=diag.copy()
    for block in (slice(0,ns),slice(ns,None)):
        x=diag[block]
        out[block]=np.maximum(x,1e-4*np.median(x))
    return np.sqrt(out)


def refine(J,c,d,q,basis,weight,R,iterations=12,tol=.005,ids=None):
    """Adaptive diagonal damping; certify and report undamped information."""
    u=np.log(c); ns=len(u); history=[]; status="iteration_limit"
    damping=0.
    for j in range(iterations+1):
        cost,q,H,g,noise=assemble(J,u,d,q,basis,weight,ids=ids)
        z=np.r_[u,d]; cost+=float(z@R@z); grad=g+R@z
        M=H+R
        scale=damping_scale(M,ns)
        scaled=M/scale[:,None]/scale[None,:]
        gg=grad/scale
        step=-cho_solve(cho_factor(scaled),gg)/scale
        decrease=float(-grad@step)
        rec=dict(iteration=j,objective=cost,undamped_decrease=decrease,
            stellar_min=float(np.exp(u).min()),stellar_max=float(np.exp(u).max()),
            planet_max_abs=float(np.max(np.abs(d))),
            undamped_stellar_step=float(np.max(np.abs(step[:ns]))),
            undamped_planet_step=float(np.max(np.abs(step[ns:]))),
            stellar_min_index=int(np.argmin(u)),stellar_max_index=int(np.argmax(u)),
            largest_stellar_step_index=int(np.argmax(np.abs(step[:ns]))),
            rejected_attempts=[])
        history.append(rec); print(rec,flush=True)
        if 0<=decrease<tol:
            status="stationarity_verified"; break
        if j==iterations: break
        for k in range(24):
            try:
                step=-cho_solve(cho_factor(scaled+damping*np.eye(len(z))),gg)/scale
            except np.linalg.LinAlgError:
                damping=max(1e-8,damping*10); continue
            v=z+step
            predicted=float(-2*grad@step-step@M@step)
            reason=None
            if np.max(np.abs(step[:ns]))>1 or v[:ns].min()<np.log(1e-4) or v[:ns].max()>np.log(20):
                reason="stellar_step_or_bounds"
            elif np.max(np.abs(v[ns:]))>100:
                reason="planet_bounds"
            elif not np.isfinite(predicted) or predicted<=0:
                reason="invalid_prediction"
            else:
                trial,qn,_,_,_=assemble(J,v[:ns],v[ns:],q,basis,weight,False,ids=ids)
                trial+=float(v@R@v)
                actual=cost-trial
                ratio=actual/predicted
                if actual>0 and ratio>.1:
                    u,d,q=v[:ns],v[ns:],qn
                    rec.update(accepted_damping=damping,actual_decrease=actual,
                        predicted_decrease=predicted,ratio=ratio)
                    if ratio>.75: damping/=5
                    elif ratio<.25: damping*=2
                    if damping<1e-12: damping=0.
                    print(rec,flush=True)
                    break
                reason="objective_ratio"
            rec["rejected_attempts"].append(dict(reason=reason,damping=damping,
                stellar_step=float(np.max(np.abs(step[:ns]))),
                planet_trial_max=float(np.max(np.abs(v[ns:])))))
            damping=max(1e-8,damping*10)
        else:
            status="no_descent_step"; print(rec,flush=True); break
        if len(history)>=6:
            recent=history[-5:]
            if all(x.get("accepted_damping",0)>1 and
                   x.get("actual_decrease",0)<.005*x["undamped_decrease"]
                   for x in recent):
                # Stop at the next assembled point, not at stale curvature.
                cost,q,H,g,noise=assemble(J,u,d,q,basis,weight,ids=ids)
                status="stagnation"; break
    return np.exp(u),d,q,information(H,R,noise,ns),history,status
