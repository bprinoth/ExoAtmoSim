"""Joint log-coefficient/log-column solver for the native stellar block.

All derivatives of atmosphere use the combined PCHIP convention, including
its dependence on column scaling. The two local nuisance columns per exposure
are eliminated in the damped normal equations. No truth spectra are used.
"""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve


def local_blocks(J,i,u,q):
    c=np.exp(u)
    T=J.transmission(i,q)
    B=J.B[i]
    star=B@c
    A=(J.K@B.multiply(T[:,None]).tocsr()).multiply(c[None,:]).tocsr()
    r=(J.K@(star*T)-J.y[i])*J.w[i]
    A=A.multiply(J.w[i,:,None]).tocsr()
    # Central derivatives of the actual combined optical depth interpolator.
    h=1e-5
    cols=[]
    for k in range(2):
        v=np.zeros(2); v[k]=h
        dt=(J.transmission(i,q+v)-J.transmission(i,q-v))/(2*h)
        cols.append((J.K@(star*dt))*J.w[i])
    return r,A,np.column_stack(cols)


def objective(J,ids,u,q,lam):
    N=int(J.g[ids].sum())
    c=np.exp(u)
    val=0.
    for i in ids:
        r=(J.predict(i,c,q[i])-J.y[i])*J.w[i]
        val+=float(r@r)/N
    # Regularize log coefficients, not arbitrary preconvolved flux.
    val+=lam*np.mean((J.D@u)**2)+1e-10*np.mean(u*u)
    return .5*val


def normal_blocks(J,ids,u,q,lam,known=False):
    N=int(J.g[ids].sum())
    if not N: raise ValueError("No valid data")
    n=J.n
    H=sparse.csr_matrix((n,n)); g=np.zeros(n); blocks=[]
    for i in ids:
        r,A,V=local_blocks(J,i,u,q[i])
        H=H+A.T@A/N
        g+=np.asarray(A.T@r).ravel()/N
        if not known:
            cross=np.asarray(A.T@V)/N
            blocks.append((i,cross,V.T@V/N,V.T@r/N))
    P=lam*(J.D.T@J.D)/(n-2)+sparse.eye(n)*(1e-10/n)
    return (H+P).tocsr(),g+P@u,blocks


def schur_step(H,g,blocks,damping):
    # Diagonal-scaled Levenberg damping. Local atmospheric blocks are 2x2.
    ds=np.maximum(H.diagonal(),1e-12)
    S=H.toarray()
    S.flat[::len(g)+1]+=damping*ds
    rhs=-g.copy(); factors=[]; whitened=[]
    for i,C,L,b in blocks:
        D=L+damping*np.diag(np.maximum(np.diag(L),1e-12))
        Lchol=np.linalg.cholesky(D)
        Z=np.linalg.solve(Lchol,C.T)
        whitened.append(Z)
        invC=np.linalg.solve(Lchol.T,Z)
        invb=np.linalg.solve(D,b)
        rhs+=C@invb
        factors.append((i,invC,invb))
    if whitened:
        Z=np.concatenate(whitened,axis=0)
        S-=Z.T@Z
    S=(S+S.T)*.5
    from scipy.linalg import solve
    du=solve(S,rhs,assume_a="pos")
    dq={i:-b-C@du for i,C,b in factors}
    return du,dq


def optimize_joint(J,ids,c,q,lam,iterations,stage,known=False):
    # Coefficient bounds are deliberately broad and apply to the empirical
    # normalized flux scale, not a stellar template. Bounds on columns are
    # the same broad physical range as the previous solver.
    lo,hi=np.log(1e-4),np.log(20.)
    qlo=np.log([.1,.005]); qhi=np.log([5.,30.])
    u=np.clip(np.log(np.maximum(c,1e-4)),lo,hi)
    q=q.copy()
    damping=1e-3; history=[]
    f=objective(J,ids,u,q,lam)
    status="iteration_limit"
    for j in range(iterations):
        H,g,blocks=normal_blocks(J,ids,u,q,lam,known)
        # Scaled projected gradient: zero outward directions at active bounds.
        gu=np.where(((u<=lo+1e-10)&(g>0))|((u>=hi-1e-10)&(g<0)),0.,g)
        grad=float(np.max(np.abs(gu)/np.sqrt(np.maximum(H.diagonal(),1e-12))))
        for i,C,L,b in blocks:
            b=np.where(((q[i]<=qlo+1e-10)&(b>0))|((q[i]>=qhi-1e-10)&(b<0)),0.,b)
            grad=max(grad,float(np.max(np.abs(b)/np.sqrt(np.maximum(np.diag(L),1e-12)))))
        if grad<1e-7:
            status="gradient_converged"
            break
        accepted=False
        for attempt in range(12):
            try: du,dq=schur_step(H,g,blocks,damping)
            except (np.linalg.LinAlgError,ValueError):
                damping*=10.; continue
            # Limit logarithmic movement, then project to broad bounds.
            mag=max(float(np.max(np.abs(du))),max((float(np.max(np.abs(v))) for v in dq.values()),default=0.))
            alpha=min(1.,1./max(mag,1e-30))
            un=np.clip(u+alpha*du,lo,hi); qn=q.copy()
            for i,v in dq.items(): qn[i]=np.clip(q[i]+alpha*v,qlo,qhi)
            fn=objective(J,ids,un,qn,lam)
            if np.isfinite(fn) and fn<f:
                step=max(float(np.max(np.abs(un-u))),float(np.max(np.abs(qn-q))))
                rel=(f-fn)/max(abs(f),1e-30)
                u,q,f=un,qn,fn
                damping=max(damping/3,1e-10)
                accepted=True
                break
            damping*=10.
        m=J.metrics(ids,np.exp(u),q)
        m.update(stage=stage,iteration=j+1,objective=float(f),scaled_gradient_before_step=grad,
                 damping=float(damping),accepted=accepted,
                 max_log_step=float(step) if accepted else None,
                 relative_objective_change=float(rel) if accepted else None)
        history.append(m)
        import json
        print(json.dumps(m),flush=True)
        if not accepted:
            status="no_descent_step"; break
        if step<1e-6 and rel<1e-9 and grad<1e-5:
            status="step_and_objective_converged"; break
    history.append(dict(stage=stage,status=status,objective=float(f),
        stellar_bound_count=int(np.sum((u<=lo+1e-8)|(u>=hi-1e-8))),
        atmospheric_bound_count=int(np.sum((q[ids]<=qlo+1e-8)|(q[ids]>=qhi-1e-8))) if not known else 0))
    return np.exp(u),q,history
