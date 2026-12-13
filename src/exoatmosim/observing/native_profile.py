"""Native adaptation of the TF variable-projection solver in PR #29.

Atmospheric nuisance parameters are reprofiled at every trial; the stellar
step is solved in projected, right-preconditioned least-squares coordinates.
The detector operator and combined PCHIP optical depth are unchanged.
"""
import numpy as np
from scipy import sparse
from scipy.optimize import least_squares
from scipy.linalg import cholesky_banded, solve_banded
from scipy.sparse.linalg import LinearOperator, lsmr
import json


def local(J,i,u,q,fit=True):
    c=np.exp(u)
    star=J.B[i]@c
    g=J.g[i]
    w=J.w[i,g]
    y=J.y[i,g]
    K=J.detector(i)[g]
    def residual(v):
        return (K@(star*J.transmission(i,v))-y)*w
    def jac(v):
        h=1e-5
        cols=[]
        for k in range(len(v)):
            z=np.zeros(len(v)); z[k]=h
            t=J.transmission(i,v) if k==2 else (J.transmission(i,v+z)-J.transmission(i,v-z))/(2*h)
            cols.append((K@(star*t))*w)
        return np.column_stack(cols)
    if fit:
        ans=least_squares(residual,q,jac=jac,bounds=J.nuisance_bounds,
             x_scale="jac",ftol=1e-10,xtol=1e-10,gtol=1e-8,max_nfev=100)
        if not ans.success: raise RuntimeError(f"Exposure {i} nuisance fit: {ans.message}")
        q=ans.x
        if J.fit_throughput and min(q[2]-J.nuisance_bounds[0][2],J.nuisance_bounds[1][2]-q[2])<1e-7:
            raise RuntimeError("Scalar throughput at numerical bound")
    r=residual(q)
    A=(K@J.B[i].multiply(J.transmission(i,q)[:,None]).tocsr()).multiply(c[None,:]).multiply(w[:,None]).tocsr()
    if fit:
        V=jac(q)
        lo,hi=J.nuisance_bounds
        free=(q>lo+1e-7)&(q<hi-1e-7)
        V=V[:,free]
        if V.shape[1]:
            U,s,_=np.linalg.svd(V,full_matrices=False)
            Q=U[:,s>max(s[0]*1e-10,1e-12)]
        else: Q=np.empty((len(r),0))
    else: Q=np.empty((len(r),0))
    return q,r,A,Q


def penalty(J,lam,N):
    L=sparse.vstack((np.sqrt(N*lam/(J.n-2))*J.D,
        sparse.eye(J.n)*np.sqrt(N*1e-10/J.n)),format="csr")
    if J.fit_throughput:
        # Exact stellar scale gauge: mean(log c)=0 is reachable by
        # rescaling all throughputs, without changing any detector flux.
        # Explicit gauge curvature avoids a near-singular stellar Schur block.
        L=sparse.vstack((L,sparse.csr_matrix(np.full((1,J.n),np.sqrt(N)/J.n))),format="csr")
    return L


def profile(J,ids,u,q,L,known=False,design=True):
    q=q.copy(); cost=float(np.sum((L@u)**2))
    As=[]; Qs=[]; rs=[]
    for i in ids:
        if design:
            q[i],r,A,Q=local(J,i,u,q[i],not known)
            As.append(A); Qs.append(sparse.csr_matrix(Q)); rs.append(r)
        else:
            if not known:
                q[i],r,_,_=local(J,i,u,q[i],True)
            else:
                g=J.g[i]; r=(J.predict(i,np.exp(u),q[i])-J.y[i])[g]*J.w[i,g]
        cost+=float(r@r)
    return cost,q,As,Qs,rs


def projected_operator(As,Qs,rs,L,u,damping):
    A=sparse.vstack(As,format="csr"); AT=A.T.tocsr()
    Q=sparse.block_diag(Qs,format="csr"); QT=Q.T.tocsr()
    def project(v): return v-Q@(QT@v)
    # The dense mean-gauge row stays in the exact operator and objective,
    # but omit it from the banded preconditioner to preserve sparsity.
    # Dense continuum rows belong to the exact operator, not its banded metric.
    Lpre=L[np.diff(L.indptr)<L.shape[1]//2] if L.shape[1]>8 else L
    H=(AT@A+Lpre.T@Lpre).tocsr()
    D=sparse.diags(np.sqrt(damping*np.maximum(H.diagonal(),1e-12)))
    H=H+D.T@D
    coo=H.tocoo()
    bw=int(np.max(np.abs(coo.row-coo.col)))
    n=H.shape[0]
    upper=np.zeros((bw+1,n))
    for k in range(bw+1): upper[bw-k,k:]=H.diagonal(k)
    R=cholesky_banded(upper,lower=False)
    RT=np.zeros_like(R)
    for k in range(bw+1): RT[k,:n-k]=R[bw-k,k:]
    def unscale(v): return solve_banded((0,bw),R,v,check_finite=False)
    def adj(v): return solve_banded((bw,0),RT,v,check_finite=False)
    m=A.shape[0]; l=L.shape[0]
    def mv(v):
        z=unscale(v)
        return np.r_[project(A@z),L@z,D@z]
    def rm(v):
        return adj(AT@project(v[:m])+L.T@v[m:m+l]+D.T@v[m+l:])
    op=LinearOperator((m+l+n,n),matvec=mv,rmatvec=rm,dtype=float)
    r=np.r_[project(np.concatenate(rs)),L@u,np.zeros(n)]
    return op,r,unscale


def stationarity(As,Qs,rs,L,u,tol=.005):
    """Undamped local quadratic decrease; independent of step damping.

    A tiny negative decrease can arise from roundoff, but a failed linear
    solve or large projected gradient is not evidence of stationarity.
    """
    op,r,unscale=projected_operator(As,Qs,rs,L,u,0.)
    check=lsmr(op,-r,atol=1e-12,btol=1e-12,maxiter=max(4000,6*len(u)))
    z=op@check[0]
    decrease=float(-2*(r@z)-z@z)
    gradient=float(np.linalg.norm(op.rmatvec(r),ord=np.inf))
    diag=dict(undamped_decrease=decrease,undamped_lsmr_status=int(check[1]),
        undamped_lsmr_iterations=int(check[2]),preconditioned_gradient_inf=gradient,
        undamped_max_log_step=float(np.max(np.abs(unscale(check[0])))))
    ok=check[1] in (0,1,2,4,5) and -1e-10<=decrease<tol and gradient<np.sqrt(tol)
    return ok,diag


def optimize_profile(J,ids,c,q,lam,iterations,stage,known=False,tol=.005,extra_precision_rows=None):
    u=np.log(np.maximum(c,1e-8))
    N=int(J.g[ids].sum())
    L=penalty(J,lam,N)
    if extra_precision_rows is not None:
        L=sparse.vstack((L,extra_precision_rows),format="csr")
    damping=1e-3; history=[]; status="iteration_limit"; certificate={}; attempts=[]
    for j in range(iterations):
        cost,q,As,Qs,rs=profile(J,ids,u,q,L,known)
        if J.fit_throughput and not known:
            shift=float(u.mean())
            lo,hi=J.nuisance_bounds
            if np.all((q[:,2]+shift>lo[2])&(q[:,2]+shift<hi[2])) and np.all((u-shift>np.log(1e-4))&(u-shift<np.log(20.))):
                u=u-shift; q[:,2]+=shift
                cost,q,As,Qs,rs=profile(J,ids,u,q,L,known)
        accepted=False; attempts=[]
        for attempt in range(14):
            try:
                op,r,unscale=projected_operator(As,Qs,rs,L,u,damping)
                sol=lsmr(op,-r,atol=1e-9,btol=1e-9,maxiter=max(2000,3*len(u)))
            except np.linalg.LinAlgError:
                damping*=10; continue
            if sol[1] not in (0,1,2,4,5): damping*=10; continue
            step=unscale(sol[0])
            trial=u+step
            if np.max(np.abs(step))>1. or trial.min()<np.log(1e-4) or trial.max()>np.log(20.):
                attempts.append(dict(reason="step_or_bounds",damping=damping,maximum_log_step=float(np.max(np.abs(step))),trial_min=float(np.exp(np.clip(trial.min(),-700,700))),trial_max=float(np.exp(np.clip(trial.max(),-700,700)))))
                damping*=10; continue
            v=op@sol[0]
            predicted=float(-2*(r@v)-v@v)
            # If tiny decrease, certify using undamped projected system.
            if predicted<tol:
                ok,certificate=stationarity(As,Qs,rs,L,u,tol=tol)
                if ok:
                    status="stationarity_verified"; break
            new,qn,_,_,_=profile(J,ids,trial,q,L,known,False)
            decrease=cost-new
            ratio=decrease/predicted if predicted>0 else -np.inf
            if decrease>=0 and ratio>.1:
                u,q=trial,qn; accepted=True
                if ratio>.75: damping=max(1e-10,damping/5)
                elif ratio<.25: damping*=2
                m=J.metrics(ids,np.exp(u),q)
                m.update(stage=stage,iteration=j+1,objective=new,decrease=decrease,
                    predicted=predicted,ratio=ratio,damping=damping,lsmr_iterations=int(sol[2]),
                    maximum_log_step=float(np.max(np.abs(step))))
                history.append(m); print(json.dumps(m),flush=True)
                break
            attempts.append(dict(reason="objective_ratio",damping=damping,predicted=predicted,decrease=decrease,ratio=float(ratio) if np.isfinite(ratio) else None))
            damping*=10
        if status=="stationarity_verified": break
        if not accepted:
            ok,certificate=stationarity(As,Qs,rs,L,u,tol=tol)
            status="stationarity_verified" if ok else "no_descent_step"
            break
    # Recheck at the final accepted point, including iteration-limit exits.
    cost,q,As,Qs,rs=profile(J,ids,u,q,L,known)
    ok,certificate=stationarity(As,Qs,rs,L,u,tol=tol)
    if ok: status="stationarity_verified"
    elif status=="stationarity_verified": status="stationarity_recheck_failed"
    terminal=dict(stage=stage,status=status,objective=cost,
        minimum_coefficient=float(np.exp(u).min()),maximum_coefficient=float(np.exp(u).max()),
        stationarity=certificate,rejected_attempts=attempts)
    history.append(terminal)
    print(json.dumps(terminal),flush=True)
    return np.exp(u),q,history
