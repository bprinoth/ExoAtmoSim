"""Opt-in bounded stellar-only variable projection; unchanged physical model."""
import json
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline
from .native_profile import profile,penalty
from ..observational_telluric_performance import dense_box,kkt

def optimize_bounded(J,ids,c,q,lam,iterations,stage,known=False,tol=.005,extra_precision_rows=None,output=None):
    u=np.log(c); lo=np.log(1e-4); hi=np.log(20.)
    if np.any(u<lo-1e-12) or np.any(u>hi+1e-12): raise ValueError("Initial stellar coefficients outside bounds")
    u=np.clip(u,lo,hi)
    L=penalty(J,lam,int(J.g[ids].sum()))
    if extra_precision_rows is not None: L=sparse.vstack((L,extra_precision_rows),format="csr")
    history=[]; damping=1e-3; status="iteration_limit"
    def save():
        if output is None: return
        tmp=output/"bounded_accepted.tmp"
        with tmp.open("wb") as f: np.savez_compressed(f,stellar_coefficients=np.exp(u),log_columns=q,stellar_knots=J.knots)
        tmp.replace(output/"bounded_accepted.npz")
        (output/"bounded_history.json").write_text(json.dumps(history,indent=2))
    for j in range(iterations+1):
        cost,q,As,Qs,rs=profile(J,ids,u,q,L,known)
        A=sparse.vstack(As,format="csr"); Q=sparse.block_diag(Qs,format="csr")
        def proj(v): return v-Q@(Q.T@v)
        rr=np.r_[proj(np.concatenate(rs)),L@u]
        V=A.T@Q
        H=(A.T@A+L.T@L).toarray()
        for k in range(0,V.shape[1],32):
            B=V[:,k:k+32].toarray(); H-=B@B.T
        H=(H+H.T)/2
        scale=np.sqrt(np.maximum(np.diag(H),1e-8))
        H/=scale[:,None]; H/=scale[None,:]
        def forward(v):
            s=v/scale
            return np.r_[proj(A@s),L@s]
        def adjoint(v):
            m=A.shape[0]
            return np.asarray(A.T@proj(v[:m])+L.T@v[m:]).ravel()/scale
        g=adjoint(rr); lower=(lo-u)*scale; upper=(hi-u)*scale
        probe=np.random.default_rng(42).normal(size=len(u)); exact=adjoint(forward(probe))
        mismatch=float(np.linalg.norm(H@probe-exact)/max(np.linalg.norm(exact),1e-30))
        if mismatch>1e-8: raise RuntimeError("Projected curvature mismatch")
        def quad(damp,trust):
            D=H.copy(); D.flat[::len(u)+1]+=damp
            low=np.maximum(lower,-trust*scale); high=np.minimum(upper,trust*scale)
            v,_,_=dense_box(D,g,low,high)
            f=forward(v)
            pred=float(-2*(rr@f)-f@f)
            err=kkt(v,adjoint(rr+f)+damp*v,low,high)
            if np.any(v<low-1e-8) or np.any(v>high+1e-8): raise RuntimeError("Quadratic bound violation")
            return v,pred,err
        rec=dict(stage=stage,iteration=j,objective=cost,projected_gradient_inf=kkt(np.zeros(len(u)),g,lower,upper),curvature_probe_error=mismatch)
        v,pred,err=quad(0.,np.inf)
        rec.update(undamped_decrease=pred,quadratic_kkt_inf=err,undamped_max_log_step=float(np.max(abs(v/scale))))
        history.append(rec); print(json.dumps(rec),flush=True); save()
        if err<1e-4 and -1e-10<=pred<tol and rec["projected_gradient_inf"]<np.sqrt(tol):
            status="stationarity_verified"; break
        if j==iterations: break
        accepted=False
        for attempt in range(12):
            if attempt or err>=1e-4 or np.max(abs(v/scale))>1. or pred<=0:
                v,pred,err=quad(damping,1.)
            if err>=1e-4 or pred<=0: damping*=10; continue
            trial=np.clip(u+v/scale,lo,hi)
            new,qn,*_=profile(J,ids,trial,q,L,known,False)
            actual=cost-new
            if actual>0 and actual/pred>.1:
                u,q=trial,qn; accepted=True
                rec.update(actual_decrease=actual,predicted_decrease=pred,damping=damping)
                damping=max(1e-10,damping/5 if actual/pred>.75 else damping)
                save(); break
            damping*=10
        if not accepted: status="no_certified_descent_step"; break
    terminal=dict(stage=stage,status=status,objective=cost,minimum_coefficient=float(np.exp(u).min()),
        maximum_coefficient=float(np.exp(u).max()),stationarity=rec,
        stellar_bound_count=int(np.sum((u<=lo+1e-8)|(u>=hi-1e-8))))
    history.append(terminal); print(json.dumps(terminal),flush=True); save()
    return np.exp(u),q,history

def support_atlas(J,ids,c,q,d,out,label):
    from .native_profile import local
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    nights=np.unique(d["seed"][ids]); raw=np.zeros((len(nights),J.n)); projected=raw.copy()
    for i in ids:
        _,r,A,Q=local(J,i,np.log(c),q[i],True)
        j=int(np.flatnonzero(nights==d["seed"][i])[0])
        v=np.asarray(A.power(2).sum(axis=0)).ravel()
        raw[j]+=v; projected[j]+=np.maximum(0,v-np.sum(np.asarray(A.T@Q)**2,axis=1))
    w=np.exp([J.knots[k+1:k+4].mean() for k in range(J.n)])
    x=np.linspace(J.knots[3],J.knots[-4],8*J.n); s=BSpline(J.knots,c,3)(x)
    fig,ax=plt.subplots(4,1,figsize=(15,11),layout="constrained")
    ax[0].plot(np.exp(x),s); ax[0].set_ylabel("Stellar flux, full range")
    ax[1].plot(np.exp(x),s); ax[1].set(ylim=(0,2),ylabel="Stellar flux, zoom")
    for j,n in enumerate(nights):
        ax[2].plot(w,np.maximum(raw[j],1e-30),label=f"Night {n}",lw=.7)
        ax[3].plot(w,np.maximum(projected[j],1e-30),label=f"Night {n}",lw=.7)
    for a,name in zip(ax[2:],("Raw information diagonal","Nuisance-projected diagonal")):
        a.set(yscale="log",ylabel=name); a.legend()
    for a in ax: a.set_xlabel("Stellar rest vacuum nm")
    fig.suptitle(label+" | local support, not posterior uncertainty")
    fig.savefig(out/"stellar_support.png",dpi=160); plt.close(fig)
    total=projected.sum(axis=0); good=total[total>0]; med=float(np.median(good)) if len(good) else 0.
    (out/"stellar_support.json").write_text(json.dumps(dict(coefficients=J.n,zero_support=int(np.sum(total<=0)),
        below_one_percent_median=int(np.sum(total<.01*med)),max_coefficient=float(c.max()),
        max_coefficient_wavelength_nm=float(w[np.argmax(c)]),max_coefficient_projected_support=float(total[np.argmax(c)]),
        median_positive_projected_support=med,limitations="Diagonal only; no pixel or coefficient removed."),indent=2))
