"""NE2: empirical star and exposure-level dry/wet columns on native pixels.

Only N2/N3 observations enter the fit. Known columns are used solely in the
explicit oracle experiment and in post-fit diagnostics. No N1 or truth access.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline, PchipInterpolator
from scipy.sparse.linalg import spsolve
from scipy.optimize import least_squares
from .native_extraction import load_segment
from .observing.native_profile import optimize_profile
from .observing.native_predictive import select_penalty
from .native_campaign import digest
from .observing.native_orders import vacuum
from .observing.native_pixel_forward import C,pixel_edges,forward
from .observing.native_linear import detector_response,stellar_knots
from .observing.native_telluric import load_master
from .observing.conditions import read_observing_conditions


class Joint:
    def __init__(self,edges,R,rv,y,sigma,valid,airmass,master,spacing,os,floor):
        self.fit_throughput=False
        self.edges=edges; self.R=R; self.rv=rv; self.am=airmass
        edges=np.asarray(edges,float)
        if edges.ndim==1:
            self.x,self.K=detector_response(edges,R,os)
            self._operators=None
            lo,hi=edges[0],edges[-1]
        elif edges.ndim==2 and edges.shape==(len(rv),y.shape[1]+1):
            # NaN suffix denotes absent pixels, not artificial wavelength bins.
            counts=np.sum(np.isfinite(edges),axis=1)-1
            if np.any(counts<2): raise ValueError("Too few native pixels")
            present=np.arange(edges.shape[1])[None,:]<=counts[:,None]
            if not np.array_equal(np.isfinite(edges),present): raise ValueError("Invalid edge padding")
            if np.any(valid & (np.arange(y.shape[1])[None,:]>=counts[:,None])): raise ValueError("Padding must be masked")
            # Sentinel used only to deduplicate rows, never for integration.
            unique,inverse=np.unique(np.where(present,edges,0.),axis=0,return_inverse=True)
            lo,hi=float(np.nanmin(edges)),float(np.nanmax(edges))
            sig=1/(R*np.sqrt(8*np.log(2)))
            xlo,xhi=np.log(lo)-9*sig,np.log(hi)+9*sig
            n=int(np.ceil((xhi-xlo)*R*os))+1
            if n>2_000_000: raise ValueError("Split detector segment")
            self.x=np.linspace(xlo,xhi,n)
            self._operators=[]
            for e in unique:
                native=e[e!=0.]
                K=detector_response(native,R,os,model_grid=self.x)[1]
                self._operators.append(sparse.vstack((K,sparse.csr_matrix((y.shape[1]-K.shape[0],n))),format="csr"))
            self._operator_index=inverse
            self.K=None
        else: raise ValueError("Invalid native edge array")
        self.knots=stellar_knots(self.x,rv,spacing)
        self.n=len(self.knots)-4
        self.D=sparse.diags([np.ones(self.n-2),-2*np.ones(self.n-2),np.ones(self.n-2)],[0,1,2],shape=(self.n-2,self.n),format="csr")
        self.norm=float(np.median(y[valid]))
        if not np.isfinite(self.norm) or self.norm<=0: raise ValueError("Invalid scale")
        self.y=np.where(valid,y/self.norm,0.)
        self.g=valid
        self.sig=np.maximum(sigma/self.norm,floor)
        self.floor_count=int(np.sum(valid&(sigma/self.norm<floor)))
        self.w=np.zeros_like(y)
        self.w[valid]=1/self.sig[valid]
        w,d,t,self.ref,_,_=load_master(master,lo-.5,hi+.5)
        self.lw=np.log(w); self.d=d; self.t=t
        # Same PCHIP of combined optical depth as the simulator; do not
        # interpolate dry/wet separately and then sum.
        self.B=[sparse.csr_matrix(BSpline.design_matrix(self.x-np.log1p(v/C),self.knots,3,extrapolate=False)) for v in rv]

    def detector(self,i):
        return self.K if self._operators is None else self._operators[self._operator_index[i]]

    def tau(self,i,q,x=None):
        dry,wet=np.exp(q[:2])
        spline=PchipInterpolator(self.lw,self.am[i]*(dry*self.d+wet*self.t),extrapolate=False)
        z=spline(self.x if x is None else x)
        if not np.isfinite(z).all(): raise ValueError("Atmospheric coverage")
        return np.maximum(z,0.)

    @property
    def nuisance_bounds(self):
        lo=np.log([.1,.005]); hi=np.log([5.,30.])
        if self.fit_throughput:
            lo=np.r_[lo,-10.]; hi=np.r_[hi,10.]
        return lo,hi

    @property
    def nuisance_size(self):
        return 3 if self.fit_throughput else 2

    def transmission(self,i,q):
        # Scalar throughput commutes with the linear detector operator.
        # tau() remains physical optical depth, excluding throughput.
        return np.exp(-self.tau(i,q)+(q[2] if self.fit_throughput else 0.))

    def predict(self,i,c,q):
        return self.detector(i)@((self.B[i]@c)*self.transmission(i,q))

    def linear(self,ids,q,lam):
        n=self.n; H=sparse.csr_matrix((n,n)); rhs=np.zeros(n)
        N=int(self.g[ids].sum())
        if not N: raise ValueError("No valid training samples")
        for i in ids:
            A=self.detector(i)@self.B[i].multiply(self.transmission(i,q[i])[:,None]).tocsr()
            Aw=A.multiply(self.w[i,:,None]).tocsr()
            H=H+Aw.T@Aw; rhs+=Aw.T@(self.y[i]*self.w[i])
        M=H/N+lam*(self.D.T@self.D)/(n-2)+sparse.eye(n)*1e-10
        c=spsolve(M.tocsc(),rhs/N+1e-10)
        if not np.isfinite(c).all(): raise ValueError("Invalid stellar solve")
        return c

    def atmosphere(self,i,c,q,mask=None):
        star=self.B[i]@c
        w=self.w[i] if mask is None else self.w[i]*mask
        def residual(v):
            return (self.detector(i)@(star*self.transmission(i,v))-self.y[i])*w
        result=least_squares(residual,q,bounds=self.nuisance_bounds,
            max_nfev=25,ftol=1e-9,xtol=1e-9,gtol=1e-9)
        if not np.isfinite(result.x).all(): raise ValueError('Invalid atmospheric solution')
        return result.x

    def metrics(self,ids,c,q):
        pred=np.stack([self.predict(i,c,q[i]) for i in ids])
        g=self.g[ids]; r=pred-self.y[ids]
        z=r[g]/self.sig[ids][g]
        return dict(rms_ppm=float(np.sqrt(np.mean(r[g]**2))*1e6),
            max_abs_ppm=float(np.max(np.abs(r[g]))*1e6),
            chi2_per_valid=float(np.mean(z*z)),valid=int(g.sum()))

    def optimize(self,ids,c,q,lam,iterations,stage):
        return optimize_profile(self,ids,c,q,lam,iterations,stage)



def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--campaign",type=Path,required=True)
    p.add_argument("--master",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--seeds",type=int,nargs="+",default=[4,5])
    p.add_argument("--segment",type=int,default=18)
    p.add_argument("--window-nm",type=float,nargs=2,default=[2427,2433.5])
    p.add_argument("--variant",choices=["N2_joint_null","N3_noisy_null"],required=True)
    p.add_argument("--strategy",choices=["known","oot","flat"],required=True)
    p.add_argument("--spacing",type=float,default=1.)
    p.add_argument("--penalty",type=float,default=1e-6)
    p.add_argument("--predictive-penalties",type=float,nargs="+")
    p.add_argument("--oversampling",type=float,default=80.)
    p.add_argument("--sigma-floor",type=float,default=1e-6,help="Normalized flux uncertainty floor for numerical stability")
    p.add_argument("--initial-sigma-floor",type=float,default=0.01)
    p.add_argument("--warm-iterations",type=int,default=15)
    p.add_argument("--iterations",type=int,default=40)
    p.add_argument("--oot-iterations",type=int,default=25)
    a=p.parse_args(argv)
    if a.spacing<=0 or a.penalty<=0 or a.sigma_floor<=0 or min(a.iterations,a.oot_iterations)<1: p.error("Invalid fit settings")
    arrays={k:[] for k in ("y","sigma","valid","rv","am","pwv","weight","seed","exposure")}
    edges=None; R=None; centers=None
    master_hash=digest(a.master)
    for seed in a.seeds:
        root=a.campaign/f"seed_{seed:04d}"
        w,y,s,g,m=load_segment(root,a.variant,a.segment)
        if m["master_sha256"]!=master_hash: raise ValueError("Master hash differs from simulator")
        rv=np.atleast_1d(np.genfromtxt(root/"rv_kms.csv",names=True,delimiter=","))
        cond=read_observing_conditions(root/"observing_conditions.ecsv")
        if len(rv)!=len(y) or len(cond)!=len(y) or not np.array_equal(rv["source_exposure"],m["source_exposures"]) or not np.allclose(rv["mid_jd_utc"],cond["midpoint_jd_utc"],rtol=0,atol=1e-8):
            raise ValueError("Geometry mismatch")
        vac=vacuum(w,m["wavelength_medium"])
        ix=np.flatnonzero((vac>=a.window_nm[0])&(vac<=a.window_nm[1]))
        if len(ix)<8 or np.any(np.diff(ix)!=1): raise ValueError("Invalid window")
        e=vacuum(pixel_edges(w),m["wavelength_medium"])[ix[0]:ix[-1]+2]
        if edges is None: edges=e; R=float(m["resolution"]); centers=vac[ix]
        elif not np.array_equal(e,edges) or R!=float(m["resolution"]): raise ValueError("Common grid required")
        for k,v in dict(y=y[:,ix],sigma=s[:,ix],valid=g[:,ix],rv=rv["rvstar_observer_kms"],
                am=np.asarray(cond["airmass"]),pwv=np.asarray(cond["pwv_mm"]),weight=rv["transit_weight"],
                seed=np.full(len(y),seed),exposure=rv["source_exposure"]).items(): arrays[k].append(v)
    d={k:np.concatenate(v) for k,v in arrays.items()}
    J=Joint(edges,R,d["rv"],d["y"],d["sigma"],d["valid"],d["am"],a.master,a.spacing,a.oversampling,a.sigma_floor)
    ids=np.arange(len(d["rv"])); oot=ids[d["weight"]==0]; it=ids[d["weight"]>0]
    if not len(oot) or not len(it): raise ValueError("Need OOT and in-transit")
    q=np.zeros((len(ids),2)); c=np.ones(J.n); history=[]
    a.output.mkdir(parents=True,exist_ok=False)
    if a.predictive_penalties is not None and (a.strategy!="oot" or min(a.predictive_penalties)<=0): p.error("Predictive selection requires OOT strategy and positive penalties")
    if a.strategy=="known":
        q[:,1]=np.log(d["pwv"]/J.ref)
        c,q,h=optimize_profile(J,ids,c,q,a.penalty,a.iterations,'known',known=True)
        history+=h
    else:
        if a.strategy=="oot" and a.predictive_penalties is not None:
            a.penalty,c,q,selection=select_penalty(J,d["seed"],d["exposure"],d["weight"],
                a.predictive_penalties,a.iterations,a.warm_iterations,a.initial_sigma_floor,
                diagnostics_path=a.output/'candidate_diagnostics.json')
            (a.output/"predictive_selection.json").write_text(json.dumps(selection,indent=2))
            c,q,h=J.optimize(oot,c,q,a.penalty,a.oot_iterations,"oot")
            history+=h
            np.savez_compressed(a.output/"oot_fit.npz",coefficients=c,knots=J.knots,ids=oot,log_columns=q[oot])
        elif a.strategy=="oot":
            target=J.w.copy()
            original_sig=J.sig.copy()
            J.sig=np.maximum(original_sig,a.initial_sigma_floor)
            J.w[J.g]=1/J.sig[J.g]
            c,q,h=J.optimize(oot,c,q,max(a.penalty,1e-4),a.warm_iterations,"oot_stabilized")
            history+=h
            J.sig=np.maximum(original_sig,max(a.sigma_floor,a.initial_sigma_floor*.1))
            J.w[J.g]=1/J.sig[J.g]
            c,q,h=J.optimize(oot,c,q,max(a.penalty,1e-6),a.warm_iterations,"oot_intermediate")
            history+=h
            J.sig=original_sig; J.w=target
            c,q,h=J.optimize(oot,c,q,a.penalty,a.oot_iterations,"oot")
            history+=h
            np.savez_compressed(a.output/"oot_fit.npz",coefficients=c,knots=J.knots,ids=oot,log_columns=q[oot])
            for i in it: q[i]=J.atmosphere(i,c,q[i])
            c0=c.copy()
            # OOT-only star prediction, conditional atmosphere fitted on each IT exposure.
            (a.output/"oot_summary.json").write_text(json.dumps(dict(oot=J.metrics(oot,c0,q),in_transit_conditional=J.metrics(it,c0,q)),indent=2))
        c,q,h=J.optimize(ids,c,q,a.penalty,a.iterations,"all")
        history+=h
    pred=np.stack([J.predict(i,c,q[i]) for i in ids])
    fn=BSpline(J.knots,c,3,extrapolate=False)
    rest=np.linspace(J.knots[3],J.knots[-4],3*J.n)
    # Verify sparse prediction against direct native forward reference for
    # a small fixed subset. Never evaluate against intrinsic generating truth.
    check=np.unique(np.linspace(0,len(ids)-1,12,dtype=int))
    delta=[]
    if np.min(fn(rest))>=0:
        for i in check:
            ref=forward(edges,fn,lambda x:J.tau(i,q[i],x),rv_star=d["rv"][i],resolution=R,oversampling=160)
            delta.append((pred[i]-ref)*1e6)
    op=None if not delta else dict(rms_ppm=float(np.sqrt(np.mean(np.asarray(delta)**2))),max_abs_ppm=float(np.max(np.abs(delta))))
    dry,wet=np.exp(q).T; pwv=wet*J.ref
    report=dict(strategy=a.strategy,variant=a.variant,exposures=len(ids),oot_exposures=len(oot),in_transit_exposures=len(it),
        pixels=len(centers),normalization=J.norm,spacing_kms=a.spacing,penalty=a.penalty,sigma_floor=a.sigma_floor,
        floored_valid_samples=J.floor_count,all=J.metrics(ids,c,q),oot=J.metrics(oot,c,q),in_transit=J.metrics(it,c,q),
        sparse_vs_reference=op,minimum_stellar_flux=float(np.min(fn(rest))),
        pwv_rmse_mm=float(np.sqrt(np.mean((pwv-d["pwv"])**2))),dry_scale_rmse=float(np.sqrt(np.mean((dry-1)**2))),
        history=history,solver='native_variable_projection_preconditioned_LSMR',convergence_status=history[-1].get('status'),limitations="Profiled penalized Gauss-Newton fit; no posterior. Broad coefficient and atmospheric bounds; poorly constrained modes remain prior dependent. Regularization fixed or selected on disjoint OOT holdouts; see predictive_selection.json if present. Same atmosphere library as generator. In-sample metrics, not blind predictive accuracy. Sigma floor changes simulated likelihood for very dark pixels. Fixed common grid; no planet fitted.")
    np.savez_compressed(a.output/"joint_fit.npz",wavelength_nm=centers,edges_nm=edges,
        rest_wavelength_nm=np.exp(rest),stellar_flux=fn(rest),knots=J.knots,coefficients=c,
        predicted=pred,observed=J.y,valid=J.g,sigma_effective=J.sig,normalization=J.norm,
        residual_ppm=(pred-J.y)*1e6,exposure_seed=d["seed"],source_exposure=d["exposure"],transit_weight=d["weight"],
        pwv_mm=pwv,dry_scale=dry,pwv_reference_mm=d["pwv"],log_columns=q)
    (a.output/"summary.json").write_text(json.dumps(report,indent=2))
    print(json.dumps({k:v for k,v in report.items() if k!="history"}),flush=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(4,1,figsize=(12,10),layout="constrained")
    ax[0].plot(np.exp(rest),fn(rest)); ax[0].set(xlabel="Rest vacuum nm",ylabel="Stellar flux")
    i=it[len(it)//2]
    ax[1].plot(centers,J.y[i],label="Observed"); ax[1].plot(centers,pred[i],ls="--",label="Model"); ax[1].legend()
    ax[2].plot(centers,(pred[i]-J.y[i])*1e6); ax[2].set(ylabel="Residual ppm",xlabel="Detector vacuum nm")
    ax[3].plot(ids,d["pwv"],label="Reference (scoring only)"); ax[3].plot(ids,pwv,label="Inferred"); ax[3].legend(); ax[3].set(ylabel="PWV mm",xlabel="Exposure index")
    fig.savefig(a.output/"joint_fit.png",dpi=150); plt.close(fig)


if __name__=="__main__": main()
