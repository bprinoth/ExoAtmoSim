"""REAL05 screening: fixed REAL04 shared spectra, training-only night parameters.

Conditional tests, not joint stellar refits. No planet, no reserved test use.
"""
import argparse,json,time,os
from pathlib import Path
import numpy as np
from scipy.interpolate import BSpline,PchipInterpolator,CubicSpline
from scipy.optimize import least_squares
from scipy.signal import fftconvolve
from scipy.ndimage import gaussian_filter1d
from .observational_real04 import inputs,BlazeModel
from .observational_extract import sha
from .observational_overnight import atomic,read
from .observing.native_pixel_forward import C
from .observing.native_stable_integral import pixel_average
from .observational_calibration_screen import SQ

# RV km/s, wing fraction, asymmetric displacement in core sigma units,
# dry/wet shifts km/s, extra dry/wet Gaussian broadening km/s.
NAMES=["rv","wing","asym","dry_shift","wet_shift","dry_width","wet_width"]
LO=np.array([-1.,0.,-1.,-.6,-.6,0.,0.])
HI=np.array([1.,.35,1.,.6,.6,1.,1.])
GRID={"P00":[], "RV01":[0], "RV02":[0], "LSF01":[1],
      "LSF02":[1,2], "TEL01":[3,4], "TEL02":[5,6],
      "JOINT01":[0,1,2], "JOINT02":[0,1,2,3,4,5,6]}

class Screen:
    def __init__(self,M,z,coeff):
        self.M=M
        self.star=BSpline(M.sk,coeff,3,extrapolate=False)
        self.dry=PchipInterpolator(M.x,M.base_d*np.exp(M.T@z[M.ns:M.ns+M.nt0]),extrapolate=False)
        self.wet=PchipInterpolator(M.x,M.base_w*np.exp(M.T@z[M.ns+M.nt0:]),extrapolate=False)
        # Model grid has padding; clip only outer quadrature points, never data.
    def prediction(self,i,q,p,rv_extra=0.):
        M=self.M; x=M.x
        rv=M.d["rv"][i]+p[0]+rv_extra
        s=self.star(np.clip(x-np.log1p(rv/C),M.sk[3],M.sk[-4]))
        td=np.maximum(self.dry(np.clip(x-p[3]/C,x[0],x[-1])),0.)
        tw=np.maximum(self.wet(np.clip(x-p[4]/C,x[0],x[-1])),0.)
        if p[5]>.0001: td=gaussian_filter1d(td,p[5]/(C*M.dx))
        if p[6]>.0001: tw=gaussian_filter1d(tw,p[6]/(C*M.dx))
        f=s*np.exp(q[2:M.nq]@M.poly-M.am[i]*(np.exp(q[0])*td+np.exp(q[1])*tw))
        R=M.R0*np.exp(q[-1]); sig=1/(R*SQ)
        # Positive centered two-Gaussian mixture. R refers to core.
        wing=p[1]; asym=p[2]
        u=np.arange(-int(np.ceil(9*2.5*sig/M.dx)),int(np.ceil(9*2.5*sig/M.dx))+1)*M.dx/sig
        k0=np.exp(-.5*(u+wing*asym)**2); k0/=k0.sum()
        k1=np.exp(-.5*((u-(1-wing)*asym)/2.)**2); k1/=k1.sum()
        kernel=(1-wing)*k0+wing*k1
        # Discrete centroid check, truncation negligible.
        if abs(kernel@u)>1e-6: raise ValueError("LSF centroid")
        le=M.centered_edges(i,q[M.nq:])
        if le[0]-max(abs(u))*sig<x[0]-M.mid or le[-1]+max(abs(u))*sig>x[-1]-M.mid:
            # For finite FFT support, require margin for all retained weights.
            # Existing REAL04 padding can be shorter than a 9-sigma wing;
            # use exact check on omitted probability at detector endpoints.
            margin=min(le[0]-(x[0]-M.mid),(x[-1]-M.mid)-le[-1])/sig
            if np.sum(kernel[abs(u)>margin])>1e-7: raise ValueError("Insufficient LSF padding")
        smooth=fftconvolve(f,kernel,mode="same")
        xx=x-M.mid
        return pixel_average(CubicSpline(xx,smooth*np.exp(xx)),le)*M.blaze[i]
    def local(self,i,q,p,mask,extra=False,prior=.3):
        M=self.M; good=M.g[i]&mask
        lo=np.r_[M.ql,-1.] if extra else M.ql
        hi=np.r_[M.qh,1.] if extra else M.qh
        x0=np.r_[q,0.] if extra else q
        def fun(v):
            pred=self.prediction(i,v[:len(q)],p,v[-1] if extra else 0.)
            r=(pred[good]-M.y[i,good])*M.w[i,good]
            return np.r_[r,v[-1]/prior] if extra else r
        ans=least_squares(fun,np.clip(x0,lo,hi),bounds=(lo,hi),x_scale="jac",max_nfev=35,
                          ftol=1e-7,xtol=1e-7,gtol=1e-6)
        return ans.x[:len(q)],float(ans.x[-1]) if extra else 0.,bool(ans.success),float(ans.optimality)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--observations",type=Path,nargs=3,required=True)
    p.add_argument("--candidate",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--hours",type=float,default=10)
    p.add_argument("--train-per-night",type=int,default=5)
    p.add_argument("--models",nargs="+",choices=list(GRID),default=list(GRID))
    a=p.parse_args()
    if a.hours<=0 or a.train_per_night<1: p.error("Positive budget required")
    e,d,b,cfg,master,tr,va,te,score,prov=inputs(a.source.resolve(),[r.resolve() for r in a.observations])
    m=read(a.candidate/"summary.json")
    if m["provenance"]!=prov or sha(a.candidate/"fit.npz")!=m["fit_sha256"]: raise ValueError("Checkpoint provenance mismatch")
    with np.load(a.candidate/"fit.npz",allow_pickle=False) as f:
        z,q,high,sk,tk,coeff,blaze=[f[k] for k in ("z","q","high","stellar_knots","telluric_knots","physical_coefficients","blaze")]
    lo=float(np.log(np.nanmin(e)))-.01; hi=float(np.log(np.nanmax(e)))+.01
    M=BlazeModel(e,d,np.r_[np.repeat(lo,4),np.repeat(hi,4)],np.ones(4),m["normalization"],m["spec"],master,80,"hybrid",1.5,3.,width=m["width"],blaze=blaze)
    np.testing.assert_array_equal(M.sk,sk); np.testing.assert_array_equal(M.tk,tk)
    M.high=high.copy()
    S=Screen(M,z,coeff)
    # Check null model against the actual REAL04 prediction before any screen.
    for i in [int(tr[0]),int(tr[-1])]:
        v=S.prediction(i,q[i],np.zeros(7))
        np.testing.assert_allclose(v,M.prediction(i,z,q[i]),rtol=0,atol=5e-6)
    a.output.mkdir(parents=True,exist_ok=True)
    settings=dict(fit_sha256=m["fit_sha256"],models=a.models,train_per_night=a.train_per_night,provenance=prov,driver_sha256=sha(Path(__file__)))
    sp=a.output/"settings.json"
    if sp.exists() and read(sp)!=settings: raise ValueError("Changed screen settings")
    atomic(sp,settings)
    deadline=time.monotonic()+3600*a.hours
    status={}
    statuspath=a.output/"campaign_status.json"
    if statuspath.exists(): status=read(statuspath)
    def budget():
        if time.monotonic()>deadline: raise TimeoutError("Screen time budget reached")
    for name in a.models:
        out=a.output/name; out.mkdir(exist_ok=True)
        if (out/"summary.json").exists(): continue
        try:
            budget()
            print("Starting",name,flush=True)
            night_params=[]; train_records=[]; rows=[]; residuals=[]
            for n in np.unique(d["seed"]):
                ids=tr[d["seed"][tr]==n]
                ids=ids[np.unique(np.linspace(0,len(ids)-1,min(len(ids),a.train_per_night)).round().astype(int))]
                free=np.asarray(GRID[name],int)
                params=np.zeros(7)
                if 1 in free: params[1]=.05
                if 5 in free: params[5:7]=.1
                def shared(v):
                    budget()
                    pp=params.copy(); pp[free]=v
                    return np.concatenate([(S.prediction(i,q[i],pp)[M.g[i]]-M.y[i,M.g[i]])*M.w[i,M.g[i]] for i in ids])
                if len(free):
                    ans=least_squares(shared,params[free],bounds=(LO[free],HI[free]),max_nfev=25,x_scale="jac")
                    params[free]=ans.x
                    train_records.append(dict(night=int(n),ids=ids.tolist(),success=bool(ans.success),optimality=float(ans.optimality)))
                night_params.append(params.tolist())
                for i in va[d["seed"][va]==n]:
                    budget()
                    start=np.median(q[tr[d["seed"][tr]==n]],axis=0)
                    qi,rv,ok,opt=S.local(i,start,params,~score[i],extra=name=="RV02")
                    pred=S.prediction(i,qi,params,rv)
                    hold=M.g[i]&score[i]; r=(M.y[i]-pred)*M.w[i]
                    rows.append(dict(id=int(i),night=int(n),count=int(hold.sum()),chi2=float(r[hold]@r[hold]),q=qi.tolist(),extra_rv=rv,success=ok,optimality=opt))
                    residuals.append(np.where(hold,r,np.nan))
                print(name,"night",n,"parameters",params.tolist(),flush=True)
            by=[sum(r["chi2"] for r in rows if r["night"]==n)/sum(r["count"] for r in rows if r["night"]==n) for n in range(3)]
            np.savez_compressed(out/"residuals.npz",residual=np.asarray(residuals),ids=[r["id"] for r in rows])
            atomic(out/"summary.json",dict(model=name,parameter_names=NAMES,night_parameters=night_params,training=train_records,validation=rows,
                by_night=by,balanced=float(np.mean(by)),limitations="Conditional fixed shared spectra; training night parameters with local REAL04 state fixed; validation local refit on disjoint calibration pixels. No absolute RV inference, no joint optimum, no wiggle reduction measurement. Extra RV prior 0.3 km/s on validation only."))
            status[name]=dict(status="completed",balanced=float(np.mean(by)))
        except TimeoutError:
            status[name]=dict(status="budget_exhausted"); atomic(statuspath,status); break
        except Exception as exc:
            import traceback
            (out/"error.txt").write_text(traceback.format_exc())
            status[name]=dict(status="failed",error=str(exc))
        atomic(statuspath,status)
    print(json.dumps(status,indent=2),flush=True)

if __name__=="__main__": main()
