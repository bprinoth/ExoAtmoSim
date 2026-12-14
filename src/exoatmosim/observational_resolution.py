"""Resolution experiments on uncorrected OOT native detector data.

RES01: fixed spectra/columns/calibration; numerical quadrature only.
RES02: fixed R and physical tellurics; Gaussian-smoothed positive stellar
basis before atmosphere multiplication, with unchanged native detector LSF.
Neither experiment fits a planet or changes the measurements.
"""
import argparse,json,fcntl,time,gc,resource,sys
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import BSpline
from scipy.ndimage import gaussian_filter1d
from .observational_extract import load,sha
from .observational_oot_diagnostics import build,atomic_json
from .observational_physical_selection import anchor_rows,transfer,validation,atlas
from .observational_component_plots import save_components
from .observational_calibration_screen import Screen,SQ
from .observing.native_linear import detector_response
from .observing.native_pixel_forward import C
from .observing.native_predictive import partitions
from .observing.native_bounded_profile import optimize_bounded
from .observing.native_profile import local,penalty

def inputs(source):
    settings=json.loads((source/"settings.json").read_text())
    sel=json.loads((source/"summary.json").read_text())["selected"]
    if not sel["eligible"] or sel["status"]!="stationarity_verified": raise ValueError("Require certified REAL01c winner")
    state=source/sel["name"]/"fit.npz"
    if sha(state)!=sel["fit_sha256"]: raise ValueError("Selected fit changed")
    old=Path(settings["source"]); manifest=old/"extraction_manifest.json"
    if sha(manifest)!=settings["manifest_sha256"]: raise ValueError("Manifest changed")
    plan=json.loads(manifest.read_text()); cfg=plan["config"]; master=Path(plan["master"])
    if sha(master)!=plan["master_sha256"]: raise ValueError("Master changed")
    for path,digest in plan["input_sha256"].items():
        if sha(Path(path))!=digest: raise ValueError(f"Input changed: {path}")
    k=settings["segment"]; warm=old/f"selection_{k:02d}"/"selected_training.npz"
    if sha(warm)!=settings["warm_sha256"]: raise ValueError("Training normalization changed")
    with np.load(warm,allow_pickle=False) as f: norm=float(f["normalization"])
    with np.load(state,allow_pickle=False) as f: start=(f["knots"],f["c"],f["q"])
    edges,d=load([Path(v) for v in plan["observations"]],cfg,k)
    oot=np.flatnonzero(d["weight"]==0)
    if edges.ndim==2: edges=edges[oot]
    d={k:v[oot] for k,v in d.items()}
    train,val,test,score=partitions(d["seed"],d["exposure"],d["weight"],d["y"].shape[1])
    for key,v in (("train",train),("validation",val),("reserved_test",test)):
        np.testing.assert_array_equal(settings[key],v)
    if len(start[2])!=len(d["seed"]): raise ValueError("Nuisance shape mismatch")
    provenance=dict(source=str(source),source_summary_sha256=sha(source/"summary.json"),manifest_sha256=sha(manifest),fit_sha256=sha(state),segment=k)
    return edges,d,cfg,master,norm,sel["spec"],start,train,val,test,score,provenance

def memory_mb():
    # Process high-water RSS (not isolated allocation peak for each candidate).
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/(1024**2 if sys.platform=="darwin" else 1024)

def stats(delta):
    a=np.asarray(delta)
    return dict(rms=float(np.sqrt(np.mean(a*a))),max=float(np.max(abs(a))),p99=float(np.percentile(abs(a),99)))

def fixed_prediction(M,i,q,cal,probe=None):
    e=M.native(i,cal); R=M.R0*np.exp(cal[2])
    if probe is None:
        f,T=M.intrinsic(i,q,M.x)
    else:
        f,T=M.intrinsic(i,q,M.x,star=probe)
    return M.integrate(f,e,R),M.integrate(T,e,R)

def derivative_matrix(M,i,q,cal,probe):
    # Derivative in normalized flux units, along the same fixed physical
    # directions at all quadrature levels. No optimizer or refitting.
    cols=[]; v=np.r_[q,cal]
    h=np.r_[np.full(len(q),1e-4),.002,.002,1e-4]
    for j in range(len(v)):
        a=v.copy(); b=v.copy(); a[j]+=h[j]; b[j]-=h[j]
        pa,_=fixed_prediction(M,i,a[:len(q)],a[len(q):])
        pb,_=fixed_prediction(M,i,b[:len(q)],b[len(q):])
        cols.append((pa-pb)/(2*h[j]))
    # A deterministic small-scale stellar perturbation plus smooth line-like
    # structure. Linearity in intrinsic flux makes this derivative exact.
    p,_=fixed_prediction(M,i,q,cal,probe)
    cols.append(p)
    return np.column_stack(cols)

def benchmark(edges,d,cfg,master,norm,spec,start,train,out,levels,reference,samples):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    knots,c,q=start
    ids=[]
    for night in np.unique(d["seed"]):
        ii=train[d["seed"][train]==night]
        ids.extend(ii[np.unique(np.linspace(0,len(ii)-1,min(len(ii),samples),dtype=int))].tolist())
    # Actual nominal sampling, independent of model quadrature.
    ee=np.broadcast_to(edges,(len(d["seed"]),edges.shape[-1])) if edges.ndim==1 else edges
    sampling=[]
    for night in np.unique(d["seed"]):
        a=[]
        for i in np.flatnonzero(d["seed"]==night):
            e=ee[i]; e=e[np.isfinite(e)]
            a.extend((1/(spec["R"]*np.diff(np.log(e)))).tolist())
        sampling.append(dict(night=int(night),pixels_per_resolution_element=np.percentile(a,[0,5,50,95,100]).tolist()))
    atomic_json(out/"detector_sampling.json",sampling)
    cases=[np.zeros(3),np.array([.15,-.1,np.log(.95)]),np.array([-.2,.15,np.log(1.05)])]
    def collect(os):
        t=time.perf_counter(); M=Screen(edges,d,knots,c,norm,spec,master,os)
        # Screen normally uses 1.3*R0*OS to cover the highest trial R.
        # Here OS means actual samples per nominal R0 resolution element.
        M.x=np.linspace(M.x[0],M.x[-1],int(np.ceil((M.x[-1]-M.x[0])*M.R0*os))+1)
        M.dx=M.x[1]-M.x[0]; M.poly=M.polynomial(M.x)
        # Production RES02 uses the original sparse operator, nominal R,
        # and a common grid without the extra calibration padding.
        lo,hi=M.oldlo,M.oldhi
        nx=np.linspace(lo,hi,int(np.ceil((hi-lo)*M.R0*os))+1)
        rows=[]; saved={}; native={}
        setup=time.perf_counter()-t
        for i in ids:
            xr=M.x-np.log1p(d["rv"][i]/C)
            probe=.01*(np.sin(2*np.pi*(xr-knots[3])*C/2.)+np.cos(2*np.pi*(xr-knots[3])*C/9.))
            # Benchmark the actual sparse nominal operator separately.
            e=M.native(i,np.zeros(3))
            t=time.perf_counter()
            K=detector_response(e,M.R0,os,model_grid=nx)[1]
            kt=time.perf_counter()-t
            f,T=M.intrinsic(i,q[i],nx)
            t=time.perf_counter(); p0=K@f; pt=time.perf_counter()-t
            directions=[]
            for j in range(len(q[i])):
                h=1e-4; a=q[i].copy(); b=q[i].copy(); a[j]+=h; b[j]-=h
                fa,_=M.intrinsic(i,a,nx); fb,_=M.intrinsic(i,b,nx)
                directions.append(K@((fa-fb)/(2*h)))
            xr0=nx-np.log1p(d["rv"][i]/C)
            pr=.01*(np.sin(2*np.pi*(xr0-knots[3])*C/2.)+np.cos(2*np.pi*(xr0-knots[3])*C/9.))
            fp,_=M.intrinsic(i,q[i],nx,star=pr)
            directions.append(K@fp)
            n=len(p0); g=d["valid"][i,:n]; wt=M.w[i,:n]
            native[i]=(p0,np.column_stack(directions),g,wt)
            del K
            for j,cal in enumerate(cases):
                t=time.perf_counter(); p,T=fixed_prediction(M,i,q[i],cal)
                pred_time=time.perf_counter()-t
                t=time.perf_counter(); D=derivative_matrix(M,i,q[i],cal,probe)
                der_time=time.perf_counter()-t
                n=len(p); good=d["valid"][i,:n]; wt=M.w[i,:n]
                e=M.native(i,cal); w=(e[1:]+e[:-1])/2
                saved[(i,j)]=(p,T,D,good,wt,w)
                rows.append(dict(exposure=int(i),night=int(d["seed"][i]),case=j,prediction_seconds=pred_time,derivative_seconds=der_time,native_operator_setup_seconds=kt,native_matvec_seconds=pt))
        meta=dict(oversampling=os,grid_points=len(M.x),setup_seconds=setup,peak_process_rss_mb=memory_mb(),timings=rows)
        del M; gc.collect()
        return saved,meta,native
    ref,rm,rn=collect(reference)
    # Independent reference refinement check before calling OS80 ground truth.
    fine,fm,fn=collect(reference*2)
    ref_delta=np.concatenate([(ref[k][0]-fine[k][0])[ref[k][3]] for k in ref])
    ref_der=np.concatenate([(ref[k][2]-fine[k][2])[ref[k][3]] for k in ref],axis=0)
    atomic_json(out/"reference_check.json",dict(reference=reference,refined=reference*2,flux_ppm=stats(ref_delta*1e6),derivative_rms_ppm=(1e6*np.sqrt(np.mean(ref_der**2,axis=0))).tolist(),reference_timing=rm,refined_timing=fm))
    records=[]
    # Compare against refined reference, not the measured detector residual.
    fig,ax=plt.subplots(len(ids),2,figsize=(14,2.4*len(ids)),squeeze=False,layout="constrained")
    for os in levels:
        pred,meta,native=collect(os) if os not in (reference,reference*2) else (ref,rm,rn) if os==reference else (fine,fm,fn)
        dd=[]; zz=[]; ds=[]; dref=[]; deep=[]; per=[]
        for k,(p,T,D,g,wt,w) in pred.items():
            r,Tr,Dr,*_=fine[k]
            delta=p-r; diff=D-Dr
            dd.append(delta[g]); zz.append((delta*wt)[g]); ds.append(diff[g]); dref.append(Dr[g])
            mask=g&(Tr<.5)
            if mask.any(): deep.append(delta[mask])
            per.append(dict(exposure=int(k[0]),case=int(k[1]),flux_ppm=stats(delta[g]*1e6),sigma=stats((delta*wt)[g]),deep_pixels=int(mask.sum())))
            if k[1]==0:
                a=ax[ids.index(k[0])]
                a[0].plot(w[g],delta[g]*1e6,lw=.6,label=f"OS {os}")
                a[1].plot(w[g],(delta*wt)[g],lw=.6,label=f"OS {os}")
        dd=np.concatenate(dd); zz=np.concatenate(zz); ds=np.concatenate(ds); dref=np.concatenate(dref)
        ratio=np.linalg.norm(ds,axis=0)/np.maximum(np.linalg.norm(dref,axis=0),1e-30)
        nd=[]; nz=[]; nD=[]; nref=[]
        for i,(p,D,g,wt) in native.items():
            r,Dr,*_=fn[i]
            nd.append((p-r)[g]); nz.append(((p-r)*wt)[g]); nD.append((D-Dr)[g]); nref.append(Dr[g])
        nd=np.concatenate(nd); nz=np.concatenate(nz); nD=np.concatenate(nD); nref=np.concatenate(nref)
        native_report=dict(flux_ppm=stats(nd*1e6),sigma=stats(nz),
            derivative_relative_l2=(np.linalg.norm(nD,axis=0)/np.maximum(np.linalg.norm(nref,axis=0),1e-30)).tolist())
        rec=dict(meta,native_sparse=native_report,flux_ppm=stats(dd*1e6),sigma=stats(zz),deep_flux_ppm=stats(np.concatenate(deep)*1e6) if deep else None,
            derivative_relative_l2=ratio.tolist(),derivative_rms_ppm=(1e6*np.sqrt(np.mean(ds**2,axis=0))).tolist(),per_exposure=per,
            median_prediction_seconds=float(np.median([r["prediction_seconds"] for r in meta["timings"]])),
            median_derivative_seconds=float(np.median([r["derivative_seconds"] for r in meta["timings"]])))
        records.append(rec); atomic_json(out/"progress.json",records)
        print(json.dumps({k:v for k,v in rec.items() if k not in ("timings","per_exposure")}),flush=True)
    for i,a in zip(ids,ax):
        a[0].set(title=f"Training exposure {i}",ylabel="Quadrature error [ppm]"); a[1].set(ylabel="Error / effective sigma")
    for a in ax[-1]: a.set_xlabel("Observer vacuum nm"); a.legend(ncol=3,fontsize=7)
    fig.savefig(out/"quadrature_error_atlas.png",dpi=140); plt.close(fig)
    fig,ax=plt.subplots(3,1,figsize=(11,9),layout="constrained")
    xx=[r["oversampling"] for r in records]
    ax[0].loglog(xx,[max(r["flux_ppm"]["rms"],1e-12) for r in records],".-",label="RMS")
    ax[0].loglog(xx,[max(r["flux_ppm"]["max"],1e-12) for r in records],".-",label="Maximum"); ax[0].set_ylabel("Flux error [ppm]"); ax[0].legend()
    ax[1].loglog(xx,[max(max(r["derivative_relative_l2"]),1e-12) for r in records],".-"); ax[1].set_ylabel("Worst relative derivative L2 error")
    ax[2].loglog(xx,[r["median_prediction_seconds"] for r in records],".-",label="Prediction")
    ax[2].loglog(xx,[r["median_derivative_seconds"] for r in records],".-",label="All derivatives"); ax[2].set(xlabel="Nominal oversampling",ylabel="Seconds"); ax[2].legend()
    fig.savefig(out/"quadrature_comparison.png",dpi=150); plt.close(fig)
    # Illustrate actual fixed spectra and predictions; no claim of extraction.
    fig,ax=plt.subplots(len(ids),3,figsize=(18,2.7*len(ids)),squeeze=False,layout="constrained")
    for i,a in zip(ids,ax):
        p,T,D,g,wt,w=fine[(i,0)]
        a[0].plot(w[g],d["y"][i,:len(p)][g]/norm,lw=.6,label="Observed"); a[0].plot(w[g],p[g],lw=.8,label="Reference model")
        a[1].plot(w[g],T[g],lw=.7); a[2].plot(w[g],((d["y"][i,:len(p)]/norm-p)*wt)[g],lw=.6)
        a[0].set(title=f"Training exposure {i}",ylabel="Normalized flux"); a[1].set_ylabel("Pixel telluric transmission"); a[2].set_ylabel("Data-model / sigma")
    for a in ax[-1]: a.set_xlabel("Observer vacuum nm")
    ax[0,0].legend(); fig.savefig(out/"fixed_detector_spectra.png",dpi=140); plt.close(fig)
    # Explicit provisional numerical screen, not proof for future planet spectra.
    def pass_screen(r):
        return r["flux_ppm"]["rms"]<=1 and r["flux_ppm"]["max"]<=10 and r["sigma"]["max"]<=.01 and max(r["derivative_relative_l2"])<=1e-3
    # Guard against both quadrature families' reference levels being
    # insufficiently converged; do not silently recommend a level.
    reference_record=next((r for r in records if r["oversampling"]==reference),None)
    if reference_record is None: raise ValueError("Reference must be included among tested levels")
    reference_ok=pass_screen(reference_record) and pass_screen(reference_record["native_sparse"])
    good=[r for r in records if reference_ok and pass_screen(r) and pass_screen(r["native_sparse"])]
    atomic_json(out/"summary.json",dict(candidates=records,detector_sampling=sampling,reference=reference*2,
        provisional_lowest_os=min((r["oversampling"] for r in good),default=None),reference_passed=reference_ok,derivative_names=["log_dry","log_wet","log_scalar"]+["chromatic_"+str(i+1) for i in range(spec["degree"])]+["offset_kms","stretch_kms","log_R_ratio","stellar_direction"],native_derivative_names=["log_dry","log_wet","log_scalar"]+["chromatic_"+str(i+1) for i in range(spec["degree"])]+["stellar_direction"],
        thresholds=dict(rms_ppm=1,max_ppm=10,max_sigma=.01,max_derivative_relative_l2=.001),
        limitations="Fixed training spectra only; both FFT/cubic calibrated and sparse nominal pixel integration tested; empirical/hybrid spectra and planetary signal not tested. Peak RSS is cumulative process high-water mark. Reference is refined quadrature, not exact truth. No fit or data resampling."))

def smooth_basis(J,width):
    # Positive normalized Gaussian blur of the latent stellar spline basis in
    # the intrinsic rest frame. This is a modelling prior, not the detector LSF.
    # Sparse coefficient-space Gaussian mixing preserves positivity and a
    # constant continuum. It is an approximate minimum feature scale, not a
    # strict Fourier band limit or exact Gaussian broadening of the spline.
    if width==0: return sparse.eye(J.n,format="csr")
    x=np.array([J.knots[k+1:k+4].mean() for k in range(J.n)])
    sigma=width/(C*SQ); rows=[]; cols=[]; vals=[]
    for i,xi in enumerate(x):
        j=np.arange(np.searchsorted(x,xi-5*sigma),np.searchsorted(x,xi+5*sigma,side="right"))
        v=np.exp(-.5*((x[j]-xi)/sigma)**2); v/=v.sum()
        rows.extend([i]*len(j)); cols.extend(j); vals.extend(v)
    return sparse.csr_matrix((vals,(rows,cols)),shape=(J.n,J.n))

def information(J,c,q,train,lam,Lx,out):
    H=sparse.csr_matrix((J.n,J.n)); cross=[]
    for i in train:
        _,r,A,Q=local(J,i,np.log(c),q[i],True); H+=A.T@A
        cross.append(np.asarray(A.T@Q))
    H=H.toarray()
    for k in range(0,len(cross),24):
        V=np.concatenate(cross[k:k+24],axis=1); H-=V@V.T
    H=(H+H.T)/2
    L=sparse.vstack((penalty(J,lam,int(J.g[train].sum())),Lx),format="csr")
    P=(L.T@L).toarray()
    ev=np.linalg.eigvalsh(H)
    # Generalized information fractions: eigenvalues of (H+P)^-1/2 H
    # (H+P)^-1/2. Restrict only numerical null modes, disclose tolerance.
    ep,U=np.linalg.eigh(H+P)
    keep=ep>max(float(ep[-1])*1e-12,1e-20)
    W=U[:,keep]/np.sqrt(ep[keep]); F=W.T@H@W; F=(F+F.T)/2
    f,V=np.linalg.eigh(F)
    response=W@W.T@H
    cov=W@W.T@H@W@W.T
    np.savez_compressed(out/"information.npz",H=H,P=P,eigenvalues=ev,information_fractions=f,response=response,sampling_covariance=cov,knots=J.knots,latent_coefficients=c)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,1,figsize=(11,7),layout="constrained")
    ax[0].semilogy(np.maximum(ev[::-1],1e-12)); ax[0].set(ylabel="Data curvature eigenvalue",xlabel="Mode index")
    ax[1].plot(f[::-1]); ax[1].axhline(.5,ls="--"); ax[1].set(xlabel="Mode index",ylabel="Local data information fraction")
    fig.savefig(out/"information_modes.png",dpi=150); plt.close(fig)
    return dict(dimension=J.n,retained_numerical_modes=int(keep.sum()),effective_dimension=float(np.sum(f)),data_dominated_modes=int(np.sum(f>.5)),min_fraction=float(f.min()),max_fraction=float(f.max()),limitations="Local log-latent-coefficient curvature, sampling covariance conditional on model and independent pixel weights; no nonlinear posterior or calibrated correlated detector noise.")

def fit_widths(edges,d,cfg,master,norm,spec,start,train,val,score,out,widths,os,iterations,resume):
    records=[]
    for width in widths:
        dest=out/f"width_{width:g}"; dest.mkdir(exist_ok=True)
        rp=dest/"result.json"; state=dest/"fit.npz"
        if rp.exists():
            rec=json.loads(rp.read_text())
            if sha(state)!=rec["fit_sha256"]: raise ValueError("Completed candidate changed")
            records.append(rec); continue
        if (dest/"bounded_accepted.npz").exists():
            import time
            dest.rename(dest.with_name(dest.name+f".interrupted_{time.time_ns()}")); dest.mkdir()
        J=build(edges,d,dict(cfg,oversampling=os),master,spec["spacing"],norm,spec)
        c,q=transfer(J,start)
        G=smooth_basis(J,width)
        J.B=[(b@G).tocsr() for b in J.B]
        L,relative,weak=anchor_rows(J,train,spec["anchor"])
        print("Starting stellar width",width,"OS",os,flush=True)
        c,q,h=optimize_bounded(J,train,c,q,spec["lam"],iterations,f"width_{width:g}",tol=.005,extra_precision_rows=L,output=dest)
        status=h[-1]["status"]; physical_c=G@c
        # The forward basis already includes G. To use the established plots,
        # pass physical spline coefficients with the original unblurred B,
        # never smooth twice.
        v,by,saved=validation(J,c,q,val,score,d)
        info=information(J,c,q,train,spec["lam"],L,dest) if status=="stationarity_verified" else None
        np.savez_compressed(state,knots=J.knots,latent_coefficients=c,physical_coefficients=physical_c,q=q,relative_support=relative)
        from scipy.interpolate import BSpline
        J.B=[sparse.csr_matrix(BSpline.design_matrix(J.x-np.log1p(rv/C),J.knots,3,extrapolate=False)) for rv in J.rv]
        save_components(J,physical_c,q,d,dest,ids=train,status=status)
        atlas(J,physical_c,q,val,score,d,relative,weak,dest,saved)
        xx=np.linspace(J.knots[3],J.knots[-4],8*J.n); b=BSpline(J.knots,physical_c,3)(xx)
        broad=gaussian_filter1d(b,1/(J.R*SQ)/(xx[1]-xx[0]))
        active=int(np.sum((c<=1e-4*(1+1e-8))|(c>=20*(1-1e-8))))
        rec=dict(width_kms=width,status=status,validation=v,by_night=by,balanced_validation=float(np.mean([r["chi2_per_valid"] for r in by])),
            intrinsic_minus_broadened_rms=float(np.sqrt(np.mean((b-broad)**2))),stellar_bound_count=active,information=info,
            fit_sha256=sha(state),terminal=h[-1],eligible=status=="stationarity_verified" and active==0)
        atomic_json(rp,rec); records.append(rec); atomic_json(out/"progress.json",records)
        print(json.dumps(rec),flush=True); del J; gc.collect()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,1,figsize=(11,7),layout="constrained")
    ax[0].plot([r["width_kms"] for r in records],[r["balanced_validation"] for r in records],".-"); ax[0].set_ylabel("Night-balanced held-out chi-square / pixel")
    ax[1].plot([r["width_kms"] for r in records],[r["intrinsic_minus_broadened_rms"] for r in records],".-"); ax[1].set(xlabel="Intrinsic Gaussian coefficient mixing FWHM [km/s]",ylabel="Intrinsic minus LSF-broadened RMS")
    fig.savefig(out/"width_comparison.png",dpi=150); plt.close(fig)
    good=[r for r in records if r["eligible"]]
    atomic_json(out/"summary.json",dict(candidates=records,selected=min(good,key=lambda r:r["balanced_validation"]) if good else None,
        limitations="Fixed nominal wavelength solution and Gaussian instrumental width. Positive coefficient mixing is an approximate smoothness basis, not hard band limit. Reused validation partition; nuisance optimizer uses existing REAL01c stopping rule, not stricter REAL01e KKT. Information conditional on model. No planet."))

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--experiment",choices=["quadrature","stellar"],required=True)
    p.add_argument("--levels",type=int,nargs="+",default=[4,8,12,16,32,80])
    p.add_argument("--reference",type=int,default=80)
    p.add_argument("--samples-per-night",type=int,default=3)
    p.add_argument("--oversampling",type=int,default=16)
    p.add_argument("--quadrature-result",type=Path,help="RES01 directory; required for stellar comparison")
    p.add_argument("--widths",type=float,nargs="+",default=[0.,1.,2.,3.])
    p.add_argument("--iterations",type=int,default=40)
    p.add_argument("--resume",action="store_true"); a=p.parse_args(argv)
    source=a.source.resolve(); out=a.output.resolve()
    if source==out or source in out.parents or out in source.parents: raise ValueError("Separate output required")
    if min(a.levels+[a.reference,a.oversampling])<2 or min(a.widths)<0 or min(a.samples_per_night,a.iterations)<1: raise ValueError("Invalid experiment settings")
    edges,d,cfg,master,norm,spec,start,train,val,test,score,provenance=inputs(source)
    quad_hash=None
    if a.experiment=="stellar":
        if a.quadrature_result is None: raise ValueError("Supply verified RES01 directory with --quadrature-result")
        qr=a.quadrature_result/"summary.json"; qm=json.loads((a.quadrature_result/"settings.json").read_text())
        for key,value in provenance.items():
            if qm[key]!=value: raise ValueError("RES01 provenance differs")
        result=json.loads(qr.read_text())
        if not result["reference_passed"] or result["provisional_lowest_os"] is None: raise ValueError("RES01 has no passing quadrature level")
        candidates=[r for r in result["candidates"] if r["oversampling"]==a.oversampling]
        def ok(r): return r["flux_ppm"]["rms"]<=1 and r["flux_ppm"]["max"]<=10 and r["sigma"]["max"]<=.01 and max(r["derivative_relative_l2"])<=1e-3
        if len(candidates)!=1 or not ok(candidates[0]) or not ok(candidates[0]["native_sparse"]): raise ValueError("Requested OS did not pass RES01")
        quad_hash=sha(qr)
    out.mkdir(parents=True,exist_ok=a.resume)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    meta=dict(version=2,**provenance,experiment=a.experiment,quadrature_summary_sha256=quad_hash,levels=a.levels,reference=a.reference,samples_per_night=a.samples_per_night,oversampling=a.oversampling,widths=a.widths,iterations=a.iterations,train=train.tolist(),validation=val.tolist(),spec=spec)
    if (out/"settings.json").exists():
        if json.loads((out/"settings.json").read_text())!=meta: raise ValueError("Resume settings changed")
    else: atomic_json(out/"settings.json",meta)
    if a.experiment=="quadrature":
        benchmark(edges,d,cfg,master,norm,spec,start,train,out,a.levels,a.reference,a.samples_per_night)
    else:
        fit_widths(edges,d,cfg,master,norm,spec,start,train,val,score,out,a.widths,a.oversampling,a.iterations,a.resume)
    lock.close()

if __name__=="__main__": main()
