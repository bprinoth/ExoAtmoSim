"""Observation-only fixed-orbit extraction for common native detector grids.

No simulation adapters, truth, or precomputed planetary velocity inputs.
"""
import argparse,json,os,sys,hashlib,subprocess,time,fcntl
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import numpy as np
from astropy.io import fits
from astropy.table import Table
from .observing.native_orders import vacuum
from .observing.native_pixel_forward import C,pixel_edges
from .native_joint import Joint
from .observing.native_predictive import partitions,heldout
from .observing.native_profile import optimize_profile
from .native_retrieval_all_extract import export,overview

def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""): h.update(b)
    return h.hexdigest()

def system_config(path,planet):
    from .config import Config
    c=Config.from_file(path)
    if c.get("Tc_scale")!="BJD_TDB":
        raise ValueError("Existing config must explicitly declare Tc_scale BJD_TDB")
    p=c.get_float("P"); e=c.get_float("ecc"); inc=c.get_float("inclination")
    # Relative semi-major axis converted to planet barycentric semi-major axis.
    from astropy.constants import M_jup,M_sun,au
    ratio=c.get_float("Mp")*M_jup.value/(c.get_float("Ms")*M_sun.value)
    kp=2*np.pi*c.get_float("a")*au.value/1000/(1+ratio)/(p*86400)*np.sin(np.deg2rad(inc))/np.sqrt(1-e*e)
    return dict(planet=planet,period_days=p,eccentricity=e,inclination_deg=inc,
        omega_deg=c.get_float("omega"),a_over_stellar_radius=c.get_float("aRstar"),
        radius_ratio=c.get_float("RpRstar"),transit_epoch_jd=c.get_float("Tc"),
        transit_epoch_scale="BJD_TDB",orbital_model="rvtrace_v1",stellar_k_kms=c.get_float("K"),
        stellar_mass_solar=c.get_float("Ms"),planet_mass_jupiter=c.get_float("Mp"),semimajor_axis_au=c.get_float("a"),
        mass_ratio_star_to_planet=float(1/ratio),kp_kms=float(c.get_float("K")/ratio),vsys_kms=c.get_float("vsys"),
        vsini_kms=c.get_float("vsini"),resolution=c.get_float("resolution"),
        ra=c["RA"],dec=c["DEC"],latitude_deg=c.get_float("lat"),
        longitude_deg=c.get_float("long"),elevation_m=c.get_float("elev"),
        time_convention="midpoint_jd_utc",berv_convention="add_to_observed",
        oversampling=80,stellar_penalties=[100,10,1],planet_spacing_kms=1.5,
        planet_smooth=.01,planet_anchor=.01,iterations=40)

def barycentric_times(t,cfg):
    from astropy.time import Time
    from astropy.coordinates import SkyCoord,EarthLocation
    from astropy import units as u
    from astropy.utils import iers
    location=EarthLocation.from_geodetic(cfg["longitude_deg"]*u.deg,cfg["latitude_deg"]*u.deg,cfg["elevation_m"]*u.m)
    target=SkyCoord(cfg["ra"],cfg["dec"],unit=(u.hourangle,u.deg),frame="icrs")
    with iers.conf.set_temp("auto_download",False):
        times=Time(t,format="jd",scale="utc",location=location)
        return (times.tdb+times.light_travel_time(target,kind="barycentric")).jd

def geometry(t,berv,cfg):
    """Infer conjunction by minimizing projected separation near inferior conjunction.
    Epoch must be a midpoint transit ephemeris in the same time scale as t.
    Uniform stellar disk: weight is occulted fraction of full planet disk.
    """
    model=cfg.get("orbital_model","legacy_projected_conjunction_v1")
    if model=="rvtrace_v1":
        from .rvtrace import orbital_trace
        vs,vp,w=orbital_trace(t,period_days=cfg["period_days"],epoch_jd=cfg["transit_epoch_jd"],
            eccentricity=cfg["eccentricity"],omega_deg=cfg["omega_deg"],stellar_k_kms=cfg["stellar_k_kms"],
            mass_ratio=cfg["mass_ratio_star_to_planet"],inclination_deg=cfg["inclination_deg"],
            a_over_stellar_radius=cfg["a_over_stellar_radius"],radius_ratio=cfg["radius_ratio"],
            stellar_mass_solar=cfg["stellar_mass_solar"],planet_mass_jupiter=cfg["planet_mass_jupiter"],semimajor_axis_au=cfg["semimajor_axis_au"])
        if not np.isclose(cfg["kp_kms"],cfg["stellar_k_kms"]*cfg["mass_ratio_star_to_planet"],rtol=1e-12,atol=0):
            raise ValueError("Inconsistent Kp for rvtrace_v1; change stellar K or mass ratio explicitly")
        offset=cfg["vsys_kms"]-berv
        return vs+offset,vp+offset,w
    if model!="legacy_projected_conjunction_v1": raise ValueError(f"Unknown orbital model {model}")
    from scipy.optimize import minimize_scalar
    e=cfg["eccentricity"]; omega=np.deg2rad(cfg["omega_deg"]); inc=np.deg2rad(cfg["inclination_deg"])
    if not 0<=e<1 or not 0<inc<=np.pi/2: raise ValueError("Invalid orbit")
    a=cfg["a_over_stellar_radius"]; p=cfg["period_days"]; rp=cfg["radius_ratio"]
    if min(a,p,rp,cfg["kp_kms"])<=0 or rp>=1: raise ValueError("Invalid geometry")
    def sep(f):
        u=f+omega
        return a*(1-e*e)/(1+e*np.cos(f))*np.sqrt(np.cos(u)**2+np.cos(inc)**2*np.sin(u)**2)
    f0=minimize_scalar(sep,bounds=(.01-omega,np.pi-.01-omega),method="bounded",options={"xatol":1e-13}).x
    E0=2*np.arctan2(np.sqrt(1-e)*np.sin(f0/2),np.sqrt(1+e)*np.cos(f0/2))
    M0=E0-e*np.sin(E0)
    M=(M0+2*np.pi*(t-cfg["transit_epoch_jd"])/p+np.pi)%(2*np.pi)-np.pi
    E=M.copy()
    for _ in range(80):
        delta=(E-e*np.sin(E)-M)/(1-e*np.cos(E)); E-=delta
        if np.max(abs(delta))<1e-13: break
    if np.max(abs(E-e*np.sin(E)-M))>1e-10: raise RuntimeError("Kepler solver failed")
    f=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2))
    z=sep(f); front=np.sin(f+omega)>0
    weight=np.zeros_like(z); weight[front&(z<=1-rp)]=1
    m=front&(z>1-rp)&(z<1+rp); d=z[m]
    weight[m]=(rp**2*np.arccos(np.clip((d*d+rp*rp-1)/(2*d*rp),-1,1))+np.arccos(np.clip((d*d+1-rp*rp)/(2*d),-1,1))-.5*np.sqrt(np.maximum(0,(-d+rp+1)*(d+rp-1)*(d-rp+1)*(d+rp+1))))/(np.pi*rp**2)
    # Planet positive-receding convention; BERV added to observed RV to barycentric.
    vp=cfg["vsys_kms"]-berv-cfg["kp_kms"]*(np.cos(f+omega)+e*np.cos(omega))
    vs=cfg["vsys_kms"]-berv
    return vs,vp,np.clip(weight,0,1)

def metadata(root,cfg):
    if (root/"observing_conditions.ecsv").is_file():
        q=Table.read(root/"observing_conditions.ecsv",format="ascii.ecsv")
        t=np.asarray(q["midpoint_jd_utc"],float); am=np.asarray(q["airmass"],float); b=np.asarray(q["berv_kms"],float)
    else:
        if cfg.get("obs_times_convention")!="midpoint_utc_berv_add_kms": raise ValueError("Explicit confirmed obs_times convention required")
        q=np.loadtxt(root/"obs_times",dtype=str,ndmin=2)
        if q.shape[1]!=5: raise ValueError("Expected five obs_times columns")
        t=q[:,0].astype(float)+2400000.5; am=q[:,3].astype(float); b=q[:,4].astype(float)
    if not np.isfinite([t,am,b]).all() or np.any(np.diff(t)<=0) or np.any(am<1): raise ValueError("Invalid observing metadata")
    scale=cfg.get('transit_epoch_scale')
    if scale!='BJD_TDB': raise ValueError('Explicit BJD_TDB transit epoch required')
    override=cfg.get("transit_times",{}).get(str(root.resolve()))
    if override is None:
        vs,vp,w=geometry(barycentric_times(t,cfg),b,cfg)
    else:
        epoch=override["epoch_jd"]
        if not np.isfinite(epoch): raise ValueError("Nonfinite transit epoch")
        local=dict(cfg,transit_epoch_jd=epoch)
        if override["scale"]=="legacy_synthetic_jd_utc":
            vs,vp,w=geometry(t,b,local)
        elif override["scale"]=="BJD_TDB":
            vs,vp,w=geometry(barycentric_times(t,cfg),b,local)
        else: raise ValueError("Unsupported transit timing scale")
    return t,am,vs,vp,w

def load(roots,cfg,k):
    blocks=[]; grids=[]; segment_names=[]
    for night,root in enumerate(roots):
        t,am,vs,vp,weight=metadata(root,cfg)
        y,fh=fits.getdata(root/f"order_{k}.fits",header=True)
        y=y.astype(float)
        s,sh=fits.getdata(root/f"sigma_{k}.fits",header=True)
        s=s.astype(float)
        w,h=fits.getdata(root/f"wave_{k}.fits",header=True)
        if y.ndim!=2 or s.shape!=y.shape or len(y)!=len(t): raise ValueError("Invalid flux or sigma shape")
        if w.ndim==1: w=np.broadcast_to(w,y.shape)
        if w.shape!=y.shape: raise ValueError("Invalid native wavelength shape")
        if str(h.get("WAVEFRAM",cfg.get("wavelength_frame",""))).upper() not in ("TOPOCENT","TOPOCENTRIC"): raise ValueError("Require confirmed topocentric wavelengths")
        medium=str(h.get("WAVEMED",cfg.get("wavelength_medium",""))).lower()
        if medium not in ("air","vacuum") or h.get("BUNIT",cfg.get("wavelength_unit"))!="nm": raise ValueError("Require confirmed wavelength medium and nm units")
        names={str(header["SEGMENT"]) for header in (h,fh,sh) if "SEGMENT" in header}
        if len(names)>1: raise ValueError("Inconsistent segment headers")
        segment_names.extend(names)
        if np.any(np.isfinite(s)&(s<0)): raise ValueError("Negative sigma")
        g=np.isfinite(y)&np.isfinite(s)&(s>0)
        counts=[]; ee=[]
        for i,row in enumerate(w):
            valid=np.isfinite(row)&(row>0)
            n=int(valid.sum())
            if n<2 or not valid[:n].all() or not np.isnan(row[n:]).all() or np.any(np.diff(row[:n])<=0):
                raise ValueError(f"Invalid native wavelength grid: {root}, segment {k}, exposure {i}")
            if g[i,n:].any(): raise ValueError("Usable measurements beyond native wavelength coverage")
            counts.append(n)
            e=vacuum(pixel_edges(row[:n]),medium)
            ee.append(np.pad(e,(0,y.shape[1]+1-len(e)),constant_values=np.nan))
        grids.append(np.stack(ee))
        if not np.all(g.any(axis=1)): raise ValueError("Exposure without valid pixels")
        blocks.append(dict(y=y,sigma=s,valid=g,rv=vs,vp=vp,weight=weight,am=am,seed=np.full(len(t),night),exposure=np.arange(len(t)),native_pixel_count=np.asarray(counts,dtype=int)))
    if len(set(segment_names))>1: raise ValueError(f"Detector segment identity differs across nights: {segment_names}")
    width=max(b["y"].shape[1] for b in blocks)
    for b in blocks:
        pad=width-b["y"].shape[1]
        if pad:
            b["y"]=np.pad(b["y"],((0,0),(0,pad)),constant_values=0.)
            b["sigma"]=np.pad(b["sigma"],((0,0),(0,pad)),constant_values=1.)
            b["valid"]=np.pad(b["valid"],((0,0),(0,pad)),constant_values=False)
    edges=np.concatenate([np.pad(e,((0,0),(0,width+1-e.shape[1])),constant_values=np.nan) for e in grids])
    if np.isfinite(edges).all() and np.all(edges==edges[0]): edges=edges[0].copy()
    return edges,{k:np.concatenate([b[k] for b in blocks]) for k in blocks[0]}

def make_joint(edges,d,cfg,master,spacing,ids,norm):
    J=Joint(edges if edges.ndim==1 else edges[ids],cfg["resolution"],d["rv"][ids],d["y"][ids],d["sigma"][ids],d["valid"][ids].copy(),d["am"][ids],master,spacing,cfg["oversampling"],1e-6)
    J.fit_throughput=cfg.get('fit_throughput',False)
    J.norm=norm; J.y=np.where(J.g,d["y"][ids]/norm,0)
    J.raw_sigma=np.where(J.g,d["sigma"][ids]/norm,1.)
    J.sig=np.maximum(J.raw_sigma,1e-6); J.w=np.where(J.g,1/J.sig,0)
    return J

def select(edges,d,cfg,master,out):
    oot=np.flatnonzero(d["weight"]==0)
    train,val,test,score=partitions(d["seed"][oot],d["exposure"][oot],d["weight"][oot],d["y"].shape[1])
    norm=float(np.median(d["y"][oot[train]][d["valid"][oot[train]]]))
    if not np.isfinite(norm) or norm<=0: raise ValueError("Invalid OOT normalization")
    inst=C/cfg["resolution"]
    spacings=sorted(set([round(inst/3,2),round(inst/2,2),round(min(inst,max(inst/2,cfg["vsini_kms"]/4)),2)]))
    out.mkdir()
    rows=[]; best=None
    for spacing in spacings:
        J=make_joint(edges,d,cfg,master,spacing,oot,norm)
        sig=J.sig.copy(); weights=J.w.copy(); c=np.ones(J.n); q=np.zeros((len(oot),J.nuisance_size)); parent=None
        for lam in cfg["stellar_penalties"]:
            ci=c.copy(); qi=q.copy(); rec=dict(spacing_kms=spacing,penalty=lam)
            try:
                stages=[(.01,100),(.001,100),(1e-6,100)] if parent is None else []
                if not stages or stages[-1][1]!=lam: stages.append((1e-6,lam))
                for floor,pen in stages:
                    J.sig=np.maximum(sig,floor); J.w=np.where(J.g,1/J.sig,0)
                    ci,qi,h=optimize_profile(J,train,ci,qi,pen,80,"selection",tol=.005)
                    from .observational_component_plots import save_components
                    save_components(J,ci,qi,dict(seed=d["seed"][oot],exposure=d["exposure"][oot],weight=d["weight"][oot]),out/f"spacing_{spacing}_penalty_{lam}_floor_{floor}",ids=train,status=h[-1]["status"])
                    if h[-1]["status"]!="stationarity_verified": raise RuntimeError("Uncertified stage")
                J.sig=sig; J.w=weights
                if ci.min()<=1.01e-4 or ci.max()>=19.99: raise RuntimeError("Coefficient boundary")
                c,q,parent=ci.copy(),qi.copy(),lam
                v,_=heldout(J,val,ci,qi,score); rec.update(status="stationarity_verified",validation=v)
                if best is None or v["chi2_per_valid"]<best[0]: best=(v["chi2_per_valid"],spacing,lam,ci.copy(),qi.copy(),J.knots.copy())
            except (RuntimeError,ValueError,np.linalg.LinAlgError) as exc: rec.update(status="failed",error=str(exc))
            finally: J.sig=sig; J.w=weights
            rows.append(rec); print(json.dumps(rec),flush=True)
        del J
    if best is None:
        (out/"selection_failed.json").write_text(json.dumps(dict(candidates=rows,train_ids=train.tolist(),validation_ids=val.tolist(),test_ids=test.tolist()),indent=2))
        raise RuntimeError("No certified stellar candidate")
    _,spacing,lam,c,q,k=best
    J=make_joint(edges,d,cfg,master,spacing,oot,norm)
    v,_=heldout(J,test,c,q,score)
    report=dict(selected_spacing_kms=spacing,selected_penalty=lam,candidates=rows,heldout_test=v,train_ids=train.tolist(),validation_ids=val.tolist(),test_ids=test.tolist(),exposure_seed=d["seed"][oot].tolist(),source_exposure=d["exposure"][oot].tolist())
    (out/"selection.json").write_text(json.dumps(report,indent=2))
    np.savez_compressed(out/"selected_training.npz",stellar_knots=k,stellar_coefficients=c,log_columns=q,normalization=norm,spacing=spacing,penalty=lam)
    return spacing,lam

def worker(plan,k):
    from .native_planet_blind import fit_observation_arrays
    cfg=plan["config"]; out=Path(plan["output"]); master=Path(plan["master"])
    edges,d=load([Path(x) for x in plan["observations"]],cfg,k)
    sel=out/f"selection_{k:02d}"
    if cfg.get('reuse_selection'):
        import shutil
        source=Path(cfg['reuse_selection'])/f'selection_{k:02d}'
        for n,digest in cfg['selection_hashes'][str(k)].items():
            if sha(source/n)!=digest: raise ValueError('Selection source changed')
        shutil.copytree(source,sel)
        for n,digest in cfg['selection_hashes'][str(k)].items():
            if sha(sel/n)!=digest: raise ValueError('Selection copy changed')
        report=json.loads((sel/'selection.json').read_text())
        spacing,lam=report['selected_spacing_kms'],report['selected_penalty']
    else:
        spacing,lam=select(edges,d,cfg,master,sel)
    root=out/f"segment_{k:02d}"
    fit_observation_arrays(edges,d,cfg,master,root,spacing,lam,sel,k)
    rank=export(root)
    return dict(segment=k,status="certified",rank=rank,measurement_sha256=sha(root/"measurement.npz"),stellar_spacing_kms=spacing,stellar_penalty=lam)

def main(argv=None):
    p=argparse.ArgumentParser(prog="exoatmosim extract",description=__doc__)
    p.add_argument("--planet",required=True); p.add_argument("--data-root","--data-dir",type=Path,default=Path(os.environ.get("EXOATMOSIM_DATA_ROOT","data")))
    g=p.add_mutually_exclusive_group(required=True); g.add_argument("--dates",nargs="+"); g.add_argument("--observations",nargs="+",type=Path)
    p.add_argument("--orbit",choices=["fixed","constrained","free"],default="fixed")
    p.add_argument("--config",type=Path,required=True); p.add_argument("--master",type=Path,required=True); p.add_argument("--output",type=Path,required=True)
    p.add_argument("--workers",type=int,default=4); p.add_argument("--resume",action="store_true"); p.add_argument("--dry-run",action="store_true")
    p.add_argument("--manifest-only",action="store_true",help="Validate and save observation manifest without running intrinsic extraction")
    p.add_argument("--transit-times",type=Path,help="Explicit per-observation transit epochs (JSON); legacy synthetic UTC is opt-in only")
    p.add_argument("--segments",type=int,nargs="+",help="Explicit detector segment indices; default all 21")
    p.add_argument("--obs-times-convention",choices=["midpoint_utc_berv_add_kms"],help="Only after confirming obs_times provenance")
    p.add_argument("--wavelength-frame",choices=["topocentric"])
    p.add_argument("--wavelength-medium",choices=["air","vacuum"])
    p.add_argument("--wavelength-unit",choices=["nm"])
    p.add_argument('--fit-throughput',action='store_true',help='Fit a positive scalar per exposure; differential transit spectrum only')
    p.add_argument('--bounded-stellar',action='store_true')
    p.add_argument('--reuse-selection',type=Path,help='Previous extraction with identical inputs and physical settings')
    a=p.parse_args(argv)
    segments=sorted(set(a.segments)) if a.segments is not None else list(range(21))
    if any(k not in range(21) for k in segments): p.error("Segment indices must be 0 through 20")
    if a.orbit!="fixed": p.error("Only fixed orbit implemented")
    if a.workers<1: p.error("Invalid workers")
    cfg=json.loads(a.config.read_text()) if a.config.suffix.lower()==".json" else system_config(a.config,a.planet)
    for key in ("obs_times_convention","wavelength_frame","wavelength_medium","wavelength_unit"):
        value=getattr(a,key)
        if value is not None:
            if key in cfg and cfg[key]!=value: raise ValueError(f"Conflicting {key}")
            cfg[key]=value
    if a.fit_throughput: cfg['fit_throughput']=True
    if cfg["planet"]!=a.planet: raise ValueError("Planet mismatch")
    if cfg["time_convention"]!="midpoint_jd_utc" or cfg["berv_convention"]!="add_to_observed": raise ValueError("Unsupported time or BERV convention")
    if cfg["stellar_penalties"]!=sorted(set(cfg["stellar_penalties"]),reverse=True) or min(cfg["stellar_penalties"])<=0: raise ValueError("Invalid penalty grid")
    root=a.data_root/a.planet.replace(" ","_")
    roots=[x.resolve() for x in (a.observations or [root/"observations"/x for x in a.dates])]
    if len(set(roots))!=len(roots): raise ValueError("Repeated observations")
    if a.transit_times is not None:
        times=json.loads(a.transit_times.read_text())
        if not isinstance(times,dict): raise ValueError("Expected mapping of observation directories to epochs")
        times={str(Path(k).resolve()):v for k,v in times.items()}
        if set(times)!=set(map(str,roots)): raise ValueError("Transit timing paths must match all observation directories")
        for value in times.values():
            if set(value)!={"epoch_jd","scale"} or value["scale"] not in ("legacy_synthetic_jd_utc","BJD_TDB") or not np.isfinite(value["epoch_jd"]): raise ValueError("Invalid transit timing entry")
            if value["scale"]=="legacy_synthetic_jd_utc" and a.dates: raise ValueError("Legacy synthetic timing requires explicit observation directories")
        cfg["transit_times"]=times
    out=(a.output if a.output.is_absolute() else root/"extractions"/a.output).resolve()
    files={}
    for r in roots:
        for n in ["observing_conditions.ecsv" if (r/"observing_conditions.ecsv").is_file() else "obs_times"]+[f"{s}_{k}.fits" for k in segments for s in ("order","sigma","wave")]:
            files[str(r/n)]=sha(r/n)
    files[str(a.config.resolve())]=sha(a.config)
    if a.transit_times is not None: files[str(a.transit_times.resolve())]=sha(a.transit_times)
    plan=dict(config=cfg,observations=list(map(str,roots)),master=str(a.master.resolve()),master_sha256=sha(a.master),output=str(out),input_sha256=files,orbit="fixed",limitations="Common native detector grid only; uniform stellar disk, midpoint geometry, versioned orbital model (rvtrace_v1 includes stellar reflex; legacy does not), independent provided detector noise, fixed Gaussian LSF. Planet regularization fixed; stellar selected on OOT.")
    if cfg.get('fit_throughput',False): plan['limitations']+=' Scalar throughput profiled per exposure; absolute stellar and broadband transit normalization not measured.'
    if segments!=list(range(21)): plan["segments"]=segments
    if a.bounded_stellar: cfg['bounded_stellar']=True
    if a.reuse_selection:
        previous=a.reuse_selection.resolve()
        if previous==out: raise ValueError('Reuse selection requires separate output')
        old=json.loads((previous/'extraction_manifest.json').read_text())
        for key in ('observations','master_sha256','input_sha256','orbit'):
            if old[key]!=plan[key]: raise ValueError(f'Selection provenance differs: {key}')
        if old['config']!={k:v for k,v in cfg.items() if k!='bounded_stellar'}: raise ValueError('Selection configuration differs')
        cfg['reuse_selection']=str(previous)
        cfg['selection_hashes']={str(k):{n:sha(previous/f'selection_{k:02d}'/n) for n in ('selection.json','selected_training.npz')} for k in segments}
    diagnostics=[]
    for r in roots:
        t,am,vs,vp,w=metadata(r,cfg)
        inside=w>0
        diagnostics.append(dict(path=str(r),exposures=len(t),oot=int((~inside).sum()),in_transit=int(inside.sum()),jd_utc_range=[float(t.min()),float(t.max())],planet_observer_rv_range_kms=[float(vp[inside].min()),float(vp[inside].max())] if inside.any() else None,weight_sum=float(w.sum())))
    plan["geometry_diagnostics"]=diagnostics
    for k in segments:
        edges,d=load(roots,cfg,k)
        if edges.ndim==2:
            plan['limitations']=plan['limitations'].replace('Common native detector grid only','Night-specific native detector grids; unequal pixel counts masked in storage; common grid within each night')
        print(json.dumps(dict(segment=k,grid_shape=list(edges.shape),nights=[dict(night=str(r),exposures=int(np.sum(d['seed']==j)),native_pixels=int(d['native_pixel_count'][d['seed']==j][0]),valid_pixels=int(d['valid'][d['seed']==j].sum()),oot=int(np.sum((d['seed']==j)&(d['weight']==0))),in_transit=int(np.sum((d['seed']==j)&(d['weight']>0)))) for j,r in enumerate(roots)])),flush=True)
        if not np.any(d["weight"]>0): raise ValueError("No in-transit data")
        for night in range(len(roots)):
            if np.sum((d["seed"]==night)&(d["weight"]==0))<10: raise ValueError("Insufficient OOT data per night")
    if a.dry_run:
        print(json.dumps({k:v for k,v in plan.items() if k!="input_sha256"},indent=2)); return
    out.mkdir(parents=True,exist_ok=a.resume)
    lock=(out/".lock").open("a"); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    manifest=out/"extraction_manifest.json"
    if manifest.exists():
        if json.loads(manifest.read_text())!=plan: raise ValueError("Resume manifest mismatch")
    else: manifest.write_text(json.dumps(plan,indent=2))
    if a.manifest_only:
        print(f"Manifest saved: {manifest}",flush=True); lock.close(); return
    rows={r["segment"]:r for r in json.loads((out/"segments.json").read_text())} if (out/"segments.json").exists() else {}
    def run(k):
        old=rows.get(k,{})
        if old.get("status")=="certified":
            if sha(out/f"segment_{k:02d}"/"measurement.npz")!=old["measurement_sha256"]: raise ValueError("Certified hash mismatch")
            return old
        for path in (out/f"segment_{k:02d}",out/f"selection_{k:02d}",out/f"segment_{k:02d}.log"):
            if path.exists(): path.rename(path.with_name(path.name+f".interrupted_{time.time_ns()}"))
        with (out/f"segment_{k:02d}.log").open("w") as log:
            subprocess.run([sys.executable,"-u","-m","exoatmosim.observational_extract","--worker",str(manifest),str(k)],stdout=log,stderr=subprocess.STDOUT,check=True)
        return json.loads((out/f"segment_{k:02d}"/"certificate.json").read_text())
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        futures={pool.submit(run,k):k for k in segments}
        for f in as_completed(futures):
            k=futures[f]
            try: rec=f.result()
            except Exception as exc: rec=dict(segment=k,status="failed",error=str(exc))
            rows[k]=rec; tmp=out/"segments.tmp"; tmp.write_text(json.dumps([rows[i] for i in sorted(rows)],indent=2)); tmp.replace(out/"segments.json")
            print(json.dumps(rec),flush=True)
    if segments==list(range(21)): overview(out,[rows[i] for i in sorted(rows)])
    if any(r["status"]!="certified" for r in rows.values()): raise RuntimeError("Incomplete extraction; inspect logs")
    lock.close()

if __name__=="__main__":
    if len(sys.argv)==4 and sys.argv[1]=="--worker":
        plan=json.loads(Path(sys.argv[2]).read_text()); k=int(sys.argv[3]); rec=worker(plan,k)
        (Path(plan["output"])/f"segment_{k:02d}"/"certificate.json").write_text(json.dumps(rec,indent=2))
    else: main()
