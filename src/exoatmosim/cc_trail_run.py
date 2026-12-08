"""Runner for trail diagnostics; original and injected inputs remain read-only."""
import json
from pathlib import Path
import numpy as np

def run(a):
    import h5py
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from datetime import date
    from .workflow import _locations
    from .config import Config
    from .cc import expected_planet_kp
    from .cc_real import load_order,orbit,digest,template_vacuum,run_real
    from .cc_grid import load_mask
    from .cc_diagnostics import phase_ab
    from .cc_trail import normalize_oot,pixel_keep,shift_ab,weighted_stack,zstat,exact_scan
    import re
    config,model,_=_locations(a.config,a.seed)
    cfg=Config.from_file(config)
    template=model/"templates"/f"{a.species}.fits"
    if digest(model/"config")!=digest(config):
        raise ValueError("Template configuration differs")
    wave,depth=template_vacuum(template)
    kp=expected_planet_kp(config)
    systemic=cfg.get_float("vsys")
    original=config.parent/"observations"
    datasets={"original":original}
    inj=None
    if a.injection:
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*",a.injection):
            raise ValueError("Invalid injection label")
        root=config.parent/"injections"/a.injection
        inj=json.loads((root/"injection.json").read_text())
        if inj["config_sha256"]!=digest(config) or inj["template_sha256"]!=digest(template) or inj["seed"]!=a.seed or inj["species"]!=a.species:
            raise ValueError("Injection provenance mismatch")
        if not set(a.night)<=set(inj["nights"]):
            raise ValueError("Night not in injection")
        datasets={"injected":root/"observations"}
        if a.compare_original: datasets["original"]=original
        for key,entry in inj["orders"].items():
            night,name=key.split("/")
            if night not in a.night: continue
            if digest(root/"observations"/night/"poseidon_raw"/name)!=entry["injected_sha256"]:
                raise ValueError("Injected input changed: "+key)
            if a.compare_original and digest(original/night/"poseidon_raw"/name)!=entry["original_sha256"]:
                raise ValueError("Original input changed: "+key)
    offset=a.vsys_offset if a.vsys_offset is not None else (inj["residual_vsys"] if inj else 0.)
    if not np.isfinite(offset): raise ValueError("Invalid systemic offset")
    intervals=json.loads(a.pixel_mask.read_text()) if a.pixel_mask else []
    rv=np.arange(-int(a.rv_limit/a.step),int(a.rv_limit/a.step)+1)*a.step
    dv=np.arange(-int(a.rest_limit/a.step),int(a.rest_limit/a.step)+1)*a.step
    for night in a.night:
        if date.fromisoformat(night).isoformat()!=night: raise ValueError("Invalid night")
    available={f"{n}/{p.stem}" for n in a.night for p in (next(iter(datasets.values()))/n/"poseidon_raw").glob("order_*.h5")}
    excluded,_,mask=load_mask(a.order_mask,available)
    for root in datasets.values():
        if {f"{n}/{p.stem}" for n in a.night for p in (root/n/"poseidon_raw").glob("order_*.h5")}!=available:
            raise ValueError("Dataset order sets differ")
    if a.telluric_audit is not None:
        audit=json.loads((a.telluric_audit/"audit.json").read_text())
        if audit["config_sha256"]!=digest(config) or not set(a.night)<=set(audit["nights"]):
            raise ValueError("Telluric audit provenance mismatch")
    if a.stellar_reference is not None:
        stellar_meta=json.loads((a.stellar_reference/"stellar.json").read_text())
        if stellar_meta["config_sha256"]!=digest(config) or not set(a.night)<=set(stellar_meta["nights"]):
            raise ValueError("Stellar reference provenance mismatch")
    a.output.mkdir(parents=True,exist_ok=False)
    (a.output/"settings.json").write_text(json.dumps(dict(config_sha256=digest(config),template_sha256=digest(template),kp=kp,systemic=systemic,planet_offset=offset,injection=a.injection,mask=mask,pixel_intervals=intervals,stellar_reference=str(a.stellar_reference) if a.stellar_reference else None,stellar_support_only=a.stellar_support_only,telluric_audit=str(a.telluric_audit) if a.telluric_audit else None,min_transmission=a.min_transmission,oot_mask_threshold=a.oot_mask_threshold,continuum_method="weighted exposure constant in none mode; legacy temporal projection otherwise",sysrem=a.sysrem,nights=a.night,step=a.step,rv_limit=a.rv_limit,rest_limit=a.rest_limit,limitations="OOT reference treated as fixed; diagonal noise; descriptive phase CCF is not SYSREM model filtered; exact scan conditional on fitted basis; no RM/CLV correction or calibrated significance"),indent=2))
    combined={}
    quality_masks={}
    stellar_cache={}
    def plot_map(ax,x,t,Z,track,star,inside,title):
        bound=np.nanpercentile(np.abs(Z),99) if np.isfinite(Z).any() else 1.
        bound=bound or 1.
        im=ax.pcolormesh(x,t,Z,shading="auto",cmap="RdBu_r",vmin=-bound,vmax=bound)
        ax.plot(track,t,color="limegreen",lw=1,label="Planet")
        ax.plot(star,t,color="orange",lw=1,label="Star")
        ax.set_xlim(x[0],x[-1])
        ax.set(title=title,xlabel="RV (km/s)",ylabel="Hours from predicted mid-transit")
        ax.legend(fontsize=7)
        ax.figure.colorbar(im,ax=ax,label="Descriptive Z")
        if inside.any():
            for y in (t[inside][0],t[inside][-1]): ax.axhline(y,color="k",ls=":",lw=.7)
    for mode in a.sysrem:
        for label,root in datasets.items():
            jointA=np.zeros_like(dv); jointB=np.zeros_like(dv)
            for night in sorted(a.night):
                obs=root/night
                paths=sorted((obs/"poseidon_raw").glob("order_*.h5"))
                if not paths: raise FileNotFoundError(obs)
                ref=load_order(paths[0])
                rows=[r.split() for r in (obs/"obs_times").read_text().splitlines() if r.strip() and not r.lstrip().startswith("#")]
                if len(rows)!=len(ref["bjd_tdb"]) or any(len(r)<5 for r in rows): raise ValueError("Timing mismatch")
                duration=np.array([float(r[2]) for r in rows])
                if not np.allclose([float(r[0]) for r in rows],ref["mjd_utc"],rtol=0,atol=1e-8) or not np.allclose([float(r[4]) for r in rows],ref["V_bary"],rtol=0,atol=1e-6): raise ValueError("Timing/BERV mismatch")
                phi,light,_,e,w=orbit(cfg,ref["bjd_tdb"],duration)
                weight=(1-light)/cfg.get_float("RpRstar")**2
                inside=weight>0
                g=np.cos(phi+w)+e*np.cos(w)
                track=systemic+offset-kp*g-ref["V_bary"]
                star=systemic+cfg.get_float("K")*g-ref["V_bary"]
                tc=cfg.get_float("Tc"); period=cfg.get_float("P")
                epoch=tc+round((np.median(ref["bjd_tdb"])-tc)/period)*period
                t=(ref["bjd_tdb"]-epoch)*24
                if track.min()+dv.min()<rv.min() or track.max()+dv.max()>rv.max():
                    raise ValueError("Increase --rv-limit to cover shifted rest-frame grid")
                prep=None
                if mode!="none":
                    prep=obs/"cc"/f"sysrem_{mode}"/"prepared"
                    if not prep.exists():
                        run_real(config,night=night,seed=a.seed,sysrem=int(mode),species=[a.species],prepare_only=True,observation_root=root)
                    meta=json.loads((prep/"preparation.json").read_text())
                    if any(meta.get(k)!=v for k,v in dict(night=night,seed=a.seed,sysrem=int(mode),config_sha256=digest(config),obs_times_sha256=digest(obs/"obs_times"),orders={p.name:digest(p) for p in paths}).items()):
                        raise ValueError("Stale preparation: "+str(prep))
                A=np.zeros((len(t),len(rv))); B=A.copy()
                EA=np.zeros_like(dv); EB=EA.copy()
                used=[]
                order_profiles=[]; quality=[]
                for path in paths:
                    if f"{night}/{path.stem}" in excluded: continue
                    d=load_order(path)
                    for key in ("mjd_utc","bjd_tdb","V_bary"):
                        if not np.array_equal(d[key],ref[key]): raise ValueError("Inconsistent order metadata")
                    wl=d["wl_grid"][0]
                    if prep is None:
                        res,sig=normalize_oot(d["flux"][0],d["sigma"][0],inside)
                        basis=None
                    else:
                        with h5py.File(prep/path.stem/"data_processed.hdf5","r") as h:
                            res=h["residuals"][0]; sig=h["uncertainties"][0]; basis=h["Bs"][0]
                            if not np.array_equal(wl,h["wl_grid"][0]) or not np.allclose(phi,h["phi"][:],rtol=0,atol=1e-10) or not np.allclose(ref["V_bary"],h["V_bary"][:],rtol=0,atol=1e-9) or not np.allclose(light,h["transit_weight"][:],rtol=0,atol=1e-12):
                                raise ValueError("Prepared metadata differs")
                    # Derive quality diagnostics from uninjected OOT spectra only,
                    # identically for injected and original analyses.
                    key=(night,path.name)
                    if key not in quality_masks:
                        raw=load_order(original/night/"poseidon_raw"/path.name)
                        if not np.array_equal(raw["wl_grid"][0],wl) or not np.array_equal(raw["bjd_tdb"],ref["bjd_tdb"]):
                            raise ValueError("Original and trial wavelength/time grids differ")
                        rr,ss=normalize_oot(raw["flux"][0],raw["sigma"][0],inside)
                        oo=rr[~inside]; os=ss[~inside]
                        # Remove one scalar continuum from each OOT exposure before
                        # measuring wavelength-local variability.
                        iv=1/os**2
                        oo=oo-(np.sum(oo*iv,axis=1)/np.sum(iv,axis=1))[:,None]
                        center=np.median(oo,axis=0)
                        scatter=1.4826*np.median(np.abs(oo-center),axis=0)
                        ratio=scatter/np.median(os,axis=0)
                        keep=pixel_keep(wl,intervals)
                        if a.oot_mask_threshold is not None:
                            keep &= ratio<=a.oot_mask_threshold
                        if a.telluric_audit is not None:
                            with np.load(a.telluric_audit/night/(path.stem+".npz"),allow_pickle=False) as q:
                                if str(q["raw_sha256"])!=digest(original/night/"poseidon_raw"/path.name) or not np.allclose(q["wavelength_um"],wl,rtol=0,atol=1e-12):
                                    raise ValueError("Telluric audit order provenance mismatch")
                                transmission=q["min_transmission"]
                                if transmission.shape!=wl.shape or not np.isfinite(transmission).all():
                                    raise ValueError("Invalid audit transmission")
                                keep &= transmission>=a.min_transmission
                        quality_masks[key]=(keep,wl.copy(),scatter,ratio,center)
                    keep,qwl,scatter,ratio,center=quality_masks[key]
                    if a.stellar_reference is not None:
                        if key not in stellar_cache:
                            sp=a.stellar_reference/night/(path.stem+".npz")
                            if not sp.exists():
                                stellar_cache[key]=None
                            else:
                                with np.load(sp,allow_pickle=False) as q:
                                    rawpath=original/night/"poseidon_raw"/path.name
                                    if str(q["raw_sha256"])!=digest(rawpath) or not np.array_equal(q["wavelength_um"],wl) or not np.array_equal(q["bjd_tdb"],d["bjd_tdb"]) or not np.array_equal(q["oot"],~inside):
                                        raise ValueError("Stellar reference order mismatch")
                                    for sn,so,sh in zip(q["source_nights"],q["source_orders"],q["source_sha256"]):
                                        if digest(original/str(sn)/"poseidon_raw"/(str(so)+".h5"))!=str(sh):
                                            raise ValueError("Stellar reference source changed")
                                    sr=q["reference"].copy()
                                    sk=keep&q["keep"].astype(bool)
                                if sk.sum()<20:
                                    stellar_cache[key]=None
                                else:
                                    if sr.shape!=d["flux"][0].shape or not np.isfinite(sr[:,sk]).all() or np.any(sr[:,sk]<=0):
                                        raise ValueError("Invalid stellar reference")
                                    raw=load_order(rawpath)
                                    scale=np.median(raw["flux"][0][:,sk]/sr[:,sk],axis=1)
                                    if not np.isfinite(scale).all() or np.any(scale<=0):
                                        raise ValueError("Invalid original continuum scale")
                                    stellar_cache[key]=(sk,sr[:,sk]*scale[:,None])
                        item=stellar_cache[key]
                        if item is None:
                            print("Skipping insufficient stellar support:",night,path.stem,flush=True)
                            continue
                        keep,reference=item
                        if not a.stellar_support_only:
                            # Identical reference and continuum scale for original and injection.
                            res[:,keep]=d["flux"][0][:,keep]/reference-1
                            sig[:,keep]=d["sigma"][0][:,keep]/reference
                    quality.append((path.stem,qwl,scatter,ratio,center,keep))
                    if keep.sum()<20: continue
                    wl=wl[keep]; res=res[:,keep]; sig=sig[:,keep]
                    if wl.min()/(1+rv.max()/299792.458)<wave[0] or wl.max()/(1+rv.min()/299792.458)>wave[-1]:
                        print("Skipping insufficient template coverage:",night,path.stem,flush=True); continue
                    x,y=phase_ab(wave,depth,wl,res,sig,rv)
                    A+=x; B+=y
                    x,y=exact_scan(wave,depth,wl,res,sig,basis,track,weight,dv)
                    EA+=x; EB+=y
                    order_profiles.append((path.stem,x,y))
                    used.append(path.stem)
                    print(mode,label,night,path.stem,flush=True)
                if not used or not np.any(EB>0): raise ValueError("No informative orders")
                PA,PB=shift_ab(A,B,rv,track,dv)
                SA,SB=weighted_stack(PA,PB,weight)
                OA,OB=weighted_stack(PA,PB,(~inside).astype(float))
                jointA+=EA; jointB+=EB
                folder=a.output/f"sysrem_{mode}"/label/night
                folder.mkdir(parents=True)
                np.savez_compressed(folder/"trail.npz",rv=rv,dv=dv,bjd_tdb=ref["bjd_tdb"],hours=t,weight=weight,planet=track,star=star,A=A,B=B,planet_A=PA,planet_B=PB,stack_A=SA,stack_B=SB,oot_A=OA,oot_B=OB,exact_A=EA,exact_B=EB)
                (folder/"orders.json").write_text(json.dumps(used))
                names=np.array([q[0] for q in order_profiles])
                aa=np.stack([q[1] for q in order_profiles])
                bb=np.stack([q[2] for q in order_profiles])
                np.savez_compressed(folder/"order_profiles.npz",orders=names,dv=dv,A=aa,B=bb)
                fig,ax=plt.subplots(figsize=(9,max(4,len(names)*.28)),layout="constrained")
                zz=zstat(aa,bb)
                bound=np.nanpercentile(np.abs(zz),99) or 1.
                im=ax.pcolormesh(dv,np.arange(len(names)),zz,shading="auto",cmap="RdBu_r",vmin=-bound,vmax=bound)
                ax.set(yticks=np.arange(len(names)),yticklabels=names,xlabel="Planet-frame RV (km/s)",title="Per-order exact fixed-orbit profiles")
                ax.axvline(0,color="k",ls=":")
                fig.colorbar(im,ax=ax,label="Nominal Z")
                fig.savefig(folder/"order_profiles.png",dpi=180); plt.close(fig)
                qdir=folder/"wavelength_quality"
                qdir.mkdir()
                for name,qwl,scatter,ratio,center,keep in quality:
                    np.savez_compressed(qdir/(name+".npz"),wavelength_um=qwl,oot_scatter=scatter,scatter_over_sigma=ratio,oot_center=center,keep=keep)
                fig,axs=plt.subplots(len(quality),1,figsize=(11,max(3,len(quality)*1.25)),squeeze=False,layout="constrained")
                for ax,(name,qwl,scatter,ratio,center,keep) in zip(axs[:,0],quality):
                    ax.plot(qwl,ratio,lw=.6)
                    ax.scatter(qwl[~keep],ratio[~keep],s=3,c="red")
                    if a.oot_mask_threshold is not None: ax.axhline(a.oot_mask_threshold,color="gray",ls=":")
                    ax.set(ylabel=name)
                axs[-1,0].set_xlabel("Vacuum wavelength (um)")
                fig.suptitle("Original OOT robust residual scatter / measured sigma; red = masked")
                fig.savefig(folder/"wavelength_quality.png",dpi=140); plt.close(fig)
                fig,axs=plt.subplots(1,3,figsize=(15,5),layout="constrained")
                plot_map(axs[0],rv,t,zstat(A,B),track,star,inside,"Topocentric")
                axs[0].axvline(0,color="gray",ls="--",label="Telluric")
                plot_map(axs[1],dv,t,zstat(PA,PB),np.zeros_like(track),star-track,inside,"Planet rest frame")
                axs[1].plot(-track,t,color="gray",ls="--",lw=1,label="Telluric")
                for ax in axs[:2]: ax.legend(fontsize=7)
                axs[2].plot(dv,zstat(EA,EB),label="Exact fixed-orbit")
                axs[2].plot(dv,zstat(SA,SB),label="Descriptive IT stack",alpha=.7)
                axs[2].plot(dv,zstat(OA,OB),label="Descriptive OOT control",alpha=.7)
                axs[2].axvline(0,color="k",ls=":")
                axs[2].set(xlabel="Planet-frame RV (km/s)",ylabel="Nominal Z",title="Collapsed profiles")
                axs[2].legend(fontsize=8)
                fig.suptitle(f"{label} | SYSREM {mode} | {night}")
                fig.savefig(folder/"trail.png",dpi=180); plt.close(fig)
            combined[mode,label]=(jointA,jointB)
            folder=a.output/f"sysrem_{mode}"/label
            np.savez_compressed(folder/"joint_profile.npz",dv=dv,A=jointA,B=jointB)
        fig,axs=plt.subplots(2,1,figsize=(8,7),sharex=True,layout="constrained")
        for label in datasets:
            A,B=combined[mode,label]
            axs[0].plot(dv,zstat(A,B),label=label)
            axs[1].plot(dv,np.divide(A,B,out=np.full_like(A,np.nan),where=B>0),label=label)
        for ax in axs: ax.axvline(0,color="k",ls=":"); ax.legend()
        axs[0].set(ylabel="Nominal Z",title=f"Joint exact fixed-orbit scan | SYSREM {mode}")
        axs[1].set(xlabel="Planet-frame RV (km/s)",ylabel="Recovered amplitude")
        fig.savefig(a.output/f"sysrem_{mode}"/"joint_comparison.png",dpi=180); plt.close(fig)
    print(a.output,flush=True)
    return 0
