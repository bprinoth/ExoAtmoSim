"""Read-only RV and telluric diagnostics for real-night CC.

Requires the existing local cc_real implementation. No SYSREM reruns.
Run python -m exoatmosim.cc_diagnostics --help.
"""
from pathlib import Path
import argparse
import csv
from datetime import date
import numpy as np

C = 299792.458


def rv_tracks(phi, berv, ecc, omega, kp, systemic):
    """Same stellar-omega convention as the eccentric CC implementation."""
    g = np.cos(phi + omega) + ecc * np.cos(omega)
    return systemic - kp * g - berv, -berv + systemic


def phase_ab(wave, depth, wl, residual, sigma, rv):
    """Per-exposure descriptive CCF; no transit weighting or SYSREM model projection.

    Remove weighted wavelength means from data and template. A and B have
    the same matched-filter units across orders. Correlated residuals mean
    A/sqrt(B) is NOT a calibrated significance.
    """
    if np.any(sigma <= 0) or not all(np.isfinite(x).all() for x in
                                      (wave, depth, wl, residual, sigma, rv)):
        raise ValueError("Invalid CCF input")
    if np.any(np.diff(wave) <= 0) or np.any(np.diff(wl) <= 0):
        raise ValueError("Wavelength grids must increase")
    if wl.min() / (1 + rv.max()/C) < wave[0] or wl.max() / (1 + rv.min()/C) > wave[-1]:
        raise ValueError("Insufficient Doppler template coverage")
    m = -np.interp(wl[None, :] / (1 + rv[:, None]/C), wave, depth)
    w = 1 / sigma**2
    sw = w.sum(axis=1)
    wm = w @ m.T
    wd = (w * residual).sum(axis=1)
    A = (w * residual) @ m.T - wd[:, None] * wm / sw[:, None]
    B = w @ (m*m).T - wm**2 / sw[:, None]
    return A, np.maximum(B, 0)


def zmap(A, B):
    return np.divide(A, np.sqrt(B), out=np.full_like(A, np.nan), where=B>0)


def read_night(config, night):
    from .config import Config
    from .cc_real import load_order, orbit
    from .cc import expected_planet_kp
    if date.fromisoformat(night).isoformat() != night:
        raise ValueError("Invalid night")
    cfg = Config.from_file(config)
    obs = config.parent / "observations" / night
    paths = sorted((obs / "poseidon_raw").glob("order_*.h5"),
                   key=lambda p: int(p.stem.split("_")[-1]))
    if not paths:
        raise FileNotFoundError(obs / "poseidon_raw")
    d = load_order(paths[0])
    rows = [r.split() for r in (obs/"obs_times").read_text().splitlines()
            if r.strip() and not r.lstrip().startswith("#")]
    if len(rows) != len(d["bjd_tdb"]) or any(len(r)<5 for r in rows):
        raise ValueError("obs_times length mismatch")
    duration = np.array([float(r[2]) for r in rows])
    if not np.isfinite(duration).all() or np.any(duration<=0):
        raise ValueError("Invalid durations")
    if not np.allclose([float(r[0]) for r in rows], d["mjd_utc"], rtol=0, atol=1e-8) or not np.allclose([float(r[4]) for r in rows], d["V_bary"], rtol=0, atol=1e-6):
        raise ValueError("Timing/BERV mismatch")
    phi, light, weight, ecc, omega = orbit(cfg, d["bjd_tdb"], duration)
    planet, star_approx = rv_tracks(phi, d["V_bary"], ecc, omega,
                                   expected_planet_kp(config), cfg.get_float("vsys"))
    # Include stellar reflex motion rather than the systemic track alone.
    star = star_approx + cfg.get_float("K") * (np.cos(phi+omega)+ecc*np.cos(omega))
    return obs, paths, d, phi, light, planet, star


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("config", type=Path)
    p.add_argument("--night", nargs="+", required=True)
    p.add_argument("--sysrem", type=int, default=3)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--species", default="H2O")
    p.add_argument("--rv-only", action="store_true")
    p.add_argument("--telluric-template", type=Path,
                   help="Optional two-column text file: vacuum microns, positive telluric absorption depth")
    p.add_argument("--exclude", nargs="*", default=[])
    p.add_argument("--rv-limit", type=float, default=150.)
    p.add_argument("--rv-step", type=float, default=1.)
    p.add_argument("--vsys-offset", type=float, default=0.,
                   help="Illustrative planet-only velocity offset in km/s")
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args(argv)
    if not np.isfinite([args.rv_limit,args.rv_step,args.vsys_offset]).all() or min(args.rv_limit,args.rv_step)<=0:
        p.error("Invalid RV grid")
    if len(set(args.night)) != len(args.night):
        p.error("Duplicate night")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from .cc_real import load_order, digest, template_vacuum
    import json
    args.config = args.config.resolve()
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    rv = np.arange(-int(args.rv_limit/args.rv_step),int(args.rv_limit/args.rv_step)+1)*args.rv_step
    if not args.rv_only:
        from .workflow import _locations
        _, model, _ = _locations(args.config,args.seed)
        wave, depth = template_vacuum(model/"templates"/f"{args.species}.fits")
        if args.telluric_template:
            tw, td = np.loadtxt(args.telluric_template, unpack=True)
    fig, axes = plt.subplots(1,len(args.night), figsize=(5*len(args.night),4), squeeze=False, layout="constrained")
    summary = []
    for ax, night in zip(axes[0],args.night):
        obs, paths, d, phi, light, planet, star = read_night(args.config,night)
        t = (d["bjd_tdb"]-d["bjd_tdb"][0])*24
        inside = light < 1
        folder = out/night
        folder.mkdir()
        np.savetxt(folder/"rv_tracks.csv", np.column_stack([d["bjd_tdb"],t,d["V_bary"],light,planet,star,planet+args.vsys_offset]),
                   delimiter=",",header="bjd_tdb,hours_since_start,berv_kms,transit_flux,planet_topocentric_kms,star_topocentric_kms,planet_offset_kms",comments="")
        ax.plot(t,planet,label="Planet")
        if args.vsys_offset:
            ax.plot(t,planet+args.vsys_offset,ls="--",label="Planet + offset")
        ax.plot(t,star,label="Star")
        ax.axhline(0,color="k",ls=":",label="Telluric")
        ax.scatter(t[inside],planet[inside],s=12,color="C0")
        ax.set(title=night,xlabel="Hours since first exposure",ylabel="Topocentric RV (km/s)")
        ax.legend(fontsize=8)
        row = dict(night=night,exposures=len(t),in_transit=int(inside.sum()),
                   berv_min=float(d["V_bary"].min()),berv_max=float(d["V_bary"].max()),
                   planet_in_min=float(planet[inside].min()),planet_in_max=float(planet[inside].max()),
                   min_abs_planet_in=float(np.min(np.abs(planet[inside]))))
        summary.append(row)
        print(row,flush=True)
        if args.rv_only:
            continue
        import h5py
        prep = obs/"cc"/f"sysrem_{args.sysrem}"/"prepared"
        meta = json.loads((prep/"preparation.json").read_text())
        if meta["config_sha256"] != digest(args.config) or meta["obs_times_sha256"] != digest(obs/"obs_times") or meta["orders"] != {x.name:digest(x) for x in paths}:
            raise ValueError("Stale preparation: "+str(prep))
        totals = {}
        order_rows = []
        for path in paths:
            name = path.stem
            if name in args.exclude or f"{night}/{name}" in args.exclude:
                continue
            raw = load_order(path)
            for key in ("bjd_tdb","mjd_utc","V_bary"):
                if not np.array_equal(raw[key],d[key]):
                    raise ValueError(f"{path}: inconsistent {key}")
            with h5py.File(prep/name/"data_processed.hdf5","r") as h:
                wl,res,sig = h["wl_grid"][0],h["residuals"][0],h["uncertainties"][0]
                if not np.allclose(h["phi"][:],phi,rtol=0,atol=1e-10) or not np.allclose(h["V_bary"][:],d["V_bary"],rtol=0,atol=1e-9):
                    raise ValueError("Prepared orbit mismatch")
            if res.shape != sig.shape or res.shape != raw["flux"][0].shape or not np.array_equal(wl,raw["wl_grid"][0]):
                raise ValueError("Prepared grid mismatch")
            templates = [("planet_template",wave,depth)]
            if args.telluric_template:
                templates.append(("telluric_template",tw,td))
            f, axs = plt.subplots(1,2+len(templates),figsize=(4*(2+len(templates)),4),layout="constrained")
            med=np.median(raw["flux"][0],axis=0)
            axs[0].plot(wl,med/np.median(med),lw=.7)
            axs[0].set(xlabel="Vacuum wavelength (um)",ylabel="Median relative flux")
            bound=np.percentile(np.abs(res),98) or 1
            axs[1].pcolormesh(wl,t,res,shading="auto",cmap="RdBu_r",vmin=-bound,vmax=bound)
            axs[1].set(xlabel="Vacuum wavelength (um)",ylabel="Hours",title="SYSREM residuals")
            order_rows.append(dict(order=name,wl_min=float(wl.min()),wl_max=float(wl.max()),median_sigma=float(np.median(sig)),residual_rms=float(np.sqrt(np.mean(res**2))),whitened_rms=float(np.sqrt(np.mean((res/sig)**2)))))
            for a,(label,wave1,depth1) in zip(axs[2:],templates):
                try:
                    A,B=phase_ab(wave1,depth1,wl,res,sig,rv)
                except ValueError as exc:
                    if str(exc)!="Insufficient Doppler template coverage": raise
                    a.set(title=label+": insufficient coverage")
                    print(night,name,label,exc)
                    continue
                if label not in totals:
                    totals[label]=[np.zeros_like(A),np.zeros_like(B)]
                totals[label][0]+=A; totals[label][1]+=B
                plot_cc(a,rv,t,zmap(A,B),planet,star,inside,label,args.vsys_offset)
            f.suptitle(night+" "+name)
            f.savefig(folder/(name+".png"),dpi=140); plt.close(f)
        if order_rows:
            with (folder/"order_quality.csv").open("w") as h:
                writer=csv.DictWriter(h,fieldnames=list(order_rows[0])); writer.writeheader(); writer.writerows(order_rows)
        for label,(A,B) in totals.items():
            f,(a,b)=plt.subplots(1,2,figsize=(10,4),layout="constrained")
            plot_cc(a,rv,t,zmap(A,B),planet,star,inside,label,args.vsys_offset)
            for mask,legend in ((inside,"In transit"),(~inside,"Out of transit")):
                b.plot(rv,zmap(A[mask].sum(0),B[mask].sum(0)),label=legend)
            b.axvline(0,color="k",ls=":"); b.set(xlabel="Topocentric RV (km/s)",ylabel="Nominal Z (uncalibrated)",title="Stationary-frame controls"); b.legend()
            f.savefig(folder/(label+".png"),dpi=180); plt.close(f)
            np.savez_compressed(folder/(label+".npz"),A=A,B=B,rv=rv,bjd_tdb=d["bjd_tdb"],in_transit=inside)
    fig.savefig(out/"rv_tracks.png",dpi=180); plt.close(fig)
    with (out/"rv_summary.csv").open("w") as h:
        writer=csv.DictWriter(h,fieldnames=list(summary[0])); writer.writeheader(); writer.writerows(summary)
    (out/"diagnostics.json").write_text(json.dumps({**vars(args),"config_sha256":digest(args.config),"limitations":"Descriptive per-exposure CCF, no model SYSREM projection; stationary-frame controls are not an independent null significance; planet template at zero RV is only a telluric proxy"},default=str,indent=2))
    return 0


def plot_cc(ax,rv,t,z,planet,star,inside,label,offset):
    bound=np.nanpercentile(np.abs(z),98) if np.isfinite(z).any() else 1
    im=ax.pcolormesh(rv,t,z,shading="auto",cmap="RdBu_r",vmin=-(bound or 1),vmax=bound or 1)
    ax.axvline(0,color="k",ls=":",label="Telluric")
    ax.plot(planet,t,color="C2",lw=1,label="Planet")
    ax.plot(star,t,color="C1",lw=1,label="Star")
    ax.scatter(planet[inside],t[inside],s=5,color="C2")
    if offset: ax.plot(planet+offset,t,color="C2",ls="--",lw=1)
    ax.set(xlabel="Topocentric RV (km/s)",ylabel="Hours",title=label+" (nominal Z)")
    ax.legend(fontsize=7)
    ax.figure.colorbar(im,ax=ax)


if __name__ == "__main__":
    raise SystemExit(main())
