"""Single-segment empirical RV diagnostic, not a physical RM fit.

An explicitly selected out-of-transit exposure is the reference. The reference
is never included as a zero-error measurement. All velocities are relative.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.signal import find_peaks
from scipy.ndimage import gaussian_filter1d
from scipy.interpolate import PchipInterpolator
from scipy.optimize import minimize_scalar
from .extract import read_segment, write_csv
from .rv import C, log_doppler


def load_epoch(path, meta, threshold, edge_pixels=0):
    w, f, s, mask, t, drift, resolution = read_segment(path, threshold)
    if edge_pixels < 0 or 2*edge_pixels >= len(w):
        raise ValueError("Invalid detector edge trim")
    if edge_pixels:
        mask = mask.copy()
        mask[:edge_pixels] = False
        mask[-edge_pixels:] = False
    x = np.full(w.shape, np.nan)
    valid = np.isfinite(w) & (w > 0)
    x[valid] = C*(np.log(w[valid])+log_doppler(meta["berv_kms"])-log_doppler(drift))
    idx = np.argsort(x[valid])
    x, f, s, mask = [a[valid][idx] for a in (x,f,s,mask)]
    if np.any(np.diff(x)<=0) or mask.sum()<100:
        raise ValueError("Nonmonotonic grid or insufficient valid pixels")
    # Smooth multiplicative continuum, not a division by an external blaze.
    u = 2*(x-x.min())/np.ptp(x)-1
    p = np.polynomial.legendre.legvander(u, 3)
    keep = mask.copy()
    for _ in range(5):
        a = np.linalg.lstsq(p[keep]/s[keep,None], f[keep]/s[keep], rcond=None)[0]
        continuum = p@a
        r = (f-continuum)[keep]
        scale = 1.4826*np.median(abs(r-np.median(r)))
        if not np.isfinite(scale) or scale<=0: break
        new = mask & (f-continuum > -1.5*scale) & (f-continuum < 4*scale)
        if new.sum()<100: break
        keep = new
    if np.any(continuum<=0) or not np.isfinite(continuum).all():
        raise ValueError("Invalid continuum")
    return x, f/continuum, s/continuum, mask, resolution


def reference_model(x, f, s, mask):
    """Piecewise interpolants; never interpolate across masked reference gaps."""
    runs = np.split(np.flatnonzero(mask), np.flatnonzero(np.diff(np.flatnonzero(mask))>1)+1)
    pieces = [(x[r[0]], x[r[-1]], PchipInterpolator(x[r],f[r],extrapolate=False),
               PchipInterpolator(x[r],s[r]**2,extrapolate=False))
              for r in runs if len(r)>=4]
    def evaluate(q):
        y = np.full(q.shape,np.nan); var = y.copy()
        for lo,hi,fun,err in pieces:
            m=(q>=lo)&(q<=hi)
            y[m]=fun(q[m]); var[m]=err(q[m])
        return y,var
    def safe(q, margin):
        out=np.zeros(q.shape,bool)
        for lo,hi,_,_ in pieces:
            out |= (q-margin>=lo)&(q+margin<=hi)
        return out
    return evaluate,safe


def measure(x,f,s,mask,reference,window=None,half_width=1.,inject=0.):
    """Fit a relative shift and multiplicative local linear continuum.

    Freeze pixel selection and weights across the trial velocities. Injection
    adds the reference's shifted-minus-unshifted profile to real target flux;
    it is a conditional sensitivity test, not a new independent observation.
    """
    evaluate,safe=reference
    good=mask & safe(x,half_width+abs(inject)+.05)
    if window is not None:
        good &= abs(x-window[0])<=window[1]
    if good.sum()<8: raise ValueError("Too few common pixels")
    q,y,e=x[good],f[good].copy(),s[good]
    u=2*(q-q.min())/np.ptp(q)-1
    p=np.column_stack((np.ones(len(q)),u))
    _,var=evaluate(q)
    weight=1/np.sqrt(e**2+var)
    def profile(v, flux):
        model,_=evaluate(q-v)
        a=model[:,None]*p*weight[:,None]
        coef,_,rank,_=np.linalg.lstsq(a,flux*weight,rcond=None)
        if rank!=2: return np.inf
        residual=flux*weight-a@coef
        return float(residual@residual)
    def solve(flux):
        grid=np.linspace(-half_width,half_width,81)
        j=np.argmin([profile(v,flux) for v in grid])
        if j==0 or j==len(grid)-1: raise ValueError("Velocity at search boundary")
        opt=minimize_scalar(lambda v:profile(v,flux),bounds=(grid[j-1],grid[j+1]),
                            method="bounded",options={"xatol":1e-8})
        if not opt.success: raise ValueError("Fit failed")
        v=opt.x
        h=.002
        curv=(profile(v+h,flux)+profile(v-h,flux)-2*opt.fun)/h**2
        if not np.isfinite(curv) or curv<=0: raise ValueError("No RV information")
        return v,np.sqrt(2/curv),opt.fun
    v,err,chi=solve(y)
    # Photon information after projecting out continuum nuisance parameters.
    model,_=evaluate(q-v)
    plus,_=evaluate(q-v-.001); minus,_=evaluate(q-v+.001)
    a=model[:,None]*p/e[:,None]
    coef=np.linalg.lstsq(a,y/e,rcond=None)[0]
    derivative=(plus-minus)/.002*(p@coef)/e
    derivative-=a@np.linalg.lstsq(a,derivative,rcond=None)[0]
    info=float(derivative@derivative)
    recovery=np.nan
    if inject:
        shifted,_=evaluate(q-v-inject)
        base,_=evaluate(q-v)
        v2,_,_=solve(y+(shifted-base)*(p@coef))
        recovery=(v2-v)*1000
    return dict(rv_ms=v*1000,error_ms=err*1000,photon_ms=1000/np.sqrt(info) if info>0 else np.inf,
                chi2_red=chi/(len(q)-3),pixels=len(q),recovered_ms=recovery)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--night",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--segment",default="D3_04_01")
    p.add_argument("--reference",type=int,required=True,help="Native index of verified out-of-transit exposure")
    p.add_argument("--transmission",type=float,default=0.)
    p.add_argument("--inject-ms",type=float,default=20.)
    p.add_argument("--line-depth",type=float,default=.03)
    args=p.parse_args()
    if not 0<=args.transmission<=1 or not 0<args.line_depth<1 or abs(args.inject_ms)>100:
        p.error("Invalid threshold, line depth or injection")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    meta=json.loads((args.night/"processing.json").read_text())["exposures"]
    epochs={}
    failed=[]
    for folder in sorted((args.night/"native").glob("exposure_*")):
        i=int(folder.name.split("_")[-1])
        try:
            epochs[i]=load_epoch(folder/(args.segment+".npz"),meta[i],args.transmission)
        except (OSError,ValueError,KeyError,IndexError) as exc:
            failed.append(dict(native_index=i,reason=str(exc)))
    if args.reference not in epochs: raise ValueError("Reference unavailable")
    if len(epochs)<2: raise ValueError("Need at least two valid exposures")
    x,f,s,mask,R=epochs[args.reference]
    reference=reference_model(x,f,s,mask)
    # Select lines solely from reference depth, before examining their RVs.
    smooth=gaussian_filter1d(np.interp(x,x[mask],f[mask]),1)
    peaks,_=find_peaks(1-smooth,height=args.line_depth,prominence=args.line_depth/2,
                       distance=max(1,int(15/np.median(np.diff(x)))))
    _,safe=reference
    centers=[x[j] for j in peaks if safe(np.array([x[j]]),9.)[0]]
    args.output.mkdir(parents=True,exist_ok=False)
    rows=[]; lines=[]
    for i,(xx,ff,ss,mm,res) in epochs.items():
        if i==args.reference: continue
        row=dict(native_index=i,bjd=meta[i]["bjd_tdb"],resolution=res,status="failed")
        try:
            row.update(measure(xx,ff,ss,mm,reference,inject=args.inject_ms/1000))
            row["status"]="ok"
        except (ValueError,np.linalg.LinAlgError) as exc: row["reason"]=str(exc)
        rows.append(row)
        for j,c in enumerate(centers):
            r=dict(native_index=i,bjd=meta[i]["bjd_tdb"],line=j,
                   wavelength_nm=float(np.exp(c/C)),status="failed")
            try:
                r.update(measure(xx,ff,ss,mm,reference,window=(c,8.),inject=args.inject_ms/1000))
                r["status"]="ok"
            except (ValueError,np.linalg.LinAlgError) as exc: r["reason"]=str(exc)
            lines.append(r)
    write_csv(args.output/"rv.csv",rows)
    if lines: write_csv(args.output/"lines.csv",lines)
    if failed: write_csv(args.output/"failed.csv",failed)
    origin=meta[args.reference]["bjd_tdb"]
    fig,ax=plt.subplots(figsize=(13,5))
    for i,(xx,ff,ss,mm,res) in epochs.items():
        ax.plot(np.exp(xx/C),np.where(mm,ff,np.nan),alpha=.25,lw=.6)
    ax.plot(np.exp(x/C),np.where(mask,f,np.nan),color="k",lw=.8,label="Reference")
    for c in centers: ax.axvline(np.exp(c/C),color="tab:orange",alpha=.4)
    ax.set(xlabel="Barycentric drift-corrected wavelength [nm]",ylabel="Normalized flux",title=args.segment)
    ax.legend(); fig.tight_layout(); fig.savefig(args.output/"overlay.png",dpi=150); plt.close(fig)
    good=[r for r in rows if r["status"]=="ok"]
    fig,ax=plt.subplots(2,1,sharex=True)
    if good:
        time=[(r["bjd"]-origin)*24 for r in good]
        ax[0].errorbar(time,[r["rv_ms"] for r in good],yerr=[r["error_ms"] for r in good],fmt=".")
        ax[1].plot(time,[r["recovered_ms"] for r in good],".")
    ax[1].axhline(args.inject_ms,ls="--",color="k")
    ax[0].set_ylabel("Relative RV [m/s]"); ax[1].set_ylabel("Recovered injection [m/s]")
    ax[1].set_xlabel("Hours from reference")
    fig.tight_layout(); fig.savefig(args.output/"rv_injection.png",dpi=150); plt.close(fig)
    if centers:
        fig,axes=plt.subplots((len(centers)+2)//3,3,figsize=(12,3*((len(centers)+2)//3)),sharex=True,sharey=True,squeeze=False)
        for j,(c,ax) in enumerate(zip(centers,axes.flat)):
            rr=[r for r in lines if r["line"]==j and r["status"]=="ok"]
            ax.errorbar([(r["bjd"]-origin)*24 for r in rr],[r["rv_ms"] for r in rr],
                        yerr=[r["error_ms"] for r in rr],fmt=".")
            ax.set_title(f"{np.exp(c/C):.4f} nm; n={len(rr)}")
        for ax in list(axes.flat)[len(centers):]: ax.set_visible(False)
        fig.supxlabel("Hours from reference"); fig.supylabel("Relative RV [m/s]")
        fig.tight_layout(); fig.savefig(args.output/"line_rvs.png",dpi=150); plt.close(fig)
    print(f"{len(good)}/{len(rows)} RVs; {len(centers)} reference lines; {len(failed)} unavailable exposures")
    if good:
        print("Median photon limit [m/s]:",np.median([r["photon_ms"] for r in good]))
        print("Median recovered injection [m/s]:",np.median([r["recovered_ms"] for r in good]))


if __name__=="__main__":
    main()
