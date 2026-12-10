"""Shared instrument-independent production spectral synthesis."""
import numpy as np
from .native_pixel_forward import C,forward,pixel_edges,interpolator
from .rotation_reference import rotated_spectrum
from .telluric_utils import air_to_vacuum_nm


def vacuum(w,medium):
    if medium=="vacuum": return np.asarray(w,float)
    if medium=="air": return air_to_vacuum_nm(w)
    raise ValueError("Explicit air or vacuum wavelength medium required")


def synthesize(orders,sw,sf,pw,pf,vs,vp,weight,*,resolution,vsini=0.,
               detector_medium,stellar_medium,planet_medium,oversampling=80,
               telluric_factory=None,snr=100.,seed=42,add_noise=True):
    """Return original detector coordinates, draws, sigma and noiseless flux.
    telluric_factory(index, vacuum_edges) returns an exposure-indexed tau callable.
    Callable SNR is per supplied sample, with legacy ETC reference star flux.
    Invalid ETC samples remain in place with infinite sigma.
    """
    vs,vp,weight=map(lambda v:np.asarray(v,float),(vs,vp,weight))
    if vs.ndim!=1 or vp.shape!=vs.shape or weight.shape!=vs.shape or not len(vs) or not np.isfinite(np.r_[vs,vp,weight]).all() or np.any((weight<0)|(weight>1)):
        raise ValueError("Invalid exposure arrays")
    sw=vacuum(sw,stellar_medium); pw=vacuum(pw,planet_medium)
    sf=np.asarray(sf,float); pf=np.asarray(pf,float)
    norm=float(np.median(sf))
    if not np.isfinite(norm) or norm<=0: raise ValueError("Invalid stellar scale")
    base=interpolator(sw,sf/norm)
    rotation=rotated_spectrum(base,vsini,n=128)
    planet=interpolator(pw,pf)
    rng=np.random.default_rng(seed)
    for k,w in enumerate(orders):
        w=np.asarray(w,float)
        edges=vacuum(pixel_edges(w),detector_medium)
        # Cache rotation on a finer grid than the forward quadrature. Its
        # interpolation error is an additional approximation to validate.
        pad=12/(resolution*np.sqrt(8*np.log(2)))
        lo=np.log(edges[0])-pad-np.max(np.log1p(vs/C))
        hi=np.log(edges[-1])+pad-np.min(np.log1p(vs/C))
        n=int(np.ceil((hi-lo)*resolution*oversampling*2))+1
        if n>4_000_000: raise ValueError("Split large wavelength segments")
        x=np.linspace(lo,hi,n)
        star=interpolator(np.exp(x),rotation(x))
        factory=telluric_factory(k,edges) if telluric_factory else None
        y=[]; sigma=[]
        etc=np.asarray(snr(k,w),float) if callable(snr) else None
        if etc is not None and etc.shape!=(len(vs),len(w)): raise ValueError("Invalid ETC array")
        if etc is None and (not np.isfinite(snr) or snr<=0): raise ValueError("Invalid SNR")
        for i in range(len(vs)):
            kw=dict(rv_star=vs[i],rv_planet=vp[i],weight=weight[i],resolution=resolution,oversampling=oversampling)
            tau=factory(i) if factory else None
            f=forward(edges,star,tau,planet,**kw)*norm
            if etc is None: err=np.abs(f)/snr
            else:
                ref=forward(edges,star,None,planet,**kw)*norm
                err=np.divide(np.abs(ref),etc[i],out=np.full_like(f,np.inf),where=np.isfinite(etc[i])&(etc[i]>0))
            y.append(f); sigma.append(err)
        y=np.asarray(y); sigma=np.asarray(sigma)
        draws=y.copy()
        if add_noise:
            good=np.isfinite(sigma)&(sigma>0)
            draws[good]+=rng.normal(size=y.shape)[good]*sigma[good]
        yield np.broadcast_to(w,y.shape).copy(),draws,sigma,y
