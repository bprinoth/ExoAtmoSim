"""PHOENIX-supported empirical line selection, using training spectra only."""
import numpy as np
from scipy.signal import find_peaks
from scipy.ndimage import maximum_filter1d, gaussian_filter1d
from .rv import C, broaden, log_doppler


def load_phoenix(wave_path, flux_path):
    from astropy.io import fits
    wave=np.asarray(fits.getdata(wave_path),float).ravel()/10.  # PHOENIX Angstrom to nm
    flux=np.asarray(fits.getdata(flux_path),float).ravel()
    if wave.shape!=flux.shape or not np.isfinite(wave).all() or np.any(np.diff(wave)<=0):
        raise ValueError("Invalid PHOENIX wavelength/flux arrays")
    return wave,flux


def select_lines(model, refs, phoenix, vsini, resolution, guess,
                 search_kms=10., min_depth=.01, min_fraction=.7):
    """Return windows in master coordinates and auditable candidate metrics.

    The synthetic spectrum identifies features only; no synthetic flux enters
    the final empirical template. References must already be in master gauge.
    """
    spline,grid,count=model
    wave,flux=phoenix
    pad=abs(guess)+search_kms+max(100.,5*vsini)
    lo,hi=np.exp((grid[[0,-1]]+np.array([-pad,pad]))/C)
    use=(wave>=lo)&(wave<=hi)
    px,py=broaden(wave[use],flux[use],vsini,resolution)
    px=px*C
    # Local pseudo-continuum, applied only to the synthetic model.
    continuum=gaussian_filter1d(maximum_filter1d(py,size=1501),150)
    if np.any(continuum<=0):raise ValueError("Invalid PHOENIX continuum")
    py=py/continuum
    observed=spline(grid)
    supported=(count>=max(2,int(np.ceil(min_fraction*len(refs)))))
    # Compare smoothed absorption structure on a fixed set of covered pixels.
    smooth=gaussian_filter1d(observed,10)
    data=smooth-gaussian_filter1d(smooth,150)
    usable=supported&(grid>px[0]+guess+search_kms)&(grid<px[-1]+guess-search_kms)
    if usable.sum()<100:raise ValueError("Insufficient PHOENIX overlap")
    scores=[];velocities=np.linspace(guess-search_kms,guess+search_kms,201)
    for v in velocities:
        pred=np.interp(grid-log_doppler(v)*C,px,py)
        pred=pred-gaussian_filter1d(pred,150)
        a,b=data[usable],pred[usable]
        a=a-a.mean();b=b-b.mean()
        norm=np.linalg.norm(a)*np.linalg.norm(b)
        scores.append(float(a@b/norm) if norm>0 else -1.)
    j=int(np.argmax(scores))
    if j in (0,len(scores)-1) or scores[j]<.2:
        raise ValueError("PHOENIX alignment is weak or at search boundary")
    shift=float(velocities[j])
    predicted=np.interp(grid-log_doppler(shift)*C,px,py)
    peaks,_=find_peaks(1-predicted,height=min_depth,prominence=min_depth/2,
                       distance=max(1,int(max(3.,vsini/2)/.1)))
    half=max(8.,1.5*vsini+3*C/resolution)
    rows=[];mask=np.zeros(len(grid),bool)
    for j in peaks:
        center=grid[j];window=abs(grid-center)<=half
        core=abs(grid-center)<=max(3.,vsini*.6)
        # Each OOT exposure must support an absorption feature against
        # its own local continuum. No use of target RVs or RM morphology.
        depths=[];significance=[]
        for x,f,s,m,_ in refs:
            inside=m&(abs(x-center)<=max(3.,vsini*.6))
            flank=m&(abs(x-center)>=half*.65)&(abs(x-center)<=half)
            if inside.sum()<3 or flank.sum()<4:continue
            depth=float(np.median(f[flank])-np.mean(f[inside]))
            noise=float(np.sqrt(np.sum(s[inside]**2)/inside.sum()**2+
                                np.pi/2*np.sum(s[flank]**2)/flank.sum()**2))
            if noise>0:depths.append(depth);significance.append(depth/noise)
        fraction=len(depths)/len(refs)
        depth=float(np.median(depths)) if depths else 0.
        repeat=float(np.mean(np.asarray(depths)>0)) if depths else 0.
        snr=float(np.median(significance)) if significance else 0.
        accepted=bool(fraction>=min_fraction and repeat>=min_fraction and
                      depth>=min_depth/2 and snr>=1. and
                      np.mean(supported[core])>=min_fraction)
        rows.append(dict(wavelength_nm=float(np.exp(center/C)),synthetic_depth=float(1-predicted[j]),
                         empirical_depth=depth,reference_fraction=fraction,positive_fraction=repeat,
                         median_depth_snr=snr,accepted=accepted,half_width_kms=half))
        if accepted:mask|=window
    if not mask.any():raise ValueError("No PHOENIX-supported reproducible lines")
    return mask,predicted,rows,dict(phoenix_velocity_kms=shift,correlation=scores[int(np.argmax(scores))])
