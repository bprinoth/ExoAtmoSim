"""Profile-likelihood stellar RV fitting on native detector pixels.

All velocities are km/s internally; wavelength units must match.
Positive stellar RV and telluric shift both redshift the measured spectrum.
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize_scalar, brentq

C = 299792.458


def log_doppler(v):
    return np.arctanh(np.asarray(v) / C)


def broaden(wave, flux, vsini, resolution, dv=0.1, epsilon=0.6):
    """Resample the model only, then apply Gray rotation and Gaussian IP."""
    wave, flux = np.asarray(wave), np.asarray(flux)
    if not (np.isfinite([vsini, resolution, dv, epsilon]).all()
            and vsini >= 0 and resolution > 0 and dv > 0 and 0 <= epsilon <= 1):
        raise ValueError("Invalid broadening parameters")
    if (wave.ndim != 1 or wave.shape != flux.shape or len(wave) < 3
            or not np.isfinite(wave).all() or not np.isfinite(flux).all()
            or np.any(wave <= 0) or np.any(np.diff(wave) <= 0)):
        raise ValueError("Template must be finite and strictly increasing")
    x = np.arange(np.log(wave[0]), np.log(wave[-1]), dv / C)
    y = np.interp(x, np.log(wave), flux)
    if vsini > 0:
        k = np.arange(-int(np.ceil(vsini/dv)), int(np.ceil(vsini/dv))+1)*dv/vsini
        z = np.maximum(0, 1-k*k)
        kernel = np.where(abs(k)<1, 2*(1-epsilon)*np.sqrt(z)+np.pi*epsilon*z/2, 0)
        kernel /= kernel.sum()
        from scipy.ndimage import convolve1d
        y = convolve1d(y, kernel, mode="nearest")
    y = gaussian_filter1d(y, C/(2*np.sqrt(2*np.log(2))*resolution*dv), mode="nearest")
    return x, y


def fit_rv(wave, flux, sigma, mask, template, *, berv, drift, guess,
           half_width=5., degree=2, min_pixels=100):
    """Profile continuum coefficients analytically at each trial RV.

    BERV is added to topocentric RV; drift is the apparent redshift
    of stationary telluric lines. Errors are conditional on fixed calibration.
    """
    wave, flux, sigma, mask = map(np.asarray, (wave, flux, sigma, mask))
    if not (np.isfinite([berv, drift, guess, half_width]).all() and half_width > 0
            and degree >= 0 and min_pixels > degree+2):
        raise ValueError("Invalid fit settings")
    x, y = template
    valid = mask.astype(bool) & np.isfinite(wave) & (wave>0) & np.isfinite(flux) & np.isfinite(sigma) & (sigma>0)
    w = np.log(wave[valid])
    f, s = flux[valid], sigma[valid]
    shift = log_doppler(drift)-log_doppler(berv)
    lo, hi = guess-half_width, guess+half_width
    use = (w-shift-log_doppler(hi) >= x[0]) & (w-shift-log_doppler(lo) <= x[-1])
    w, f, s = w[use], f[use], s[use]
    if len(w)<min_pixels or np.ptp(w)<=0:
        raise ValueError("Insufficient usable pixels")
    p = np.polynomial.legendre.legvander(2*(w-w.min())/np.ptp(w)-1, degree)
    def profile(v):
        model = np.interp(w-shift-log_doppler(v), x, y)
        a = model[:,None]*p/s[:,None]
        coef, _, rank, _ = np.linalg.lstsq(a, f/s, rcond=None)
        if rank != degree+1:
            return np.inf
        r = f/s-a@coef
        return float(r@r)
    grid = np.linspace(lo, hi, 101)
    values = np.array([profile(v) for v in grid])
    j = np.argmin(values)
    if j in (0,len(grid)-1) or not np.isfinite(values[j]):
        raise ValueError("RV minimum outside search interval or singular fit")
    opt = minimize_scalar(profile, bounds=(grid[j-1],grid[j+1]), method="bounded",
                          options={"xatol":1e-7})
    if not opt.success:
        raise ValueError("RV optimization failed")
    v, chi = opt.x, opt.fun
    def delta(t):
        return profile(t)-chi-1
    # Find the nearest crossing on each side, not a remote likelihood minimum.
    crossings = []
    for edge in (lo, hi):
        prev = v
        for t in np.linspace(v, edge, 101)[1:]:
            if delta(t)>0:
                crossings.append(brentq(delta,min(prev,t),max(prev,t)))
                break
            prev = t
    if len(crossings)!=2:
        raise ValueError("RV uncertainty not bounded")
    return dict(rv_ms=v*1000, error_ms=(crossings[1]-crossings[0])*500,
                chi2=chi, dof=len(w)-degree-2, pixels=len(w))
