"""Initial flat-source, instrumental-LSF benchmark on native detector pixels."""
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares, lsq_linear
from scipy.interpolate import BSpline
from time import perf_counter

C = 299792.458

def fit_order(order, wave, tau, *, airmass, resolution=100000., stage=2,
              fit_mask=None, validation_mask=None, initial_columns=None, continuum_degree=1,
              spline_spacing_nm=None, spline_penalty=30.):
    """Fit vertical column multipliers, smooth continuum, shift and Gaussian R.

    The library must use a uniform log wavelength grid, with padding.
    No stellar/planet model; use only known telluric/continuum regions.
    Masks are on original pixels. Returned errors exclude model uncertainty.
    """
    wave, tau = np.asarray(wave,float), np.asarray(tau,float)
    x = np.log(wave)
    dx = np.diff(x)
    if not np.allclose(dx, dx.mean(), rtol=1e-5, atol=1e-12):
        raise ValueError('Library must have uniform log wavelength spacing')
    if tau.ndim != 2 or tau.shape[1] != len(wave) or np.any(tau<0) or not np.all(np.isfinite(tau)):
        raise ValueError('Invalid optical depth grid')
    if stage not in (0,1,2,3,4) or not np.isfinite(airmass) or airmass < 1 or not 50000 <= resolution <= 150000:
        raise ValueError('Invalid fit settings')
    if not isinstance(continuum_degree, int) or not 1 <= continuum_degree <= 8:
        raise ValueError('continuum_degree must be an integer from 1 to 8')
    valid = order.valid
    train = valid.copy() if fit_mask is None else valid & np.asarray(fit_mask,bool)
    hold = np.zeros_like(valid) if validation_mask is None else valid & np.asarray(validation_mask,bool)
    if np.any(train & hold):
        raise ValueError('Training and validation masks overlap')
    # Derive pixel edges from wavelength-valid pixels, not the flux mask.
    # Otherwise a bad flux pixel would artificially widen adjacent pixels.
    wavelength_valid = np.isfinite(order.wavelength_nm) & (order.wavelength_nm > 0)
    w = np.log(order.wavelength_nm[wavelength_valid])
    good = valid[wavelength_valid]
    if len(w)<3 or not (np.all(np.diff(w)>0) or np.all(np.diff(w)<0)):
        raise ValueError('Non-monotonic detector wavelengths')
    # Pixel boundaries in log wavelength; integrate convolved spectrum per pixel.
    edges = np.r_[w[0]-(w[1]-w[0])/2, (w[1:]+w[:-1])/2, w[-1]+(w[-1]-w[-2])/2]
    pad = (5 if stage<3 else 7)/C + (6 if stage<4 else 9)/(50000*2.35482)
    if edges.min()-pad < x[0] or edges.max()+pad > x[-1]:
        raise ValueError('Library requires padding around detector pixels')
    y = order.flux[valid]
    err = order.sigma[valid]
    train = train[valid]; hold = hold[valid]
    n = tau.shape[0]
    if train.sum() <= n+4:
        raise ValueError('Insufficient fitting pixels')
    scale = np.median(y[train])
    if scale <= 0:
        raise ValueError('Nonpositive median flux')
    y, err = y/scale, err/scale
    z = (x-w.mean())/np.ptp(w)
    columns = np.ones(n) if initial_columns is None else np.asarray(initial_columns,float)
    p0 = np.r_[columns, 1., 0.]
    lower = np.r_[np.zeros(n), .01, -2.]
    upper = np.r_[np.full(n,30.), 10., 2.]
    if stage>=1:
        p0=np.r_[p0,0.]; lower=np.r_[lower,-5.]; upper=np.r_[upper,5.]
    if stage>=2:
        p0=np.r_[p0,resolution/100000]; lower=np.r_[lower,.5]; upper=np.r_[upper,1.5]
    if stage>=3:
        # Velocity difference between the two ends of the order (km/s).
        p0=np.r_[p0,0.]; lower=np.r_[lower,-2.]; upper=np.r_[upper,2.]
    if stage>=4:
        # Positive two-Gaussian mixture: broad asymmetric satellite.
        p0=np.r_[p0,.05,0.]; lower=np.r_[lower,0.,-1.5]; upper=np.r_[upper,.35,1.5]
    # Preserve the original parameter layout for M0–M2.
    extra_start = len(p0)
    basis = np.polynomial.chebyshev.chebvander(2*z, continuum_degree)[:,2:]
    if continuum_degree > 1:
        p0 = np.r_[p0, np.zeros(continuum_degree-1)]
        lower = np.r_[lower, np.full(continuum_degree-1,-.2)]
        upper = np.r_[upper, np.full(continuum_degree-1,.2)]
    if train.sum() <= len(p0):
        raise ValueError('Insufficient fitting pixels')
    # Optional continuum is fitted only on fixed reference-transparent
    # training pixels, alternating with the physical atmospheric fit.
    # Holdout flux never participates in either step.
    spline = None
    if spline_spacing_nm is not None:
        if not np.isfinite(spline_spacing_nm) or spline_spacing_nm < .5 or spline_penalty < 0:
            raise ValueError('Invalid spline spacing or penalty')
        lo, hi = np.exp(x[[0,-1]])
        interior = np.arange(lo+spline_spacing_nm,hi,spline_spacing_nm)
        knots = np.r_[np.repeat(lo,4),interior,np.repeat(hi,4)]
        spline_basis = BSpline.design_matrix(np.clip(wave,lo,hi),knots,3).toarray()
        spline = np.ones(spline_basis.shape[1])
        roughness = np.diff(np.eye(len(spline)),n=2,axis=0)
        # Fix unused polynomial parameters by omitting them from optimization.
        free = np.r_[np.arange(n),np.arange(n+2,extra_start)]
    def evaluate(p, transmission_only=False, optical_depth=None, continuum_override=None):
        shift = p[n+2]/C if stage>=1 else 0.
        R = p[n+3]*100000 if stage>=2 else resolution
        t = np.exp(-airmass*np.sum(p[:n,None]*tau,axis=0)) if optical_depth is None else np.exp(-airmass*optical_depth)
        continuum = p[n]+p[n+1]*z + np.sum(basis*p[extra_start:],axis=1)
        if spline is not None:
            continuum = spline_basis @ spline
        if continuum_override is not None:
            continuum = continuum_override
        high = t if transmission_only else t*continuum
        sigma_log = 1/(2.35482*R)
        blurred = gaussian_filter1d(high, sigma_log/dx.mean(), mode='nearest', truncate=5.)
        if stage>=4:
            fraction, asymmetry = p[n+5:n+7]
            # Keep the mixture centroid at zero so shift remains identifiable.
            offset = asymmetry*sigma_log
            broad = gaussian_filter1d(high, 1.8*sigma_log/dx.mean(), mode='nearest', truncate=5.)
            blurred = ((1-fraction)*np.interp(x+fraction*offset,x,blurred)
                       + fraction*np.interp(x-(1-fraction)*offset,x,broad))
        integral = np.r_[0.,np.cumsum((blurred[1:]+blurred[:-1])*dx/2)]
        stretch = p[n+4]/C if stage>=3 else 0.
        mapped = edges-shift-stretch*(edges-w.mean())/np.ptp(w)
        return (np.diff(np.interp(mapped,x,integral))/np.diff(mapped))[good]
    def residual(p):
        return ((evaluate(p)-y)/err)[train]
    start = perf_counter()
    if spline is None:
        fit = least_squares(residual,p0,bounds=(lower,upper),x_scale='jac',max_nfev=200)
    else:
        p = p0.copy()
        anchors = train & (evaluate(p,True) >= .99)
        if anchors.sum() < 3*len(spline):
            raise ValueError('Too few transparent continuum anchors; increase knot spacing')
        nfev_total = 0
        for iteration in range(8):
            previous = p.copy()
            old_spline = spline.copy()
            design = np.column_stack([evaluate(p, continuum_override=b)
                                      for b in spline_basis.T])
            A = design[anchors]/err[anchors,None]
            b = y[anchors]/err[anchors]
            # Robust anchor regression; downweight unidentified stellar features.
            for _ in range(4):
                dev = A@spline-b
                weight = np.sqrt(np.minimum(1.,3./np.maximum(np.abs(dev),1e-12)))
                sf = lsq_linear(np.vstack((weight[:,None]*A,spline_penalty*roughness)),
                                np.r_[weight*b,np.zeros(len(roughness))],bounds=(.05,5.))
                if not sf.success:
                    raise RuntimeError('Continuum regression did not converge')
                spline = sf.x
            def unpack(q):
                full = p.copy()
                full[free] = q
                return full
            fit = least_squares(lambda q:residual(unpack(q)),p[free],
                                bounds=(lower[free],upper[free]),x_scale='jac',max_nfev=200)
            p = unpack(fit.x)
            nfev_total += fit.nfev
            if np.max(np.abs(p-previous))<1e-5 and np.max(np.abs(spline-old_spline))<1e-5:
                break
        fit.x = p
        fit.nfev = nfev_total
    elapsed = perf_counter()-start
    pred = evaluate(fit.x)
    trans = evaluate(fit.x,True)
    residuals = (y-pred)/err
    continuum = np.divide(pred,trans,out=np.full_like(pred,np.nan),where=trans>0)
    def expand(a):
        out=np.full(valid.shape,np.nan); out[valid]=a; return out
    def rms(mask):
        return float(np.sqrt(np.mean(residuals[mask]**2))) if mask.any() else None
    usable = trans>=.1
    corrected=np.divide(y*scale,trans,out=np.full_like(y,np.nan),where=usable)
    corrected_sigma=np.divide(err*scale,trans,out=np.full_like(err,np.nan),where=usable)
    species_transmission = np.array([expand(evaluate(fit.x,True,optical_depth=fit.x[i]*tau[i])) for i in range(n)])
    return dict(parameters=fit.x, species_transmission=species_transmission,
                spline_coefficients=np.array([]) if spline is None else spline,
                continuum_anchor_mask=expand(anchors.astype(float)) if spline is not None else np.zeros(valid.shape), stretch_kms=float(fit.x[n+4]) if stage>=3 else 0.,
                lsf_wing_fraction=float(fit.x[n+5]) if stage>=4 else 0.,
                lsf_asymmetry_sigma=float(fit.x[n+6]) if stage>=4 else 0., success=fit.success, nfev=fit.nfev, seconds=elapsed,
                train_rms=rms(train), validation_rms=rms(hold), model=expand(pred*scale),
                transmission=expand(trans), continuum=expand(continuum*scale), standardized_residual=expand(residuals),
                corrected_flux=expand(corrected), corrected_sigma=expand(corrected_sigma))
