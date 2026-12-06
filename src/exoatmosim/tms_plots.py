"""Diagnostic plots for direct transmission recovery; never used in fitting."""
import numpy as np


def plot_diagnostics(out, data, seed):
    import matplotlib.pyplot as plt
    from .plotting import publication_style
    folder = out/'diagnostics'
    folder.mkdir(parents=True, exist_ok=True)
    wave, master = data['wave'], data['master']
    with publication_style():
        fig, ax = plt.subplots(figsize=(11,4))
        ax.plot(wave, master, lw=.7, label='Master out of transit')
        ax.fill_between(wave, master-data['master_sigma'], master+data['master_sigma'],
                        alpha=.25, label='Diagonal uncertainty')
        ax.set(xlabel='Stellar rest wavelength (air nm)', ylabel='Electrons / resolution element',
               title=f'Seed {seed}: master from {data["outside"].sum()} out-of-transit exposures')
        ax.legend()
        fig.tight_layout(); fig.savefig(folder/'master_out_of_transit.png',dpi=180); plt.close(fig)
        fig, ax = plt.subplots(figsize=(11,4))
        ax.plot(wave, data['stellar_flux'][data['outside']][0], lw=.5, alpha=.65,
                label='First out-of-transit exposure')
        ax.plot(wave, master, lw=.7,label='Master')
        ax.set(xlabel='Stellar rest wavelength (air nm)',ylabel='Electrons / resolution element')
        ax.legend()
        fig.tight_layout(); fig.savefig(folder/'stellar_alignment.png',dpi=180); plt.close(fig)
        # Shared symmetric colour scale, centred on zero differential absorption.
        # Remove each row's median only for display; not used in recovery.
        def differential(matrix):
            m = matrix.copy()
            for row in m:
                if np.isfinite(row).any():
                    row -= np.nanmedian(row)
            return m*1e6
        a = differential(data['stellar_residual'])
        b = differential(data['planet_residual'])
        finite = np.abs(a[np.isfinite(a)])
        limit = max(float(np.percentile(finite,98)) if finite.size else 1.,1.)
        for name, grid, matrix, frame in (
            ('stellar_division',wave,a,'Stellar'),
            ('planet_rest_frame',data['target'],b,'Planet')):
            fig, ax = plt.subplots(figsize=(11,5))
            im = ax.pcolormesh(grid,np.arange(len(matrix)),matrix,shading='auto',
                               cmap='RdBu_r',vmin=-limit,vmax=limit,rasterized=True)
            ax.set(xlabel=f'{frame} rest wavelength (air nm)',ylabel='Exposure index',
                   title=f'Seed {seed}: {frame.lower()} frame, row median removed')
            indices = np.flatnonzero(~data['outside'])
            for y in (indices[0]-.5,indices[-1]+.5):
                ax.axhline(y,color='k',ls='--',lw=.8)
            fig.colorbar(im,ax=ax,label='Differential absorption (ppm)')
            fig.tight_layout(); fig.savefig(folder/f'{name}.png',dpi=180); plt.close(fig)
        fig, ax = plt.subplots(figsize=(9,4))
        ax.plot(data['star_rv'],label='Star (observer frame)')
        ax.plot(data['planet_rv'],label='Planet (observer frame)')
        ax.set(xlabel='Exposure index',ylabel='RV (km/s)')
        ax.legend(loc='upper left')
        twin=ax.twinx(); twin.plot(data['weight'],color='0.5',ls=':',label='Transit weight')
        twin.set_ylabel('Transit weight'); twin.set_ylim(-.05,1.05)
        fig.tight_layout(); fig.savefig(folder/'velocity_and_transit_weight.png',dpi=180); plt.close(fig)


def model_on_grid(path, target, resolution, *, is_depth=False):
    """Read model FITS in air nm; convolve depth with instrumental LSF."""
    from astropy.io import fits
    from .observing.spectral_processing import broaden_spectrum
    with fits.open(path) as hd:
        wave = np.asarray(hd[1].data,float).ravel()
        values = np.asarray(hd[2].data,float).ravel()
    depth = values if is_depth else 1.-values
    w,d = broaden_spectrum(wave,depth,resolution=resolution)
    return np.interp(target,w,d,left=np.nan,right=np.nan)


def plot_model_comparison(out, model_path, target, depth, sigma, resolution, *,
                          oxygen_template=None):
    """Overlay full injected model, approximate LSF only; no model fit."""
    import matplotlib.pyplot as plt
    from .plotting import publication_style
    if not model_path.is_file():
        print(f'[TMS] Model overlay skipped: missing {model_path}')
        return 'missing injected model'
    model = model_on_grid(model_path,target,resolution)
    valid = np.isfinite(model)&np.isfinite(depth)
    if not valid.any():
        print('[TMS] Model overlay skipped: no common valid wavelengths')
        return 'no common wavelengths'
    # Separate median subtraction is for shape comparison only. Preserve absolute plot.
    data_base = np.median(depth[valid])
    model_base = np.median(model[valid])
    oxygen = None
    if oxygen_template is not None and oxygen_template.is_file():
        oxygen = model_on_grid(oxygen_template,target,resolution,is_depth=True)
        if not np.isfinite(oxygen).any():
            oxygen = None
    with publication_style():
        for differential in (False,True):
            fig,ax=plt.subplots(figsize=(12,5))
            d=(depth-(data_base if differential else 0))*1e6
            m=(model-(model_base if differential else 0))*1e6
            ax.errorbar(target,d,yerr=sigma*1e6,fmt='.',ms=1.5,lw=.35,
                        color='0.5',alpha=.4,label='Recovered (diagonal errors)')
            ax.plot(target,m,lw=1.1,label=f'Injected full model (R={resolution:,.0f})')
            if differential and oxygen is not None:
                ax.plot(target,(oxygen-np.nanmedian(oxygen))*1e6,lw=.8,ls='--',
                        label='O2-only opacity template (not a no-O2 model)')
            ax.set(xlabel='Planet rest wavelength (air nm)',
                   ylabel='Differential absorption (ppm)' if differential else 'Transit depth (ppm)')
            ax.legend()
            fig.tight_layout()
            fig.savefig(out/('model_comparison_differential.png' if differential else
                            'model_comparison_absolute.png'),dpi=180)
            plt.close(fig)
    np.savetxt(out/'model_comparison.csv',np.column_stack((target,depth,sigma,model)),
               delimiter=',',header='wavelength_air_nm,recovered_depth,sigma_diagonal,injected_lsf_depth',comments='')
    return 'LSF-convolved injected model; separate median subtraction in differential plot'


def plot_validation(out, target, depth, controls, model_path, resolution, seed):
    """Compare first-seed noiseless controls with the full noisy stack."""
    import matplotlib.pyplot as plt
    from .plotting import publication_style
    if not controls:
        return
    model = (model_on_grid(model_path,target,resolution) if model_path.is_file()
             else np.full_like(target,np.nan))
    null = controls.get('stellar_null',np.full_like(target,np.nan))
    planet = controls.get('noiseless_planet',np.full_like(target,np.nan))
    np.savetxt(out/'validation.csv',np.column_stack((target,null,planet,model,depth)),
               delimiter=',',header='wavelength_air_nm,stellar_null,noiseless_planet,injected_lsf_depth,noisy_stack',comments='')
    with publication_style():
        fig,axes = plt.subplots(3,1,figsize=(12,9),sharex=True)
        axes[0].plot(target,null*1e6,lw=.7)
        axes[0].axhline(0,color='0.5',ls='--')
        axes[0].set_title(f'Seed {seed}: stellar-only null')
        axes[1].plot(target,planet*1e6,lw=.8,label='Noiseless recovery')
        axes[1].plot(target,model*1e6,lw=.8,label='Injected model (LSF only)')
        axes[1].legend()
        axes[1].set_title(f'Seed {seed}: noiseless planet')
        axes[2].plot(target,depth*1e6,lw=.6,label='Noisy stack')
        axes[2].plot(target,model*1e6,lw=.8,label='Injected model')
        axes[2].legend()
        for ax in axes:
            ax.set_ylabel('Depth (ppm)')
        axes[2].set_xlabel('Planet rest wavelength (air nm)')
        fig.tight_layout(); fig.savefig(out/'validation.png',dpi=180); plt.close(fig)
    for name, arr in [('stellar null',null),('noiseless minus model',planet-model)]:
        valid = arr[np.isfinite(arr)]
        if valid.size:
            print(f'[TMS] {name}: median={np.median(valid)*1e6:.2f} ppm; RMS={np.std(valid)*1e6:.2f} ppm')


def plot_velocity_audit(out, audit):
    """Compare BERV sources without changing the recovered spectra."""
    import matplotlib.pyplot as plt
    from .plotting import publication_style
    keys = ('mid_jd_utc','scheduler_berv_kms','obs_times_berv_kms',
            'estimator_berv_kms','injection_berv_kms','star_observer_kms',
            'planet_observer_kms','transit_weight')
    folder = out/'diagnostics'
    folder.mkdir(parents=True,exist_ok=True)
    np.savetxt(folder/'velocity_audit.csv',np.column_stack([audit[k] for k in keys]),
               delimiter=',',header=','.join(keys),comments='')
    x = (audit['mid_jd_utc']-audit['mid_jd_utc'][0])*24
    delta = (audit['scheduler_berv_kms']-audit['estimator_berv_kms'])*1000
    print(f'[TMS] Velocity source: {audit["source"]}')
    print(f'[TMS] Scheduler minus estimator BERV max: {np.max(np.abs(delta)):.6f} m/s')
    with publication_style():
        fig,axes = plt.subplots(2,1,figsize=(10,6),sharex=True)
        for key,label in (('scheduler_berv_kms','Scheduler'),('estimator_berv_kms','Estimator'),
                          ('injection_berv_kms','Injection (saved or reconstructed)')):
            axes[0].plot(x,audit[key],label=label)
        axes[0].set_ylabel('BERV (km/s)')
        axes[0].legend()
        axes[1].plot(x,delta)
        axes[1].set(xlabel='Hours since first exposure midpoint',
                    ylabel='Scheduler - estimator (m/s)')
        fig.tight_layout(); fig.savefig(folder/'berv_audit.png',dpi=180); plt.close(fig)


def bin_spectrum(wave, depth, sigma, model, bin_pixels):
    """Non-overlapping native-pixel bins with identical inverse-variance weights."""
    if not isinstance(bin_pixels, (int, np.integer)) or bin_pixels < 1:
        raise ValueError('bin_pixels must be a positive integer')
    wave, depth, sigma, model = map(lambda x: np.asarray(x,float),
                                    (wave,depth,sigma,model))
    if wave.ndim != 1 or any(x.shape != wave.shape for x in (depth,sigma,model)):
        raise ValueError('Incompatible binning arrays')
    rows = []
    for i in range(0,len(wave),bin_pixels):
        sl = slice(i,i+bin_pixels)
        good = np.isfinite(wave[sl]) & np.isfinite(depth[sl]) & np.isfinite(sigma[sl]) & (sigma[sl]>0)
        if not good.any():
            continue
        w = 1/sigma[sl][good]**2
        wsum = w.sum()
        w /= wsum
        m = model[sl][good]
        rows.append((np.dot(w,wave[sl][good]),np.dot(w,depth[sl][good]),
                     1/np.sqrt(wsum),np.dot(w,m) if np.isfinite(m).all() else np.nan,
                     good.sum()))
    return np.asarray(rows,float).reshape(-1,5)


def plot_binned_products(out, target, depth, sigma, model, *, bin_pixels=1,
                         zoom=None, wavelength_medium='vacuum'):
    """Display-only wavelength conversion; native air-grid recovery is untouched."""
    import matplotlib.pyplot as plt
    from .plotting import publication_style
    if wavelength_medium == 'vacuum':
        from tayph.operations import airtovac
        wave = np.asarray(airtovac(target),float)
    elif wavelength_medium == 'air':
        wave = np.asarray(target,float)
    else:
        raise ValueError('Expected air or vacuum wavelength medium')
    if zoom is not None:
        lo,hi = map(float,zoom)
        if not np.isfinite([lo,hi]).all() or not wave[0]<=lo<hi<=wave[-1]:
            raise ValueError(f'Zoom must lie within {wave[0]:.6f}–{wave[-1]:.6f} {wavelength_medium} nm')
    products = [('binned',np.ones(len(wave),bool))]
    if zoom is not None:
        products.append(('zoom_binned',(wave>=lo)&(wave<=hi)))
    for name,mask in products:
        if not mask.any():
            raise ValueError('No native pixels in zoom')
        b = bin_spectrum(wave[mask],depth[mask],sigma[mask],model[mask],bin_pixels)
        if not len(b):
            raise ValueError('No valid samples for binned spectrum')
        np.savetxt(out/f'{name}.csv',b,delimiter=',',comments='',
                   header=f'wavelength_{wavelength_medium}_nm,recovered_depth,sigma_diagonal,injected_lsf_depth,n_pixels')
        render_binned_comparison(out, name, b, wave[mask], depth[mask],
                                 model[mask], bin_pixels=bin_pixels,
                                 wavelength_medium=wavelength_medium,
                                 zoom=(lo,hi) if name.startswith('zoom') else None)
    return products[-1][0]


def render_binned_comparison(out, name, b, wave, depth, model, *,
                             bin_pixels, wavelength_medium, zoom=None):
    """Render a clean comparison from existing numerical products."""
    import matplotlib.pyplot as plt
    from matplotlib.ticker import ScalarFormatter, MaxNLocator
    from .plotting import publication_style
    common = np.isfinite(model)&np.isfinite(depth)
    db = np.median(depth[common]) if common.any() else 0.
    mb = np.median(model[common]) if common.any() else 0.
    with publication_style():
        for differential in (False,True):
            fig,ax = plt.subplots(figsize=(11,4.8))
            d0,m0 = (db,mb) if differential else (0.,0.)
            if differential:
                ax.axhline(0,color='0.7',lw=.8,ls=':',zorder=0)
            # Native recovered samples provide context without competing with bins.
            raw, = ax.plot(wave,(depth-d0)*1e6,linestyle='none',marker='.',
                           markersize=2,color='0.35',alpha=.09,zorder=1,
                           label='Unbinned recovery')
            obs = ax.errorbar(b[:,0],(b[:,1]-d0)*1e6,yerr=b[:,2]*1e6,
                              fmt='o',ms=3.2 if zoom else 1.8,lw=.65,
                              color='#2878a0',ecolor='#9bbdce',alpha=.9,
                              label=f'Recovered ({bin_pixels} pixels/bin)',zorder=2)
            handles = [raw, obs]
            if np.isfinite(b[:,3]).any():
                native_model, = ax.plot(wave,(model-m0)*1e6,
                                        color='#b34b27',lw=.8,alpha=.25,zorder=1.5,
                                        label='Injected model (unbinned)')
                handles.append(native_model)
                line, = ax.plot(b[:,0],(b[:,3]-m0)*1e6,color='#b34b27',
                                lw=1.6,label='Injected model (same bins)',zorder=3)
                handles.append(line)
            ax.set_xlabel(f'Planet rest wavelength ({wavelength_medium} nm)',fontsize=13)
            ax.set_ylabel('Differential depth (ppm)' if differential else 'Transit depth (ppm)',fontsize=13)
            ax.tick_params(labelsize=11,width=1)
            for spine in ax.spines.values():
                spine.set_linewidth(1.)
            formatter = ScalarFormatter(useOffset=False)
            formatter.set_scientific(False)
            ax.xaxis.set_major_formatter(formatter)
            ax.xaxis.set_major_locator(MaxNLocator(7))
            if zoom is not None:
                ax.set_xlim(*zoom)
            else:
                ax.set_xlim(wave[0],wave[-1])
            ax.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,1.015),
                      ncol=2,frameon=False,fontsize=10,borderaxespad=0.)
            fig.text(.5,.015,'Error bars: diagonal approximation',
                     ha='center',fontsize=9,color='0.4')
            fig.tight_layout(rect=(0,.045,1,1))
            fig.savefig(out/f'{name}_{"differential" if differential else "absolute"}.png',dpi=250)
            plt.close(fig)
