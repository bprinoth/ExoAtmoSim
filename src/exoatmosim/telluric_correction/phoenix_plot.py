"""Plot a diagnostic stellar model against saved native telluric results.

No telluric refitting or changes to science arrays. PHOENIX uses the existing
solar-metallicity nearest-grid provider and rotational/LSF broadening.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from ..config import Config
from ..objects import Star
from ..stellar_spectra import PhoenixSpectrumProvider
from ..observing.spectral_processing import broaden_spectrum, C_KMS


def stellar_parameters(config):
    star=Star.from_config(config)
    vsys=config.get_float('vsys')
    vsini=config.get_float('vsini')
    if star.teff_k is None or star.logg_cgs is None:
        raise ValueError('PHOENIX plotting requires Teff and logg')
    if not np.isfinite([vsys,vsini]).all() or vsini<0:
        raise ValueError('PHOENIX plotting requires finite vsys and nonnegative vsini')
    return star,vsys,vsini


def doppler_factor(vsys,berv):
    # Astropy BERV is the correction added to observed radial velocity.
    beta=(float(vsys)-float(berv))/C_KMS
    if not np.isfinite(beta) or abs(beta)>=1:
        raise ValueError('Invalid stellar observer-frame RV')
    return np.sqrt((1+beta)/(1-beta))


def model_on_pixels(spectrum,w,vsys,berv,vsini,resolution):
    w=np.asarray(w,float)
    valid=np.isfinite(w)&(w>0)
    if valid.sum()<8:
        raise ValueError('Too few valid wavelengths')
    if not np.isfinite(resolution) or resolution<=0:
        raise ValueError('Invalid fitted resolution')
    factor=doppler_factor(vsys,berv)
    rest=w[valid]/factor
    # Crop first: the existing rotational kernel assumes a narrow interval.
    pad=max(30.,5*vsini,5*C_KMS/resolution)/C_KMS
    lo,hi=rest.min()*np.exp(-pad),rest.max()*np.exp(pad)
    sw=spectrum.wavelength_nm
    take=(sw>=lo)&(sw<=hi)
    if spectrum.wavelength_medium!='vacuum' or sw[0]>lo or sw[-1]<hi or take.sum()<8:
        raise ValueError('Insufficient vacuum PHOENIX coverage')
    # The existing broadener operates on numeric wavelengths with constant
    # velocity LSF; a narrow vacuum interval works identically to air.
    bw,bf=broaden_spectrum(sw[take],spectrum.flux_erg_s_cm2_nm[take],
                           resolution=resolution,vsini_kms=vsini)
    out=np.full(w.shape,np.nan)
    out[valid]=np.interp(rest,bw,bf,left=np.nan,right=np.nan)
    return out


def match_continuum(model,corrected,keep):
    """Fit a smooth multiplicative slope, not individual stellar lines."""
    model,corrected=np.asarray(model,float),np.asarray(corrected,float)
    good=np.asarray(keep,bool)&np.isfinite(model)&(model>0)&np.isfinite(corrected)&(corrected>0)
    if good.sum()<10:
        raise ValueError('Too few retained positive pixels for stellar normalization')
    x=np.linspace(-1,1,len(model))
    ratio=np.full(model.shape,np.nan)
    ratio[good]=np.log(corrected[good]/model[good])
    for _ in range(4):
        coeff=np.polyfit(x[good],ratio[good],1)
        residual=ratio-np.polyval(coeff,x)
        center=np.median(residual[good])
        mad=1.4826*np.median(np.abs(residual[good]-center))
        if mad<=0:
            break
        new=good&(np.abs(residual-center)<3*mad)
        if new.sum()<10 or np.array_equal(new,good):
            break
        good=new
    return model*np.exp(np.polyval(coeff,x))


def plot_night(root,exposure=None):
    """Write separate *_phoenix.png files; leave original diagnostics intact."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    root=Path(root)
    config=Config.from_file(root/'config')
    star,vsys,vsini=stellar_parameters(config)
    meta=json.loads((root/'processing.json').read_text())['exposures']
    folders=sorted((root/'native').glob('exposure_*'))
    if exposure is not None:
        folders=[p for p in folders if p.name==f'exposure_{exposure:04d}']
    if not folders:
        raise FileNotFoundError('No matching native exposure folders')
    # Load once per invocation; the provider uses Astropy's PHOENIX cache.
    spectrum=PhoenixSpectrumProvider(vacuum=True).get_spectrum(star)
    count=0
    for folder in folders:
        i=int(folder.name.split('_')[-1])
        berv=float(meta[i]['berv_kms'])
        summary=folder/'summary.json'
        if not summary.exists():
            continue
        for row in json.loads(summary.read_text()):
            if row.get('status')!='ok':
                continue
            path=folder/(row['order']+'.npz')
            with np.load(path,allow_pickle=False) as d:
                w=d['wavelength_nm']
                corrected=d['corrected_flux']
                keep=d['science_keep_mask']
                resolution=float(row['resolution'])
                try:
                    model=model_on_pixels(spectrum,w,vsys,berv,vsini,resolution)
                    model=match_continuum(model,corrected,keep)
                except ValueError as exc:
                    print(f'Skipping {folder.name}/{path.stem}: {exc}',flush=True)
                    continue
                fig,ax=plt.subplots(3,1,figsize=(14,8),sharex=True)
                try:
                    ax[0].plot(w,d['flux'],lw=.6,label='Observed')
                    ax[0].plot(w,d['model'],lw=.7,label='Telluric + continuum fit')
                    ax[0].legend()
                    ax[1].plot(w,model,color='0.5',lw=1.,label='PHOENIX (diagnostic)',zorder=1)
                    ax[1].plot(w,np.where(keep,corrected,np.nan),lw=.6,label='Corrected data',zorder=2)
                    ax[1].legend()
                    ax[2].plot(w,d['transmission'],lw=.7,color='tab:blue')
                    ax[2].set_ylabel('Telluric transmission')
                    ax[2].set_ylim(-.03,1.05)
                    for panel in ax[:2]:
                        panel.set_ylabel('Original flux units')
                    ax[2].set_xlabel('Vacuum topocentric wavelength [nm]')
                    fig.suptitle(f"{path.stem} | stellar RV ~ {vsys-berv:+.2f} km/s | "
                                 f"vsini {vsini:g} km/s | R {resolution:.0f}")
                    fig.tight_layout()
                    fig.savefig(path.with_name(path.stem+'_phoenix.png'),dpi=150)
                finally:
                    plt.close(fig)
                count+=1
        print(f'{folder.name}: PHOENIX diagnostics complete',flush=True)
    print(f'Wrote {count} PHOENIX plots',flush=True)
    return count


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('night',type=Path,help='Existing observation-night directory')
    p.add_argument('--exposure',type=int,help='Optional zero-based exposure index')
    a=p.parse_args()
    plot_night(a.night,a.exposure)


if __name__=='__main__':
    main()
