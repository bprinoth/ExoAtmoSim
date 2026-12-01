"""Benchmark a single extracted order against cached physical optical depths."""
import argparse
import json
from pathlib import Path
import numpy as np
from .io import read_orders
from .optical_depth import read_library
from .fitting import fit_order

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('fits', type=Path)
    p.add_argument('--library', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--detector', type=int, default=2)
    p.add_argument('--segment', default='05_01')
    p.add_argument('--airmass', type=float, required=True)
    p.add_argument('--resolution', type=float, default=100000.)
    p.add_argument('--min-stage',type=int,default=0,choices=range(5))
    p.add_argument('--max-stage',type=int,default=4,choices=range(5))
    p.add_argument('--line-center',type=float,action='append',default=[],help='Diagnostic line center in nm; repeat as needed')
    p.add_argument('--spline-spacing-nm',type=float,default=None)
    p.add_argument('--spline-penalty',type=float,default=30.)
    p.add_argument('--continuum-degree',type=int,default=1,choices=range(1,9))
    p.add_argument('--exclude', nargs=2, type=float, action='append', default=[],
                   metavar=('LO_NM','HI_NM'))
    p.add_argument('--holdout', nargs=2, type=float, action='append', default=[],
                   metavar=('LO_NM','HI_NM'))
    a = p.parse_args()
    if a.min_stage>a.max_stage:
        p.error('--min-stage must not exceed --max-stage')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    order, = [o for o in read_orders(a.fits) if
              (o.detector,o.segment)==(a.detector,a.segment)]
    w = order.wavelength_nm
    valid = order.valid
    # Include convolution padding and wavelength-valid edge pixels.
    positive = np.isfinite(w)&(w>0)
    wave,names,tau,meta = read_library(a.library,w[positive].min()-.25,w[positive].max()+.25)
    active = np.any(tau>0,axis=1)
    names = [name for name,keep in zip(names,active) if keep]
    tau = tau[active]
    if not names:
        raise ValueError('No absorbing species in this order')
    print('Active species:', ', '.join(names))
    train = valid.copy()
    for lo,hi in a.exclude:
        train &= ~((w>=lo)&(w<=hi))
    hold = np.zeros_like(valid)
    for lo,hi in a.holdout:
        hold |= (w>=lo)&(w<=hi)
    hold &= train
    train &= ~hold
    a.output.mkdir(parents=True,exist_ok=True)
    summary = []
    for stage in range(a.min_stage,a.max_stage+1):
        result = fit_order(order,wave,tau,airmass=a.airmass,
                           resolution=a.resolution,stage=stage,
                           fit_mask=train,validation_mask=hold,continuum_degree=a.continuum_degree,
                           spline_spacing_nm=a.spline_spacing_nm,spline_penalty=a.spline_penalty)
        n = len(names)
        par = result['parameters']
        stats = {k:result[k] for k in ('success','nfev','seconds','train_rms','validation_rms')}
        stats.update(stage=stage,continuum_degree=a.continuum_degree,columns=dict(zip(names,par[:n].tolist())),
                     shift_kms=float(par[n+2]) if stage>=1 else 0.,
                     resolution=float(par[n+3]*100000) if stage>=2 else a.resolution)
        stats.update(stretch_kms=result['stretch_kms'],
                     lsf_wing_fraction=result['lsf_wing_fraction'],
                     lsf_asymmetry_sigma=result['lsf_asymmetry_sigma'])
        stats.update(spline_spacing_nm=a.spline_spacing_nm,spline_penalty=a.spline_penalty,
                     n_continuum_anchors=int(np.nansum(result['continuum_anchor_mask'])))
        tr = result['transmission']
        r = result['standardized_residual']
        stats['transmission_bins'] = []
        stats['n_train'] = int(train.sum())
        stats['n_validation'] = int(hold.sum())
        stats['validation_transmission_bins'] = []
        for lo,hi in zip([0,.1,.3,.5,.7,.9],[.1,.3,.5,.7,.9,1.00001]):
            m = train&(tr>=lo)&(tr<hi)
            stats['transmission_bins'].append(dict(lo=lo,hi=hi,n=int(m.sum()),
                 rms=float(np.sqrt(np.mean(r[m]**2))) if m.any() else None))
            m = hold&(tr>=lo)&(tr<hi)
            stats['validation_transmission_bins'].append(dict(lo=lo,hi=hi,n=int(m.sum()),
                 rms=float(np.sqrt(np.mean(r[m]**2))) if m.any() else None))
        # Adjacent-pixel residual differences in near-transparent training regions.
        # This is a diagnostic only: correlated noise or unresolved lines can bias it.
        quiet = train & (tr >= .99)
        adjacent = quiet[:-1] & quiet[1:]
        diff = np.diff(order.flux-result['model'])
        denom = np.hypot(order.sigma[:-1],order.sigma[1:])
        d = diff[adjacent]/denom[adjacent]
        stats['noise_diagnostic'] = dict(n_pairs=int(len(d)),
            robust_adjacent_sigma=float(1.4826*np.median(np.abs(d-np.median(d)))) if len(d) else None,
            transparent_rms=float(np.sqrt(np.mean(r[quiet]**2))) if quiet.any() else None)
        if 'water_groups' in meta:
            stats['water_groups'] = [dict(g, fitted_pwv_mm=g['reference_pwv_mm']*stats['columns'].get(g['name'],0.))
                                     for g in meta['water_groups']]
            stats['total_pwv_mm'] = sum(g['fitted_pwv_mm'] for g in stats['water_groups'])
        elif 'H2O' in names and 'pwv_mm' in meta.get('profile',{}):
            stats['total_pwv_mm'] = meta['profile']['pwv_mm']*stats['columns']['H2O']
        summary.append(stats)
        print(json.dumps(stats,indent=2),flush=True)
        np.savez_compressed(a.output/f'M{stage}.npz',wavelength_nm=w,flux=order.flux,
                            sigma=order.sigma,train_mask=train,validation_mask=hold,
                            species=np.array(names),**result)
        fig,ax = plt.subplots(4,1,figsize=(15,10),sharex=False,
                             gridspec_kw={'height_ratios':[2,2,1.5,1.5]})
        norm=np.median(order.flux[train])
        ax[0].plot(w[valid],order.flux[valid]/norm,lw=.7,label='Data')
        ax[0].plot(w[valid],result['model'][valid]/norm,lw=.8,label='Model')
        ax[0].legend()
        ax[0].set_ylabel('Relative flux')
        ax[1].plot(w[valid],result['corrected_flux'][valid]/norm,lw=.7)
        ax[1].plot(w[valid],result['continuum'][valid]/norm,lw=.8,label='Fitted continuum')
        ax[1].legend()
        ax[1].set_ylabel('Corrected flux')
        ax[2].plot(w[valid],r[valid],lw=.65)
        ax[2].axhspan(-1,1,alpha=.15,color='gray')
        ax[2].set_ylabel('Residual / sigma')
        ax[2].set_xlabel('Vacuum wavelength [nm]')
        ax[3].scatter(tr[train],r[train],s=3,alpha=.5)
        if hold.any():
            ax[3].scatter(tr[hold],r[hold],s=5,label='Held out')
            ax[3].legend()
        ax[3].axhspan(-1,1,alpha=.15,color='gray')
        ax[3].set_xlabel('Model transmission')
        ax[3].set_ylabel('Residual / sigma')
        for panel in ax[:3]:
            panel.set_xlim(w[valid].min(),w[valid].max())
            for lo,hi in a.exclude:
                panel.axvspan(lo,hi,color='gray',alpha=.15)
            for lo,hi in a.holdout:
                panel.axvspan(lo,hi,color='orange',alpha=.12)
        fig.suptitle(f'Detector {a.detector}, {a.segment}, M{stage}: '
                     f'RMS/sigma={stats["train_rms"]:.2f}, {stats["seconds"]:.2f} s')
        fig.tight_layout()
        fig.savefig(a.output/f'M{stage}.png',dpi=180)
        plt.close(fig)
        if a.line_center:
            fig, panels = plt.subplots(len(a.line_center),2,figsize=(11,2.6*len(a.line_center)),squeeze=False)
            line_stats = []
            for center, (left,right) in zip(a.line_center,panels):
                mask = valid & (np.abs(w-center)<=.10)
                if not mask.any():
                    continue
                v = 299792.458*np.log(w[mask]/center)
                cont = result['continuum'][mask]
                left.plot(v,order.flux[mask]/cont,'.-',ms=2,label='Data')
                left.plot(v,tr[mask],label='Model')
                for name,component in zip(names,result['species_transmission']):
                    if np.nanmax(1-component[mask])>.005:
                        left.plot(v,component[mask],ls='--',lw=.8,label=name)
                left.legend(fontsize=7)
                left.set_ylabel(f'{center:.3f} nm')
                right.plot(v,r[mask],'.-',ms=2)
                right.axhspan(-1,1,color='gray',alpha=.2)
                right.scatter(v[hold[mask]],r[mask][hold[mask]],s=15,color='orange',label='Held out')
                right.set_ylabel('Residual / sigma')
                line_stats.append(dict(center_nm=center,n=int(mask.sum()),
                    rms=float(np.sqrt(np.mean(r[mask]**2))),
                    n_train=int((mask&train).sum()),n_validation=int((mask&hold).sum()),
                    component_max_depth={name:float(np.nanmax(1-comp[mask])) for name,comp in zip(names,result['species_transmission'])}))
            panels[0,0].legend()
            for panel in panels[-1]:
                panel.set_xlabel('Relative velocity [km/s]')
            fig.tight_layout()
            fig.savefig(a.output/f'M{stage}_lines.png',dpi=180)
            plt.close(fig)
            stats['line_diagnostics']=line_stats
    (a.output/'summary.json').write_text(json.dumps(summary,indent=2))
    print(f'Saved benchmark to {a.output}')

if __name__=='__main__':
    main()
