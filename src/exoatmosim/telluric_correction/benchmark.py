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
    p.add_argument('--continuum-degree',type=int,default=1,choices=range(1,9))
    p.add_argument('--exclude', nargs=2, type=float, action='append', default=[],
                   metavar=('LO_NM','HI_NM'))
    p.add_argument('--holdout', nargs=2, type=float, action='append', default=[],
                   metavar=('LO_NM','HI_NM'))
    a = p.parse_args()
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
    for stage in range(3):
        result = fit_order(order,wave,tau,airmass=a.airmass,
                           resolution=a.resolution,stage=stage,
                           fit_mask=train,validation_mask=hold,continuum_degree=a.continuum_degree)
        n = len(names)
        par = result['parameters']
        stats = {k:result[k] for k in ('success','nfev','seconds','train_rms','validation_rms')}
        stats.update(stage=stage,continuum_degree=a.continuum_degree,columns=dict(zip(names,par[:n].tolist())),
                     shift_kms=float(par[n+2]) if stage>=1 else 0.,
                     resolution=float(par[n+3]*100000) if stage>=2 else a.resolution)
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
    (a.output/'summary.json').write_text(json.dumps(summary,indent=2))
    print(f'Saved benchmark to {a.output}')

if __name__=='__main__':
    main()
