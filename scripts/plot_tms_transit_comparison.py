#!/usr/bin/env python3
"""Compare nested transit stacks without repeating recovery."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter, MaxNLocator
from exoatmosim.plotting import publication_style
from exoatmosim.tms_plots import bin_spectrum


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder', type=Path, help='TMS wavelength-range folder containing seeds_0-N')
    p.add_argument('--counts', type=int, nargs=4, default=[25,50,75,100])
    p.add_argument('--zoom', type=float, nargs=2, required=True)
    p.add_argument('--bin-pixels', type=int, default=8)
    p.add_argument('--wavelength-medium', choices=['air','vacuum'], default='vacuum')
    p.add_argument('--ylim', type=float, nargs=2, help='Shared depth limits in ppm')
    p.add_argument('--absolute', action='store_true')
    p.add_argument('--output', type=Path)
    args = p.parse_args()
    lo, hi = args.zoom
    if not np.isfinite([lo,hi]).all() or lo >= hi or args.bin_pixels < 1:
        p.error('Require increasing finite zoom bounds and positive bin size')
    if min(args.counts) < 1 or len(set(args.counts)) != 4:
        p.error('Require four distinct positive transit counts')
    panels = []
    reference = None
    for count in args.counts:
        name = 'seeds_0' if count == 1 else f'seeds_0-{count-1}'
        folder = args.folder/name
        meta = json.loads((folder/'manifest.json').read_text())
        if sorted(meta['seeds']) != list(range(count)):
            raise ValueError(f'Unexpected seed selection in {folder}')
        data = np.genfromtxt(folder/'model_comparison.csv',delimiter=',',names=True)
        wave = data['wavelength_air_nm']
        depth = data['recovered_depth']
        sigma = data['sigma_diagonal']
        model = data['injected_lsf_depth']
        if reference is None:
            reference = (wave.copy(),model.copy(),meta.get('instrument'),meta.get('tellurics'))
        elif (wave.shape != reference[0].shape or
              not np.allclose(wave,reference[0],rtol=0,atol=1e-8) or
              not np.allclose(model,reference[1],rtol=0,atol=1e-10,equal_nan=True) or
              (meta.get('instrument'),meta.get('tellurics')) != reference[2:]):
            raise ValueError(f'Incompatible wavelength grid, model or observing setup: {folder}')
        if args.wavelength_medium == 'vacuum':
            from tayph.operations import airtovac
            wave = np.asarray(airtovac(wave),float)
        if not wave[0] <= lo < hi <= wave[-1]:
            raise ValueError(f'Zoom outside {args.wavelength_medium} coverage: {folder}')
        mask = (wave>=lo)&(wave<=hi)
        panels.append((count,wave[mask],depth[mask],sigma[mask],model[mask]))
    # Identical valid-pixel mask and bin boundaries across all nested stacks.
    valid = np.logical_and.reduce([np.isfinite(d)&np.isfinite(s)&(s>0)&np.isfinite(m)
                                   for _,w,d,s,m in panels])
    if not valid.any():
        raise ValueError('No common valid pixels')
    with publication_style():
        fig,axes = plt.subplots(2,2,figsize=(14,8),sharex=True,sharey=True)
        for ax,(count,w,d,s,m) in zip(axes.flat,panels):
            b = bin_spectrum(w,np.where(valid,d,np.nan),s,m,args.bin_pixels)
            db = 0. if args.absolute else np.median(d[valid])
            mb = 0. if args.absolute else np.median(m[valid])
            if not args.absolute:
                ax.axhline(0,color='0.7',ls=':',lw=.7,zorder=0)
            raw, = ax.plot(w[valid],(d[valid]-db)*1e6,'.',ms=2,color='0.35',
                           alpha=.09,zorder=1,label='Unbinned recovery')
            native, = ax.plot(w,(m-mb)*1e6,color='#b34b27',alpha=.25,lw=.8,
                              zorder=1.5,label='Injected model (unbinned)')
            obs = ax.errorbar(b[:,0],(b[:,1]-db)*1e6,yerr=b[:,2]*1e6,fmt='o',
                              ms=3,lw=.65,color='#2878a0',ecolor='#9bbdce',
                              alpha=.9,zorder=2,label=f'Recovered ({args.bin_pixels} pixels/bin)')
            line, = ax.plot(b[:,0],(b[:,3]-mb)*1e6,color='#b34b27',lw=1.5,
                            zorder=3,label='Injected model (same bins)')
            ax.text(.035,.94,f'{count} transits',transform=ax.transAxes,
                    ha='left',va='top',fontsize=13,fontweight='bold',
                    bbox=dict(facecolor='white',edgecolor='none',alpha=.85))
            ax.set_xlim(lo,hi)
            ax.tick_params(labelsize=11,width=1)
            fmt = ScalarFormatter(useOffset=False)
            fmt.set_scientific(False)
            ax.xaxis.set_major_formatter(fmt)
            ax.xaxis.set_major_locator(MaxNLocator(6))
        if args.ylim:
            axes[0,0].set_ylim(*args.ylim)
        fig.legend(handles=[raw,obs,native,line],loc='upper center',
                   bbox_to_anchor=(.5,.985),ncol=2,frameon=False,fontsize=11)
        fig.supxlabel(f'Planet rest wavelength ({args.wavelength_medium} nm)',fontsize=14,y=.065)
        fig.supylabel('Transit depth (ppm)' if args.absolute else 'Differential depth (ppm)',fontsize=14)
        fig.text(.5,.018,'Error bars: diagonal approximation; stacks share transits',
                 ha='center',fontsize=10,color='0.4')
        fig.tight_layout(rect=(.035,.10,1,.88))
        output = args.output or args.folder/('transit_comparison_absolute.png' if args.absolute else 'transit_comparison_differential.png')
        output.parent.mkdir(parents=True,exist_ok=True)
        fig.savefig(output,dpi=300,bbox_inches='tight')
        plt.close(fig)
        print(output)


if __name__ == '__main__':
    main()
