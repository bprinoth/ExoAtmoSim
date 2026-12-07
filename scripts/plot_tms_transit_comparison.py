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


def fit_amplitude(depth, sigma, model):
    """Weighted fit of depth = amplitude * model + offset, diagonal errors."""
    w = 1./sigma**2
    mc = model - np.average(model,weights=w)
    dc = depth - np.average(depth,weights=w)
    precision = np.sum(w*mc**2)
    if not np.isfinite(precision) or precision <= 0 or len(depth)<3:
        raise ValueError('Insufficient model structure for amplitude fit')
    amplitude = np.sum(w*mc*dc)/precision
    error = 1./np.sqrt(precision)
    offset = np.average(depth-amplitude*model,weights=w)
    residual = depth-amplitude*model-offset
    chi2_red = np.sum(w*residual**2)/(len(depth)-2)
    return amplitude,error,amplitude/error,offset,chi2_red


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
    p.add_argument('--fit-range', type=float, nargs=2,
                   help='Fit range in display medium; default entire saved native spectrum')
    p.add_argument('--planet', help='Planet name for figure title')
    p.add_argument('--archetype', help='Atmospheric archetype for figure subtitle')
    p.add_argument('--resolution', type=float, help='Instrument resolving power for subtitle')
    args = p.parse_args()
    lo, hi = args.zoom
    if not np.isfinite([lo,hi]).all() or lo >= hi or args.bin_pixels < 1:
        p.error('Require increasing finite zoom bounds and positive bin size')
    if min(args.counts) < 1 or len(set(args.counts)) != 4:
        p.error('Require four distinct positive transit counts')
    panels = []
    reference = None
    fit_data = []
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
        fit_lo,fit_hi = args.fit_range or (wave[0],wave[-1])
        if not np.isfinite([fit_lo,fit_hi]).all() or not wave[0]<=fit_lo<fit_hi<=wave[-1]:
            raise ValueError('Fit range outside saved wavelength coverage')
        fm = (wave>=fit_lo)&(wave<=fit_hi)
        fit_data.append((depth[fm],sigma[fm],model[fm]))
        mask = (wave>=lo)&(wave<=hi)
        panels.append((count,wave[mask],depth[mask],sigma[mask],model[mask]))
    # Identical valid-pixel mask and bin boundaries across all nested stacks.
    valid = np.logical_and.reduce([np.isfinite(d)&np.isfinite(s)&(s>0)&np.isfinite(m)
                                   for _,w,d,s,m in panels])
    if not valid.any():
        raise ValueError('No common valid pixels')
    fit_valid = np.logical_and.reduce([np.isfinite(d)&np.isfinite(s)&(s>0)&np.isfinite(m)
                                       for d,s,m in fit_data])
    stats = np.asarray([fit_amplitude(d[fit_valid],s[fit_valid],m[fit_valid])
                        for d,s,m in fit_data])
    planet = args.planet or args.folder.resolve().parents[2].name.replace('_',' ')
    instrument,tellurics = reference[2:]
    subtitle = [instrument or 'VIOLA', 'tellurics excluded' if tellurics is False else
                'tellurics included' if tellurics is True else 'telluric setting unknown']
    if args.archetype:
        subtitle.insert(1,f'Archetype {args.archetype}')
    if args.resolution:
        subtitle.insert(1,f'R = {args.resolution:,.0f}')
    fit_label = f'Fit: {fit_lo:.3f}–{fit_hi:.3f} {args.wavelength_medium} nm, unbinned'
    with publication_style():
        fig,axes = plt.subplots(2,2,figsize=(14,8),sharex=True,sharey=True,layout='none')
        for ax,(count,w,d,s,m),stat in zip(axes.flat,panels,stats):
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
            amp,err,snr,_,_ = stat
            ax.text(.035,.94,f'{count} transits\nA = {amp:.2f} ± {err:.2f} | S/N = {snr:.1f}',
                    transform=ax.transAxes,
                    ha='left',va='top',fontsize=13,fontweight='bold',
                    bbox=dict(facecolor='white',edgecolor='none',alpha=.85))
            ax.set_xlim(lo,hi)
            ax.tick_params(labelsize=11,width=1)
            for spine in ax.spines.values():
                spine.set_linewidth(1.)
            fmt = ScalarFormatter(useOffset=False)
            fmt.set_scientific(False)
            ax.xaxis.set_major_formatter(fmt)
            ax.xaxis.set_major_locator(MaxNLocator(6))
        if args.ylim:
            axes[0,0].set_ylim(*args.ylim)
        # Explicit layout: avoid tight_layout reserving a second title margin.
        fig.suptitle(f'{planet} — Transmission recovery',fontsize=17,
                     y=.975,va='top')
        fig.text(.5,.925,' | '.join(subtitle).replace('VIOLA_VIS','VIOLA VIS'),
                 ha='center',va='top',fontsize=11)
        fig.legend(handles=[raw,obs,native,line],loc='upper center',
                   bbox_to_anchor=(.5,.886),ncol=2,frameon=False,fontsize=10,
                   borderaxespad=0.,labelspacing=.4,columnspacing=1.5)
        fig.supxlabel(f'Planet rest wavelength ({args.wavelength_medium} nm)',
                      fontsize=14,y=.065)
        fig.supylabel('Transit depth (ppm)' if args.absolute else 'Differential depth (ppm)',
                      fontsize=14,x=.025)
        fig.text(.5,.018,fit_label+' | Formal diagonal S/N; cumulative stacks share transits',
                 ha='center',fontsize=9,color='0.4')
        fig.subplots_adjust(left=.095,right=.98,bottom=.14,top=.79,
                            wspace=.10,hspace=.12)
        output = args.output or args.folder/('transit_comparison_absolute.png' if args.absolute else 'transit_comparison_differential.png')
        output.parent.mkdir(parents=True,exist_ok=True)
        fig.savefig(output,dpi=300,bbox_inches=None)
        plt.close(fig)
        print(output)
        csv_path = output.with_name(output.stem+'_fit.csv')
        np.savetxt(csv_path,np.column_stack((args.counts,stats,np.full(4,fit_valid.sum()),
                                           np.full(4,fit_lo),np.full(4,fit_hi))),
                   delimiter=',',comments='',
                   header='n_transits,amplitude,sigma_amplitude_diagonal,formal_snr,offset_depth,chi2_reduced_diagonal,n_pixels,fit_min_nm,fit_max_nm')
        fig,ax = plt.subplots(figsize=(7,4.5))
        counts = np.asarray(args.counts)
        order = np.argsort(counts)
        ax.plot(counts[order],stats[order,2],'o-',color='#2878a0',
                label='Full-model amplitude / diagonal error')
        n = np.linspace(counts.min(),counts.max(),200)
        # Normalize the reference at the largest stack, not an independent fit.
        idx = np.argmax(counts)
        ax.plot(n,stats[idx,2]*np.sqrt(n/counts[idx]),'--',color='0.5',
                label=r'$\sqrt{N}$ reference (normalized at largest stack)')
        ax.set(xlabel='Number of transits',ylabel='Formal model-recovery S/N',title=planet)
        ax.legend(frameon=False,fontsize=9)
        for spine in ax.spines.values():
            spine.set_linewidth(1.)
        fig.text(.5,.015,'Diagonal errors; nested stacks; not molecule-specific significance',
                 ha='center',fontsize=9,color='0.4')
        fig.tight_layout(rect=(0,.06,1,1))
        snr_path = output.with_name(output.stem+'_snr.png')
        fig.savefig(snr_path,dpi=300,bbox_inches='tight')
        plt.close(fig)
        print(csv_path)
        print(snr_path)


if __name__ == '__main__':
    main()
