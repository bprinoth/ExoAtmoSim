"""Full-exposure physical correction; prepare and fit are separate commands."""
import argparse
import json
from pathlib import Path
import tempfile
import os
import numpy as np
import h5py
from .io import read_orders
from .precompute import precompute,digest
from .vertical import regroup
from .master import scaling, read_for_profile
from .fitting import fit_order
from .masking import overcorrection_mask, quality_mask, INVALID, LOW_TRANSMISSION, TELLURIC_RESIDUAL, FIT_FAILED

def key(order):
    return f'D{order.detector}_{order.segment}'

def coverage(order):
    w=order.wavelength_nm
    w=w[np.isfinite(w)&(w>0)]
    return float(w.min()-.35),float(w.max()+.35)

def water_boundaries(profile):
    # Two water groups separated 2 km above the measured site altitude.
    return [round(float(profile['altitude_km'])+2., 9)]

def library_catalog(directory,profile,master_library=None,pressure_tolerance_hpa=0.):
    """Index legacy caches or one explicitly selected master; never mix them."""
    catalog=[]
    profile_id=digest(profile)
    paths=[Path(master_library)] if master_library is not None else sorted(directory.glob('*.h5'))
    for path in paths:
        with h5py.File(path,'r') as h:
            if h.attrs.get('schema')!=1:
                if master_library is not None:
                    raise ValueError('Unknown master library schema')
                continue
            meta=json.loads(h.attrs['metadata'])
            if master_library is not None:
                scales=scaling(meta,profile,pressure_tolerance_hpa)
                if meta.get('medium')!='vacuum' or meta.get('frame')!='topocentric':
                    raise ValueError('Master must contain vacuum topocentric wavelengths')
                names=json.loads(h.attrs['species'])
                w=h['wavelength_nm']
                if h['tau'].shape!=(len(names),len(w)):
                    raise ValueError('Invalid master optical-depth array shape')
                if scales['altitude_geometry_approximated']:
                    print(f"Master: retaining reference slab geometry for {scales['altitude_difference_m']:.3f} m altitude difference",flush=True)
                if scales['pressure_broadening_approximated']:
                    print('Master: pressure broadening held fixed at reference pressure; '
                          f"dry columns scaled by {scales['dry']:.6g}",flush=True)
            elif meta.get('master_schema') is not None or digest(meta.get('profile'))!=profile_id or meta.get('sampling')!=3000000:
                continue
            bounds=meta.get('water_boundaries_km')
            expected_bounds=water_boundaries(meta['profile'] if master_library is not None else profile)
            if bounds not in (None,expected_bounds):
                if master_library is not None:
                    raise ValueError('Master vertical water groups differ')
                continue
            if master_library is not None and bounds is None:
                raise ValueError('Master lacks grouped water optical depths')
            w=h['wavelength_nm']
            catalog.append((len(w),str(path),path,float(w[0]),float(w[-1]),bounds is not None))
    return tuple(catalog)

def find_library(directory,order,profile,grouped,catalog=None):
    lo,hi=coverage(order)
    if catalog is None:
        catalog=library_catalog(directory,profile)
    candidates=[(n,label,path) for n,label,path,wlo,whi,is_grouped in catalog
                if is_grouped==grouped and wlo<=lo+.1 and whi>=hi-.1]
    return min(candidates)[2] if candidates else None

def prepare(orders,profile,directory):
    directory.mkdir(parents=True,exist_ok=True)
    for order in orders:
        if find_library(directory,order,profile,True):
            print(f'{key(order)}: existing A1 library',flush=True)
            continue
        source=find_library(directory,order,profile,False)
        if source is None:
            lo,hi=coverage(order)
            lo=float(np.floor(lo)); hi=float(np.ceil(hi))
            source=directory/f'mipas_{digest(profile)[:12]}_{lo:.0f}_{hi:.0f}.h5'
            precompute(profile,source,lo,hi)
        target=source.with_name(source.stem+'_A1.h5')
        regroup(source,target,water_boundaries(profile))

def save_npz(path,**values):
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        temp=Path(tmp)/'result.npz'
        np.savez_compressed(temp,**values)
        os.replace(temp,path)

def fit_unsaturated(order,wave,tau,*,fit_mask,cutoff=0.,**options):
    """Freeze model-selected pixels during each fit; refine monotonically."""
    train=np.asarray(fit_mask,bool).copy()
    for _ in range(8):
        result=fit_order(order,wave,tau,fit_mask=train,
                         fit_min_transmission=cutoff,**options)
        used=result['fit_train_mask']
        if cutoff==0:
            return result
        final=result['transmission']
        revised=used&np.isfinite(final)&(final>=cutoff)
        if np.array_equal(revised,used):
            return result
        train=revised
    raise RuntimeError('Saturation selection did not stabilize')

def reference_solution(orders,profile,directory,airmass,exclude,reference,cutoff=0.,continuum_model='C0',envelope_weight=.2,envelope_degree=4,catalog=None,master_pressure_tolerance_hpa=0.):
    # Use the established benchmark, rather than pooling poorly identified
    # per-order columns. Unconstrained species retain their MIPAS values.
    order=next((o for o in orders if key(o)==reference),None)
    if order is None:
        raise ValueError(f'Reference segment {reference} not found')
    library=find_library(directory,order,profile,True,catalog=catalog)
    if library is None:
        raise FileNotFoundError('Missing reference library')
    lo,hi=coverage(order)
    wave,names,tau,_=read_for_profile(library,lo+.1,hi-.1,profile,master_pressure_tolerance_hpa)
    # A component with negligible peak opacity cannot constrain a column.
    active=np.max(tau,axis=1)*airmass>=.005
    fit_names=np.asarray(names)[active]
    if not active.any():
        raise ValueError('No measurable atmospheric components in reference')
    train=order.valid.copy()
    for lo,hi in exclude.get(reference,[]):
        train &= ~((order.wavelength_nm>=lo)&(order.wavelength_nm<=hi))
    result=fit_unsaturated(order,wave,tau[active],airmass=airmass,stage=2,cutoff=cutoff,
        fit_mask=train,spline_spacing_nm=1.,robust=True,
        continuum_model=continuum_model,envelope_weight=envelope_weight,envelope_degree=envelope_degree,
        column_bounds=(np.full(active.sum(),.25),np.full(active.sum(),3.)),
        resolution_bounds=(80000.,130000.))
    if not result['success']:
        raise RuntimeError('Reference atmospheric fit did not converge')
    columns=dict(zip(fit_names.tolist(),result['parameters'][:active.sum()].tolist()))
    return dict(reference=reference,continuum_model=continuum_model,columns=columns,
        unconstrained_species=[name for name in names if name not in columns],
        default_scale=1.,train_rms=result['train_rms'],
        outer_converged=result['outer_converged'],
        resolution=float(result['parameters'][active.sum()+3]*100000),
        shift_kms=float(result['parameters'][active.sum()+2]))

def fit_exposure(orders,profile,directory,output,airmass,exclude,thresholds,shared=False,reference='D2_05_01',fit_only=False,saturation_cutoff=0.,fit_cutoff=None,continuum_model='C0',envelope_weight=.2,envelope_degree=4, mask_overcorrection=False, overcorrection_sigma=4., overcorrection_excess=.02,catalog=None,adaptive_iterations=4,adaptive_tolerance=.02,master_pressure_tolerance_hpa=0.):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    output.mkdir(parents=True,exist_ok=True)
    fit_cutoff=saturation_cutoff if fit_cutoff is None else fit_cutoff
    if not 0<=saturation_cutoff<=fit_cutoff<1:
        raise ValueError('Require 0 <= correction cutoff <= fit cutoff < 1')
    if catalog is None:
        catalog=library_catalog(directory,profile)
    if shared and reference=='adaptive':
        from .adaptive import solve
        solution=solve(orders,profile,directory,airmass,exclude,fit_cutoff,
                       continuum_model,envelope_weight,envelope_degree,catalog,
                       max_iterations=adaptive_iterations,tolerance=adaptive_tolerance,
                       master_pressure_tolerance_hpa=master_pressure_tolerance_hpa)
    else:
        solution=reference_solution(orders,profile,directory,airmass,exclude,reference,fit_cutoff,continuum_model,envelope_weight,envelope_degree,catalog=catalog,master_pressure_tolerance_hpa=master_pressure_tolerance_hpa) if shared else None
    if solution is not None:
        (output/'atmosphere_solution.json').write_text(json.dumps(solution,indent=2))
        print(json.dumps({k:v for k,v in solution.items() if k!='iterations'},indent=2),flush=True)
    summary=[]
    for order in orders:
        name=key(order)
        w=order.wavelength_nm
        valid=order.valid
        protected=np.zeros_like(valid)
        for lo,hi in exclude.get(name,[]):
            protected|=(w>=lo)&(w<=hi)
        train=valid&~protected
        library=find_library(directory,order,profile,True,catalog=catalog)
        try:
            if library is None:
                raise FileNotFoundError('Missing A1 library; run prepare')
            lo,hi=coverage(order)
            wave,names,tau,_=read_for_profile(library,lo+.1,hi-.1,profile,master_pressure_tolerance_hpa)
            active=np.any(tau>0,axis=1)
            names=np.asarray(names)[active]
            tau=tau[active]
            if not len(names):
                raise ValueError('No active molecular components')
            # Try coarser splines if transparent anchor coverage is insufficient.
            errors=[]
            for spacing in ((1.,) if continuum_model=='C2' else ((1.,2.,4.,8.) if shared else (1.,2.,4.))):
                try:
                    options={} if not shared else dict(fixed_columns=[solution['columns'].get(n,1.) for n in names],
                        adaptive_anchors=True,robust=True,resolution_bounds=(80000.,130000.),
                        resolution=solution['resolution'],spline_penalty=100.)
                    result=fit_unsaturated(order,wave,tau,airmass=airmass,stage=2,cutoff=fit_cutoff,
                         fit_mask=train,spline_spacing_nm=spacing,continuum_model=continuum_model,
                         envelope_weight=envelope_weight,envelope_degree=envelope_degree,**options)
                    if not result['success']:
                        raise RuntimeError('Atmospheric fit did not converge')
                    break
                except (ValueError,RuntimeError) as exc:
                    errors.append(str(exc))
            else:
                raise RuntimeError('; '.join(errors))
            train=result['fit_train_mask']
            tr=result['transmission']
            r=result['standardized_residual']
            prediction=valid&~train&~protected&(tr>=saturation_cutoff)&(tr<fit_cutoff)
            flags=None if fit_only else quality_mask(w,valid,tr,r,protected=protected,**thresholds)
            keep=valid if fit_only else flags==0
            stats=dict(order=name,status='ok',library=str(library),spacing_nm=None if continuum_model=='C2' else spacing,
                       continuum_model=continuum_model,envelope_weight=envelope_weight,envelope_degree=envelope_degree,
                       seconds=result['seconds'],train_rms=result['train_rms'],
                       shared_atmosphere=shared,anchor_threshold=result['anchor_threshold'],
                       outer_converged=result['outer_converged'],
                       n_anchors=int(np.nansum(result['continuum_anchor_mask'])),
                       valid_pixels=int(valid.sum()),fit_only=fit_only,
                       saturation_cutoff=saturation_cutoff,fit_cutoff=fit_cutoff,
                       prediction_pixels=int(prediction.sum()),
                       prediction_rms=float(np.sqrt(np.mean(r[prediction]**2))) if prediction.any() else None,
                       saturated_pixels=int(np.sum(valid&(tr<saturation_cutoff))),
                       fitting_pixels=int(train.sum()),
                       columns=dict(zip(names.tolist(),result['parameters'][:len(names)].tolist())),
                       resolution=float(result['parameters'][len(names)+3]*100000))
            extra={}
            if not fit_only:
                stats.update(retained_pixels=int(keep.sum()),invalid=int(np.sum((flags&INVALID)!=0)),
                    low_transmission=int(np.sum((flags&LOW_TRANSMISSION)!=0)),
                    telluric_residual=int(np.sum((flags&TELLURIC_RESIDUAL)!=0)),
                    retained_training_rms=float(np.sqrt(np.mean(r[keep&train]**2))) if (keep&train).any() else None)
                extra=dict(quality_flags=flags,keep_mask=keep,
                    masked_flux=np.where(keep,result['corrected_flux'],np.nan),
                    masked_sigma=np.where(keep,result['corrected_sigma'],np.nan))
            else:
                # Retain all pixels above the independent correction cutoff.
                with np.errstate(divide='ignore',invalid='ignore',over='ignore'):
                    for k,raw in [('corrected_flux',order.flux),('corrected_sigma',order.sigma)]:
                        values=np.divide(raw,tr,out=np.full_like(w,np.nan),
                                         where=valid&np.isfinite(tr)&(tr>0)&(tr>=saturation_cutoff))
                        values[~np.isfinite(values)]=np.nan
                        result[k]=values
            if fit_only:
                extra.update(correction_mask=valid&np.isfinite(tr)&(tr>0)&(tr>=saturation_cutoff))
            base_keep=extra['correction_mask'] if fit_only else keep
            rejected_positive=np.zeros_like(valid)
            if mask_overcorrection:
                rejected_positive=overcorrection_mask(w,base_keep,tr,r,result['corrected_flux'],
                    result['continuum'],sigma=overcorrection_sigma,excess=overcorrection_excess,
                    protected=protected)
            plot_keep=base_keep&~rejected_positive
            stats.update(overcorrection_pixels=int(rejected_positive.sum()),
                overcorrection_sigma=overcorrection_sigma,overcorrection_excess=overcorrection_excess,
                final_retained_pixels=int(plot_keep.sum()),mask_overcorrection=mask_overcorrection)
            extra.update(overcorrection_mask=rejected_positive,science_keep_mask=plot_keep,
                         masked_flux=np.where(plot_keep,result['corrected_flux'],np.nan),
                         masked_sigma=np.where(plot_keep,result['corrected_sigma'],np.nan))
            save_npz(output/f'{name}.npz',wavelength_nm=w,flux=order.flux,sigma=order.sigma,
                     species=names,train_mask=train,protected_mask=protected,**extra,**result)
            fig,ax=plt.subplots(4 if fit_only else 3,1,figsize=(14,9 if fit_only else 7),sharex=True)
            norm=np.median(order.flux[train])
            ax[0].plot(w[valid],order.flux[valid],lw=.6,label='Data')
            ax[0].plot(w[valid],result['model'][valid],lw=.7,label='Best-fit telluric + continuum model')
            ax[0].plot(w,result['continuum'],lw=.8,ls='--',label='Fitted continuum (diagnostic only)')
            ax[0].set_ylabel('Original flux units')
            ax[0].legend()
            ax[1].plot(w,np.where(plot_keep,result['corrected_flux'],np.nan),lw=.6,label='Telluric-only corrected flux (retained)')
            ax[1].set_ylabel('Original flux units')
            ax[1].legend()
            ax[2].plot(w,np.where(plot_keep,r,np.nan),lw=.6)
            ax[2].axhspan(-1,1,color='gray',alpha=.15)
            ax[2].set_ylabel('Residual / sigma')
            if fit_only:
                # Shade actual native pixel intervals, including single pixels.
                pos=np.isfinite(w)&(w>0)
                wp=w[pos]
                edges=np.r_[wp[0]-(wp[1]-wp[0])/2,(wp[:-1]+wp[1:])/2,wp[-1]+(wp[-1]-wp[-2])/2]
                rejected=valid&~extra['correction_mask']
                fit_excluded=valid&~train&extra['correction_mask']
                for mask,color,label in [(fit_excluded,'tab:orange','Excluded from fit only'),
                                         (rejected,'tab:red','Excluded from correction'),
                                         (rejected_positive,'tab:purple','Candidate overcorrection')]:
                    runs=np.flatnonzero(np.diff(np.r_[False,mask[pos],False].astype(int)))
                    for j,(start,end) in enumerate(runs.reshape(-1,2)):
                        for panel in (ax[0],ax[3]):
                            panel.axvspan(edges[start],edges[end],color=color,alpha=.16,
                                          lw=0,label=label if panel is ax[3] and j==0 else None)
                ax[3].plot(w[pos],tr[pos],color='tab:blue',lw=.8,label='Model transmission')
                ax[3].axhline(fit_cutoff,color='tab:orange',ls='--',label=f'Fit threshold {fit_cutoff:.0%}')
                ax[3].axhline(saturation_cutoff,color='tab:red',ls=':',label=f'Correction threshold {saturation_cutoff:.0%}')
                ax[3].set_ylim(-.03,1.05)
                ax[3].set_ylabel('Transmission')
                ax[3].legend(ncol=3,fontsize=8)
            ax[-1].set_xlabel('Vacuum wavelength [nm]')
            fig.suptitle(f'{name} {continuum_model}: fit T >= {fit_cutoff:.0%}; correct T >= {saturation_cutoff:.0%}' if fit_only else f'{name}: retained {keep.sum()}/{valid.sum()} valid pixels')
            fig.tight_layout()
            fig.savefig(output/f'{name}.png',dpi=150)
            plt.close(fig)
        except (ValueError,RuntimeError,FileNotFoundError) as exc:
            stats=dict(order=name,status='failed',error=str(exc),valid_pixels=int(valid.sum()),fit_only=fit_only)
            extra={}
            if not fit_only:
                stats['retained_pixels']=0
                flags=np.full(w.shape,FIT_FAILED,np.uint8)
                flags[~valid]|=INVALID
                extra=dict(quality_flags=flags,keep_mask=np.zeros_like(valid),
                     masked_flux=np.full_like(w,np.nan),masked_sigma=np.full_like(w,np.nan))
            save_npz(output/f'{name}.npz',wavelength_nm=w,flux=order.flux,sigma=order.sigma,**extra)
        summary.append(stats)
        print(json.dumps(stats),flush=True)
        (output/'summary.json').write_text(json.dumps(summary,indent=2))
    print(f"Successful segments: {sum(s['status']=='ok' for s in summary)}/{len(summary)}")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['prepare','fit'])
    p.add_argument('fits',type=Path)
    p.add_argument('--profile',type=Path,required=True)
    p.add_argument('--libraries',type=Path,required=True)
    p.add_argument('--output',type=Path)
    p.add_argument('--airmass',type=float)
    p.add_argument('--exclude-json',type=Path)
    p.add_argument('--min-transmission',type=float,default=.3)
    p.add_argument('--telluric-threshold',type=float,default=.98)
    p.add_argument('--residual-sigma',type=float,default=4.)
    p.add_argument('--grow-kms',type=float,default=3.)
    p.add_argument('--shared-atmosphere',action='store_true')
    p.add_argument('--reference',default='D2_05_01')
    p.add_argument('--fit-only',action='store_true',help='Save best fit and unmasked correction without quality flags or transmission cuts')
    p.add_argument('--saturation-cutoff',type=float,default=0.,help='Exclude model transmission below this value from fitting and fit-only corrected spectra')
    p.add_argument('--fit-min-transmission',type=float,default=None,help='Independent minimum transmission for fitting; defaults to saturation cutoff')
    p.add_argument('--continuum-model',choices=['C0','C1','C2'],default='C0')
    p.add_argument('--envelope-weight',type=float,default=.2)
    p.add_argument('--envelope-degree',type=int,default=4)
    p.add_argument('--mask-overcorrection',action='store_true',help='Post-fit one-sided candidate overcorrection mask')
    p.add_argument('--overcorrection-sigma',type=float,default=4.)
    p.add_argument('--overcorrection-excess',type=float,default=.02)
    a=p.parse_args()
    if not np.isfinite(a.overcorrection_sigma) or a.overcorrection_sigma<=0 or not np.isfinite(a.overcorrection_excess) or a.overcorrection_excess<0:
        p.error('Invalid overcorrection thresholds')
    if a.fit_min_transmission is not None and (not a.fit_only or not a.saturation_cutoff<=a.fit_min_transmission<1):
        p.error('Require --fit-only and correction cutoff <= fit minimum < 1')
    if not 0<=a.saturation_cutoff<1:
        p.error('saturation cutoff must be in [0,1)')
    if a.saturation_cutoff and not a.fit_only and a.mode=='fit':
        p.error('Use --fit-only with --saturation-cutoff for saturation-only selection')
    orders=read_orders(a.fits)
    profile=json.loads(a.profile.read_text())
    if a.mode=='prepare':
        prepare(orders,profile,a.libraries)
    else:
        if a.output is None or a.airmass is None:
            p.error('fit requires --output and --airmass')
        exclude=json.loads(a.exclude_json.read_text()) if a.exclude_json else {}
        fit_exposure(orders,profile,a.libraries,a.output,a.airmass,exclude,
                     dict(min_transmission=a.min_transmission,telluric_threshold=a.telluric_threshold,
                          residual_sigma=a.residual_sigma,grow_kms=a.grow_kms),
                     shared=a.shared_atmosphere,reference=a.reference,fit_only=a.fit_only,saturation_cutoff=a.saturation_cutoff,fit_cutoff=a.fit_min_transmission,continuum_model=a.continuum_model,
                     envelope_weight=a.envelope_weight,envelope_degree=a.envelope_degree,
                     mask_overcorrection=a.mask_overcorrection,overcorrection_sigma=a.overcorrection_sigma,
                     overcorrection_excess=a.overcorrection_excess)

if __name__=='__main__':
    main()
