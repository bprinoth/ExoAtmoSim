"""Correct a real CRIRES+ night and export native and common-grid order products.

No synthetic phase, transit weights, ephemeris or simulated spectra are written.
The common-grid HDF5 is POSEIDON staging, not a prepared retrieval dataset.
"""
import argparse
import datetime
import json
from pathlib import Path
import numpy as np
from .full_exposure import fit_exposure, find_library, library_catalog, key
from .io import read_orders
from .master import scaling
import h5py
from .native_export import validate_destination, export_exposure
from .conditions import exposure_conditions

def metadata(path):
    from astropy.io import fits
    from astropy.time import Time, TimeDelta
    from astropy.coordinates import SkyCoord, EarthLocation
    from astropy.utils import iers
    import astropy.units as u
    h=fits.getheader(path)
    exposure=float(h['EXPTIME'])
    start=Time(h['DATE-OBS'],scale='utc')
    mid=start+TimeDelta(exposure/2,format='sec')
    airmass=exposure_conditions(h)['airmass']
    if airmass is None:
        raise ValueError(f'Missing valid measured airmass in {path.name}')
    if not np.isfinite([exposure,airmass]).all() or exposure<=0 or airmass<1:
        raise ValueError(f'Invalid exposure metadata in {path.name}')
    loc=EarthLocation.from_geodetic(float(h['ESO TEL GEOLON'])*u.deg,
         float(h['ESO TEL GEOLAT'])*u.deg,float(h['ESO TEL GEOELEV'])*u.m)
    target=SkyCoord(float(h['RA'])*u.deg,float(h['DEC'])*u.deg,frame='icrs')
    # Use local IERS tables; never issue a target-name query or data upload.
    with iers.conf.set_temp('auto_download',False):
        berv=target.radial_velocity_correction(obstime=mid,location=loc).to_value(u.km/u.s)
        bjd=(mid.tdb+mid.light_travel_time(target,location=loc)).jd
    if not np.isfinite([berv,bjd]).all():
        raise ValueError('Invalid barycentric metadata')
    return dict(filename=path.name,object=str(h['OBJECT']),setting=str(h['ESO INS WLEN ID']),
                mjd_utc=float(mid.mjd),iso_utc=mid.isot,exposure_s=exposure,
                airmass=airmass,berv_kms=float(berv),bjd_tdb=float(bjd))

def on_grid(w,flux,sigma,keep,grid):
    """Linear interpolation only between adjacent valid detector pixels.

    Independent input variances propagate with squared interpolation weights.
    Interpolated samples may have covariance; native arrays remain authoritative.
    """
    w,f,s=np.asarray(w,float),np.asarray(flux,float),np.asarray(sigma,float)
    keep=np.asarray(keep,bool)&np.isfinite(w)&(w>0)&np.isfinite(f)&np.isfinite(s)&(s>0)
    out=np.full(len(grid),np.nan); err=out.copy()
    pos=np.flatnonzero(np.isfinite(w)&(w>0))
    if len(pos)<2:
        return out,err
    if w[pos[0]]>w[pos[-1]]:
        w,f,s,keep=w[::-1],f[::-1],s[::-1],keep[::-1]
        pos=np.flatnonzero(np.isfinite(w)&(w>0))
    if np.any(np.diff(w[pos])<=0):
        raise ValueError('Non-monotonic native wavelengths')
    j=np.searchsorted(w[pos],grid)
    right=pos[np.clip(j,0,len(pos)-1)]
    left=pos[np.clip(j-1,0,len(pos)-1)]
    exact=(w[right]==grid)&keep[right]
    out[exact]=f[right[exact]]; err[exact]=s[right[exact]]
    ok=(j>0)&(j<len(pos))&(right-left==1)&keep[left]&keep[right]&~exact
    a,b=left[ok],right[ok]
    q=(grid[ok]-w[a])/(w[b]-w[a])
    out[ok]=(1-q)*f[a]+q*f[b]
    err[ok]=np.hypot((1-q)*s[a],q*s[b])
    return out,err

def export_orders(root,exposures,meta,minimum_fraction,minimum_pixels):
    from astropy.io import fits
    import h5py
    names=sorted({p.stem for folder in exposures for p in folder.glob('D*.npz')})
    export=root/'poseidon_raw'
    export.mkdir(exist_ok=True)
    records=[]
    for name in names:
        rows=[]
        for folder in exposures:
            path=folder/(name+'.npz')
            if not path.exists():
                rows.append(None); continue
            with np.load(path,allow_pickle=False) as d:
                if 'science_keep_mask' not in d:
                    rows.append(None); continue
                rows.append(tuple(d[k].copy() for k in ('wavelength_nm','corrected_flux',
                                  'corrected_sigma','science_keep_mask')))
        record=dict(segment=name,status='excluded')
        if any(row is None for row in rows):
            record['reason']='Missing or failed fit in at least one exposure'
            records.append(record); continue
        w0=rows[0][0]
        grid=np.sort(w0[np.isfinite(w0)&(w0>0)])
        if len(grid)<2 or np.any(np.diff(grid)<=0):
            raise ValueError(f'Invalid common grid for {name}')
        flux,sigma=map(np.asarray,zip(*(on_grid(*row,grid) for row in rows)))
        usable=np.isfinite(flux)&(flux>0)&np.isfinite(sigma)&(sigma>0)
        common=usable.all(axis=0)
        fraction=float(common.sum()/len(grid))
        record.update(grid_pixels=len(grid),common_pixels=int(common.sum()),
                      common_fraction=fraction,median_exposure_fraction=float(np.median(usable.mean(axis=1))))
        if common.sum()<minimum_pixels or fraction<minimum_fraction:
            record['reason']='Insufficient common usable wavelengths'
            records.append(record); continue
        i=sum(r['status']=='retained' for r in records)
        record.update(status='retained',index=i)
        wave=grid[common]; f=flux[:,common]; s=sigma[:,common]
        hdr=fits.Header({'DATATYPE':'REAL','WAVEMED':'VACUUM','WAVEFRAM':'TOPOCENT','BUNIT':'nm'})
        fits.writeto(root/f'wave_{i}.fits',wave,hdr,overwrite=False)
        hdr=fits.Header({'DATATYPE':'REAL','SEGMENT':name})
        fits.writeto(root/f'order_{i}.fits',f,hdr,overwrite=False)
        fits.writeto(root/f'sigma_{i}.fits',s,hdr,overwrite=False)
        with h5py.File(export/f'order_{i}.h5','x') as h:
            h.attrs.update(data_kind='real_observation',wavelength_medium='vacuum',
                           wavelength_frame='topocentric',wavelength_unit='um',
                           orbital_metadata='not supplied',segment=name)
            for k,value in dict(flux=f[None,:,:],wl_grid=wave[None,:]/1000,
                                sigma=s[None,:,:],V_bary=[m['berv_kms'] for m in meta],
                                mjd_utc=[m['mjd_utc'] for m in meta],
                                bjd_tdb=[m['bjd_tdb'] for m in meta]).items():
                h.create_dataset(k,data=value)
        records.append(record)
    return records

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path)
    p.add_argument('--target',required=True)
    p.add_argument('--output',type=Path,help='Additional corrected FITS copies in original layout')
    p.add_argument('--overwrite-native-export',action='store_true')
    p.add_argument('--date',required=True,help='Observing-night date YYYY-MM-DD, not UTC exposure date')
    p.add_argument('--data-dir',type=Path,default=Path('data'))
    p.add_argument('--profile',type=Path,required=True)
    p.add_argument('--libraries',type=Path,required=True)
    p.add_argument('--master-library',type=Path)
    p.add_argument('--master-pressure-tolerance-hpa',type=float,default=0.)
    p.add_argument('--pattern',default='VIPER_Extr1D_PRIMARY__STARE_*.fits')
    p.add_argument('--reference',default='D2_05_01')
    p.add_argument('--adaptive-iterations',type=int,default=4)
    p.add_argument('--adaptive-tolerance',type=float,default=.02)
    p.add_argument('--min-order-fraction',type=float,default=.2)
    p.add_argument('--min-order-pixels',type=int,default=200)
    p.add_argument('--fit-min-transmission',type=float,default=.4)
    p.add_argument('--saturation-cutoff',type=float,default=.3)
    p.add_argument('--export-only',action='store_true',help='Reuse completed native fits; do not refit')
    p.add_argument('--fits-target',help='Actual FITS OBJECT name, if different from planet folder')
    a=p.parse_args(argv)
    if not np.isfinite(a.master_pressure_tolerance_hpa) or a.master_pressure_tolerance_hpa<0 or (a.master_pressure_tolerance_hpa and a.master_library is None):
        p.error('Nonnegative master pressure tolerance requires --master-library')
    if datetime.date.fromisoformat(a.date).isoformat()!=a.date:
        p.error('Expected date YYYY-MM-DD')
    target='_'.join(a.target.split())
    if not target or target in ('.','..') or '/' in target or '\\' in target:
        p.error('Invalid target path')
    if not 0<=a.min_order_fraction<=1 or a.min_order_pixels<20:
        p.error('Invalid order retention thresholds')
    root=a.data_dir/target/'observations'/a.date
    files=sorted(a.input.glob(a.pattern))
    if not files:
        raise FileNotFoundError('No matching extracted FITS files')
    if a.output is not None:
        validate_destination(a.output,files,a.overwrite_native_export)
    def normalized(s):
        return ''.join(c.lower() for c in s if c.isalnum())
    print(f'Found {len(files)} extracted exposures; reading metadata and computing BERV/BJD offline',flush=True)
    pairs=[]
    for i,f in enumerate(files,1):
        if i==1 or i%10==0 or i==len(files):
            print(f'Metadata {i}/{len(files)}',flush=True)
        pairs.append((metadata(f),f))
    pairs.sort(key=lambda x:x[0]['mjd_utc'])
    meta=[m for m,f in pairs]
    if any(normalized(m['object'])!=normalized(a.fits_target or a.target) for m in meta):
        raise ValueError('Mixed or mismatched OBJECT headers; restrict --pattern')
    if len({m['setting'] for m in meta})!=1:
        raise ValueError('Mixed wavelength settings; restrict --pattern')
    if np.any(np.diff([m['mjd_utc'] for m in meta])<=0):
        raise ValueError('Duplicate/non-increasing timestamps')
    profile=json.loads(a.profile.read_text())
    # Do not silently prepare new libraries or send requests while processing.
    catalog=None
    if not a.export_only:
        print('Indexing existing optical-depth libraries',flush=True)
        catalog=library_catalog(a.libraries,profile,a.master_library,a.master_pressure_tolerance_hpa)
        print(f'Indexed {len(catalog)} matching libraries; checking detector coverage',flush=True)
        for i,(m,f) in enumerate(pairs,1):
            if i==1 or i%10==0 or i==len(pairs):
                print(f'Coverage {i}/{len(pairs)}',flush=True)
            missing=[key(o) for o in read_orders(f) if find_library(a.libraries,o,profile,True,catalog=catalog) is None]
            if missing:
                raise ValueError(f'Missing library coverage in {f.name}: {missing}')
    if (root/'manifest.json').exists() or list(root.glob('order_*.fits')):
        raise FileExistsError(f'Export already exists: {root}; preserve or move it before rerunning')
    root.mkdir(parents=True,exist_ok=True)
    settings=dict(data_kind='real_observation',night=a.date,target=target,
                  fit_min_transmission=a.fit_min_transmission,saturation_cutoff=a.saturation_cutoff,
                  continuum='C1',reference=a.reference,overcorrection_sigma=4.,overcorrection_excess=.02,
                  profile=profile,exposures=meta)
    if a.reference=='adaptive':
        settings.update(adaptive_iterations=a.adaptive_iterations,adaptive_tolerance=a.adaptive_tolerance)
    if a.master_library is not None:
        with h5py.File(a.master_library,'r') as h:
            master_meta=json.loads(h.attrs['metadata'])
            master_names=json.loads(h.attrs['species'])
        settings['master_library']=dict(path=str(a.master_library.resolve()),
            reference_profile_id=master_meta['reference_profile_id'],
            database_tag=master_meta['database_tag'],radis_version=master_meta['radis_version'],
            sampling=master_meta['sampling'],species=master_names,
            lo_nm=master_meta['lo_nm'],hi_nm=master_meta['hi_nm'],
            pressure_tolerance_hpa=a.master_pressure_tolerance_hpa,
            scales=scaling(master_meta,profile,a.master_pressure_tolerance_hpa))
    provenance=root/'processing.json'
    if provenance.exists():
        if json.loads(provenance.read_text())!=settings:
            raise ValueError('Existing native results have different inputs/settings')
    elif a.export_only:
        raise FileNotFoundError('No native processing provenance')
    else:
        provenance.write_text(json.dumps(settings,indent=2))
    folders=[]
    for i,(m,f) in enumerate(pairs):
        folder=root/'native'/f'exposure_{i:04d}'
        folders.append(folder)
        orders=read_orders(f)
        summary=folder/'summary.json'
        expected={key(o) for o in orders}
        complete=False
        if summary.exists():
            saved=json.loads(summary.read_text())
            complete={r['order'] for r in saved}==expected and all((folder/(n+'.npz')).exists() for n in expected)
        if complete:
            print(f'Exposure {i+1}/{len(pairs)}: reuse native fit',flush=True)
            if a.output is not None:
                export_exposure(f,folder,a.output,a.overwrite_native_export)
            continue
        if a.export_only:
            raise ValueError(f'Incomplete native exposure {i}')
        print(f'Exposure {i+1}/{len(pairs)}: fitting',flush=True)
        fit_exposure(orders,profile,a.libraries,folder,m['airmass'],{},
            dict(min_transmission=.3,telluric_threshold=.98,residual_sigma=4.,grow_kms=3.),
            shared=True,reference=a.reference,fit_only=True,saturation_cutoff=a.saturation_cutoff,
            fit_cutoff=a.fit_min_transmission,continuum_model='C1',mask_overcorrection=True,catalog=catalog,adaptive_iterations=a.adaptive_iterations,
            adaptive_tolerance=a.adaptive_tolerance,
            master_pressure_tolerance_hpa=a.master_pressure_tolerance_hpa)
        if a.output is not None:
            export_exposure(f,folder,a.output,a.overwrite_native_export)
    print('All native fits complete; exporting common-grid orders',flush=True)
    records=export_orders(root,folders,meta,a.min_order_fraction,a.min_order_pixels)
    with (root/'obs_times').open('w') as f:
        for m in meta:
            f.write(f"{m['mjd_utc']:.11f}\t{m['iso_utc']}\t{m['exposure_s']:.4f}\t{m['airmass']:.8f}\t{m['berv_kms']:.8f}\n")
    (root/'manifest.json').write_text(json.dumps(dict(**settings,orders=records,
        min_order_fraction=a.min_order_fraction,min_order_pixels=a.min_order_pixels,
        orbital_metadata='not supplied; no simulation ephemeris or transit weights',
        common_grid='first exposure vacuum topocentric wavelengths; adjacent valid interpolation only',
        uncertainties='observational diagonal errors only; interpolation covariance not exported'),indent=2))
    n=sum(r['status']=='retained' for r in records)
    print(f'{len(meta)} real exposures; {n}/{len(records)} common-grid segments retained: {root}')
    if not n:
        raise RuntimeError('No segments pass night-wide retention requirements; native fits preserved')
    return root

if __name__=='__main__':
    main()
