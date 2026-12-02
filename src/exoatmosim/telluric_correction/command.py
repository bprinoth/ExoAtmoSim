"""One-command entry point for real extracted CRIRES+ observations."""
import datetime
import json
from pathlib import Path
import numpy as np
from astropy.io import fits
from ..config import Config
from .atmosphere import convert
from .conditions import exposure_conditions, night_value
from .full_exposure import prepare, library_catalog, find_library, key
from .io import read_orders, Order
from .night import main as night_main
from .native_export import validate_destination

def add_arguments(p):
    p.add_argument('--plot-phoenix',action='store_true',help='Create additional PHOENIX overlay diagnostic plots')
    p.add_argument('--overwrite',action='store_true',help='Archive existing night products locally and restart; reuse matching profile and caches')
    p.add_argument('--master-library',type=Path,help='Use a precomputed broadband master HDF5; never generate new libraries')
    p.add_argument('--master-pressure-tolerance-hpa',type=float,default=0.,help='Explicit pressure approximation allowance; default requires matching pressure')
    p.add_argument('--cached-only',action='store_true',help='Require existing compatible optical-depth libraries; never invoke RADIS')
    p.add_argument('--rebuild-profile',action='store_true',help='Regenerate the measured reference atmosphere; requires --overwrite if a night exists')
    p.add_argument('--planet',required=True)
    p.add_argument('--date',required=True)
    p.add_argument('--input',required=True,type=Path)
    p.add_argument('--output',type=Path,help='Additional corrected FITS copies with original filenames and layout')
    p.add_argument('--data-dir',type=Path,default=Path('data'))
    p.add_argument('--pattern',default='VIPER_Extr1D_PRIMARY__STARE_*.fits')
    p.add_argument('--fits-target',help='Override FITS OBJECT name; default accepts planet or host name')
    p.add_argument('--cache-dir',type=Path,default=Path('telluric_data'))
    p.add_argument('--atm',type=Path,help='Local MIPAS equ.atm reference profile')
    p.add_argument('--profile',type=Path,help='Reuse an explicit existing atmosphere JSON')
    p.add_argument('--pressure-hpa',type=float)
    p.add_argument('--pwv-mm',type=float)
    p.add_argument('--reference',default='adaptive',help='Adaptive molecular selection (default), or a fixed detector segment')
    p.add_argument('--adaptive-iterations',type=int,default=4)
    p.add_argument('--adaptive-tolerance',type=float,default=.02)
    p.add_argument('--min-order-fraction',type=float,default=.2)
    p.add_argument('--min-order-pixels',type=int,default=200)
    p.add_argument('--fit-min-transmission',type=float,default=.4)
    p.add_argument('--saturation-cutoff',type=float,default=.3)

def norm(s):
    return ''.join(c.lower() for c in s if c.isalnum())

def run(a):
    if not np.isfinite(a.master_pressure_tolerance_hpa) or a.master_pressure_tolerance_hpa<0 or (a.master_pressure_tolerance_hpa and a.master_library is None):
        raise ValueError('Nonnegative master pressure tolerance requires --master-library')
    if datetime.date.fromisoformat(a.date).isoformat()!=a.date:
        raise ValueError('Expected date YYYY-MM-DD')
    target='_'.join(a.planet.split())
    if not target or target in ('.','..') or '/' in target or chr(92) in target:
        raise ValueError('Invalid planet name')
    config=a.data_dir/target/'config'
    cfg=Config.from_file(config)
    if not cfg.get('instrument','').upper().startswith('CRIRES'):
        raise ValueError('Currently only extracted CRIRES+ VIPER observations are supported')
    if a.plot_phoenix:
        from .phoenix_plot import stellar_parameters
        stellar_parameters(cfg)
    files=sorted(a.input.glob(a.pattern))
    if not files:
        raise FileNotFoundError(f'No extracted FITS matching {a.pattern} in {a.input}')
    if a.output is not None:
        validate_destination(a.output,files,a.overwrite)
    root=a.data_dir/target/'observations'/a.date
    if not a.overwrite and ((root/'manifest.json').exists() or list(root.glob('order_*.fits'))):
        raise FileExistsError(f'Night export already exists: {root}')
    if not 0<=a.saturation_cutoff<=a.fit_min_transmission<1:
        raise ValueError('Invalid transmission thresholds')
    print(f'Checking {len(files)} local extracted exposures',flush=True)
    headers=[fits.getheader(f) for f in files]
    objects={norm(str(h['OBJECT'])) for h in headers}
    host=a.planet.rsplit(' ',1)
    allowed={norm(a.planet)}
    if len(host)==2 and len(host[1])==1 and host[1].lower() in 'bcdefghijklmnopqrstuvwxyz':
        allowed.add(norm(host[0]))
    if a.fits_target:
        allowed={norm(a.fits_target)}
    if len(objects)!=1 or not objects<=allowed:
        raise ValueError('Mixed or mismatched FITS OBJECT; use --pattern or --fits-target explicitly')
    if len({str(h['ESO INS WLEN ID']) for h in headers})!=1:
        raise ValueError('Mixed wavelength settings; select one with --pattern')
    fits_target=str(headers[0]['OBJECT'])
    rows=[exposure_conditions(h) for h in headers]
    pressure=night_value(rows,'pressure_hpa',a.pressure_hpa)
    pwv=night_value(rows,'pwv_mm',a.pwv_mm)
    altitude=night_value(rows,'altitude_m')/1000
    night_value(rows,'airmass')
    profile_path=a.profile or root/'telluric_profile.json'
    if a.profile is not None and not profile_path.is_file():
        raise FileNotFoundError(profile_path)
    if a.rebuild_profile and a.profile is not None:
        raise ValueError('Choose --profile or --rebuild-profile, not both')
    if a.rebuild_profile and root.exists() and not a.overwrite:
        raise ValueError('Use --overwrite with --rebuild-profile for an existing night')
    reuse=profile_path.exists() and not a.rebuild_profile
    if reuse:
        profile=json.loads(profile_path.read_text())
        for field,value in [('pressure_hpa',pressure),('pwv_mm',pwv),('altitude_km',altitude)]:
            if not np.isclose(profile[field],value):
                raise ValueError(f'Existing profile differs from measured/explicit {field}; omit --profile and use --overwrite --rebuild-profile')
    else:
        atm=a.atm or a.cache_dir/'profiles'/'equ.atm'
        if not atm.is_file():
            raise FileNotFoundError(f'Missing local MIPAS profile {atm}; supply --atm')
        profile=convert(atm,altitude_km=altitude,pressure_hpa=pressure,pwv_mm=pwv)
    print(f"Atmosphere: pressure {profile['pressure_hpa']} hPa; initial PWV {profile['pwv_mm']} mm",flush=True)
    libraries=a.cache_dir/'libraries'
    libraries.mkdir(parents=True,exist_ok=True)
    # Check the union of native wavelength coverage before expensive calculations.
    extents={}
    for i,f in enumerate(files,1):
        if i==1 or i%20==0 or i==len(files):
            print(f'Library coverage scan {i}/{len(files)}',flush=True)
        for o in read_orders(f):
            w=o.wavelength_nm
            w=w[np.isfinite(w)&(w>0)]
            lo,hi=float(w.min()),float(w.max())
            name=key(o)
            if name in extents:
                old=extents[name]
                lo,hi=min(lo,old[2]),max(hi,old[3])
            extents[name]=(o.detector,o.segment,lo,hi)
    reference=a.reference
    if reference=='adaptive' and (a.adaptive_iterations<2 or not 0<a.adaptive_tolerance<1):
        raise ValueError('Invalid adaptive iteration settings')
    if reference!='adaptive' and reference not in extents:
        raise ValueError('Requested reference segment absent')
    union=[Order(d,s,np.array([lo,hi]),np.ones(2),np.ones(2))
           for d,s,lo,hi in extents.values()]
    catalog=library_catalog(libraries,profile,a.master_library,a.master_pressure_tolerance_hpa)
    missing=[o for o in union if find_library(libraries,o,profile,True,catalog=catalog) is None]
    print(f'{len(missing)}/{len(union)} segment libraries need preparation',flush=True)
    if missing and (a.cached_only or a.master_library is not None):
        raise FileNotFoundError('Missing compatible cached libraries: '+', '.join(key(o) for o in missing))
    if missing:
        prepare(missing,profile,libraries)
    # Validate inputs and the replacement profile before moving anything.
    # Preserve the old directory, including any user-created files.
    if a.overwrite and root.exists():
        resolved=root.resolve()
        for protected in (a.input,a.cache_dir,config,a.atm,a.profile,a.master_library):
            if protected is not None and protected.resolve().is_relative_to(resolved):
                raise ValueError('Cannot overwrite: an input/config/cache/profile is inside the night output directory')
        if root.is_symlink():
            raise ValueError('Refusing to overwrite a symlinked night directory')
        stamp=datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
        backup=root.with_name(root.name+'.backup-'+stamp)
        root.rename(backup)
        print(f'Previous night products preserved at {backup}',flush=True)
    root.mkdir(parents=True,exist_ok=True)
    snapshot=root/'config'
    if snapshot.exists() and snapshot.read_bytes()!=config.read_bytes():
        raise ValueError('Existing night config differs from source config; use --overwrite')
    if not snapshot.exists():
        snapshot.write_bytes(config.read_bytes())
    if not reuse or (a.overwrite and a.profile is None):
        profile_path.write_text(json.dumps(profile,indent=2))
    (root/'header_conditions.json').write_text(json.dumps(dict(
        pressure_override_hpa=a.pressure_hpa,pwv_override_mm=a.pwv_mm,
        exposures=[dict(filename=f.name,**row) for f,row in zip(files,rows)]),indent=2))

    export_args=[] if a.output is None else ['--output',str(a.output)]
    if a.output is not None and a.overwrite:
        export_args.append('--overwrite-native-export')
    if a.master_library is not None:
        export_args.extend(['--master-library',str(a.master_library),
                            '--master-pressure-tolerance-hpa',str(a.master_pressure_tolerance_hpa)])
    result=night_main([str(a.input),'--target',a.planet,'--fits-target',fits_target,
        '--date',a.date,'--data-dir',str(a.data_dir),'--profile',str(profile_path),
        '--libraries',str(libraries),'--pattern',a.pattern,'--reference',reference,
        '--adaptive-iterations',str(a.adaptive_iterations),'--adaptive-tolerance',str(a.adaptive_tolerance),
        '--min-order-fraction',str(a.min_order_fraction),'--min-order-pixels',str(a.min_order_pixels),
        '--fit-min-transmission',str(a.fit_min_transmission),'--saturation-cutoff',str(a.saturation_cutoff)]+export_args)

    if a.plot_phoenix:
        from .phoenix_plot import plot_night
        plot_night(result)
    return result
