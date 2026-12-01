"""One-command entry point for real extracted CRIRES+ observations."""
import argparse
import datetime
import json
from pathlib import Path
import numpy as np
from astropy.io import fits
from ..config import Config
from .atmosphere import convert
from .full_exposure import prepare, library_catalog, find_library, key
from .io import read_orders, Order
from .night import main as night_main
from .precompute import digest

def add_arguments(p):
    p.add_argument('--planet',required=True)
    p.add_argument('--date',required=True)
    p.add_argument('--input',required=True,type=Path)
    p.add_argument('--data-dir',type=Path,default=Path('data'))
    p.add_argument('--pattern',default='VIPER_Extr1D_PRIMARY__STARE_*.fits')
    p.add_argument('--fits-target',help='Override FITS OBJECT name; default accepts planet or host name')
    p.add_argument('--cache-dir',type=Path,default=Path('telluric_data'))
    p.add_argument('--atm',type=Path,help='Local MIPAS equ.atm reference profile')
    p.add_argument('--profile',type=Path,help='Reuse an explicit existing atmosphere JSON')
    p.add_argument('--pressure-hpa',type=float)
    p.add_argument('--pwv-mm',type=float)
    p.add_argument('--reference',help='Reference detector segment; defaults to D2_05_01 if present')
    p.add_argument('--min-order-fraction',type=float,default=.2)
    p.add_argument('--min-order-pixels',type=int,default=200)
    p.add_argument('--fit-min-transmission',type=float,default=.4)
    p.add_argument('--saturation-cutoff',type=float,default=.3)

def norm(s):
    return ''.join(c.lower() for c in s if c.isalnum())

def run(a):
    if datetime.date.fromisoformat(a.date).isoformat()!=a.date:
        raise ValueError('Expected date YYYY-MM-DD')
    target='_'.join(a.planet.split())
    if not target or target in ('.','..') or '/' in target or chr(92) in target:
        raise ValueError('Invalid planet name')
    config=a.data_dir/target/'config'
    cfg=Config.from_file(config)
    if not cfg.get('instrument','').upper().startswith('CRIRES'):
        raise ValueError('Currently only extracted CRIRES+ VIPER observations are supported')
    files=sorted(a.input.glob(a.pattern))
    if not files:
        raise FileNotFoundError(f'No extracted FITS matching {a.pattern} in {a.input}')
    root=a.data_dir/target/'observations'/a.date
    if (root/'manifest.json').exists() or list(root.glob('order_*.fits')):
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
    root.mkdir(parents=True,exist_ok=True)
    snapshot=root/'config'
    if snapshot.exists() and snapshot.read_bytes()!=config.read_bytes():
        raise ValueError('Existing night config differs from source config')
    if not snapshot.exists():
        snapshot.write_bytes(config.read_bytes())
    profile_path=a.profile or root/'telluric_profile.json'
    if a.profile is not None and not profile_path.is_file():
        raise FileNotFoundError(profile_path)
    if profile_path.exists():
        profile=json.loads(profile_path.read_text())
        for field,value in [('pressure_hpa',a.pressure_hpa),('pwv_mm',a.pwv_mm)]:
            if value is not None and not np.isclose(profile[field],value):
                raise ValueError(f'Existing profile has different {field}')
    else:
        def median_header(keys):
            values=[]
            for h in headers:
                for k in keys:
                    if k in h:
                        try:
                            v=float(h[k])
                        except (TypeError,ValueError):
                            continue
                        if np.isfinite(v) and v>0:
                            values.append(v); break
            return float(np.median(values)) if values else None
        pressure=a.pressure_hpa if a.pressure_hpa is not None else median_header(
            ('ESO TEL AMBI PRES START','ESO TEL AMBI PRES END'))
        if pressure is None:
            raise ValueError('No valid pressure header; supply --pressure-hpa')
        pwv=a.pwv_mm if a.pwv_mm is not None else median_header(('ESO TEL AMBI IWV',))
        if pwv is None:
            pwv=1.27
            print('No recognized IWV header: using initial PWV 1.27 mm (fitted later)',flush=True)
        atm=a.atm or a.cache_dir/'profiles'/'equ.atm'
        if not atm.is_file():
            raise FileNotFoundError(f'Missing local MIPAS profile {atm}; supply --atm')
        # Existing A1 library grouping assumes the Paranal 4.635 km boundary.
        altitude=median_header(('ESO TEL GEOELEV',))
        if altitude is None or abs(altitude-2635)>150:
            raise ValueError('Only Paranal altitude supported by current A1 grouping')
        profile=convert(atm,altitude_km=2.635,pressure_hpa=pressure,pwv_mm=pwv)
        profile_path.write_text(json.dumps(profile,indent=2))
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
    reference=a.reference or 'D2_05_01'
    if reference not in extents:
        raise ValueError('Default reference segment absent; supply --reference for this setting')
    union=[Order(d,s,np.array([lo,hi]),np.ones(2),np.ones(2))
           for d,s,lo,hi in extents.values()]
    catalog=library_catalog(libraries,profile)
    missing=[o for o in union if find_library(libraries,o,profile,True,catalog=catalog) is None]
    print(f'{len(missing)}/{len(union)} segment libraries need preparation',flush=True)
    if missing:
        prepare(missing,profile,libraries)
    return night_main([str(a.input),'--target',a.planet,'--fits-target',fits_target,
        '--date',a.date,'--data-dir',str(a.data_dir),'--profile',str(profile_path),
        '--libraries',str(libraries),'--pattern',a.pattern,'--reference',reference,
        '--min-order-fraction',str(a.min_order_fraction),'--min-order-pixels',str(a.min_order_pixels),
        '--fit-min-transmission',str(a.fit_min_transmission),'--saturation-cutoff',str(a.saturation_cutoff)])
