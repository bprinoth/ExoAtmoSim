"""Observation-specific ERA5/MIPAS atmosphere; CDS access is optional."""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile
import os
import numpy as np
from .atmosphere import read_atm

LEVELS = [1,2,3,5,7,10,20,30,50,70,100,125,150,175,200,225,250,300,
          350,400,450,500,550,600,650,700,750,775,800,825,850,875,900,
          925,950,975,1000]

def observation_time(fits_path):
    from astropy.io import fits
    from astropy.time import Time, TimeDelta
    h = fits.getheader(fits_path)
    return Time(h['DATE-OBS'], scale='utc') + TimeDelta(float(h.get('EXPTIME',0))/2, format='sec')

def retrieve(fits_path, directory, nearest_hour=False):
    from datetime import timedelta
    stamp = observation_time(fits_path).to_datetime()
    hour = stamp.replace(minute=0,second=0,microsecond=0)
    directory = Path(directory)
    directory.mkdir(parents=True,exist_ok=True)
    paths = []
    for dt in (hour,hour+timedelta(hours=1)):
        request = dict(product_type=['reanalysis'],variable=['temperature','specific_humidity','geopotential'],
                       pressure_level=[str(v) for v in LEVELS],year=[str(dt.year)],
                       month=[f'{dt.month:02d}'],day=[f'{dt.day:02d}'],
                       time=[dt.strftime('%H:00')],area=[-24.5,-70.75,-24.75,-70.25],
                       data_format='netcdf',download_format='unarchived')
        key = hashlib.sha256(json.dumps(request,sort_keys=True).encode()).hexdigest()[:16]
        target = directory/f'era5_{dt:%Y%m%dT%H}_{key}.nc'
        if not target.exists():
            if nearest_hour:
                continue
            import cdsapi
            with tempfile.TemporaryDirectory(dir=directory) as tmp:
                temp = Path(tmp)/'profile.nc'
                cdsapi.Client().retrieve('reanalysis-era5-pressure-levels',request,str(temp))
                os.replace(temp,target)
        else:
            print(f'Reusing {target}')
        paths.append(target)
    if nearest_hour:
        if not paths:
            raise FileNotFoundError('No cached ERA5 profile for either bracketing hour; run without --nearest-hour to download')
        from datetime import datetime
        def timestamp(path):
            return datetime.strptime(path.name.split('_')[1],'%Y%m%dT%H')
        chosen = min(paths,key=lambda path:abs((timestamp(path)-stamp).total_seconds()))
        offset = (timestamp(chosen)-stamp).total_seconds()
        print(f'Using nearest cached ERA5 profile: {chosen}; offset {offset/60:+.2f} min; no CDS requests')
        return [chosen],None
    return paths,(stamp-hour).total_seconds()/3600

def read_column(path):
    import xarray as xr
    with xr.open_dataset(path) as ds:
        if 'expver' in ds.dims:
            raise ValueError('Resolve ERA5 expver dimension before conversion')
        # Nearest grid point; no extrapolation below the actual observatory.
        lon = 289.6 if float(ds.longitude.min())>=0 else -70.4
        d = ds.sel(latitude=-24.625,longitude=lon,method='nearest').squeeze(drop=True)
        level = 'pressure_level' if 'pressure_level' in d.coords else 'level'
        arrays = [np.asarray(d[v].transpose(level),float) for v in ('z','t','q')]
        p = np.asarray(d[level],float)
    return p,*arrays

def hybrid(reference, pressure, geopotential, temperature, humidity, *,
           altitude_km=2.635, pressure_hpa=744.9, surface_temperature_K=285.69,
           pwv_mm=1.27, dz_km=1., species=('H2O','CO2','CH4','CO','N2O'),co2_ppmv=420.):
    b = read_atm(reference)
    if min(dz_km,pwv_mm,pressure_hpa,surface_temperature_K)<=0:
        raise ValueError('Invalid site parameters')
    p,g,t,q = map(lambda a:np.asarray(a,float),(pressure,geopotential,temperature,humidity))
    if not (p.shape==g.shape==t.shape==q.shape) or p.ndim!=1:
        raise ValueError('Invalid meteorological arrays')
    # Convert geopotential height to approximate geometric altitude.
    H = g/9.80665
    z = 6371000*H/(6371000-H)/1000
    use = np.isfinite(p+z+t+q)&(z>altitude_km)&(p<pressure_hpa)&(p>0)&(t>0)&(q>=0)&(q<1)
    idx = np.argsort(z[use])
    z,p,t,q = (a[use][idx] for a in (z,p,t,q))
    if len(z)<5 or np.any(np.diff(z)<=0) or np.any(np.diff(p)>=0):
        raise ValueError('Invalid above-site ERA5 column')
    # Specific humidity (mass fraction) to moist-air mole fraction.
    v = (q/18.01528)/(q/18.01528+(1-q)/28.9647)
    z = np.r_[altitude_km,z]
    p = np.r_[pressure_hpa,p]
    t = np.r_[surface_temperature_K,t]
    # No measured surface humidity: use lowest valid ERA5 level.
    v = np.r_[v[0],v]
    rz,rp,rt = (b[k] for k in ('HGT','PRE','TEM'))
    join = z[-1]
    if not altitude_km<join<rz[-1]:
        raise ValueError('Reference atmosphere does not cover ERA5 join')
    edges = np.r_[np.arange(altitude_km,rz[-1],dz_km),rz[-1]]
    mid = (edges[:-1]+edges[1:])/2
    thickness = np.diff(edges)*1000
    above = mid>join
    pp = np.exp(np.interp(mid,z,np.log(p)))
    pp[above] = np.exp(np.interp(mid[above],rz,np.log(rp)))*p[-1]/np.exp(np.interp(join,rz,np.log(rp)))
    tt = np.interp(mid,z,t)
    # Taper the temperature offset over 10 km above the join.
    tt[above] = np.interp(mid[above],rz,rt)+(t[-1]-np.interp(join,rz,rt))*np.maximum(0,1-(mid[above]-join)/10)
    vmr = {m:np.interp(mid,rz,b[m])*1e-6 for m in species}
    if 'CO2' in vmr:
        vmr['CO2'] *= co2_ppmv/np.interp(altitude_km,rz,b['CO2'])
    raw_pwv = None
    if 'H2O' in vmr:
        water = np.interp(mid,z,v)
        refwater = b['H2O']*1e-6
        join_ref = np.interp(join,rz,refwater)
        if join_ref<=0:
            raise ValueError('Invalid reference water at join')
        water[above] = np.interp(mid[above],rz,refwater)*v[-1]/join_ref
        weight = pp*100/(1.380649e-23*tt)*thickness*2.9915076e-26
        raw_pwv = float(weight@water)
        if raw_pwv<=0:
            raise ValueError('No meteorological water column')
        vmr['H2O'] = water*pwv_mm/raw_pwv
    if np.any(np.diff(pp)>=0) or np.any(tt<=0) or any(np.any(~np.isfinite(a)|(a<0)|(a>=1)) for a in vmr.values()):
        raise ValueError('Invalid merged profile')
    layers = [dict(altitude_km=float(h),pressure_bar=float(pr/1000),
                   temperature_K=float(te),thickness_m=float(d),
                   vmr={m:float(vmr[m][i]) for m in species})
              for i,(h,pr,te,d) in enumerate(zip(mid,pp,tt,thickness))]
    return dict(species=list(species),layers=layers,source=str(reference),
                source_sha256=hashlib.sha256(Path(reference).read_bytes()).hexdigest(),
                altitude_km=altitude_km,pressure_hpa=pressure_hpa,pwv_mm=pwv_mm,
                original_pwv_mm=raw_pwv,co2_ppmv=co2_ppmv,dz_km=dz_km,
                surface_temperature_K=surface_temperature_K,era5_join_km=float(join),
                temperature_source='ERA5 hourly pressure levels with site anchor and MIPAS extension')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('fits',type=Path)
    p.add_argument('reference',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--cache-dir',type=Path,required=True)
    p.add_argument('--nearest-hour',action='store_true',help='Use nearest available cached bracketing hour only; never download')
    p.add_argument('--dz-km',type=float,default=1.)
    p.add_argument('--pressure-hpa',type=float,default=744.9)
    p.add_argument('--temperature-K',type=float,default=285.69)
    p.add_argument('--pwv-mm',type=float,default=1.27)
    a=p.parse_args()
    if a.output.exists():
        raise FileExistsError(a.output)
    files,f=retrieve(a.fits,a.cache_dir,nearest_hour=a.nearest_hour)
    if len(files)==1:
        column=read_column(files[0])
    else:
        c0,c1=map(read_column,files)
        if not np.array_equal(c0[0],c1[0]):
            raise ValueError('ERA5 pressure levels differ')
        column=[c0[0]]+[(1-f)*x+f*y for x,y in zip(c0[1:],c1[1:])]
    profile=hybrid(a.reference,*column,dz_km=a.dz_km,pressure_hpa=a.pressure_hpa,
                   surface_temperature_K=a.temperature_K,pwv_mm=a.pwv_mm)
    profile.update(observation_utc=observation_time(a.fits).isot,
                   era5_files=[dict(path=str(x),sha256=hashlib.sha256(x.read_bytes()).hexdigest()) for x in files],
                   era5_time_fraction=f,
                   era5_temporal_method='nearest_cached_hour' if a.nearest_hour else 'linear_interpolation')
    with a.output.open('x') as out:
        json.dump(profile,out,indent=2)
    print(f"Saved {len(profile['layers'])} layers; raw ERA5 hybrid PWV={profile['original_pwv_mm']:.3f} mm; normalized PWV={a.pwv_mm} mm")

if __name__=='__main__':
    main()
