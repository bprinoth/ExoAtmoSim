#!/usr/bin/env python3
"""Fast, optimistic fixed-archetype target ranking; no transit simulations."""
import argparse
import csv
from pathlib import Path
import numpy as np
from astropy.coordinates import Angle
from astropy import units as u
from astropy.constants import G, k_B, u as m_u
from exoatmosim.config import Config
from exoatmosim.observing.viola_native import (
    select_viola_photometry, electron_budget, FNU0_VEGA, H, C, K_B)


def flux_at(wave, cfg):
    """Blackbody photometric proxy using the same I/J anchors as native VIOLA."""
    band, mag = select_viola_photometry(cfg, 'VIS')
    anchor = 806. if band == 'I' else 1250.
    teff = cfg.get_float('Teff')
    if not np.isfinite(teff) or teff <= 0:
        raise ValueError('Missing stellar Teff')
    def shape(w):
        lam = np.asarray(w)*1e-9
        return lam**-5 / np.expm1(H*C/(lam*K_B*teff))
    fref = C/(anchor*1e-9)**2 * FNU0_VEGA[band]*10**(-.4*mag)*1e-6
    return fref*shape(wave)/shape(anchor), band, mag


def visibility_hours(dec, max_airmass):
    """Longest continuous geometric interval below the airmass limit."""
    lat, dec = np.deg2rad([-24.6276,dec])
    a = np.sin(lat)*np.sin(dec)
    b = np.cos(lat)*np.cos(dec)
    threshold = 1/max_airmass
    if b < 1e-12:
        return 24./1.00273790935 if a >= threshold else 0.
    x = (threshold-a)/b
    return 2*np.rad2deg(np.arccos(np.clip(x,-1,1)))/15/1.00273790935


def rank(cfg, temperature, mu, max_airmass, exposure, readout,
         baseline=1., max_night_hours=10.):
    if not cfg.get_bool('transit_flag',False):
        raise ValueError('Not a confirmed transiting target')
    rp, mp, rs, duration, period = [cfg.get_float(k) for k in ('Rp','Mp','Rs','T14','P')]
    if not np.isfinite([rp,mp,rs,duration,period]).all() or min(rp,mp,rs,duration,period)<=0:
        raise ValueError('Missing positive mass/radius/duration/period')
    rp = (rp*u.R_jup).to_value(u.m)
    rs = (rs*u.R_sun).to_value(u.m)
    g = (G*(mp*u.M_jup)/(rp*u.m)**2).to_value(u.m/u.s**2)
    height = (k_B*(temperature*u.K)/(mu*m_u*g*u.m/u.s**2)).to_value(u.m)
    dec = Angle(cfg['DEC'],unit=u.deg).degree
    if not np.isfinite(dec) or abs(dec)>90:
        raise ValueError('Invalid declination')
    zenith = abs(dec+24.6276)
    if zenith>=90:
        raise ValueError('Never above Paranal horizon')
    airmass = 1/np.cos(np.deg2rad(zenith))
    if airmass>max_airmass:
        raise ValueError(f'Minimum airmass {airmass:.2f} exceeds limit')
    available = visibility_hours(dec,max_airmass)
    required = duration+2*baseline
    if required > min(available,max_night_hours):
        raise ValueError(f'Full transit + baseline requires {required:.2f} h; '
                         f'geometric window {available:.2f} h, night cap {max_night_hours:.2f} h')
    wave = np.array([760.])
    flux,band,mag = flux_at(wave,cfg)
    cfg = Config.from_mapping(dict(cfg))
    cfg.set('instrument','VIOLA_VIS')
    cfg.set('resolution',300000)
    electrons,var,_ = electron_budget(wave,flux,np.zeros_like(wave),cfg,exposure_s=exposure)
    # Separate in-transit and total out-of-transit exposure counts.
    n = duration*3600/(exposure+readout)
    n_out = 2*baseline*3600/(exposure+readout)
    if not np.isfinite(electrons[0]) or electrons[0]<=0 or not np.isfinite(var[0]) or var[0]<=0:
        raise ValueError('Invalid photon budget')
    sigma = np.sqrt(var[0]*(1/n+1/n_out))/electrons[0]
    depth = 2*rp*height/rs**2
    q = depth/sigma
    return dict(g_ms2=g,loggp_cgs=np.log10(g*100),scale_height_km=height/1000,
                ppm_per_H=depth*1e6,dec_deg=dec,min_airmass=airmass,
                photometry_band=band,anchor_mag=mag,flux760_W_m2_um=flux[0],
                T14_hours=duration,baseline_each_side_hours=baseline,required_hours=required,
                geometric_window_hours=available,night_cap_hours=max_night_hours,
                period_days=period,sigma_pixel_transit_ppm=sigma*1e6,
                score_per_transit=q,score_per_year=q*np.sqrt(365.25/period))


def annual_visibility(cfg, required_hours, max_airmass, year, twilight=-18.):
    """Count complete predicted events in a UTC calendar year at Paranal.

    NASA Tc is assumed BJD_TDB. Convert to topocentric UTC iteratively.
    Check endpoints and interior at <=5 minute spacing, no weather/Moon cuts.
    """
    from astropy.coordinates import SkyCoord, EarthLocation, AltAz, get_sun
    from astropy.time import Time
    from astropy.utils import iers
    iers.conf.auto_download = False
    iers.conf.auto_max_age = None
    site = EarthLocation.from_geodetic(-70.4051*u.deg,-24.6276*u.deg,2635*u.m)
    target = SkyCoord(cfg['RA'],cfg['DEC'],unit=(u.hourangle,u.deg),frame='icrs')
    tc, period = cfg.get_float('Tc'),cfg.get_float('P')
    if not np.isfinite([tc,period]).all() or tc<2400000 or period<=0:
        raise ValueError('Missing valid BJD transit ephemeris')
    start = Time(f'{year}-01-01',scale='utc',location=site)
    stop = Time(f'{year+1}-01-01',scale='utc',location=site)
    k = np.arange(np.floor((start.tdb.jd-tc)/period)-1,
                  np.ceil((stop.tdb.jd-tc)/period)+2)
    bjd = tc+k*period
    t = Time(bjd,format='jd',scale='tdb',location=site)
    for _ in range(3):
        t = Time(bjd,format='jd',scale='tdb',location=site)-t.light_travel_time(target)
    t = t.utc[(t.utc>=start)&(t.utc<stop)]
    offsets = np.linspace(-required_hours/2,required_hours/2,
                          int(np.ceil(required_hours*12))+1)*u.hour
    accepted = []
    min_alt = np.rad2deg(np.arcsin(1/max_airmass))
    for j in range(0,len(t),32):
        mids = t[j:j+32]
        samples = mids[:,None]+offsets[None,:]
        frame = AltAz(obstime=samples,location=site,pressure=0*u.hPa)
        alt = target.transform_to(frame).alt.degree
        sun = get_sun(samples).transform_to(frame).alt.degree
        good = np.all((alt>=min_alt)&(sun<=twilight),axis=1)
        accepted.extend(mids[good].isot.tolist())
    return len(t),accepted


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=Path('/data/bibi/VIOLA'))
    p.add_argument('--temperature',type=float,default=300.)
    p.add_argument('--mu',type=float,default=4.)
    p.add_argument('--max-airmass',type=float,default=1.5)
    p.add_argument('--exposure',type=float,default=100.)
    p.add_argument('--readout',type=float,default=5.)
    p.add_argument('--baseline',type=float,default=1.,help='Hours of baseline on each side')
    p.add_argument('--max-night-hours',type=float,default=10.,help='Optimistic dark-time duration cap (not an ephemeris check)')
    p.add_argument('--fetch-missing',action='store_true',help='Create missing NASA configs; never refresh existing ones')
    p.add_argument('--output',type=Path,default=Path('viola_target_ranking.csv'))
    p.add_argument('lists',type=Path,nargs='*')
    p.add_argument('--year',type=int,default=2027,help='UTC calendar year for predicted visibility')
    p.add_argument('--twilight',type=float,default=-18.,help='Maximum solar altitude in degrees')
    a = p.parse_args()
    if not 1900<=a.year<=2100 or not -90<a.twilight<=0:
        p.error('Invalid year or twilight limit')
    if not np.isfinite([a.baseline,a.max_night_hours]).all() or a.baseline<=0 or a.max_night_hours<=0:
        p.error('Positive baseline and night duration required')
    if not np.isfinite([a.temperature,a.mu,a.max_airmass,a.exposure,a.readout]).all() or min(a.temperature,a.mu,a.exposure)<=0 or a.readout<0 or a.max_airmass<1:
        p.error('Invalid physical or cadence parameters')
    lists = a.lists or [a.root/'target_lists'/f for f in ('ARIEL_targets.csv','PLATO_targets.csv','No_PLATO_ARIEL_targets.csv')]
    names = {}
    for path in lists:
        with path.open(encoding='utf-8-sig',newline='') as f:
            reader = csv.reader(f)
            next(reader,None)
            for row in reader:
                if row and row[0].strip():
                    names.setdefault(row[0].strip(),set()).add(path.stem)
    names = {name:sources for name,sources in names.items() if name.casefold().replace(' ','').replace('-','') != 'wasp189b'}
    good,bad,events = [],[],[]
    for name,sources in names.items():
        path = a.root/'data'/name.replace(' ','_')/'config'
        try:
            if not path.is_file() and a.fetch_missing:
                from exoatmosim.workflow import make_config
                path = make_config(name,instrument='VIOLA_VIS',data_dir=a.root/'data')
            cfg = Config.from_file(path)
            row = rank(cfg,a.temperature,a.mu,a.max_airmass,a.exposure,a.readout,a.baseline,a.max_night_hours)
            try:
                total, visible = annual_visibility(cfg,row['required_hours'],a.max_airmass,a.year,a.twilight)
                n = len(visible)
                row.update(visibility_year=a.year,theoretical_transits=total,
                           observable_transits=n,visibility_status='estimated',
                           score_per_observable_year=row['score_per_transit']*np.sqrt(n),
                           years_for_100_transits=100/n if n else np.inf,
                           observable_hours=n*row['required_hours'])
                events.extend(dict(planet=name,mid_utc=t) for t in visible)
            except Exception as exc:
                row.update(visibility_year=a.year,theoretical_transits=np.nan,
                           observable_transits=np.nan,visibility_status=str(exc),
                           score_per_observable_year=np.nan,years_for_100_transits=np.nan,
                           observable_hours=np.nan)
            good.append(dict(planet=name,sources=';'.join(sorted(sources)),**row))
        except Exception as exc:
            bad.append(dict(planet=name,reason=str(exc)))
    good.sort(key=lambda r:r['score_per_transit'],reverse=True)
    ref = next((r['score_per_transit'] for r in good if r['planet']=='L 98-59 d'),None)
    for i,row in enumerate(good,1):
        row['rank']=i
        row['relative_to_L98_59d']=row['score_per_transit']/ref if ref else np.nan
    annual = sorted([r for r in good if np.isfinite(r['score_per_observable_year'])],
                    key=lambda r:r['score_per_observable_year'],reverse=True)
    for row in good:
        row['annual_rank'] = ''
    for i,row in enumerate(annual,1):
        row['annual_rank'] = i
    a.output.parent.mkdir(parents=True,exist_ok=True)
    def write(path,rows,fields):
        with path.open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
    write(a.output,good,list(good[0]) if good else ['planet','sources'])
    write(a.output.with_name(a.output.stem+'_skipped.csv'),bad,['planet','reason'])
    write(a.output.with_name(a.output.stem+'_events.csv'),events,['planet','mid_utc'])
    print(f'{a.year}: {sum(r["observable_transits"]>0 for r in annual)} targets with at least one complete dark-time event; {len(good)-len(annual)} unknown')
    print(f'Ranked {len(good)} of {len(names)} unique targets; skipped {len(bad)}')
    for row in good[:20]:
        print(f"{row['rank']:3d} {row['planet']:22s} g={row['g_ms2']:6.2f} ppm/H={row['ppm_per_H']:7.2f} T14={row['T14_hours']:.2f}h window={row['required_hours']:.2f}/{row['geometric_window_hours']:.2f}h Q={row['score_per_transit']:.4f} N/year={row['observable_transits']}")
    print('Top annual sensitivity (geometrically observable events):')
    for row in annual[:20]:
        print(f"{row['annual_rank']:3d} {row['planet']:22s} N={row['observable_transits']:3d} Q_year={row['score_per_observable_year']:.4f}")
    print(a.output)


if __name__ == '__main__':
    main()
