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


def rank(cfg, temperature, mu, max_airmass, exposure, readout):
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
    wave = np.array([760.])
    flux,band,mag = flux_at(wave,cfg)
    cfg = Config.from_mapping(dict(cfg))
    cfg.set('instrument','VIOLA_VIS')
    cfg.set('resolution',300000)
    electrons,var,_ = electron_budget(wave,flux,np.zeros_like(wave),cfg,exposure_s=exposure)
    # Equal-duration out-of-transit reference, independent diagonal noise.
    n = duration*3600/(exposure+readout)
    if not np.isfinite(electrons[0]) or electrons[0]<=0 or not np.isfinite(var[0]) or var[0]<=0:
        raise ValueError('Invalid photon budget')
    sigma = np.sqrt(2*var[0]/n)/electrons[0]
    depth = 2*rp*height/rs**2
    q = depth/sigma
    return dict(g_ms2=g,loggp_cgs=np.log10(g*100),scale_height_km=height/1000,
                ppm_per_H=depth*1e6,dec_deg=dec,min_airmass=airmass,
                photometry_band=band,anchor_mag=mag,flux760_W_m2_um=flux[0],
                T14_hours=duration,period_days=period,sigma_pixel_transit_ppm=sigma*1e6,
                score_per_transit=q,score_per_year=q*np.sqrt(365.25/period))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=Path('/data/bibi/VIOLA'))
    p.add_argument('--temperature',type=float,default=300.)
    p.add_argument('--mu',type=float,default=4.)
    p.add_argument('--max-airmass',type=float,default=1.5)
    p.add_argument('--exposure',type=float,default=100.)
    p.add_argument('--readout',type=float,default=5.)
    p.add_argument('--fetch-missing',action='store_true',help='Create missing NASA configs; never refresh existing ones')
    p.add_argument('--output',type=Path,default=Path('viola_target_ranking.csv'))
    p.add_argument('lists',type=Path,nargs='*')
    a = p.parse_args()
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
    good,bad = [],[]
    for name,sources in names.items():
        path = a.root/'data'/name.replace(' ','_')/'config'
        try:
            if not path.is_file() and a.fetch_missing:
                from exoatmosim.workflow import make_config
                path = make_config(name,instrument='VIOLA_VIS',data_dir=a.root/'data')
            cfg = Config.from_file(path)
            row = rank(cfg,a.temperature,a.mu,a.max_airmass,a.exposure,a.readout)
            good.append(dict(planet=name,sources=';'.join(sorted(sources)),**row))
        except Exception as exc:
            bad.append(dict(planet=name,reason=str(exc)))
    good.sort(key=lambda r:r['score_per_transit'],reverse=True)
    ref = next((r['score_per_transit'] for r in good if r['planet']=='L 98-59 d'),None)
    for i,row in enumerate(good,1):
        row['rank']=i
        row['relative_to_L98_59d']=row['score_per_transit']/ref if ref else np.nan
    a.output.parent.mkdir(parents=True,exist_ok=True)
    def write(path,rows,fields):
        with path.open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
    write(a.output,good,list(good[0]) if good else ['planet','sources'])
    write(a.output.with_name(a.output.stem+'_skipped.csv'),bad,['planet','reason'])
    print(f'Ranked {len(good)} of {len(names)} unique targets; skipped {len(bad)}')
    for row in good[:20]:
        print(f"{row['rank']:3d} {row['planet']:22s} g={row['g_ms2']:6.2f} ppm/H={row['ppm_per_H']:7.2f} Q={row['score_per_transit']:.4f}")
    print(a.output)


if __name__ == '__main__':
    main()
