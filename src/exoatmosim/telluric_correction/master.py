"""Portable unconvolved molecular optical depths on a global vacuum log grid."""
import argparse
import copy
import json
import os
from pathlib import Path
import tempfile
import h5py
import numpy as np
from .precompute import precompute, digest
from .vertical import regroup
from .optical_depth import read_library

SAMPLING=3000000
REFERENCE_PWV=1.0
# Same-site geometry approximation, not an assumed observing altitude.
SITE_ALTITUDE_TOLERANCE_M=25.0


def reference_profile(profile):
    """Normalize H2O to 1 mm PWV; do not change the supplied atmosphere."""
    p=copy.deepcopy(profile)
    pwv=float(p['pwv_mm'])
    if not np.isfinite(pwv) or pwv<=0:
        raise ValueError('Invalid reference PWV')
    if 'H2O' not in p['species']:
        raise ValueError('Master atmosphere requires H2O')
    for layer in p['layers']:
        layer['vmr']['H2O']=float(format(layer['vmr']['H2O']*REFERENCE_PWV/pwv,'.12g'))
    p['pwv_mm']=REFERENCE_PWV
    p.pop('source',None)  # Local file location is not a physical parameter.
    return p


def scaling(meta,profile,pressure_tolerance_hpa=0.):
    """Validate physical compatibility and return water/dry optical-depth scales.

    Nonzero pressure tolerance is an explicitly requested approximation:
    dry-gas number columns scale with pressure, but pressure broadening is
    held at the reference atmosphere. Temperature/vertical shape must match.
    """
    if not np.isfinite(pressure_tolerance_hpa) or pressure_tolerance_hpa<0:
        raise ValueError('Invalid master pressure tolerance')
    if meta.get('master_schema')!=1 or meta.get('sampling')!=SAMPLING:
        raise ValueError('Unsupported master library schema or sampling')
    ref=meta['profile']
    if digest(ref)!=meta.get('reference_profile_id'):
        raise ValueError('Master reference profile fingerprint mismatch')
    p=reference_profile(profile)
    rp=float(ref['pressure_hpa'])
    pp=float(p['pressure_hpa'])
    if not np.isfinite([rp,pp]).all() or min(rp,pp)<=0:
        raise ValueError('Invalid master/site pressure')
    if abs(pp-rp)>pressure_tolerance_hpa+1e-8:
        raise ValueError(f'Master pressure {rp:.4f} hPa differs from measured {pp:.4f} hPa; build a compatible master or explicitly allow a pressure tolerance')
    ratio=pp/rp
    if not p.get('source_sha256') or p.get('source_sha256')!=ref.get('source_sha256'):
        raise ValueError('Master MIPAS source differs')
    reference_altitude=float(ref['altitude_km'])
    measured_altitude=float(p['altitude_km'])
    delta_m=1000.*abs(measured_altitude-reference_altitude)
    if not np.isfinite(delta_m) or delta_m>SITE_ALTITUDE_TOLERANCE_M+1e-8:
        raise ValueError(f'Master observatory altitude differs by {delta_m:.3f} m; '
                         f'same-site allowance is {SITE_ALTITUDE_TOLERANCE_M:g} m')
    approximate_altitude=delta_m>1e-6
    if approximate_altitude:
        # Keep the master's slab geometry and water partition. Both profiles
        # must come from the same MIPAS file and conversion settings.
        for field in ('dz_km','co2_ppmv'):
            if field not in p or field not in ref or not np.isclose(p[field],ref[field],rtol=0,atol=1e-10):
                raise ValueError(f'Master profile conversion setting differs: {field}')
    if not set(p['species'])<=set(ref['species']) or len(p['layers'])!=len(ref['layers']):
        raise ValueError('Master molecular components or vertical slabs differ')
    if not np.isclose(meta['reference_pwv_mm'],REFERENCE_PWV,rtol=0,atol=1e-12):
        raise ValueError('Unsupported master reference water normalization')
    def equal(a,b):
        return np.allclose(a,b,rtol=1e-10,atol=0.)
    for a,b in zip(p['layers'],ref['layers']):
        fields=('altitude_km','temperature_K','thickness_m')
        if approximate_altitude:
            # Slightly shifted slab midpoints and final slab thickness are
            # expected. Guard against unrelated temperature/pressure changes.
            if (abs(a['altitude_km']-b['altitude_km'])>delta_m/1000+1e-9 or
                    abs(a['thickness_m']-b['thickness_m'])>delta_m+1e-6 or
                    abs(a['temperature_K']-b['temperature_K'])>1.):
                raise ValueError('Master temperature or vertical geometry differs beyond same-site allowance')
        elif not equal([a[k] for k in fields],[b[k] for k in fields]):
            raise ValueError('Master temperature or vertical geometry differs')
        pressure_matches=(np.isclose(a['pressure_bar']/ratio,b['pressure_bar'],rtol=.01,atol=0.)
                          if approximate_altitude else equal(a['pressure_bar']/ratio,b['pressure_bar']))
        if not pressure_matches:
            raise ValueError('Master vertical pressure shape differs')
        for name in p['species']:
            # At equal PWV, water mixing ratio varies inversely with pressure.
            value=a['vmr'][name]*(ratio if name=='H2O' else 1.)
            abundance_matches=(np.isclose(value,b['vmr'][name],rtol=.10,atol=1e-12)
                               if approximate_altitude else equal(value,b['vmr'][name]))
            if not abundance_matches:
                raise ValueError(f'Master vertical abundance shape differs for {name}')
    return dict(water=float(profile['pwv_mm'])/REFERENCE_PWV,dry=ratio,
                reference_pressure_hpa=rp,measured_pressure_hpa=pp,
                pressure_broadening_approximated=abs(pp-rp)>1e-8,
                reference_altitude_m=reference_altitude*1000.,
                measured_altitude_m=measured_altitude*1000.,
                altitude_difference_m=delta_m,
                altitude_geometry_approximated=approximate_altitude,
                altitude_tolerance_m=SITE_ALTITUDE_TOLERANCE_M)


def compatible(meta,profile,pressure_tolerance_hpa=0.):
    try:
        scaling(meta,profile,pressure_tolerance_hpa)
    except (ValueError,TypeError,KeyError):
        return False
    return True


def read_for_profile(path,lo,hi,profile,pressure_tolerance_hpa=0.):
    wave,names,tau,meta=read_library(path,lo,hi)
    if meta.get('master_schema')==1:
        scales=scaling(meta,profile,pressure_tolerance_hpa)
        for i,name in enumerate(names):
            tau[i]*=scales['water'] if name=='H2O' or name.startswith('H2O_group') else scales['dry']
    return wave,names,tau,meta


def build(profile,output,lo=300.,hi=2600.,tile_nm=25.,database_tag='hitran-default'):
    import radis
    if not np.isfinite([lo,hi,tile_nm]).all() or not .5<lo<hi or tile_nm<=0:
        raise ValueError('Invalid master wavelength limits')
    profile=reference_profile(profile)
    output=Path(output)
    output.parent.mkdir(parents=True,exist_ok=True)
    if output.exists():
        raise FileExistsError(output)
    # Cache completed tiles and layers for interrupted builds. Include the
    # algorithm and RADIS version so incompatible caches cannot collide.
    tiles=output.parent/'.master_tiles'/digest(dict(schema=2,profile=profile,lo=lo,hi=hi,
             tile_nm=tile_nm,sampling=SAMPLING,database_tag=database_tag,
             radis_version=radis.__version__))[:24]
    tiles.mkdir(parents=True,exist_ok=True)
    boundaries=[round(float(profile['altitude_km'])+2.,9)]
    # Include margin for detector convolution at the requested range edges.
    wlo,whi=lo-.5,hi+.5
    n=int(np.ceil(SAMPLING*np.log(whi/wlo)))+1
    wave=np.exp(np.linspace(np.log(wlo),np.log(whi),n))
    wave[0]=wlo; wave[-1]=whi
    edges=np.r_[np.arange(wlo,whi,tile_nm),whi]
    seams=[]
    previous=None
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        temp=Path(tmp)/'master.h5'
        with h5py.File(temp,'x') as h:
            h.attrs['schema']=1
            h.create_dataset('wavelength_nm',data=wave,chunks=True)
            data=None
            for i,(left,right) in enumerate(zip(edges[:-1],edges[1:])):
                a=int(np.searchsorted(wave,left,'left'))
                b=n if i==len(edges)-2 else int(np.searchsorted(wave,right,'left'))
                if a==b:
                    continue
                print(f'Master tile {i+1}/{len(edges)-1}: {left:g}-{right:g} nm',flush=True)
                ap=max(0,int(np.searchsorted(wave,left-1.,'left'))-1)
                bp=min(n,int(np.searchsorted(wave,right+1.,'right'))+1)
                grid=wave[ap:bp]
                source=tiles/f'tile_{i:04d}.h5'
                precompute(profile,source,float(grid[0]),float(grid[-1]),
                           sampling=SAMPLING,database_tag=database_tag,wave_grid=grid)
                grouped=source.with_name(source.stem+'_A1.h5')
                if not grouped.exists():
                    with tempfile.TemporaryDirectory(dir=tiles) as group_tmp:
                        group_path=Path(group_tmp)/'grouped.h5'
                        regroup(source,group_path,boundaries,allow_empty=True)
                        os.replace(group_path,grouped)
                with h5py.File(source,'r') as src, h5py.File(grouped,'r') as g:
                    smeta=json.loads(src.attrs['metadata'])
                    gmeta=json.loads(g.attrs['metadata'])
                    names=json.loads(g.attrs['species'])
                    if (gmeta['source_fingerprint']!=smeta['fingerprint'] or
                            gmeta['water_boundaries_km']!=boundaries or
                            not np.array_equal(g['wavelength_nm'][:],grid)):
                        raise ValueError('Cached grouped tile differs from source; remove invalid grouped tile')
                    tau=g['tau'][:]
                if tau.shape!=(len(names),len(grid)) or not np.isfinite(tau).all() or np.any(tau<0):
                    raise ValueError('Invalid grouped master tile')
                if data is None:
                    h.attrs['species']=json.dumps(names)
                    data=h.create_dataset('tau',shape=(len(names),n),dtype='f8',
                            chunks=(1,min(16384,n)),compression='gzip',shuffle=True)
                    expected=names
                if names!=expected:
                    raise ValueError('Inconsistent molecular groups across tiles')
                if previous is not None:
                    pa,pb,pt=previous
                    x,y=max(pa,ap),min(pb,bp)
                    if y>x:
                        u,v=pt[:,x-pa:y-pa],tau[:,x-ap:y-ap]
                        delta=float(np.max(np.abs(np.exp(-u.sum(axis=0))-np.exp(-v.sum(axis=0)))))
                        seams.append(dict(wavelength_nm=float(left),max_transmission_difference=delta,
                                          overlap_pixels=y-x,airmass=1.))
                data[:,a:b]=tau[:,a-ap:b-ap]
                previous=(ap,bp,tau)
            if data is None:
                raise RuntimeError('No master wavelength tiles were produced')
            h.attrs['metadata']=json.dumps(dict(master_schema=1,medium='vacuum',
                frame='topocentric',sampling=SAMPLING,profile=profile,
                reference_profile_id=digest(profile),reference_pwv_mm=REFERENCE_PWV,
                water_boundaries_km=boundaries,database_tag=database_tag,
                radis_version=radis.__version__,tile_nm=tile_nm,lo_nm=lo,hi_nm=hi,
                overlap_diagnostics=seams))
        # Same-filesystem rename works on external drives without hard links.
        # Do not replace an existing master; concurrent builders are unsupported.
        if output.exists() or output.is_symlink():
            raise FileExistsError(output)
        os.replace(temp,output)
    print(f'Saved master library: {output}',flush=True)
    print(f'Maximum reference transmission seam difference: {max((s["max_transmission_difference"] for s in seams),default=0.):.3g}',flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--profile',type=Path,required=True,help='Existing measured nightly profile JSON')
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--lo',type=float,default=300.,help='Requested minimum vacuum wavelength in nm')
    p.add_argument('--hi',type=float,default=2600.,help='Requested maximum vacuum wavelength in nm')
    p.add_argument('--tile-nm',type=float,default=25.)
    p.add_argument('--database-tag',default='hitran-default')
    p.add_argument('--atm',type=Path,help='Original MIPAS file, required when adding species')
    p.add_argument('--species',nargs='+',help='Optional expanded set of molecules, e.g. add O2 and O3')
    a=p.parse_args()
    profile=json.loads(a.profile.read_text())
    if a.species is not None:
        if a.atm is None or not set(profile['species'])<=set(a.species) or len(set(a.species))!=len(a.species):
            p.error('--species must include the original molecules and requires --atm')
        from .atmosphere import convert
        expanded=convert(a.atm,altitude_km=profile['altitude_km'],pwv_mm=profile['pwv_mm'],
             pressure_hpa=profile['pressure_hpa'],species=a.species,dz_km=profile['dz_km'],
             co2_ppmv=profile['co2_ppmv'])
        if expanded['source_sha256']!=profile['source_sha256']:
            p.error('Supplied MIPAS file differs from the original profile source')
        profile=expanded
    build(profile,a.output,a.lo,a.hi,a.tile_nm,a.database_tag)

if __name__=='__main__':
    main()
