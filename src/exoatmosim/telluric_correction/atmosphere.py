"""Convert RFM/MIPAS ATM profiles to the optical-depth generator's JSON format.

Input profiles use the RFM/MIPAS atmospheric data format
(https://eodg.atm.ox.ac.uk/RFM/). Cite the exact supplied profile and
its original source; the conversion here does not confer redistribution rights.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np

def read_atm(path):
    blocks = {}
    count = None
    key = None
    for raw in Path(path).read_text().splitlines():
        line = raw.split('!')[0].strip()
        if not line:
            continue
        if line.startswith('*'):
            key = line[1:].split()[0].upper()
            if key == 'END':
                break
            if key in blocks:
                raise ValueError(f'Duplicate profile {key}')
            blocks[key] = []
        elif count is None:
            count = int(line.split()[0])
        else:
            if key is None:
                raise ValueError('Missing profile label')
            blocks[key].extend(float(v.replace('D','E').replace('d','e'))
                               for v in line.replace(',',' ').split())
    if count is None or any(len(v)!=count for v in blocks.values()):
        raise ValueError('Incorrect ATM profile length')
    return {k:np.asarray(v,float) for k,v in blocks.items()}

def convert(path, altitude_km=2.635, pwv_mm=1.27, pressure_hpa=744.9,
            species=('H2O','CO2','CH4','CO','N2O'), dz_km=2.,
            co2_ppmv=420.):
    b = read_atm(path)
    z,p,t = (b[k] for k in ('HGT','PRE','TEM'))
    if not np.all(np.isfinite([z,p,t])) or np.any(np.diff(z)<=0) or np.any(p<=0) or np.any(t<=0):
        raise ValueError('Invalid atmospheric profile')
    if not z[0]<=altitude_km<z[-1] or min(pwv_mm,pressure_hpa,dz_km,co2_ppmv)<=0:
        raise ValueError('Invalid site parameters')
    edges = np.r_[np.arange(altitude_km,z[-1],dz_km),z[-1]]
    mid = (edges[:-1]+edges[1:])/2
    thickness = np.diff(edges)*1000
    pressure = np.exp(np.interp(mid,z,np.log(p)))
    pressure *= pressure_hpa/np.exp(np.interp(altitude_km,z,np.log(p)))
    temp = np.interp(mid,z,t)
    q = {}
    for m in species:
        v = b[m]
        if np.any(v<0) or not np.all(np.isfinite(v)):
            raise ValueError(f'Invalid VMR {m}')
        q[m] = np.interp(mid,z,v)*1e-6
    if 'CO2' in q:
        q['CO2'] *= co2_ppmv/np.interp(altitude_km,z,b['CO2'])
    # Ideal gas number density times water molecular mass gives kg/m^2 = mm PWV.
    weight = pressure*100/(1.380649e-23*temp)*thickness*2.9915076e-26
    original_pwv = None
    if 'H2O' in q:
        original_pwv = float(np.dot(weight,q['H2O']))
        if original_pwv<=0:
            raise ValueError('No water column')
        q['H2O'] *= pwv_mm/original_pwv
    if any(np.any(v>=1) for v in q.values()):
        raise ValueError('Invalid scaled VMR')
    layers = [dict(altitude_km=float(h),pressure_bar=float(pp/1000),
                   temperature_K=float(tt),thickness_m=float(dd),
                   vmr={m:float(q[m][i]) for m in species})
              for i,(h,pp,tt,dd) in enumerate(zip(mid,pressure,temp,thickness))]
    return dict(species=list(species),layers=layers,source=str(path),
                source_sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),
                altitude_km=altitude_km,pressure_hpa=pressure_hpa,
                pwv_mm=pwv_mm,original_pwv_mm=original_pwv,co2_ppmv=co2_ppmv,
                dz_km=dz_km,temperature_source='unmodified reference profile')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--altitude-km',type=float,default=2.635)
    p.add_argument('--pressure-hpa',type=float,required=True)
    p.add_argument('--pwv-mm',type=float,required=True)
    p.add_argument('--dz-km',type=float,default=2.)
    p.add_argument('--co2-ppmv',type=float,default=420.)
    p.add_argument('--species',nargs='+',default=['H2O','CO2','CH4','CO','N2O'])
    a=p.parse_args()
    profile=convert(a.input,a.altitude_km,a.pwv_mm,a.pressure_hpa,a.species,a.dz_km,a.co2_ppmv)
    with a.output.open('x') as f:
        json.dump(profile,f,indent=2)
    print(f"Saved {len(profile['layers'])} layers to {a.output}; PWV {a.pwv_mm} mm")

if __name__=='__main__':
    main()
