"""Evaluate candidate masks on saved fits; original results remain unchanged."""
import argparse
import json
from pathlib import Path
import numpy as np
from .masking import quality_mask, INVALID, LOW_TRANSMISSION, TELLURIC_RESIDUAL

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--min-transmission',type=float,default=.3)
    p.add_argument('--telluric-threshold',type=float,default=.98)
    p.add_argument('--residual-sigma',type=float,default=4.)
    p.add_argument('--grow-kms',type=float,default=3.)
    a=p.parse_args()
    if a.input.resolve()==a.output.resolve():
        p.error('Choose an output directory different from input')
    a.output.mkdir(parents=True,exist_ok=True)
    summaries=[]
    for path in sorted(a.input.glob('D*.npz')):
        with np.load(path,allow_pickle=False) as d:
            if 'transmission' not in d:
                summaries.append(dict(order=path.stem,status='failed'))
                continue
            w=d['wavelength_nm']; r=d['standardized_residual']; t=d['transmission']
            valid=np.isfinite(w)&(w>0)&np.isfinite(d['flux'])&(d['flux']!=0)&np.isfinite(d['sigma'])&(d['sigma']>0)
            flags=quality_mask(w,valid,t,r,min_transmission=a.min_transmission,
                 telluric_threshold=a.telluric_threshold,residual_sigma=a.residual_sigma,
                 grow_kms=a.grow_kms,protected=d['protected_mask'])
            keep=flags==0
            train=d['train_mask']
            use=keep&train
            stats=dict(order=path.stem,status='ok',valid_pixels=int(valid.sum()),
                retained_pixels=int(keep.sum()),low_transmission=int(np.sum((flags&LOW_TRANSMISSION)!=0)),
                telluric_residual=int(np.sum((flags&TELLURIC_RESIDUAL)!=0)),
                retained_training_rms=float(np.sqrt(np.mean(r[use]**2))) if use.any() else None)
            np.savez_compressed(a.output/path.name,wavelength_nm=w,quality_flags=flags,keep_mask=keep,
                masked_flux=np.where(keep,d['corrected_flux'],np.nan),
                masked_sigma=np.where(keep,d['corrected_sigma'],np.nan))
            summaries.append(stats)
    if not summaries:
        raise ValueError('No saved detector spectra found')
    (a.output/'summary.json').write_text(json.dumps(summaries,indent=2))
    print(json.dumps(summaries,indent=2))

if __name__=='__main__':
    main()
