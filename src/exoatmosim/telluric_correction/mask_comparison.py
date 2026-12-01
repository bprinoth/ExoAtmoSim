"""Compare candidate masks on a full exposure without new atmospheric fits."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from .masking import quality_mask

def rms(r,m):
    return float(np.sqrt(np.mean(r[m]**2))) if m.any() else None

def compare(input_dir,output):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    input_dir,output=Path(input_dir),Path(output)
    if input_dir.resolve()==output.resolve():
        raise ValueError('Choose a separate output directory')
    output.mkdir(parents=True,exist_ok=True)
    records=[]
    configs=[('T10',.1,None),('T30',.3,None),('T30_S5',.3,5.),
             ('T30_S4',.3,4.),('T30_S3',.3,3.),('T50_S4',.5,4.)]
    paths=sorted(input_dir.glob('D*.npz'))
    if not paths:
        raise ValueError('No detector results')
    for path in paths:
        with np.load(path,allow_pickle=False) as d:
            if 'transmission' not in d:
                records.append(dict(order=path.stem,status='failed'))
                continue
            w=d['wavelength_nm']; t=d['transmission']; r=d['standardized_residual']
            valid=np.isfinite(w)&(w>0)&np.isfinite(d['flux'])&(d['flux']!=0)&np.isfinite(d['sigma'])&(d['sigma']>0)
            train=d['train_mask']; protected=d['protected_mask']
            # Same diagnostic population for all candidate thresholds.
            eligible=valid&train&np.isfinite(t)&np.isfinite(r)
            tell=eligible&(t<.98)
            # Approximate retained inverse-variance weight for a flat additive
            # signal in corrected flux; NOT a planet-specific information metric.
            weights=np.zeros_like(w)
            weights[eligible]=(t[eligible]/d['sigma'][eligible])**2
            total=weights.sum()
            fig,axes=plt.subplots(len(configs),1,figsize=(14,2*len(configs)),sharex=True)
            for (name,threshold,s),ax in zip(configs,axes):
                flags=quality_mask(w,valid,t,r,min_transmission=threshold,
                     telluric_threshold=.98,residual_sigma=s if s is not None else np.inf,
                     grow_kms=3.,protected=protected)
                keep=flags==0
                row=dict(order=path.stem,status='ok',mask=name,
                         valid_pixels=int(valid.sum()),retained_pixels=int(keep.sum()),
                         retained_fraction=float(keep.sum()/valid.sum()) if valid.any() else None,
                         retained_weight=float(weights[keep].sum()/total) if total>0 else None,
                         baseline_rms=rms(r,eligible),retained_rms=rms(r,eligible&keep),
                         telluric_pixels=int(tell.sum()),retained_telluric_pixels=int((tell&keep).sum()),
                         telluric_rms=rms(r,tell&keep))
                records.append(row)
                ax.plot(w[eligible],r[eligible],lw=.6,color='0.65')
                ax.scatter(w[eligible&keep],r[eligible&keep],s=3,label='Retained')
                ax.scatter(w[eligible&~keep],r[eligible&~keep],s=3,color='tab:orange',label='Rejected')
                ax.axhspan(-1,1,color='gray',alpha=.15)
                ax.set_ylabel(name)
                ax.set_title(f"{keep.sum()}/{valid.sum()} valid pixels retained",fontsize=9)
                folder=output/name
                folder.mkdir(exist_ok=True)
                np.savez_compressed(folder/path.name,wavelength_nm=w,quality_flags=flags,
                    keep_mask=keep,masked_flux=np.where(keep,d['corrected_flux'],np.nan),
                    masked_sigma=np.where(keep,d['corrected_sigma'],np.nan))
            axes[0].legend(loc='upper right',fontsize=8)
            axes[-1].set_xlabel('Vacuum wavelength [nm]')
            fig.suptitle(path.stem+' — candidate masks (residual / sigma)')
            fig.tight_layout()
            fig.savefig(output/f'{path.stem}_masks.png',dpi=130)
            plt.close(fig)
    (output/'summary.json').write_text(json.dumps(records,indent=2))
    fields=list(dict.fromkeys(k for row in records for k in row))
    with (output/'summary.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields)
        writer.writeheader()
        writer.writerows(records)
    print(f'Saved comparison for {len(paths)} segments to {output}')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    compare(a.input,a.output)

if __name__=='__main__':
    main()
