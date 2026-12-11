"""Export CRIRES+ native detector coordinates from a VIPER extracted FITS.

Only wavelength columns are read. Preserve all pixels and separate segments.
No wavelength conversion is performed; medium and frame must be supplied
explicitly from verified calibration provenance, or recorded as unknown.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("fits",type=Path)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--medium",choices=("air","vacuum","unknown"),default="unknown")
    p.add_argument("--frame",choices=("topocentric","barycentric","unknown"),default="unknown")
    a=p.parse_args(argv)
    from astropy.io import fits
    rows=[]
    with fits.open(a.fits) as h:
        for chip in h[1:]:
            if not chip.name.startswith("CHIP"): continue
            for col in chip.columns:
                if not col.name.endswith("_WL"): continue
                w=np.asarray(chip.data[col.name],dtype=np.float64).ravel()
                if len(w)!=2048 or not np.isfinite(w).all() or np.any(w<=0) or np.any(np.diff(w)<=0):
                    raise ValueError(f"Invalid native axis {chip.name}/{col.name}")
                if col.unit and str(col.unit).lower() not in ("nm","nanometer","nanometre"):
                    raise ValueError(f"Expected nm, found {col.unit}")
                if not 1800<w[0]<2600 or not 1800<w[-1]<2600:
                    raise ValueError("Expected CRIRES K wavelengths in nm")
                rows.append((w,chip.name,col.name))
    rows.sort(key=lambda r:r[0][0])
    if len(rows)!=21 or len({(r[1],r[2]) for r in rows})!=21:
        raise ValueError("Expected 21 distinct K2166 detector segments")
    a.output.parent.mkdir(parents=True,exist_ok=True)
    if a.output.exists() or a.output.with_suffix(".json").exists(): raise FileExistsError(a.output)
    arr=np.stack([r[0] for r in rows])
    np.save(a.output,arr,allow_pickle=False)
    meta=dict(source=a.fits.name,source_sha256=hashlib.sha256(a.fits.read_bytes()).hexdigest(),
        array_sha256=hashlib.sha256(a.output.read_bytes()).hexdigest(),wavelength_unit="nm",
        wavelength_medium=a.medium,wavelength_frame=a.frame,conversion="none",
        segments=[dict(index=i,detector=r[1],column=r[2],pixels=len(r[0]),
            min_nm=float(r[0][0]),max_nm=float(r[0][-1]),
            median_pixel_kms=float(np.median(np.diff(np.log(r[0])))*299792.458)) for i,r in enumerate(rows)])
    a.output.with_suffix(".json").write_text(json.dumps(meta,indent=2)+"\n")
    print(json.dumps(meta,indent=2))


if __name__=="__main__": main()
