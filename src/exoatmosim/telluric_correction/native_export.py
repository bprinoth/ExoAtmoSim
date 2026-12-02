"""Native-grid corrected FITS copies; never modify the original inputs."""
from pathlib import Path
import tempfile
import os
import numpy as np
from astropy.io import fits
from .io import read_orders


def validate_destination(output, sources, overwrite=False):
    output=Path(output)
    sources=[Path(p) for p in sources]
    originals={p.resolve() for p in sources}
    if output.exists() and not output.is_dir():
        raise ValueError(f'Export destination is not a directory: {output}')
    for source in sources:
        dest=output/source.name
        if dest.resolve() in originals or dest.is_symlink():
            raise ValueError(f'Unsafe corrected FITS destination: {dest}')
        if dest.exists() and not overwrite:
            raise FileExistsError(f'Corrected FITS already exists: {dest}; use --overwrite')
    return output


def export_exposure(source, folder, output, overwrite=False):
    """Keep the original extensions, columns, wavelengths and metadata.

    Failed segments and rejected pixels are NaN in both SPEC and ERR.
    The original arrays and the full mask remain in the native NPZ products.
    """
    source,folder=Path(source),Path(folder)
    output=validate_destination(output,[source],overwrite)
    dest=output/source.name
    orders=read_orders(source)
    with fits.open(source,memmap=False) as hdus:
        for order in orders:
            name=f'D{order.detector}_{order.segment}'
            path=folder/(name+'.npz')
            with np.load(path,allow_pickle=False) as d:
                w=d['wavelength_nm']
                if w.shape!=order.wavelength_nm.shape or not np.array_equal(w,order.wavelength_nm,equal_nan=True):
                    raise ValueError(f'Native wavelengths differ for {name}')
                if not np.array_equal(d['flux'],order.flux,equal_nan=True) or not np.array_equal(d['sigma'],order.sigma,equal_nan=True):
                    raise ValueError(f'Native source spectrum differs for {name}')
                flux=np.full(w.shape,np.nan)
                sigma=np.full(w.shape,np.nan)
                if 'science_keep_mask' in d:
                    keep=np.asarray(d['science_keep_mask'],bool)
                    f,s=d['corrected_flux'],d['corrected_sigma']
                    if any(a.shape!=w.shape for a in (keep,f,s)):
                        raise ValueError(f'Invalid corrected array shape for {name}')
                    keep=keep&np.isfinite(f)&np.isfinite(s)&(s>0)
                    flux[keep]=f[keep]; sigma[keep]=s[keep]
            hdu=hdus[f'CHIP{order.detector}.INT1']
            for suffix,values in (('_SPEC',flux),('_ERR',sigma)):
                column=hdu.data[order.segment+suffix]
                if column.dtype.kind!='f' or column.shape!=values.shape:
                    raise ValueError(f'Expected floating point native FITS column: {name}{suffix}')
                column[:]=values
        hdus[0].header['TELLCORR']=(True,'Telluric correction applied')
        hdus[0].header['TCMASK']=('NAN','Rejected or failed pixels are NaN')
        hdus[0].header.add_history('ExoAtmoSim: native-grid telluric correction; no continuum division.')
        output.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=output) as temp:
            path=Path(temp)/source.name
            hdus.writeto(path,checksum=True)
            if overwrite:
                os.replace(path,dest)
            else:
                # External filesystems may not support hard links. Recheck
                # before renaming; concurrent writers are unsupported.
                if dest.exists() or dest.is_symlink():
                    raise FileExistsError(dest)
                os.replace(path,dest)
    return dest
