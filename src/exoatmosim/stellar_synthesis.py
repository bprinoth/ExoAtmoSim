"""Generate an intrinsic vacuum-wavelength stellar flux template using PySME.

Run in a separate PySME environment if needed. No CRIRES instrumental LSF.

Stellar synthesis calls PySME (Wehrhahn, Piskunov & Ryabchikova 2023,
A&A 671, A171; Valenti & Piskunov 1996), with VALD line data
(Ryabchikova et al. 2015 and individual line sources) and MARCS atmospheres
(Gustafsson et al. 2008). API: https://pysme-astro.readthedocs.io/.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--linelist",type=Path,required=True,help="VALD Extract Stellar, air or vacuum")
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--lo-nm",type=float,required=True)
    p.add_argument("--hi-nm",type=float,required=True)
    p.add_argument("--teff",type=float,required=True)
    p.add_argument("--logg",type=float,required=True)
    p.add_argument("--monh",type=float,required=True)
    p.add_argument("--vmic",type=float,default=1.)
    p.add_argument("--vmac",type=float,required=True)
    p.add_argument("--vsini",type=float,required=True)
    p.add_argument("--sampling",type=float,default=1000000.)
    a=p.parse_args(argv)
    if not np.isfinite([a.lo_nm,a.hi_nm,a.teff,a.logg,a.monh,a.vmic,a.vmac,a.vsini,a.sampling]).all() or not 0<a.lo_nm<a.hi_nm or a.teff<=0 or min(a.vmic,a.vmac,a.vsini)<0 or a.sampling<300000:
        p.error("Invalid synthesis parameters")
    side=a.output.with_suffix(a.output.suffix+".json")
    if a.output.exists() or side.exists(): raise FileExistsError(a.output)
    from pysme.sme import SME_Structure
    from pysme.abund import Abund
    from pysme.linelist.vald import ValdFile
    from pysme.synthesize import synthesize_spectrum
    from importlib.metadata import version
    sme=SME_Structure()
    sme.teff=a.teff; sme.logg=a.logg
    sme.abund=Abund.solar()
    sme.monh=a.monh
    sme.vmic=a.vmic; sme.vmac=a.vmac; sme.vsini=a.vsini
    vald=ValdFile(str(a.linelist))
    input_medium=vald.medium
    if input_medium not in ("air","vac"):
        raise ValueError("Unknown VALD wavelength medium")
    before=np.asarray(vald["wlcent"],float).copy()
    vald.medium="vac"
    after=np.asarray(vald["wlcent"],float)
    if vald.medium!="vac" or not len(after) or not np.isfinite(after).all():
        raise ValueError("Invalid vacuum line list")
    if input_medium=="air" and not np.all(after>before):
        raise ValueError("Expected positive air-to-vacuum shift for this infrared line list")
    print(f"VALD medium: {input_medium} -> {vald.medium}; median wavelength shift: {np.median(after-before):.6f} Angstrom",flush=True)
    sme.linelist=vald
    sme.atmo.source="marcs2012.sav"
    sme.atmo.method="grid"
    sme.ipres=0.
    sme.vrad_flag="none"
    sme.cscale_flag="none"
    n=int(np.ceil(a.sampling*np.log(a.hi_nm/a.lo_nm)))+1
    wave=np.exp(np.linspace(np.log(10*a.lo_nm),np.log(10*a.hi_nm),n))
    sme.wave=wave
    sme=synthesize_spectrum(sme)
    w=np.asarray(sme.wave[0],float)
    flux=np.asarray(sme.synth[0],float)
    if w.shape!=wave.shape or not np.allclose(w,wave,rtol=0,atol=1e-7) or flux.shape!=w.shape or not np.isfinite(flux).all() or np.any(flux<=0):
        raise ValueError("Invalid synthesized spectrum or changed wavelength grid")
    if np.ptp(flux)<1e-5: raise ValueError("Nearly featureless stellar spectrum: check line list")
    a.output.parent.mkdir(parents=True,exist_ok=True)
    np.savetxt(a.output,np.column_stack([w/10.,flux]),header="vacuum_wavelength_nm normalized_stellar_flux",fmt="%.12g")
    settings=dict(vars(a)); settings["linelist"]=str(a.linelist); settings["output"]=str(a.output)
    settings.update(pysme_version=version("pysme-astro"),linelist_sha256=hashlib.sha256(a.linelist.read_bytes()).hexdigest(),atmosphere=sme.atmo.source,instrumental_resolution=0,wavelength_medium="vacuum",vald_input_medium=input_medium,vald_synthesis_medium=vald.medium,median_line_conversion_angstrom=float(np.median(after-before)),flux_kind="continuum normalized disk-integrated LTE synthesis")
    side.write_text(json.dumps(settings,indent=2))
    print(f"Saved {len(w)} samples; flux range {flux.min():.6f}–{flux.max():.6f}: {a.output}")

if __name__=="__main__":
    main()
