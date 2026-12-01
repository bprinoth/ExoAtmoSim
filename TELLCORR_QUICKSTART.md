# Real observations: telluric correction

Use the existing local planet config at `data/<planet>/config` and a directory of
extracted CRIRES+ VIPER STARE FITS spectra from one target and wavelength setting.
The input is reduced 1D spectra, not raw detector images. No target lookup is needed.

```bash
exoatmosim tellcorr --planet "Example b" --date YYYY-MM-DD --input /path/to/extracted/spectra
```

The observing-night date is a directory label, not the UTC date of every exposure.
The config is snapshotted. Host-name OBJECT headers are accepted for planet names
with a suffix; use `--fits-target` for another verified alias and `--pattern` to
select files. A local MIPAS equ.atm file (default
`telluric_data/profiles/equ.atm`), h5py and a compatible RADIS/HITRAN installation
are needed for first-time library generation. For the existing NumPy 1.x environment,
RADIS 0.16.3 has been exercised; do not blindly upgrade dependencies.

The default reference segment is D2_05_01; select `--reference` for other settings.
The nightly median measured header pressure and PWV initialize the MIPAS profile;
each exposure uses measured airmass and fitted molecular scales. Missing measurements
require explicit overrides, not a silent fallback. The vertical temperature profile
and two water groups are model assumptions. Header provenance is saved locally.

## Restart and caching

- Default: reuse compatible profiles and libraries; resume completed native exposures.
- `--overwrite`: archive the previous night directory locally, reuse a matching
  atmosphere and redo the fits.
- `--overwrite --rebuild-profile`: regenerate the atmosphere from measured headers.
- `--cached-only`: refuse new optical-depth calculations if compatible libraries are missing.
- `--profile PATH`: explicitly select an existing profile consistent with measured
  conditions. `--pressure-hpa` and `--pwv-mm` are explicit overrides.

The optical-depth libraries and layer caches are not removed by these commands.
Do not start concurrent writers for the same night or cache generation. Stop an
active run before restarting it with overwrite.

## Default correction and output

C1 asymmetric spline, shared molecular scales within each exposure, fit T >= 0.4,
correct T >= 0.3, post-fit positive residual rejection (4 sigma and >2% above
continuum near telluric absorption). No blaze division or PCA. Native spectra and
uncertainties, masks and diagnostic plots are saved per exposure. Candidate positive
rejection can also remove genuine emission; validate for the intended science case.

Output: `data/<planet>/observations/<date>/`. Common-grid export requires at least
200 usable pixels and 20% of the first exposure grid in every exposure of a segment.
This is conservative; native products remain available for excluded segments.
The export preserves measured times and BERV, vacuum topocentric wavelengths,
flux and propagated diagonal uncertainties. Interpolation covariance and telluric
model uncertainty are not included. The HDF5 output is POSEIDON staging only:
real orbital phases, transit weights and validation with the local POSEIDON reader
remain outstanding. Do not use the synthetic orbit workflow for real observations.

All inputs, outputs, configs and caches must remain local. The default data and
cache directories are gitignored; explicitly verify any custom directories
before staging files. No raw or derived science data belong in the repository.

## Development

The lower-level single-exposure benchmark and fitting tools are retained for
diagnosis and regression tests. ERA5 and empirical line-list experiments are
retired from the supported workflow; their historical source remains in Git.

```bash
python -m pytest tests/test_telluric*.py -v
exoatmosim tellcorr --help
```
