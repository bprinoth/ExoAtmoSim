# Empirical out-of-transit stellar reconstruction (experimental)

This branch adds an independent stellar-template training path inspired by
data-driven spectral disentangling (Bedell et al. 2019, [wobble](https://arxiv.org/abs/1901.00503);
Gilbertson et al., [SSOF](https://arxiv.org/abs/2408.17289)). No source code
from either package is bundled or invoked. The implementation uses the local
native-pixel forward model, SciPy sparse linear least squares and per-exposure
nonlinear atmospheric/continuum optimization. No SYSREM, PCA, Tayph, or division
by a stellar or telluric template.

## 1. Controlled synthetic test first

From the repository root in an environment with numpy, scipy, matplotlib
and pytest (the existing ARM JAX environment is suitable):

```bash
export PYTHONPATH="$PWD/src:$PYTHONPATH"
python -m pytest -q tests/test_empirical_stellar.py

BASE="$HOME/ExoAtmoSim_tests/empirical_v1"
mkdir -p "$BASE"
python -m exoatmosim.empirical_synthetic generate --output "$BASE/data"

python -m exoatmosim.empirical_stellar \
    "$BASE/data/night_1" "$BASE/data/night_2" "$BASE/data/night_3" \
    --validate "$BASE/data/validation/night_1" \
    --validate "$BASE/data/validation/night_2" \
    --validate "$BASE/data/validation/night_3" \
    --iterations 20 --output "$BASE/fit"

python -m exoatmosim.empirical_synthetic score "$BASE/data" "$BASE/fit"
```

By default there are four exposures per illustrative epoch, of which three
train the stellar spectrum and one calibrates nuisance parameters separately
for prediction. A further native-pixel holdout is reserved in every exposure.
The forward generator evaluates analytic star/terrestrial profiles on a
different, finer grid with subpixel quadrature. Its stellar truth is not a
solver input; it is read only by the scoring command. The synthetic velocities
+26, +32 and -12 km/s are illustrative, not measured HD 1397 RVs.

Repeat in a new directory with `generate --mismatch` to introduce a missing
telluric line and asymmetric LSF. Generate with `--validation-per-night 0` if
you want to withhold an entire night using `--validate "$BASE/data/night_3"`
and train on nights 1 and 2. Compare coverage and *all* holdout RMS, not only
the subset supported by the training response.

## 2. Existing simulated orders

Use an existing frozen simulation seed directory with `run_manifest.json`,
`config`, `order_N.fits`, `wave_N.fits`, `observing_conditions.ecsv`,
actual RV/weight CSV and the original telluric grid. The adapter does not read
the injected star or noiseless flux.

```bash
python -m exoatmosim.empirical_import_sim /path/to/seed_0000 \
    --order 0 --grid-file /path/to/telluric_paranal.h5 \
    --night-label simulation_1 --max-exposures 6 --validation-count 1 \
    --output "$BASE/existing_sim"
python -m exoatmosim.empirical_stellar "$BASE/existing_sim/train" \
    --validate "$BASE/existing_sim/validation" --iterations 20 \
    --output "$BASE/existing_sim_fit"
```

Only OOT simulation rows with exact saved `transit_weight == 0` enter
training. The current legacy order writer stores wave/flux but not its sigma
array; supply an exact `--sigma-file` if available. Otherwise, only for a
constant-SNR run, explicitly opt in with `--allow-approximate-sigma`.
This estimates a per-exposure constant sigma and is not a calibrated recovery
test. The native VIOLA backend saves noise but older versions may not save
the RV CSV; supply an exact `--rv-csv` if absent. Do not invent velocities.
Use `--range-nm LO HI` for a manageable common AIR-nm segment.

Legacy simulations apply tellurics after broadening the stellar spectrum,
so the legacy mode learns an already instrument-broadened stellar profile.
VIOLA convolves the product and samples centers; its adapter uses a distinct
center-sampling operator. Real native detector observations use pixel
integration. Never mix these conventions, or air and vacuum wavelength
coordinates, in one fit. Known simulated tellurics are fixed by default;
`--fit-telluric-scale` allows one effective scale for testing sensitivity.
The adapter is an initial implementation; verify against the exact
simulation version before scientific interpretation.

## 3. Real CRIRES+ observations, all three nights

Begin with one common detector segment, e.g. D2_02_01, and a small set of
OOT exposures from each epoch. Re-read the original extracted FITS, not
telluric-corrected spectra or resampled orders. No theoretical stellar
spectrum, planetary template, or earlier atmospheric fit is required.

```bash
export PLANET="/Volumes/HD/CRIRES/EXOATMOSIM/data/HD_1397_b"
export LIB="/Volumes/HD/CRIRES/EXOATMOSIM/telluric_data/libraries/master_300_2600.h5"
python -m exoatmosim.empirical_export "$PLANET/config" \
    --night 2025-07-24 --segment D2_02_01 \
    --raw-dir /Volumes/HD/CRIRES/HD1397/viper_input/2025-07-24 \
    --library "$LIB" --max-exposures 6 --validation-count 1 \
    --output "$PLANET/joint_fit/empirical_2025-07-24"
```

Repeat for 2025-08-16 and 2026-11-09 with their verified raw directories and
profiles. If a night manifest is absent, give `--profile` (valid independent
profile JSON) and `--fits-target` (exact FITS OBJECT), with a suitable
`--pattern`. A profile/library pressure mismatch is not silently overridden.
The exporter checks BJD_TDB geometry with a default 10-minute contact guard,
raw metadata, segment identity, native pixel validity and physical transmission.
Verify ephemeris, barycentric conventions and timing before scientific use.
Fixed resolving power is initially 100,000, shift 0 km/s; use a justified
calibration, not an unconstrained fit to the unknown star.

```bash
python -m exoatmosim.empirical_stellar \
    "$PLANET/joint_fit/empirical_2025-07-24/train" \
    "$PLANET/joint_fit/empirical_2025-08-16/train" \
    "$PLANET/joint_fit/empirical_2026-11-09/train" \
    --validate "$PLANET/joint_fit/empirical_2025-07-24/validation" \
    --validate "$PLANET/joint_fit/empirical_2025-08-16/validation" \
    --validate "$PLANET/joint_fit/empirical_2026-11-09/validation" \
    --iterations 20 --output "$PLANET/joint_fit/empirical_three_nights"
```

Older OOT JAX exports can be used as a quick smoke test with
`--allow-unverified-oot` only after independently confirming their OOT
selection and segment. They inherit earlier fitted nuisance initializations
and masks, and are not clean independent validation. The new exporter uses
unity columns and nominal R, without the prior telluric correction.

## Outputs and limitations

- `stellar_template.dat`: relative rest-frame spectrum, with medium in header.
- `stellar.npz/png`: flux and diagonal information sensitivity. This is
  **not** a covariance estimate, nor calibrated super-resolution.
- `objective.png`, `fit.json`: penalized objective, convergence criterion,
  fixed RV/LSF/shift, fitted columns/continuum, per-exposure and pooled
  holdout RMS and coverage. Validation exposures never train the shared star.
  Their nuisance parameters are estimated on their own training pixels,
  not their withheld pixels.
- `exposure_*.npz/png`: original flux, uncertainty, prediction, residual
  diagnostics, transmission and masks.
- Synthetic scoring adds `truth_comparison.png` and `truth_score.json`.
  Low-order truth alignment is only a post-fit diagnostic of line recovery;
  the continuum scale and shape are not independently identifiable.

Training uses a Gaussian diagonal-noise objective with second-difference
regularization on a positive relative-flux grid (default dv=1 km/s,
smooth=30, weak anchor=.3). These settings are exploratory. Use held-out
observations to choose regularization; do not tune against planetary residuals.
The information threshold (default 1% of max diagonal information) and 99%
pixel-response support threshold are heuristic and must be reported with
unfiltered holdout RMS. A good prediction does not guarantee an unbiased
intrinsic spectrum. Stellar broadening, correlated residuals, atmospheric
model mismatch, RM/CLV, and propagation of stellar uncertainty into planetary
retrieval remain future validation tasks. No in-transit training or
planetary detection claim is supported here.

The first reconstruction should remain a benchmark rather than silently
replacing the fixed stellar spectrum in the existing NumPyro workflow.
