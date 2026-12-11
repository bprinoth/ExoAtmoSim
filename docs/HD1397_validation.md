# HD 1397 b end-to-end validation

Baseline: d6b79ad. Keep the WASP-189 b retrieval worktree and POSEIDON checkout unchanged. No production simulation is authorized by this document alone.

## Stages

- HD00: inventory existing configuration, seed snapshots, atmospheric arrays, abundance profiles, RV and observing-condition tables, wavelength conventions and native campaign manifests. Record hashes and distinguish independent noise from distinct observing geometries.
- HD01: freeze an isothermal cloud-free controlled atmosphere, with explicit reference pressure/radius, consistent abundance budget and opacity selection. Validate intrinsic wavelength sampling separately from instrument resolving power by comparing detector-projected spectra. Preserve original configurations and arrays; do not silently renormalize chemistry. Test cache memory and exact reference reproducibility.
- HD02: generate all native detector segments, full saved exposure sequences, tellurics on, independent noise, known eccentric orbit. Audit coverage first. Preserve N1–N5 variants and truth separately. Verify RV convention, epoch, barycentric frame and transit weights.
- HD03: certify representative blind extraction with no truth input. Start with stellar and planet spacing 1.5 km/s, stellar penalty 100, planetary smoothness/anchor 0.01/0.01, oversampling 80, stationarity tolerance 0.005, iteration budget 12; these are starting settings, not validated HD 1397 settings. Do not relax stationarity tolerance on failure.
- HD04: independent regularization refits, null checks, score covariance rank and nonlinear detector profile validation for physical parameter axes and combined directions. Truth is post-fit validation only.
- HD05: all 21 CRIRES K segments with certified reference settings, preserve failures and certified checkpoints; no signal-based removal.
- HD06: joint fixed-orbit POSEIDON/MultiNest. Explicit planet-specific temperature and abundance priors, prior corner validity, exact reference check, validate-only preflight, fresh sampling directory. Current backend is isothermal, cloud-free and CO/H2O-specific. Conditional segment independence and fixed orbit are limitations. Compare shared and independent broadband offsets; assess prior sensitivity and independent sampling.
- HD07: empirical and intrinsic predictive spectra, response-space molecular knockouts, whitened residuals and full native time-series atlas. Atlas is not implemented at baseline. Include observations, star, telluric transmission, empirical planet, full model, residual ppm and standardized residuals, planet-frame residuals, wet/dry columns and physical planet projected into detector space.
- HD08: use identical HD02 observations for unknown-orbit validation. First Kp, then sqrt(e) cos(omega), sqrt(e) sin(omega), and identifiable velocity offsets. Test circular limit and eccentric recovery, priors, velocity trajectories, fine/adaptive quadrature and repeated noise realizations.
- HD09: one joint orbital-atmospheric likelihood, including orbit-dependent normalization/objective and shared nuisance dependence where needed. Never treat orbital information from the same spectra as an independent prior. Compare conditional and marginalized spectral covariance and atmospheric posteriors.

## Gates

No production launch before HD00 inventory and configuration review. No claims of calibrated coverage from one realization. No template, SYSREM, PCA, or common observational resampling during empirical extraction. Do not use truth to tune masks or fits. Preserve logs, hashes, JSON, plots, posterior arrays and portable information products. All available segments must be accounted for. Current native implementation assumes common detector grids and matched telluric library; real-night support is a later milestone.

## Environment

Use `exoatmosim-jax-arm` for native fitting and `exoatmosim` for POSEIDON/MultiNest. Launch Python directly with the MultiNest library path exported; use a separate caffeinate process if needed. No reset of POSEIDON or active experiment worktrees.
