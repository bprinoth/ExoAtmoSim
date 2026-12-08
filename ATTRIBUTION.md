# Attribution and third-party provenance

Initial review: 2026-12-08. This is a living record, not a certification of originality or legal clearance. ExoAtmoSim's MIT license applies to its own contributions; third-party material retains its applicable terms. Scientific citation does not substitute for permission to redistribute code or data.

## A personal note from the maintainer

I'm human, and with so many wonderful contributions, tools, papers and resources behind this project, I'm sure I've missed some attributions. Please don't take any omission personally — it is never intentional. If you notice that a credit or citation is missing, feel free to [open an issue](https://github.com/bprinoth/ExoAtmoSim/issues) or [send me a message](https://bprinoth.github.io/). I'll be happy to add it. Giving credit where it is due matters to me, and I appreciate your help in getting it right!

## Source reuse and packaged resources

| Component | Source and nature of relationship | Status |
|---|---|---|
| `src/exoatmosim/phoenix.py` | [aesop.phoenix](https://github.com/bmorris3/aesop/blob/master/aesop/phoenix.py), Brett M. Morris and contributors. Exact distinctive temperature-array ordering and similar retrieval interface verified against upstream blob fdf68ac8e12e002405d3e0f5e3f4e003e593bc44. Credit as adapted material; original transfer history not reconstructed. | [Upstream MIT license](licenses/aesop-MIT.txt) and source attribution retained. Cite PHOENIX separately. |
| `src/exoatmosim/wavelengths.py` | Air/vacuum dispersion relations: [VALD conversion documentation](https://www.astro.uu.se/valdwiki/Air-to-vacuum%20conversion); Husser et al. (2013), eqs. 8–10; Ciddor (1996). | Scientific formula references; historical source-code lineage remains to be checked. |
| `src/exoatmosim/observing/viola_native.py`, VIOLA wavelength resources | [VIOLA ETC](https://github.com/sirinrats/viola-etc), notably models.py, core/runner.py and observing/sky_io.py. Instrument assumptions, supplied sampling and photon/detector variance equations. See [integration review](docs/VIOLA_HDF5_INTEGRATION_REVIEW.md). Thanks to the upstream authors and contributors. | Explicit README and source credit. Maintainer will contact upstream directly regarding permission. Exact source revision, code-level reuse and redistribution terms for arrays remain open. No upstream endorsement or permission is implied. |
| Montserrat | [Montserrat project](https://github.com/JulietaUla/Montserrat), [Google Fonts distribution](https://github.com/google/fonts/tree/main/ofl/montserrat). | Existing [SIL OFL 1.1 notice](src/exoatmosim/resources/fonts/OFL.txt); font remains under its own license. |
| External POSEIDON fork | [Upstream POSEIDON](https://github.com/MartianColonist/POSEIDON), [development fork](https://github.com/bprinoth/POSEIDON/tree/feature/eccentric-cc). Fork retains Ryan J. MacDonald's BSD-3-Clause notice. Its high_res.py explicitly acknowledges an adaptation of [PySysRem](https://github.com/stephtdouglas/PySysRem) by Stephanie Douglas, Aida Ahmadi and Marcel Agueros. | External dependency, not ExoAtmoSim-owned code. Verify that the fork also preserves the PySysRem MIT notice; see its [upstream license](https://github.com/stephtdouglas/PySysRem/blob/master/LICENSE). |
| Other packaged instrument wavelength arrays (CRIRES, ESPRESSO, IGRINS/IGRINS2, SPIRou, ANDES) | Supplied instrument sampling or ETC data. | Open: identify original file, contributor, revision and redistribution terms for each array. |

## Scientific software and data

Cite the exact releases and workflows used in a publication, following upstream citation instructions. This list is a starting point, not an exhaustive dependency inventory.

- **POSEIDON:** [upstream repository](https://github.com/MartianColonist/POSEIDON); MacDonald & Madhusudhan (2017), MacDonald (2023), and high-resolution contributors as applicable. Cite the actual opacity database and individual molecular line-list sources.
- **FastChem:** [upstream](https://github.com/exoclime/FastChem); Stock et al. (2018), Stock et al. (2022), and the applicable FastChem Cond references. Review license requirements before distributing any combined software.
- **PHOENIX:** Husser et al. (2013), [doi:10.1051/0004-6361/201219058](https://doi.org/10.1051/0004-6361/201219058).
- **NASA Exoplanet Archive:** [archive](https://exoplanetarchive.ipac.caltech.edu/), specific catalog release and original parameter publications.
- **Kaltenegger/Rugheimer chemistry:** [Zenodo 14829587](https://zenodo.org/records/14829587), [related study](https://arxiv.org/abs/1912.11149); follow record citation and data terms.
- **TelFit, LBLRTM, SkyCalc:** cite the actual external grid generator and version, atmospheric input sources, and applicable data terms. [TelFit](https://github.com/kgullikson88/Telluric-Fitter), [LBLRTM](https://github.com/AER-RC/LBLRTM), [ESO SkyCalc](https://www.eso.org/sci/software/pipelines/skytools/skycalc).
- **Numerical and astronomy libraries:** NumPy, SciPy, Astropy, Astroquery, Matplotlib, h5py/HDF5, Numba, chemformula, RadVel, PyAstronomy, batman; cite those used and their version-specific upstream instructions.

## Stacked development branches

These entries describe experimental functionality, not necessarily functionality merged into main.

- **Telluric correction:** RADIS ([documentation](https://radis.readthedocs.io/)), HITRAN ([database](https://hitran.org/)), RFM/MIPAS atmospheric profiles ([RFM](https://eodg.atm.ox.ac.uk/RFM/)). Cite the actual HITRAN edition and profile origin; record database versions and redistribution conditions. CRIRES+ VIPER extracted spectra are external observational data; cite ESO instrument/pipeline and [VIPER](https://github.com/mzechmeister/viper) where applicable.
- **Stellar synthesis:** [PySME](https://pysme-astro.readthedocs.io/) (Wehrhahn et al. 2023; Valenti & Piskunov 1996; Piskunov & Valenti 2017), VALD (Piskunov et al. 1995; Kupka et al. 1999; Ryabchikova et al. 2015), individual VALD line sources and MARCS (Gustafsson et al. 2008). The synthesis wrapper uses the documented PySME API. Do not redistribute externally obtained line lists or atmosphere data without verifying terms.
- **RM and stellar profiles:** least-squares deconvolution (Donati et al. 1997); Hirano et al. RM model via rmfit; Borsa-inspired atmospheric response in rm/fit.py. Resolve exact rmfit software citation and Borsa paper before publication. These are method credits, not claims of copied code.
- **Cross-correlation:** SYSREM (Tamuz et al. 2005), model filtering (Gibson et al. 2022), POSEIDON high-resolution implementation and PySysRem as above. The fork additionally imports Tayph, RadVel and PyAstronomy. The new joint fitting architecture does not invoke SYSREM or Tayph.
- **Joint inference:** [JAX](https://github.com/jax-ml/jax), [NumPyro](https://github.com/pyro-ppl/numpyro), SciPy least_squares; NUTS (Hoffman & Gelman 2014). Cite upstream software and methods independently of the local implementation. The joint forward kernel, optimization, posterior and plotting modules use standard numerical methods and documented APIs. No specific external code copy has been identified in those modules in the initial review; this is not an exhaustive similarity check.

## Release checklist

- Record exact source URL and revision for any copied/adapted code; preserve applicable copyright and full license notices in source and distributed artifacts.
- Identify original contributors and terms for every bundled data array, font, model and example.
- Keep external licensed data separate unless distribution rights are established.
- Document upstream API usage and scientific references at the relevant module and in publications.
- Review historical commits, forks, all branches, generated files and local unpublished code before claiming full provenance clearance.
- Do not infer permission from a public GitHub URL or from a citation.

Open items: VIOLA permission discussion, historical source comparison, instrument array provenance, external POSEIDON fork notices, complete dependency and scientific reference inventory. No blanket originality or license-compliance guarantee is made.
