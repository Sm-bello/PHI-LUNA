# PHI-LUNA Gate-Driven Roadmap

Software maturity (`PLANNED` -> `IMPLEMENTED` -> `VERIFIED` -> `VALIDATED_FOR_DEFINED_USE`) and physical hardware TRL are tracked separately.

## Gate 0 — Engineering Foundation (Completed in v0.2.0)
- [x] Dual licensing established: `Apache-2.0` (software) and `CC-BY-4.0` (documentation).
- [x] Corrected regolith-diluted batch energy and adiabatic temperature bounds in `docs/`.
- [x] Updated literature baseline with `<200 Pa` rough-vacuum data (MacRobbie et al., 2025) and 2026 regolith-thermite review (MacRobbie, Assi, & Wen, 2026).
- [x] Installable `pyproject.toml` package structure and GitHub Actions verification CI.
- [x] Formal model maturity guard and out-of-interval `MODEL_FALSIFIED` mechanism (`phi_luna.governance`).

## Gate 1 — Thermochemical Engine (Completed in v0.2.0 — Software Maturity: `VERIFIED`)
- [x] Provenance-documented lunar mare, highlands, ilmenite, and simulant catalog (`data/reference/regolith_compositions.yaml`) with $\mathrm{Fe^{3+}/Fe^{2+}}$ speciation audit.
- [x] Multi-phase thermodynamic backend abstraction (`phi_luna.thermo`) separating gas, solid, non-ideal molten silicate slag, and liquid metal-alloy phases (`NistCalphadBackend` + optional `CanteraBackend`).
- [x] Three-tier energy accounting (`phi_luna.energy`): Theoretical Reaction Energy vs. Retained Thermal Energy vs. Recoverable Useful Energy above $T_{\mathrm{pinch}}$.
- [x] Three-source Uncertainty Quantification (parameter, calibration, and model-form discrepancy) + Saltelli–Jansen Sobol global sensitivity analysis (`phi_luna.uq`).
- [x] Independent benchmark registry (`benchmarks/`) reproducing NIST-JANAF and Shafirovich-group JSC-1A + $26\text{ wt\% }\mathrm{Mg}$ adiabatic peak temperature ($1417\,^\circ\text{C} / 1690\text{ K}$) within declared uncertainty while locking Gate 4 rough-vacuum blind hold-out.

## Gate 2 — Thermal Physics Engine (Next)
- [ ] 1D transient finite-volume porous-bed heat-transfer solver (`phi_luna.thermal`).
- [ ] Schreiner et al. (2016) solid contact + $T^3$ radiative effective conductivity in vacuum.
- [ ] Surface Stefan–Boltzmann radiative losses and Hertz–Knudsen volatile evaporation sink.
- [ ] Analytic limiting-case, mesh-convergence, and Method of Manufactured Solutions (MMS) verification (`BM_THERM_001`).

## Gate 3 — Coupled Process Model & Calibration
- [ ] Macro-kinetic heterogeneous SHS reaction module (`phi_luna.kinetics`) coupled to Gate 1 + Gate 2.
- [ ] Parameter calibration strictly against designated $1\text{ atm }\mathrm{Ar}$ combustion dataset (`BM_COMB_001`, Delgado & Shafirovich, 2013) with posterior calibration uncertainty propagated into `UQReport`.

## Gate 4 — Independent Blind Validation & Experimental Ingestion
- [ ] Zero-retuning blind evaluation against locked rough-vacuum `<200 Pa` dataset (`BM_VAC_001`, MacRobbie et al., 2025) with automatic falsification check.
- [ ] Standardized experimental sensor/calorimetry ingestion schema for safety-reviewed laboratory breadboard campaigns.

## Post-Gate-4 Expansions (Parked Until Gate 4 Closes)
- [ ] Reduced-gravity ($1/6\,g$) Stokes–Marangoni slag–metal droplet coalescence RVE models.
- [ ] 3D reactor heat-recuperation multiphysics, physics-constrained ROMs, and lunar settlement digital twin.
- [ ] Safety-reviewed laboratory vacuum-pellet breadboard (advancing Physical Hardware TRL 2 -> 3/4).
