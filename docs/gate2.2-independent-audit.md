# PHI-LUNA Mission 005 — Gate 2.2 Independent Evidence & Thermodynamic Integrity Audit

**Document ID:** `PHI-LUNA-DOC-AUD-009`  
**Audit Branch:** `audit/gate2.2-independent-evidence`  
**Immutable Baselines Preserved:** `main` (`9868a69996965135c0c6e0ec34198559bb97060b`), Gate 2.1 (`73e2e4a`), Release `v0.3.0` (`441858e`, tag preserved untouched)  
**Companion Reports:** [`docs/benchmark-registry-audit.md`](benchmark-registry-audit.md) | [`docs/thermodynamic-phase-audit.md`](thermodynamic-phase-audit.md) | [`docs/audit-summary-gate2.2.json`](audit-summary-gate2.2.json)  
**Scope Note:** Investigative and corrective audit only — **no Gate 3 reaction kinetics implemented, no new physics modules added, no numeric benchmark reference values altered, no new release tag created.**

---

## Final Authorization Decision

> ### **`GATE_3_NOT_READY`**
>
> **Summary rationale:** While the existing **numerical software** passes all `31/31` automated tests and CI checks, **critical scientific provenance, acceptance-criteria, and thermodynamic phase defects** remain open — alongside **all five** Mission 004 Entry Conditions (`C1`–`C5`), none of which are closed. Authorizing Gate 3 macro-kinetic calibration before closing these defects would fit kinetic parameters to unverified source data (`BM_COMB_001`) while disguising composite-pellet conductivity errors (`C1`), inactive slag thermodynamics (`G22-C1`), and interval-overlap falsification weaknesses (`G22-H1`).

---

## 1. Executive Summary & Severity-Ranked Defect Register

| Defect ID | Severity | Work Package | Title & Evidence Summary | Gate 3 Impact |
|---|---|---|---|---|
| **`G22-C1`** | **`CRITICAL`** | WP4 | **`molten_slag` is empty (`0.0000 kg`) up to `2300 K` across all representative regolith thermites** (`Apollo 11 + 20% Al`, `JSC-1A + 26% Mg`, `Apollo 16 + 18% Al`); appears at `2500 K` only as pure single-component `Al2O3(slag)` (`G_ex = 0`). 16 liquid minerals/intermetallics are routed into `solid_phase`, and `_solve_tp()` lacks an incipient slag seed. | Invalidates any claim of multi-component molten silicate slag equilibrium. Causes `uq.py` to silently report `model_form_dT = 0.0 K`. |
| **`G22-C2`** | **`CRITICAL`** | WP4 | **Zero traceable provenance for all 19 pairwise interaction parameters** (`11` in `SLAG_PAIR_INTERACTIONS_J_MOL`, `8` in `ALLOY_PAIR_INTERACTIONS_J_MOL`). All are `ILLUSTRATIVE_ASSUMPTION`; model is symmetric regular-solution, not asymmetric subregular. | Invalidates any "CALPHAD-validated" or "validated non-ideal slag" claim. |
| **`G22-C3`** | **`RESOLVED` (was `CRITICAL`)** | WP1 | **`BM_VAC_001` (`MacRobbie et al., 2025`, open-access CC BY-NC 4.0) verified from full-text PDF and corrected.** Feedstock fixed to `JSC-1A` (`JSC_1A_MACROBBIE_2025`), chamber `<200 Pa`, `400 J/g` explicitly labeled as **DSC-TGA in argon** (Table 2, p. 4), unsupported `±0.12` removed, vacuum burn speeds (Table 4, p. 7) & ignition outcomes (Sec. 3.2.2, p. 6) added as held-out targets (`HELD_OUT_VALIDATION`). | Resolved for provenance; remains locked for Gate 4 hold-out testing. |
| **`G22-C4`** | **`CRITICAL`** | WP1 | **`BM_COMB_001` (`Delgado & Shafirovich, 2013`) is `UNVERIFIED_SOURCE` for `1.8 ± 0.5 mm/s`.** Full text paywalled; pellet geometry, green porosity, Mg PSD, ignition protocol, exact Ar pressure, and thermocouple error are absent. | Blocks legitimate Gate 3 macro-kinetic calibration (`C5`). |
| **`G22-H1`** | **`HIGH`** | WP3 | **Permissive interval-overlap falsification in `evaluate_experimental_falsification()`.** Allows discrepancies up to `2.772σ` (`1.414×` wider than quadrature `1.96σ`) to pass silently; active `BM_THERM_001` passes despite `+37.55%` error; `BM_THERMO_002` ref (`1690.15 K`) lies outside predicted `CI95` (`[1691.84, 1770.67] K`). | Weakens formal model falsification guarantee; rewards wide uncertainties. |
| **`G22-H2`** | **`HIGH`** | WP2 | **Misleading benchmark classification / terminology.** Zero active benchmarks represent experimental validation (`2` `SANITY_CHECK`, `1` `ANALYTICAL_VERIFICATION`, `1` `CROSS_MODEL_COMPARISON`, `1` `EXPERIMENTAL_VALIDATION` deferred, `1` `HELD_OUT_VALIDATION` mislabeled "blind"). | Prevents honest distinction between verification, cross-model comparison, and experimental validation. |
| **`G22-H3`** | **`HIGH`** | WP5 | **All 5 Mission 004 Entry Conditions (`C1`–`C5`) remain unclosed (`FAIL` / `NOT DEMONSTRATED`).** No composite pellet conductivity, no zero-double-counting adiabatic equivalence test, `SiO` still listed as pure liquid boiling species, no Alcock (1984) vapor-pressure upgrade, no full-paper extraction. | Direct Gate 3 blocker per Mission 004 governance. |
| **`G22-M1`** | **`MODERATE`** | WP4 | **Silent `model_form_discrepancy_abs = 0.0 K` in `uq.py`.** Occurs on `BM_THERMO_002` and `Apollo 11 + 20% Al` because solution phases are empty or single-component (`Si(alloy)` only) at realistic burn temperatures. | Understates epistemic uncertainty in reported prediction intervals. |
| **`G22-M2`** | **`MODERATE`** | WP3 | **Hardcoded, non-propagated benchmark tolerances** (`±65 K` in `BM_THERMO_002`, `±0.0005 / ±0.0010` in `BM_THERM_001`, `±0.015` in `BM_REG_001`). | Must be replaced with pre-declared physical + measurement + numerical criteria or marked `INFORMATIONAL_ONLY`. |
| **`G22-L1`** | **`LOW`** | WP1/WP2 | **Terminology drift in repo docs/README** referring to `BLIND_HOLD_OUT` as "genuinely blind" and `NistCalphadBackend` as "subregular non-ideal slag" without noting inactive status below `2500 K`. | Addressed in Gate 2.2 docs & YAML notes; broader README cleanup recommended in next maintenance PR. |

---

## 2. Work Packages 1–4 Summary

- **WP1 (Provenance):** **`BM_VAC_001` (`MacRobbie et al., 2025`, open-access CC BY-NC 4.0) is now `VERIFIED_FULL_TEXT_PDF`** (corrected to `JSC-1A`, chamber `<200 Pa`, `~400 J/g` explicitly labeled as DSC-TGA in `200 mL/min Ar`, `±0.12` removed, vacuum burn speeds & ignition outcomes added as held-out targets). **`BM_COMB_001` (`Delgado & Shafirovich, 2013`) remains strictly `UNVERIFIED_SOURCE`** pending full-text retrieval. Full field-level tables are in [`docs/benchmark-registry-audit.md`](benchmark-registry-audit.md).
- **WP2 (Classification):** Active benchmarks break down as `2 SANITY_CHECK` (`BM_REG_001`, `BM_THERM_001`), `1 ANALYTICAL_VERIFICATION` (`BM_THERMO_001`), `1 CROSS_MODEL_COMPARISON` (`BM_THERMO_002`); inactive benchmarks are `1 EXPERIMENTAL_VALIDATION` deferred (`BM_COMB_001`, calibration target) and `1 HELD_OUT_VALIDATION` (`BM_VAC_001`, known to team ≠ genuinely blind).
- **WP3 (Acceptance Criteria):** `evaluate_experimental_falsification()` interval-overlap passes up to `2.772σ` (`pred = 10 ± 1`, `meas = 12 ± 1` → `model_falsified = False`). `BM_THERM_001` (`+37.55%`), `BM_THERMO_002` (ref `1690.15 K` below `CI95` lower bound `1691.84 K`), `BM_COMB_001`, and `BM_VAC_001` are flagged `INFORMATIONAL_ONLY` pending defensible pre-run thresholds.
- **WP4 (Thermodynamic Phases & Slag):** `molten_slag` is empty up to `2300 K` because 16 complex liquid species reside in `solid_phase`, pure minerals beat unmixed binary oxides in Simplex LP, and `_solve_tp()` has no incipient slag seed. At `2500 K`, only pure `Al2O3(slag)` appears (`G_ex = 0`). All 19 interaction parameters lack citations (`ILLUSTRATIVE_ASSUMPTION`). Recommendation: **narrow the non-ideal slag claim** immediately; full evidence is in [`docs/thermodynamic-phase-audit.md`](thermodynamic-phase-audit.md).

---

## 3. Work Package 5 — Mission 004 Conditions `C1`–`C5` Verification Matrix

Source requirements quoted verbatim from [`docs/gate3-readiness-review.md`](gate3-readiness-review.md) Section 7:

| ID | Verbatim Requirement (Mission 004) | Scientific Rationale | Current Implementation Check | Reproducible Verification Test & Acceptance Criterion | Status |
|---|---|---|---|---|---|
| **`C1`** | *"Add a mixture conductivity model combining regolith matrix, metallic `Mg`/`Al` filler, interstitial gas conduction $k_{\mathrm{gas}}(P_{\mathrm{tot}}, T)$ (Knudsen/Smoluchowski jump scaling), and pore radiation before fitting `BM_COMB_001` (`1 atm Ar`). Keep loose vacuum `SchreinerRegolithProperties` unchanged for loose vacuum beds."* | Loose vacuum `k_eff` (`0.003 W/(m·K)` at `300 K`) omits `Ar` gas and `Mg` filler (`10–100×` error), corrupting fitted kinetics. | Only `SchreinerRegolithProperties` exists in `src/phi_luna/thermal/properties.py`; no composite pellet conductivity class exists. | Add unit tests checking `1 atm Ar + 20% Mg` composite `k_eff(300 K)` matches analytic mixture + Smoluchowski limits (`±5%`) and preserves loose vacuum baseline identically. | **`FAIL`** |
| **`C2`** | *"Before fitting any kinetic parameter, prove via an automated `pytest` case that running the coupled 0D/1D solver adiabatically from $\eta = 0 \to 1$ with zero evaporation reproduces Gate 1's equilibrium $T_{\mathrm{ad}}$ within declared tolerance (`±10 K`)."* | Prevents double counting of sensible $\Delta c_p$, latent heat, and reaction enthalpy $\Delta_r H$. | No coupled reaction solver (`phi_luna.kinetics`) exists yet (prohibited in Missions 004–005). | Automated `pytest` driving 0D adiabatic cell ($\eta: 0 \to 1$, zero evap, zero heat loss) and checking `|T_end - T_ad_Gate1| <= 10 K`. | **`NOT DEMONSTRATED`** |
| **`C3`** | *"Couple evaporation's available `Mg`/`Al` mass directly to unreacted remaining fuel $m_{\mathrm{fuel}}(x, t)$, and disable pure-liquid `SiO` boiling (replace with Gate 1 $\mathrm{Si+SiO_2}$ equilibrium if `SiO` is modeled)."* | Static inventory ignores chemical fuel consumption; pure liquid `SiO` disproportionates and does not boil as a pure liquid. | `evaporation.py` still uses static uncoupled `initial_inventory_kg_m2` and still lists `"SiO"` in `DEFAULT_VOLATILE_SPECIES` (lines 207–213). | Test confirming `dm_fuel/dt = -m_dot_rxn - m_dot_evap` stops both sinks at `0`, and pure-liquid `SiO` is absent/blocked from boiling registry. | **`FAIL`** |
| **`C4`** | *"Upgrade `Mg`/`Al`/`Na` vapor pressures to piecewise solid/liquid Alcock (1984) correlations (or flag CC error bands explicitly), treat `D_ref` and `delta_c` as UQ random variables with documented source ranges (never silently cited as validated), and emit `EVAP-BOIL` / transition-$\mathrm{Kn}$ advisories."* | Constant-$\Delta h_{\mathrm{vap}}$ CC errs `2.37×` for `Mg(s)` at `700 K` and `3.00×` for `Al(l)` at `1000 K`; `D_ref`/`delta_c` are illustrative placeholders. | `EVAP-BOIL` advisory exists (`solver.py:751`), **but** Alcock (1984) correlations, transition-$\mathrm{Kn}$ advisory, and `D_ref`/`delta_c` UQ propagation do **not** exist. | Test verifying `Mg(s)`/`Al(l)` vapor pressures match Alcock (1984) within `±2%`, `EVAP-BOIL` + transition-$\mathrm{Kn}$ emit flags, and `D_ref`/`delta_c` propagate in UQ. | **`FAIL`** *(partial: `EVAP-BOIL` only)* |
| **`C5`** | *"Extract exact pellet geometry, green density, particle size, and measurement uncertainties from Delgado & Shafirovich (2013) before calibrating; keep `BM_VAC_001` locked strictly for Gate 4 blind testing."* | Prevents unidentifiable 1D heat-loss boundary setup and calibration/validation leakage. | Neither full paper is accessible; `BM_COMB_001` lacks geometry/density/PSD/error bars; `BM_VAC_001` has suspected `JSC-1A` vs. `LMS-1` & DSC-TGA/Ar discrepancy and is known (held-out, not blind). | Signed provenance extraction table with exact page/figure/table citations from both full PDFs + resolved `BM_VAC_001` feedstock/metric metadata. | **`FAIL`** |

---

## 4. Work Package 6 — Independent Verification Run & Readiness Separation

### 4.1 Execution Environment & Results
- **Commit SHA audited:** `9868a69996965135c0c6e0ec34198559bb97060b` (`main` baseline; audit branch `audit/gate2.2-independent-evidence`)
- **Python version:** `3.14.4`
- **Operating system:** `Microsoft Windows NT 10.0.26300.0` (`win32`)
- **Reproducible commands:**
  - `pytest -v` → **`31 passed, 0 failed, 0 skipped, 1 warning`** (`28.88s`; warning is upstream `anyio` `PytestRemovedIn10Warning` on `CallSpec2`)
  - `phi-luna audit-benchmarks`:
    - `[DEFERRED_TO_LATER_GATE]` `BM_COMB_001_DELGADO_2013_ARGON_BURN`
    - `[PASSED]` `BM_REG_001_JSC1A_FERRIC_BIAS` (`pred=0.288`, `ref=0.288 ± 0.015`)
    - `[PASSED]` `BM_THERM_001_SCHREINER_2016_VACUUM_KEFF` (`pred=0.003`, `ref=0.002 ± 0.001`, exact `+37.55%` rel diff)
    - `[PASSED]` `BM_THERMO_001_FE2O3_AL_JANAF` (`pred=3.985`, `ref=3.986 ± 0.025`)
    - `[PASSED]` `BM_THERMO_002_JSC1A_MG26_SHAFIROVICH` (`pred=1730.304 [1691.837, 1770.666]`, `ref=1690.150 ± 65.000`)
    - `[BLIND_LOCKED]` `BM_VAC_001_MACROBBIE_2025_ROUGH_VACUUM`
- **GitHub Actions CI run IDs (`PHI-LUNA Verification & Benchmark CI`):**
  - `51998136290` — `9868a69` (`main`, Mission 004): `success` (`2026-12-26T19:36:42Z`)
  - `51995832342` — `73e2e4a` (Gate 2.1): `success` (`2026-12-26T19:17:35Z`)
  - `51992073324` — `441858e` (`v0.3.0`): `success` (`2026-12-26T18:46:20Z`)
  - `51990460744` — `ad9409c` (`v0.2.0`): `success` (`2026-12-26T18:32:53Z`)

### 4.2 Strict Separation of Evidence Categories

| Evidence Dimension | Current Audit Status | Honest Assessment |
|---|---|---|
| **Software correctness** | **PASS** (`31/31` unit/integration tests, CI `success`) | Modular, typed, reproducible Python execution with passing conservation guards. |
| **Numerical verification** | **PASS** (within Gate 2/2.1 scope) | Nonlinear MMS, analytical conduction/radiation, datum-independent energy reconstruction, finite-inventory mass closure verified. |
| **Thermodynamic consistency** | **PARTIAL / DEFECTS OPEN** | Pure-species stoichiometric condensed + ideal gas balance holds (`~1e-16` residual); **however**, `molten_slag` is empty below `2500 K`, 19 interaction constants are `ILLUSTRATIVE_ASSUMPTION`, and `model_form_dT` silently collapses to `0.0 K`. |
| **Cross-model comparison** | **INFORMATIONAL ONLY** | `BM_THERMO_002` compares against `THERMO` (`1730.3 K` vs `1690.2 ± 65 K`); ref sits outside `CI95` and is NOT experimental evidence. |
| **Experimental agreement** | **NOT YET DEMONSTRATED** | Zero active benchmarks have verified primary experimental data; `BM_COMB_001` and `BM_VAC_001` remain `UNVERIFIED_SOURCE`. |
| **Physical-process / hardware readiness** | **`TRL 2`** (unchanged) | Software tests do **not** advance hardware/process TRL. Physical validation requires a safety-reviewed simulant laboratory testbed. |

---

## 5. Mandatory Closure Criteria to Re-Apply for Gate 3 Authorization

`GATE_3_NOT_READY` remains in force until **all** of the following verifiable closure artifacts are committed and independently re-audited:

1. **Close `G22-C1` & `G22-C2` (Phase & Slag Integrity):** Either narrow all repo/code claims explicitly to stoichiometric condensed phases + ideal gas (and fix `uq.py` so inactive solution phases do not emit `model_form_dT = 0.0 K`), **or** replace the phase architecture with traceable external CALPHAD data/assessments.
2. **Close `G22-C3` & `G22-C4` (`C5`, Primary Source Retrieval):** Obtain full PDFs for Delgado & Shafirovich (2013) and MacRobbie et al. (2025); replace every `UNVERIFIED_SOURCE` field with exact page/figure/table citations, resolve the `LMS-1` vs. `JSC-1A` and DSC-TGA/argon vs. vacuum-burn discrepancy on `BM_VAC_001`, and classify `BM_VAC_001` explicitly as `HELD_OUT_VALIDATION`.
3. **Close `G22-H1` & `G22-M2` (Falsification Rigor):** Replace interval-overlap pass/fail in `evaluate_experimental_falsification()` with a strict quadrature-based test (`discrepancy_sigma <= 1.96` + pre-declared engineering tolerance); retain `INFORMATIONAL_ONLY` for benchmarks without empirically defended error bars.
4. **Close `C1`, `C2`, `C3`, and `C4` (Physics Coupling Prerequisites):** Implement composite pellet `k_eff` (`C1`), automated 0D adiabatic equivalence test `|T_end - T_ad_Gate1| <= 10 K` (`C2`), coupled fuel/evaporation depletion & removal of pure-liquid `SiO` boiling (`C3`), and Alcock (1984) vapor-pressure + transition-$\mathrm{Kn}$ + `D_ref`/`delta_c` UQ updates (`C4`).
