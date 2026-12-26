# PHI-LUNA Gate 2.2 — Benchmark Registry & Acceptance Criteria Audit

**Document ID:** `PHI-LUNA-DOC-AUD-007` (Mission 005 — Work Packages 1, 2 & 3)  
**Audit Branch:** `audit/gate2.2-independent-evidence`  
**Reviewed Baseline:** `main` commit `9868a69996965135c0c6e0ec34198559bb97060b` (`v0.3.0` immutable at `441858e`)  
**Principle:** No reference values were modified to force passing results; no failing tests were removed; model-to-model comparison is never labeled experimental validation; known datasets are never labeled genuinely blind.

---

## 1. Complete Benchmark Classification & Evidence Table (WP2)

Exactly **one** primary classification is assigned to each of the 6 registered benchmarks in `benchmarks/`:

| Benchmark ID | Repo `split_role` | **Primary Classification (Gate 2.2)** | Source Verification Status | Physical Observable | Model Output | Independent of Implementation? | Acceptance Basis & Status |
|---|---|---|---|---|---|---|---|
| `BM_REG_001_JSC1A_FERRIC_BIAS` | `REFERENCE_VERIFICATION` | **`SANITY_CHECK`** | Cited (`Ray et al., 2010`, DOI `10.1016/j.jnoncrysol.2010.04.049`) — raw wt% encoded directly in `regolith_compositions.yaml` | `ferric_iron_atom_fraction` (`0.2884 ± 0.015`) | `0.288424` | **No** (computes ratio from repo-encoded `3.41% Fe2O3`, `7.57% FeO`) | `±0.015` is ad hoc around an exact stoichiometric identity (`INFORMATIONAL_ONLY` for validation; useful only as code sanity check) |
| `BM_THERMO_001_FE2O3_AL_JANAF` | `REFERENCE_VERIFICATION` | **`ANALYTICAL_VERIFICATION`** | Cited (`Chase, 1998`, NIST-JANAF 4th Ed.) — `Δ_f H°_298` values encoded in `thermodynamic_species.yaml` | `theoretical_reaction_energy_MJ_per_kg_batch` (`3.9855 ± 0.025 MJ/kg`) | `3.985259 MJ/kg` (exact `-ΔH/m = 3.985466`) | **No** (uses same NIST-JANAF enthalpies encoded in YAML) | Valid internal stoichiometric check; `±0.020` pred / `±0.025` ref tolerance is hardcoded (`±0.6%`), not propagated |
| `BM_THERMO_002_JSC1A_MG26_SHAFIROVICH` | `REFERENCE_VERIFICATION` | **`CROSS_MODEL_COMPARISON`** | Secondary group citation (`White et al., 2011`; `Alvarez et al., 2012`; `Delgado & Shafirovich, 2013`); exact table/page for `1417 °C` not independently re-inspected in full text | `adiabatic_temperature_K` (`1690.15 ± 65.0 K`, from Shafirovich `THERMO` code) | `1730.30 K` nom (`mean=1731.25 K`, `CI95=[1691.84, 1770.67] K`, `model_form_dT=0.0 K`) | **No** — compares PHI-LUNA equilibrium solver vs. another equilibrium code (`THERMO`), NOT experiment | **Not experimental validation.** Passes via interval overlap with arbitrary `±65 K` ref tolerance even though **`1690.15 K` lies outside `CI95`!** (`INFORMATIONAL_ONLY`) |
| `BM_THERM_001_SCHREINER_2016_VACUUM_KEFF` | `REFERENCE_VERIFICATION` | **`SANITY_CHECK`** | Cited (`Schreiner et al., 2016`, *Adv. Space Res.* 57(5), 1209–1222); `0.0022 ± 0.0010` exact table/page not verified | `effective_thermal_conductivity_W_m_K` at `300 K` (`0.0022 ± 0.0010 W/(m·K)`) | `0.003026 W/(m·K)` (`[0.002526, 0.003526]`) | **No** (evaluates `1.561e-3 + 5.426e-11·T³` directly) | **`+37.55%` relative difference** (`0.000826 W/(m·K)`); passes **only** because arbitrary `±0.0005` + `±0.0010` overlap (`1.448σ`). Marked **`INFORMATIONAL_ONLY`** |
| `BM_COMB_001_DELGADO_2013_ARGON_BURN` | `CALIBRATION_SET` | **`EXPERIMENTAL_VALIDATION`** *(deferred; designated calibration set)* | **`UNVERIFIED_SOURCE`** (`Delgado & Shafirovich, 2013`, *Combust. Flame* 160(9), 1876–1882 — paywalled) | `propagation_speed_mm_s` (`1.8 ± 0.5 mm/s`) | Not executed (`DEFERRED_TO_LATER_GATE`) | Intended independent lab data once extracted | **`UNVERIFIED_SOURCE` / `INFORMATIONAL_ONLY`** pending full-paper extraction of geometry, porosity, PSD, ignition, and uncertainty |
| `BM_VAC_001_MACROBBIE_2025_ROUGH_VACUUM` | `BLIND_HOLD_OUT` | **`HELD_OUT_VALIDATION`** *(NOT genuinely blind)* | **`UNVERIFIED_SOURCE`** (`MacRobbie et al., 2025`, *Fuel* 382, 133722 — paywalled) | `measured_reaction_heat_MJ_per_kg_batch` (`0.40 ± 0.12 MJ/kg`) | Not executed (`BLIND_LOCKED`) | Excluded from calibration, **but value is already known to the team** (not truly blind) | **`UNVERIFIED_SOURCE` / `INFORMATIONAL_ONLY`**; suspected `JSC-1A` vs. `LMS-1` and DSC-TGA/Ar vs. vacuum-burn discrepancy |

*(Note: Gate 2 analytical conduction, analytical radiation, and MMS tests live in `tests/test_thermal_gate2.py` and `tests/test_gate2_1_audit.py` — those are `ANALYTICAL_VERIFICATION` and `NUMERICAL_VERIFICATION`, outside the `benchmarks/` YAML registry.)*

---

## 2. Work Package 1 — Provenance Audit of `BM_VAC_001` & `BM_COMB_001`

### 2.1 `BM_VAC_001` (`MacRobbie, Wang, Hickey, & Wen, 2025`, *Fuel* 382, 133722)
- **Access status:** Paywalled on ScienceDirect (`doi:10.1016/j.fuel.2024.133722`). Full text, tables, figures, and supplementary files could **not** be inspected in this session.
- **Discrepancies identified from bibliographic/abstract web snippets:**
  1. **Feedstock mismatch:** The repository YAML specifies `feedstock_id: "LMS_1_EXOLITH_MARE"`, whereas available external snippets for MacRobbie et al. (2025) consistently identify **`JSC-1A`** lunar mare simulant combined with micro-Mg and ball-milled simulant nanoparticles.
  2. **Atmosphere / measurement-metric ambiguity:** The YAML frames `0.40 ± 0.12 MJ/kg` (`400 J/g`) as a rough-vacuum (`150 Pa`, `<200 Pa`) combustion reaction heat. External snippets indicate the study also performs **DSC-TGA under controlled argon** (referencing argon flow) alongside combustion tests; whether `400 J/g` comes from DSC-TGA under argon or a rough-vacuum burn — and what exact calorimetry metric it reports — **cannot be confirmed without the full paper**.
  3. **Missing provenance fields:** Exact page, figure, table, sample mass/geometry, compaction density, milling PSD, and experimental uncertainty for `0.40 ± 0.12 MJ/kg` are all **unverified**.
  4. **Blindness terminology:** Calling this dataset "genuinely blind" is inaccurate because `400 J/g` is already known and cited in repository docs. Its accurate Gate 2.2 classification is **`HELD_OUT_VALIDATION`** (reserved out-of-calibration for Gate 4).
- **Audit disposition:** All numeric reference fields left unchanged in YAML (no fabrication, no altering values); YAML `notes` updated to mark **`UNVERIFIED_SOURCE`** and document every open discrepancy.

### 2.2 `BM_COMB_001` (`Delgado & Shafirovich, 2013`, *Combust. Flame* 160(9), 1876–1882)
- **Access status:** Paywalled on ScienceDirect (`doi:10.1016/j.combustflame.2013.03.021`). Full text could **not** be inspected in this session.
- **Verification table for every numeric field in YAML:**

| YAML Field | Stored Value | Unit | Verification Status | Exact Page / Fig. / Table | Notes |
|---|---|---|---|---|---|
| `feedstock_id` | `JSC_1A_SHAFIROVICH_2011` | — | Partially corroborated (JSC-1A confirmed by title/abstract) | Abstract | Exact oxide assay table in Delgado (2013) not inspected |
| `reducer` / `fuel_wt_pct` | `Mg` / `20.0` | wt% | Partially corroborated (13–26 wt% Mg sweep mentioned) | Abstract/snippets | Exact 20 wt% run conditions unverified |
| `initial_temperature_K` | `298.15` | K | Inferred (ambient lab assumption) | Missing | Exact room-temperature record not inspected |
| `pressure_Pa` / `atmosphere` | `101325.0` / `Ar` | Pa | Corroborated qualitatively (Ar atmosphere) | Abstract/snippets | Exact vessel pressure & purge flow unverified |
| `value` (`propagation_speed_mm_s`) | `1.8` | mm/s | **`UNVERIFIED_SOURCE`** | **Missing** | Snippets mention ~1.5–2.0 mm/s generally; exact `1.8 mm/s` run unverified |
| `uncertainty_or_tolerance_95` | `0.5` | mm/s | **`UNVERIFIED_SOURCE`** | **Missing** | No primary error-bar source located |
| Pellet geometry / porosity / PSD / ignition | *(Absent)* | — | **Missing** | **Missing** | Required before Gate 3 calibration (`C5`) |

- **Audit disposition:** Marked **`UNVERIFIED_SOURCE`** pending full-paper retrieval; no calibration permitted until extracted.

---

## 3. Work Package 3 — Acceptance Criteria & Interval-Overlap Integrity Audit

### 3.1 Structural Defect in `evaluate_experimental_falsification()` (`G22-H1`)
Inspected [`src/phi_luna/governance.py`](../src/phi_luna/governance.py), lines 113–171.

The function computes a quadrature-based `discrepancy_sigma`:
```python
combined_half_95 = (pred_half**2 + measured_uncertainty_95**2) ** 0.5
sigma_est = max(combined_half_95 / 1.96, 1.0e-12)
discrepancy_sigma = abs(predicted_mean - measured_value) / sigma_est
```
**However**, the pass/fail decision does **not** test `discrepancy_sigma <= 1.96`. Instead, it checks **interval overlap** (lines 139–141):
```python
intervals_overlap = (predicted_lower_95 <= meas_high) and (meas_low <= predicted_upper_95)
model_falsified = not intervals_overlap
```
- **Mathematical consequence:** Interval overlap passes whenever `|pred_mean - meas| <= pred_half + meas_u95`, which is **wider than the true combined 95% interval** $\sqrt{\text{pred\_half}^2 + \text{meas\_u95}^2}$ by up to **$\sqrt{2} = 1.414\times$** (equal uncertainties) — allowing discrepancies up to **`2.772σ`** (`p < 0.006`) to **pass silently**!
- **Direct Python reproduction (executed in Mission 005):**
  - Synthetic test (`pred = 10.0 ± 1.0`, `meas = 12.0 ± 1.0`): `discrepancy_sigma = 2.772` (**well above `1.96σ`!**) → **`model_falsified = False`**.
  - Active `BM_THERM_001` (`pred = 0.003026 ± 0.0005`, `meas = 0.0022 ± 0.0010`): `sum_half = 0.001500` vs. `quadrature_95 = 0.001118` (**`1.342×` looser**), passing despite a **`+37.55%` relative error** (`discrepancy_sigma = 1.448`).
- **Additional incentive hazard:** Broadening either `pred_half` (e.g., from wide parameter ranges) or `measured_uncertainty_95` makes falsification *easier to evade*, contradicting scientific falsifiability.

### 3.2 Benchmark-by-Benchmark Threshold Integrity
- **`BM_THERM_001`:** `+37.55%` relative difference passes solely due to overlapping hardcoded tolerances (`±0.0005`, `±0.0010`) → **`INFORMATIONAL_ONLY`**.
- **`BM_THERMO_002`:** Reference value `1690.15 K` is **`1.69 K` outside** the model's predicted 95% CI `[1691.84, 1770.67] K`, and `model_form_dT` is silently `0.0 K` (see [`docs/thermodynamic-phase-audit.md`](thermodynamic-phase-audit.md)). Passes only via overlap with an arbitrary `±65.0 K` reference tolerance → **`INFORMATIONAL_ONLY`**.
- **`BM_REG_001`:** Exact algebraic check (`0.288424` vs. `0.2884`) with hardcoded `±0.015` tolerance → sanity check only (`INFORMATIONAL_ONLY` as a validation metric).
- **`BM_THERMO_001_FE2O3_AL_JANAF`:** Tight `±0.025 MJ/kg` (`±0.6%`) analytical enthalpy identity check (`3.985259` vs. `3.9855`, diff `-0.000241 MJ/kg`) — acceptable as an `ANALYTICAL_VERIFICATION` threshold (still not empirical uncertainty).
- **`BM_COMB_001` & `BM_VAC_001`:** Reference uncertainties (`±0.5 mm/s`, `±0.12 MJ/kg`) are `UNVERIFIED_SOURCE` → **`INFORMATIONAL_ONLY`** until verified from primary papers.

### 3.3 Required Pre-Run Acceptance Criterion Upgrade (Before Gate 3/4)
1. Replace raw interval overlap in `evaluate_experimental_falsification()` with a strict quadrature-based test (`discrepancy_sigma <= 1.96`, or an explicitly declared two-tailed significance level `α`) **plus** a maximum allowable relative/absolute engineering tolerance declared *before* running the benchmark.
2. Report parameter uncertainty, calibration uncertainty, numerical uncertainty, and model-form uncertainty separately — never silently substituting `0.0 K` when solution phases are inactive.
