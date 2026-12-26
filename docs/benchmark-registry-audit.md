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
| `BM_VAC_001_MACROBBIE_2025_ROUGH_VACUUM` | `BLIND_HOLD_OUT` | **`HELD_OUT_VALIDATION`** *(NOT genuinely blind)* | **Verified (full PDF inspected)** — `MacRobbie et al. (2025)`, *Fuel* 382, 133722 (open access CC BY-NC 4.0) | DSC-TGA in Ar: `~400 J/g` (Table 2: `355–405 J/g` at 20% Mg, **no ± reported**); Vacuum `<200 Pa` burn speeds (Table 4: `2.3 ± 0.2`, `2.4 ± 0.2`, `2.8 ± 0.2 mm/s`) & ignition outcomes (Sec. 3.2.2) | Not executed (`BLIND_LOCKED`) | Excluded from calibration, **but values are already known to the team** (not truly blind) | **Corrected in Gate 2.2 post-audit:** `JSC-1A` (not `LMS-1`), Ar DSC-TGA labeled explicitly, `±0.12` removed, vacuum burn speeds & ignition outcomes added |

*(Note: Gate 2 analytical conduction, analytical radiation, and MMS tests live in `tests/test_thermal_gate2.py` and `tests/test_gate2_1_audit.py` — those are `ANALYTICAL_VERIFICATION` and `NUMERICAL_VERIFICATION`, outside the `benchmarks/` YAML registry.)*

---

## 2. Work Package 1 — Provenance Audit of `BM_VAC_001` & `BM_COMB_001`

### 2.1 `BM_VAC_001` (`MacRobbie, Wang, Hickey, & Wen, 2025`, *Fuel* 382, 133722)
- **Access status:** **VERIFIED from open-access full-text PDF** (CC BY-NC 4.0, `doi:10.1016/j.fuel.2024.133722`, supplied directly in review).
- **Corrections applied against the full PDF:**
  1. **Feedstock corrected:** **`JSC-1A`** (Table 1, p. 2 — registered as `JSC_1A_MACROBBIE_2025`), NOT `LMS-1`.
  2. **Chamber pressure clarified:** Residual air pumped **below `200 Pa`** in a `0.5 ft³` stainless steel chamber (`1` test at `80 Pa` with no noticeable difference; Section 2.2, p. 3).
  3. **`~400 J/g` metric corrected & `±0.12` removed:** Measured via **DSC-TGA under `200 mL/min` argon** (Netzsch STA 449 F1, RT→`1200 °C` at `20 °C/min`; Section 2.2 p. 3, Section 3.1.3 pp. 4–5, Table 2 p. 4), **NOT** vacuum combustion. Exact Table 2 values for `20% Mg`: `355` (`0 h`), `384` (`2 h`), `398` (`5 h`), `405` (`10 h`) `J/g`. **No uncertainty bar is reported**, so the fabricated/unsupported `±0.12 MJ/kg` was removed.
  4. **Held-out vacuum burn speeds & ignition outcomes added (Section 3.2.2 p. 6, Table 4 p. 7, Section 3.2.4 pp. 8–9):**
     - `20% Mg, 5 h BM` vacuum optical: **`2.3 ± 0.2 mm/s`**; thermal (2-color pyrometry) vertical: **`2.4 ± 0.2 mm/s`**; local spinning wave: **`~6.4 mm/s`** (Fig. 8D, p. 9).
     - `20% Mg, 10 h BM` vacuum optical: **`2.8 ± 0.2 mm/s`**.
     - Peak reaction-front temperature (`20% Mg, 5 h BM`, vacuum): **`~1450 °C`** (post-flame `~1100 °C`, Fig. 8B–C; Conclusions p. 10 notes "near 1400 °C").
     - Note: Abstract's `5.9 mm/s` refers to open-air thermal test (`30% Mg, 5 h BM`, Table 4), NOT vacuum.
     - Ignition outcomes (`<200 Pa`, `2 s` at `4.75 W` 532 nm laser): `0 h` & `2 h BM` (all Mg) **did not ignite**; `20% Mg, 5 h/10 h BM` **ignited (steady deflagration)**; `30%/40% Mg, 5 h/10 h BM` **exploded (incomplete reaction)**; ignition delay `~2–3×` open air (Table 3, p. 6).
  5. **Blindness terminology:** Reclassified as **`HELD_OUT_VALIDATION`** (excluded from calibration, but NOT genuinely blind because the values are known to the team).
- **Also noted (cross-check only, does NOT verify `BM_COMB_001`):** MacRobbie p. 2 cites White et al. (2011) [23] as reporting `0.16–0.18 cm/s` (`1.6–1.8 mm/s`) and calculated `T_ad = 1417 °C`, and Alvarez et al. (2013) [24] as measuring `1297 °C` (`23 wt% Mg`). `BM_COMB_001` (`Delgado & Shafirovich, 2013`) itself remains strictly **`UNVERIFIED_SOURCE`**.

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
