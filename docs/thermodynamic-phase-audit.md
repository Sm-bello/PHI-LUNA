# PHI-LUNA Gate 2.2 — Thermodynamic Phase & Slag Integrity Audit

**Document ID:** `PHI-LUNA-DOC-AUD-008` (Mission 005 — Work Package 4)  
**Audit Branch:** `audit/gate2.2-independent-evidence`  
**Reviewed Baseline:** `main` commit `9868a69996965135c0c6e0ec34198559bb97060b` (`v0.3.0` immutable at `441858e`)  
**Scope:** Investigation of `molten_slag` / `metal_alloy` phase architecture, empty-slag behavior up to `2300 K`, interaction parameter provenance, and downstream UQ impact. **No code or thermodynamic parameters modified.**

---

## Executive Finding (WP4)

> **CRITICAL DEFECT (`G22-C1`):** In `NistCalphadBackend`, the declared `molten_slag` solution phase **remains completely empty (`0.0000 kg`) up to `2300 K`** across all representative lunar regolith thermite mixtures (`Apollo 11 + 20% Al`, `JSC-1A + 26% Mg`, `Apollo 16 + 18% Al`). When it finally appears at `2500 K` in the aluminothermic runs, it contains **only a single pure endmember (`Al2O3(slag)`)**, yielding identically zero mixing entropy and zero excess Gibbs energy (`G_ex = 0`).
>
> **CRITICAL DEFECT (`G22-C2`):** All **11** pairwise slag interaction parameters (`SLAG_PAIR_INTERACTIONS_J_MOL`) and all **8** pairwise alloy interaction parameters (`ALLOY_PAIR_INTERACTIONS_J_MOL`) have **no traceable publication or database citation anywhere in the repository**. They must be classified as **`ILLUSTRATIVE_ASSUMPTION`**, not CALPHAD-assessed parameters.
>
> **Consequence:** PHI-LUNA must **NOT** claim to be "CALPHAD-validated" or to model a validated non-ideal molten silicate slag. Furthermore, `uq.py` silently reports **`model_form_discrepancy_abs = 0.0 K`** on realistic room-temperature regolith burns (`BM_THERMO_002`, `Apollo 11 + 20% Al`), falsely implying zero slag/alloy model-form uncertainty.

---

## 1. Phase Declarations & Architectural Routing Audit

Inspected source: [`src/phi_luna/thermo/nist_calphad_backend.py`](../src/phi_luna/thermo/nist_calphad_backend.py) and [`data/reference/thermodynamic_species.yaml`](../data/reference/thermodynamic_species.yaml).

### 1.1 Declared Solution Phases
Both solution phases **are** declared and passed to `_solve_tp()` when `include_molten_solutions=True`:
- **`molten_slag`** (`SubregularMoltenSlagPhase`, lines 248–308): `['SiO2(slag)', 'TiO2(slag)', 'Al2O3(slag)', 'FeO(slag)', 'MgO(slag)', 'CaO(slag)', 'Na2O(slag)']` (7 binary oxide endmembers only).
- **`metal_alloy`** (`SubregularMetalAlloyPhase`, lines 311–373): `['Al(alloy)', 'Mg(alloy)', 'Fe(alloy)', 'Si(alloy)', 'Ti(alloy)', 'Na(alloy)', 'Ca(alloy)']` (7 elemental metallic endmembers only).

### 1.2 Misrouted Complex Liquid Species (Lines 457–474)
When `_load_phase_species_cached()` loads entries with `phase_group in ("mineral_solid", "intermetallic_solid")` and `T_melt_K is not None`, it appends their liquid polymorphs (`is_liquid_endmember=True`) directly into **`solid_phase`** as pure stoichiometric separate phases — completely **outside** `molten_slag` and `metal_alloy`.

All **16** liquid endmembers routed into `solid_phase`:
- Intermetallic liquids (4): `Mg2Si(l)`, `FeSi(l)`, `FeSi2(l)`, `FeTi(l)`
- Complex/intermediate oxide & silicate liquids (12): `Ti2O3(l)`, `Fe3O4(l)`, `FeTiO3(l)`, `Mg2SiO4(l)`, `MgSiO3(l)`, `MgAl2O4(l)`, `CaAl2Si2O8(l)`, `CaSiO3(l)`, `CaMgSi2O6(l)`, `CaAl2O4(l)`, `Fe2SiO4(l)`, `Al6Si2O13(l)`

---

## 2. Root-Cause Diagnosis: Why `molten_slag` Stays Empty Up to `2300 K`

Three compounding defects prevent multi-component molten silicate slag formation:

1. **Pure stoichiometric complex liquids undercut unmixed binary oxides in Step 1 (Two-Phase Simplex LP, line 841):**  
   The initial LP ignores ideal mixing entropy ($G_{\mathrm{id}}$) and excess mixing energy ($G_{\mathrm{ex}}$) entirely. Because formation of ternary/binary silicate liquids from pure binary oxide liquids is strongly exothermic, pure mineral liquids always defeat separate binary slag endmembers in the LP.
2. **Missing incipient slag seed in Step 2 (lines 873–894):**  
   The damped successive LP refinement updates `c_eff[sl_slag]` **only if** `np.sum(n_curr[sl_slag]) > 1.0e-12` (line 876). Because Step 1 puts zero moles in `molten_slag`, `c_eff[sl_slag]` is never shifted by mixing entropy or excess chemical potentials. By contrast, `sl_alloy` has an `elif n_al > 0 and T >= 1450.0:` incipient seed block (lines 889–893); `sl_slag` has **no** equivalent seed.
3. **Thermodynamic double-representation inconsistency (pure mineral liquids vs. oxide solution):**  
   Even if ideal + excess mixing were included, 7 of the 9 major lunar mineral liquids still undercut the mixed binary oxide slag at `2300 K` using the current (unvalidated) `SLAG_PAIR_INTERACTIONS_J_MOL` values.

### 2.1 Quantitative Gibbs Comparison at `T = 2300 K` (`mineral(l) - sum_ox(slag)`)

Direct diagnostic evaluation at `T = 2300.0 K`, `R = 8.314462618 J/(mol·K)` (`kJ/mol` per mole of mineral):

| Mineral Liquid | Oxide Decomposition | `pure_dG` (`kJ/mol`) | `G_id` (`kJ/mol`) | `G_ex` (`kJ/mol`) | `mixed_dG` (`kJ/mol`) | Thermodynamically Favored |
|---|---|---:|---:|---:|---:|---|
| `CaAl2Si2O8(l)` | `CaO + Al2O3 + 2 SiO2` | `-222.6` | `-79.5` | `-46.5` | `-96.6` | `MINERAL` (pure phase wins) |
| `Mg2SiO4(l)` | `2 MgO + SiO2` | `-102.7` | `-36.5` | `-28.0` | `-38.2` | `MINERAL` (pure phase wins) |
| `MgSiO3(l)` | `MgO + SiO2` | `-68.2` | `-26.5` | `-21.0` | `-20.7` | `MINERAL` (pure phase wins) |
| `MgAl2O4(l)` | `MgO + Al2O3` | `-47.6` | `-26.5` | `-14.0` | `-7.1` | `MINERAL` (pure phase wins) |
| `CaSiO3(l)` | `CaO + SiO2` | `-125.6` | `-26.5` | `-32.5` | `-66.6` | `MINERAL` (pure phase wins) |
| `CaMgSi2O6(l)` | `CaO + MgO + 2 SiO2` | `-237.4` | `-79.5` | `-53.5` | `-104.3` | `MINERAL` (pure phase wins) |
| `CaAl2O4(l)` | `CaO + Al2O3` | `-123.3` | `-26.5` | `-18.0` | `-78.8` | `MINERAL` (pure phase wins) |
| `Fe2SiO4(l)` | `2 FeO + SiO2` | `-25.1` | `-36.5` | `-12.0` | **`+23.4`** | **`MIXED_SLAG` (missed — no seed!)** |
| `FeTiO3(l)` | `FeO + TiO2` | `-4.0` | `-26.5` | `-11.0` | **`+33.5`** | **`MIXED_SLAG` (missed — no seed!)** |

*Note:* Even for `Fe2SiO4(l)` and `FeTiO3(l)` where mixed slag would win at `2300 K`, the solver misses the mixed phase because `sl_slag` is never seeded when empty.

---

## 3. Isothermal Equilibrium Sweeps (`101 325 Pa`, Pure `NistCalphadBackend`)

| `T` (K) | `Apollo 11 + 20% Al` Slag (`kg`) / Species | `Apollo 11 + 20% Al` Alloy (`kg`) | `JSC-1A + 26% Mg` Slag (`kg`) | `JSC-1A + 26% Mg` Alloy (`kg`) | `Apollo 16 + 18% Al` Slag (`kg`) / Species | `Apollo 16 + 18% Al` Alloy (`kg`) |
|---:|---|---:|---:|---:|---|---:|
| 1500 | `0.0000` `[]` | `0.0000` | `0.0000` | `0.0000` | `0.0000` `[]` | `0.0000` |
| 1700 | `0.0000` `[]` | `0.0235` | `0.0000` | `0.0517` | `0.0000` `[]` | `0.0949` |
| 1900 | `0.0000` `[]` | `0.0718` | `0.0000` | `0.0847` | `0.0000` `[]` | `0.1125` |
| 2100 | `0.0000` `[]` | `0.0718` | `0.0000` | `0.0847` | `0.0000` `[]` | `0.1125` |
| 2300 | `0.0000` `[]` | `0.0325` | `0.0000` | `0.0000` | `0.0000` `[]` | `0.0704` |
| 2500 | `0.2717` `['Al2O3(slag)']` | `0.0000` | `0.0000` | `0.0000` | `0.3299` `['Al2O3(slag)']` | `0.0379` |
| 2700 | `0.3119` `['Al2O3(slag)']` | `0.0000` | `0.0000` | `0.0654` | `0.2610` `['Al2O3(slag)']` | `0.0000` |
| 3000 | `0.2259` `['Al2O3(slag)']` | `0.0960` | `0.0000` | `0.0654` | `0.2276` `['Al2O3(slag)']` | `0.0350` |

**Interpretation:** Zero multi-component slag mixing occurs anywhere in `1500–3000 K` for any of these three canonical feedstocks. Above `2327 K` (`T_melt` of `Al2O3`), pure liquid alumina enters `molten_slag` alone — where $x_{\mathrm{Al_2O_3}} = 1$, so $\ln x = 0$ and $\mu^{\mathrm{ex}} = 0$.

---

## 4. Interaction Parameter Provenance Audit

Lines 165–188 of [`src/phi_luna/thermo/nist_calphad_backend.py`](../src/phi_luna/thermo/nist_calphad_backend.py).

**Mathematical formulation check:** `_base_mu_ex()` (lines 279–285, 342–348) implements a **symmetric regular solution** model ($G^{\mathrm{ex}} = \frac{1}{2}\sum_{i,j} W_{ij} x_i x_j = \sum_{i<j} W_{ij} x_i x_j$, constant $W_{ij}$ independent of composition/temperature), multiplied by an unreferenced logistic activation factor `_melt_activation_factor(T)` (`T_glass = 1050 K, width = 120 K` for slag; `950 K, 100 K` for alloy). Calling this "subregular" is technically imprecise — a subregular (Margules / Redlich–Kister $L_1$) model is asymmetric in $x_i, x_j$.

### 4.1 `SLAG_PAIR_INTERACTIONS_J_MOL` (11 Pairs)

| Oxide Pair `(a, b)` | Value (`J/mol`) | Source Publication / Database | Temp. Range | Comp. Range | Convention / Units | Provenance Classification |
|---|---:|---|---|---|---|---|
| `("CaO", "SiO2")` | `-65 000.0` | **None cited** | Unspecified | Unspecified | Symmetric $W_{ij}$, `J/mol` | **`ILLUSTRATIVE_ASSUMPTION`** |
| `("MgO", "SiO2")` | `-42 000.0` | **None cited** | Unspecified | Unspecified | Symmetric $W_{ij}$, `J/mol` | **`ILLUSTRATIVE_ASSUMPTION`** |
| `("FeO", "SiO2")` | `-18 000.0` | **None cited** | Unspecified | Unspecified | Symmetric $W_{ij}$, `J/mol` | **`ILLUSTRATIVE_ASSUMPTION`** |
| `("Na2O", "SiO2")` | `-95 000.0` | **None cited** | Unspecified | Unspecified | Symmetric $W_{ij}$, `J/mol` | **`ILLUSTRATIVE_ASSUMPTION`** |
| `("CaO", "Al2O3")` | `-36 000.0` | **None cited** | Unspecified | Unspecified | Symmetric $W_{ij}$, `J/mol` | **`ILLUSTRATIVE_ASSUMPTION`** |
| `("MgO", "Al2O3")` | `-28 000.0` | **None cited** | Unspecified | Unspecified | Symmetric $W_{ij}$, `J/mol` | **`ILLUSTRATIVE_ASSUMPTION`** |
| `("FeO", "Al2O3")` | `-14 000.0` | **None cited** | Unspecified | Unspecified | Symmetric $W_{ij}$, `J/mol` | **`ILLUSTRATIVE_ASSUMPTION`** |
| `("Al2O3", "SiO2")` | `-10 000.0` | **None cited** | Unspecified | Unspecified | Symmetric $W_{ij}$, `J/mol` | **`ILLUSTRATIVE_ASSUMPTION`** |
| `("FeO", "TiO2")` | `-22 000.0` | **None cited** | Unspecified | Unspecified | Symmetric $W_{ij}$, `J/mol` | **`ILLUSTRATIVE_ASSUMPTION`** |
| `("CaO", "TiO2")` | `-34 000.0` | **None cited** | Unspecified | Unspecified | Symmetric $W_{ij}$, `J/mol` | **`ILLUSTRATIVE_ASSUMPTION`** |
| `("MgO", "TiO2")` | `-24 000.0` | **None cited** | Unspecified | Unspecified | Symmetric $W_{ij}$, `J/mol` | **`ILLUSTRATIVE_ASSUMPTION`** |

### 4.2 `ALLOY_PAIR_INTERACTIONS_J_MOL` (8 Pairs)

| Metal Pair `(a, b)` | Value (`J/mol`) | Source Publication / Database | Temp. Range | Comp. Range | Convention / Units | Provenance Classification |
|---|---:|---|---|---|---|---|
| `("Fe", "Si")` | `-78 000.0` | **None cited** | Unspecified | Unspecified | Symmetric $W_{ij}$, `J/mol` | **`ILLUSTRATIVE_ASSUMPTION`** |
| `("Fe", "Ti")` | `-42 000.0` | **None cited** | Unspecified | Unspecified | Symmetric $W_{ij}$, `J/mol` | **`ILLUSTRATIVE_ASSUMPTION`** |
| `("Fe", "Al")` | `-36 000.0` | **None cited** | Unspecified | Unspecified | Symmetric $W_{ij}$, `J/mol` | **`ILLUSTRATIVE_ASSUMPTION`** |
| `("Ti", "Si")` | `-85 000.0` | **None cited** | Unspecified | Unspecified | Symmetric $W_{ij}$, `J/mol` | **`ILLUSTRATIVE_ASSUMPTION`** |
| `("Ti", "Al")` | `-55 000.0` | **None cited** | Unspecified | Unspecified | Symmetric $W_{ij}$, `J/mol` | **`ILLUSTRATIVE_ASSUMPTION`** |
| `("Mg", "Si")` | `-48 000.0` | **None cited** | Unspecified | Unspecified | Symmetric $W_{ij}$, `J/mol` | **`ILLUSTRATIVE_ASSUMPTION`** |
| `("Mg", "Al")` | `-10 000.0` | **None cited** | Unspecified | Unspecified | Symmetric $W_{ij}$, `J/mol` | **`ILLUSTRATIVE_ASSUMPTION`** |
| `("Al", "Si")` | `-9 000.0` | **None cited** | Unspecified | Unspecified | Symmetric $W_{ij}$, `J/mol` | **`ILLUSTRATIVE_ASSUMPTION`** |

*(Also note: the thermodynamic database itself in `data/reference/thermodynamic_species.yaml` cites NIST-JANAF 1998, Robie & Hemingway 1995, and Barin 1995 for pure species — those pure-species tables are traceable to standard references, unlike the 19 pairwise interaction constants above.)*

---

## 5. Silent Collapse of `model_form_discrepancy_abs` in `uq.py`

In [`src/phi_luna/uq.py`](../src/phi_luna/uq.py) (lines 105–121), model-form uncertainty is estimated as `abs(T_non_ideal - T_ideal)`. Direct checks at `298.15 K`, `101 325 Pa`:
- **`BM_THERMO_002` (`JSC_1A_SHAFIROVICH_2011 + 26% Mg`):** `T_non_ideal = T_ideal = 1730.3042 K`, `slag = {}`, `alloy = {'Si(alloy)': 3.0141}` (single component!) → **`model_form_dT = 0.0000 K`**.
- **`Apollo 11 + 20% Al`:** `T_non_ideal = T_ideal = 1676.7878 K`, `slag = {}`, `alloy = {}` → **`model_form_dT = 0.0 K`**.

Because the solution phases are inactive or single-component in realistic regolith thermite burns, `model_form_discrepancy_abs` silently reports `0.0 K` — failing to represent the true epistemic discrepancy between stoichiometric condensed phases and a real non-ideal silicate melt (typically tens to >100 K).

---

## 6. Recommendation

**Narrow the non-ideal slag claim immediately; do NOT attempt ad-hoc parameter tuning.**

1. **Remove / narrow claims** in documentation and code docstrings that describe `NistCalphadBackend` as "CALPHAD-validated" or as modeling a validated non-ideal molten silicate slag. State accurately that **active Gate 1 equilibrium results operate on stoichiometric condensed mineral/oxide/intermetallic phases + ideal gas**, with an illustrative (currently inactive below `2500 K`) regular-solution scaffold.
2. **Do not invent or adjust `W_ij` values** just to force `molten_slag` to populate.
3. **Architectural fix path (separate post-audit task before claiming slag modeling):** Either (a) integrate an external validated CALPHAD assessment (`FactSage FToxid` / `Thermo-Calc TCOX` lookup tables or published open `.tdb` assessments via `pycalphad`), OR (b) cleanly separate pure solid minerals from a single internally consistent liquid silicate model with traceable Redlich–Kister / MQM parameters and an incipient slag seed.
4. **Update `uq.py`:** Never display `model_form_dT = 0.0 K` as "zero model-form uncertainty" when `molten_slag` is empty; emit an explicit warning or assign a literature-grounded minimum structural uncertainty bound.

## 7. Closure Status (Post-Audit Fix)

**Implemented on `main`:** Option 1 executed — the unsupported non-ideal slag claim has been **dropped**:
- `NistCalphadBackend` now defaults to `include_molten_solutions=False`, `slag_non_ideality_scale=0.0`, `alloy_non_ideality_scale=0.0`, reporting `backend_name = "nist_stoichiometric_condensed"` with honest `model_description` (`"Disabled (... no validated slag model)"`).
- The 19 unreferenced pairwise constants remain marked `ILLUSTRATIVE_ASSUMPTION` and disabled by default (retained solely for opt-in mathematical Gibbs-Duhem verification).
- `uq.py` now reports `model_form_status = "NOT_EVALUATED_NO_VALIDATED_SLAG_MODEL"` with an explicit note clarifying that `0.0 K` does **not** mean zero structural uncertainty.
