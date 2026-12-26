# PHI-LUNA Mission 004 — Independent Physics Review & Gate 3 Authorization

**Document ID:** `PHI-LUNA-DOC-REV-006`  
**Reviewed Baseline:** Commit `73e2e4a` (Gate 2.1 closure on `main`)  
**Immutable Release Baseline:** `v0.3.0` (`441858e`, preserved unchanged)  
**Scope:** Independent scientific audit of Gates 1, 2, and 2.1 — **no Gate 3 code implemented, no existing benchmarks or tags altered.**  
**Software Maturity / Hardware TRL (Unchanged):** Software `VERIFIED` (Gates 0–2.1, TRL 3 eq.) | Physical Process / Hardware **`TRL 2`**

---

## Executive Decision

> ### Final Authorization Verdict: **`GATE_3_AUTHORIZED_WITH_CONDITIONS`**
>
> **Evidence supporting this decision:**
> - **Why not `GATE_3_NOT_READY`:** The numerical foundations of both decoupled engines are mathematically verified and conservation-closed: Gate 1 solves exact multi-phase Gibbs equilibrium (elemental residual `~1e-16`, `3/3` active benchmarks passing) and Gate 2.1 passes nonlinear MMS spatial/temporal convergence (`p_x = 1.90–2.01`, `p_t = 1.97–2.00` CN / `0.99–1.00` BE), datum-independent energy reconstruction (`rtol < 1e-6`), zero pore/surface radiation double counting, `P_{v,j}` vs. `P_tot` separation, and exact finite-inventory depletion (`31/31` automated tests passing).
> - **Why not unconditional `GATE_3_AUTHORIZED`:** Three **Critical/High** physics-to-benchmark mismatch risks would corrupt any macro-kinetic calibration against `BM_COMB_001` (`Delgado & Shafirovich, 2013`, compressed `JSC-1A + Mg` pellet in `1 atm Ar`) if Gate 3 were launched naively on current defaults: (1) loose vacuum regolith `k_eff(T)` omits interstitial `Ar` gas and metallic `Mg`/`Al` filler conduction (`10–100×` error at `300 K`), (2) coupling reaction enthalpy without a single consistent enthalpy datum risks double counting `ΔC_p` and latent heats, and (3) `BM_COMB_001` and `BM_VAC_001` still require full-paper extraction of exact pellet geometry, packing density, ignition protocol, and measurement uncertainties before fitting parameters.

Gate 3 **may proceed** only after satisfying the **5 Mandatory Entry Conditions (`C1`–`C5`)** in Section 7.

---

## 1. Findings Register (Ranked by Severity)

| ID | Severity | Axis | Finding Summary | Impact on Gate 3 Calibration / Prediction |
|---|---|---|---|---|
| **REV-C1** | **Critical** | Thermal Properties | `SchreinerRegolithProperties` represents **loose dry vacuum soil** ($k_{\mathrm{cond},0} = 1.561\times 10^{-3}\text{ W/(m}\cdot\text{K)}$), lacking **interstitial gas conduction** ($k_{\mathrm{Ar}} \approx 0.018\text{–}0.068\text{ W/(m}\cdot\text{K)}$) and **metallic fuel powder conduction** ($k_{\mathrm{Mg}} \approx 156\text{ W/(m}\cdot\text{K)}$ at 20–26 wt%). | Preheating ahead of the SHS front in `BM_COMB_001` (`1 atm Ar` compressed pellet) would be mispredicted by **$10\times\text{–}100\times$**, forcing fitted kinetic parameters $(A_k, E_{a,k})$ to absorb massive thermal-conductivity error. |
| **REV-C2** | **Critical** | Coupling / Energy | Gate 1 reports both $\Delta_r H^\circ_{298}$ and full $H_{\mathrm{eq}}(T)$, while Gate 2.1 integrates $\rho c_p(T)\,\partial T/\partial t$. No single coupled enthalpy convention is enforced yet. | Adding `q_src = rho * (-Delta_r H_eq(T)) * d(eta)/dt` onto `rho * c_p(T) * dT/dt` alongside separate latent heats **double counts** sensible $\Delta c_p$ and fusion enthalpy. |
| **REV-H1** | **High** | Evaporation / Inventory | Static `initial_inventory_kg_m2` in `evaporation.py` is uncoupled from chemical reaction consumption of `Mg`/`Al`, and `activity_fraction = 1.0` ignores alloy/slag activity depression $\gamma_j(T, \mathbf{x})$ and native $\mathrm{Al_2O_3}$/$\mathrm{MgO}$ passivation shells. | Over-predicts free metal available for evaporation as reaction proceeds and cannot represent reduced vapor pressure of dissolved alloy species. |
| **REV-H2** | **High** | Evaporation Thermodynamics | `SiO` is modeled as a pure evaporating liquid ($T_b = 2153\text{ K}$, $\Delta h_{\mathrm{vap}} = 326\text{ kJ/mol}$). In reality, condensed bulk `SiO` disproportionates ($2\mathrm{SiO} \to \mathrm{Si + SiO_2}$); `SiO(g)` pressure is governed by $\mathrm{Si(s/l) + SiO_2(s/l) \rightleftharpoons 2\,SiO(g)}$ (Schnurre et al., 2004). | Pure-liquid boiling equation is physically invalid for `SiO(g)` generation from lunar silicates. |
| **REV-H3** | **High** | Benchmark Fidelity | Current YAML specs for `BM_COMB_001` and `BM_VAC_001` capture primary observables (`1.8 ± 0.5 mm/s`, `0.40 ± 0.12 MJ/kg`) but lack full-paper details: pellet diameter/height, compaction pressure/green porosity, particle size distribution, thermocouple location/error, and exact gas/vacuum pumping rate. | Prevents defensible 1D/radial heat-loss boundary setup and honest calibration vs. validation error attribution until extracted from archival full texts. |
| **REV-M1** | **Medium** | Evaporation Thermodynamics | Constant-$\Delta h_{\mathrm{vap}}$ Clausius–Clapeyron omits $\Delta h_{\mathrm{fus}}$ and $\Delta C_p(T)$. Diagnostic comparison vs. Alcock et al. (1984) shows **`2.37×`** error for `Mg(s)` at `700 K` (`1.22×` at `923 K`) and **`3.00×`** error for `Al(l)` at `1000 K` (`1.28×` at `1690 K`). | Non-negligible vapor-pressure bias across solid-to-liquid melting transitions (`Mg`: `923 K`, `Al`: `933.5 K`, `Na`: `371 K`). |
| **REV-M2** | **Medium** | Background Gas Transport | `ref_binary_diffusivity_m2_s = 1.0e-5 m^2/s` and `boundary_layer_thickness_m = 0.01 m` are **illustrative defaults**, not species/gas-specific correlations; $T^{1.5}$ omits Chapman–Enskog collision integral $\Omega_D(T^*)$, and pure Fickian flux omits Stefan flow when $P_{\mathrm{eq}} \sim P_{\mathrm{tot}}$. | Unsuitable for predictive claims in rough vacuum (`1–200 Pa`, transition regime $0.019 \le \mathrm{Kn} \le 3.76$) or near boiling without species-specific values and UQ bounds. |
| **REV-M3** | **Medium** | Thermal Properties | `SchreinerRegolithProperties` has no explicit porosity/density scaling in $k_{\mathrm{eff}}(T)$, uses an unvalidated sigmoid above `1500 K` (where **`99.2%`** of loose-bed heat transport at `1500 K` is pore radiation!), and exhibits a `23.5 J/(kg·K)` (`2.85%`) junction gap between Hemingway (1973) and Stebbins (1984) at `350 K`. | Safe for loose dry regolith in `[100, 1500] K`; must be flagged/bounded above `1500 K` and replaced by composite-bed properties for compressed reactant pellets. |
| **REV-L1** | **Low** | Transport / Geometry | Internal porous-bed diffusion uses the same `boundary_layer_thickness_m` as external surfaces rather than pore-scale Knudsen/dusty-gas diameter ($d_{\mathrm{pore}} \sim 10\text{–}100\text{ }\mu\text{m}$), shifting the transition pressure upward by $10^2\text{–}10^3\times$. | Only affects runs with `specific_surface_area_m2_m3 > 0`. |

---

## 2. Evaporation Thermodynamics Audit (`src/phi_luna/thermal/evaporation.py`)

### 2.1 Phase Dependence & Constant-$\Delta h_{\mathrm{vap}}$ Accuracy
Quantitative spot check comparing current constant-$\Delta h_{\mathrm{vap}}$ Clausius–Clapeyron against Alcock, Itkin, & Horrigan (1984), *Canadian Metallurgical Quarterly* 23(3), 309–313 ($\log_{10}(P/\text{Pa}) = 5.0057 + A + B/T + C\log_{10} T$):

| Species & Phase | $T$ (K) | Current CC (Pa) | Alcock 1984 (Pa) | Ratio (`CC / Alcock`) | Physical Assessment |
|---|---:|---:|---:|---:|---|
| `Mg(s)` | 700.0 | `2.29e+00` | `9.67e-01` | **2.37×** | Missing $\Delta h_{\mathrm{fus}} = 8.48\text{ kJ/mol}$ & solid $\Delta C_p$ |
| `Mg(s)` | 900.0 | `3.04e+02` | `2.37e+02` | **1.28×** | Improves approaching $T_m = 923\text{ K}$ |
| `Mg(s)` | 923.0 | `4.65e+02` | `3.83e+02` | **1.22×** | Melting-point offset |
| `Al(l)` | 1000.0 | `1.52e-05` | `5.08e-06` | **3.00×** | High low-$T$ extrapolation error (absolute flux negligible) |
| `Al(l)` | 1400.0 | `3.59e-01` | `2.17e-01` | **1.65×** | Moderate offset |
| `Al(l)` | 1690.0 | `2.70e+01` | `2.11e+01` | **1.28×** | Acceptable within factor ~1.3 for screening |
| `Al(l)` | 1800.0 | `9.66e+01` | `8.14e+01` | **1.19×** | Converges toward $T_b = 2792\text{ K}$ |

### 2.2 Where Pure-Species Approximations Fail
1. **Alloy dilution & intermetallics:** In reacting `Fe-Si-Ti-Al-Mg` melts, species activity satisfies $a_j = \gamma_j(T, \mathbf{x})\,x_j < 1$, depressing $P_{\mathrm{eq},j}$ below pure liquid values. Treating `activity_fraction = 1.0` gives a conservative *upper bound*, not a predictive alloy evaporation rate.
2. **Passivation shells:** Native amorphous $\mathrm{Al_2O_3}$ (`2–5 nm`) and nascent $\mathrm{MgO}$ films strongly reduce effective accommodation coefficient $\alpha_{\mathrm{evap},j} \ll 1$ prior to shell rupture.
3. **`SiO` suboxide mechanism (`REV-H2`):** Pure condensed `SiO` does not exist stably at equilibrium; `SiO(g)` volatility must come from $\mathrm{Si + SiO_2 \rightleftharpoons 2\,SiO(g)}$ (evaluated directly by Gate 1 equilibrium or Schnurre et al., 2004 activity correlation), not pure-liquid boiling.
4. **Inventory-phase mismatch (`REV-H1`):** In a reacting pellet, volatile mass available for evaporation is the *unreacted free metal* $m_{\mathrm{fuel}}(x, t) = m_{\mathrm{fuel},0}(1 - \eta) - m_{\mathrm{evap}}$, not a fixed static reservoir.

---

## 3. Background-Gas Transport Audit (`evaporation.py`)

Computed Knudsen number $\mathrm{Kn} = \lambda / \delta_c$ for argon carrier ($d_{\mathrm{Ar}} = 3.4\times 10^{-10}\text{ m}$, $\delta_c = 0.01\text{ m}$, $T = 1400\text{ K}$):

| Total Pressure $P_{\mathrm{tot}}$ (Pa) | Mean Free Path $\lambda$ (m) | $\mathrm{Kn} = \lambda/\delta_c$ | Physical Regime | Relevance |
|---:|---:|---:|---|---|
| `1.0e-6` to `1.0e-2` | `3.76e+4` to `3.76` | `3.76e+6` to `3.76e+2` | **Free-molecular** ($\mathrm{Kn} > 10$) | Hard lunar vacuum (`J_HK` exact upper bound) |
| `1.0` to `200.0` | `3.76e-2` to `1.88e-4` | **`3.76` to `0.019`** | **Transition** ($0.01 \le \mathrm{Kn} \le 10$) | `BM_VAC_001` (`<200 Pa`) rough vacuum |
| `1.0e+3` to `1.0e+5` | `3.76e-5` to `3.71e-7` | `3.76e-3` to `3.71e-5` | **Continuum** ($\mathrm{Kn} < 0.01$) | `BM_COMB_001` (`1 atm Ar`) |

**Status of defaults & harmonic resistance approximation:**
- **Not experimentally validated:** `ref_binary_diffusivity_m2_s = 1.0e-5 m^2/s` and `boundary_layer_thickness_m = 0.01 m` are **illustrative engineering placeholders** only.
- **Harmonic resistance interpolant** $J_{\mathrm{eff}} = (J_{\mathrm{HK}}^{-1} + J_{\mathrm{diff}}^{-1})^{-1}$ smoothly bridges continuum and free-molecular limits (correct asymptotic behavior and monotonicity), which is defensible as a reduced-order 1D closure *provided* `D_ref` and `delta_c` are treated as uncertain parameters with explicit bounds in UQ and `EVAP-BOIL` flags any case where $a_j P_{\mathrm{eq},j} > P_{\mathrm{tot}}$ (missing Stefan-flow amplification).
- **Porous interior:** For future volumetric evaporation inside pores ($d_{\mathrm{pore}} \sim 10\text{–}100\text{ }\mu\text{m}$), replace $\delta_c$ with dusty-gas / Knudsen pore diffusivity $D_K = \frac{1}{3} d_{\mathrm{pore}} \bar{v}$.

---

## 4. Thermal Properties Traceability Audit (`src/phi_luna/thermal/properties.py`)

| Property | Source & Traceability | Computed Value Check | Adequacy for Gate 3 |
|---|---|---|---|
| Loose vacuum $k_{\mathrm{eff}}(T)$ | Schreiner et al. (2016), *Adv. Space Res.* 57(5), 1209–1222: $1.561\times 10^{-3} + 5.426\times 10^{-11} T^3$ | `300 K`: `0.00303 W/(m·K)` (48.4% rad); `1000 K`: `0.0558` (97.2% rad); `1500 K`: `0.1847` (**99.2% rad**) | **Adequate** for loose dry vacuum soil ($100\text{–}1500\text{ K}$). **Inadequate alone** for compressed `Mg/Al + regolith` pellets in `1 atm Ar` (`REV-C1`). |
| Low-$T$ $c_p(T)$ | Hemingway, Robie, & Wilson (1973), Apollo soil polynomial | `100 K`: `275.6`; `300 K`: `757.9`; `350 K`: `848.9 J/(kg·K)` | **Adequate** for `100–350 K` (do not extrapolate below `100 K`). |
| High-$T$ $c_p(T)$ | Stebbins, Carmichael, & Moret (1984), silicate regression | `350 K`: `825.4` (**`2.85%` gap** vs. Hemingway, blended over `[335, 365] K`); `1000 K`: `1179.0`; `1500 K`: `1319.8 J/(kg·K)` | **Adequate** for bulk silicate heat capacity (`350–1500 K`). Must be mass-weighted with metal fuel `c_p` and product phases in Gate 3. |
| Sintering / melting jump | Placeholder sigmoid (`include_sintering_transition`) | `valid_temp_range_K` kept fixed at `(100, 1500) K` | **`UNVALIDATED_ENGINEERING_ASSUMPTION`** — must NOT be tuned silently during Gate 3 calibration. |

**Single Effective Conductivity Verdict:** A single effective $k_{\mathrm{eff}}(T, \eta, P_{\mathrm{tot}}, \varepsilon)$ is sufficient for 1D macro-kinetic SHS wave modeling (valid optical-thickness continuum approximation inside compacted pellets), **provided** it explicitly accounts for: (1) mixture rule combining regolith matrix + metallic fuel fraction $(1-\eta)w_{\mathrm{fuel}}$ + solid/liquid product cermet, (2) interstitial gas conduction $k_{\mathrm{gas}}(P_{\mathrm{tot}}, T)$ via Smoluchowski/Knudsen jump scaling when $P_{\mathrm{tot}} > 1\text{ Pa}$, and (3) pore radiation $B_{\mathrm{rad}}T^3$.

---

## 5. Thermochemistry-to-Thermal Coupling Interface & Double-Counting Prevention

To eliminate double counting (`REV-C2`), Gate 3 must adopt a **Single Source of Truth Enthalpy Formulation** with conversion extent vector $\boldsymbol{\eta}(x, t) \in [0, 1]^K$:

### Required Interface Contract (`phi_luna.kinetics`, *not yet implemented*)
1. **Inputs per cell:** `(T, P_tot, regolith_id, fuel_wt_pct, eta, m_fuel_rem, m_vol_rem)`
2. **Outputs per cell:** `(d_eta_dt, q_rxn_vol, dm_fuel_consumed_dt, c_p_eff, k_eff_composite)`
3. **Energy Conservation Equation (NO Double Counting!):**
   - **Recommended Option A (Reference-State Fixed-$\Delta_r H^\circ_{298}$):**
     $$\overline{\rho c_p}(T, \boldsymbol{\eta})\frac{\partial T}{\partial t} + \sum_{\alpha} \rho_\alpha L_{f,\alpha}\frac{\partial \phi_{L,\alpha}}{\partial t} = \frac{\partial}{\partial x}\!\left(k_{\mathrm{eff}}(T, \boldsymbol{\eta}, P_{\mathrm{tot}})\frac{\partial T}{\partial x}\right) + \rho_0 (-\Delta_r H^\circ_{298})\frac{\partial \eta}{\partial t} - \sum_j \dot{q}'''_{\mathrm{evap},j}$$
     where $\overline{\rho c_p}(T, \boldsymbol{\eta}) = (1-\eta)\rho c_{p,\mathrm{react}}(T) + \eta\,\rho c_{p,\mathrm{prod}}(T)$, and **$\Delta_r H^\circ_{298}$ is fixed at $298.15\text{ K}$** (never mixed with $\Delta_r H(T)$!).
   - **Even Cleaner Check:** Verify in a unit test that an **adiabatic, zero-evaporation 0D Gate 3 cell** driven from $\eta = 0 \to 1$ lands on Gate 1's exact equilibrium $T_{\mathrm{ad}}$ within **`±10 K`** (proving zero double counting of $\Delta c_p$ or latent heat!).
4. **Mass & Depletion Coupling:** Free volatile metal inventory updates jointly from both reaction consumption and evaporation:
   $$\frac{\partial m_{\mathrm{fuel}}}{\partial t} = -\dot{m}_{\mathrm{rxn}} - \dot{m}_{\mathrm{evap}}, \qquad \text{stopping both sinks at } m_{\mathrm{fuel}} = 0.$$

---

## 6. Independent Benchmark & Calibration Plan

| Benchmark ID | Original Source | Role & Strict Split | Known Parameters & Gaps to Extract from Full Paper | Observables & Allowed Calibration |
|---|---|---|---|---|
| `BM_COMB_001` | Delgado & Shafirovich (2013), *Combust. Flame* 160(9), 1876–1882 | **`CALIBRATION_SET`** (Gate 3 only) | Compressed `JSC-1A + 20 wt% Mg` pellet, `1 atm Ar`, `T_0 = 298 K`. **Must extract from full paper before fitting:** exact pellet diameter/height, green density/porosity, Mg particle size, ignition power/duration, thermocouple bead error. | **Calibrate:** Effective Arrhenius pre-exponential $A_k$ & activation energy $E_{a,k}$ (at most 2–3 global parameters) with posterior covariance. **Observable:** wave speed `1.8 ± 0.5 mm/s` (and measured peak $T$ profile if extracted). |
| `BM_COMB_002` *(Proposed — to register after full-paper extraction)* | White, Alvarez, & Shafirovich (2011), *J. Thermophys. Heat Transf.* 25(4), 620–625 | **`INDEPENDENT_VALIDATION`** (`1 atm Ar`, different composition/fuel loading) | Requires full-text extraction of `wt% Mg/Al` sweep, ignition threshold, and peak $T$ error bars. **Do NOT use in Gate 3 fitting.** | Tests out-of-composition extrapolation across stoichiometry & reducer type. |
| `BM_VAC_001` | MacRobbie, Wang, Hickey, & Wen (2025), *Fuel* 382, 133722 | **`BLIND_HOLD_OUT`** (Gate 4 only — **LOCKED**) | Milled `LMS-1` + micro-`Mg` (`20 wt%`), `<200 Pa` rough vacuum. **Must extract from full paper before Gate 4:** exact chamber pressure trace, sample mass/geometry, calorimetry protocol, milling PSD. | **Zero retuning allowed.** Observable: measured reaction heat `0.40 ± 0.12 MJ/kg` (must be compared against **Tier 2 Retained/Calorimetric Heat**, NOT Tier 1 equilibrium!). |

> [!IMPORTANT]
> **Critical Integrity Rule:** No observation used to calibrate $(A_k, E_{a,k})$ on `BM_COMB_001` may ever be cited as validation evidence. Any Gate 4 blind prediction on `BM_VAC_001` falling outside the declared 95% prediction interval must automatically trigger `FalsificationFlag.PREDICTION_OUTSIDE_UNCERTAINTY_INTERVAL`.

---

## 7. Explicit Gate 3 Entry Criteria (`C1`–`C5`)

Gate 3 implementation (`phi_luna.kinetics` + coupled 1D solver) is authorized **conditionally** upon meeting all five criteria:

- [ ] **`C1` — Composite Pellet Conductivity:** Add a mixture conductivity model combining regolith matrix, metallic `Mg`/`Al` filler, interstitial gas conduction $k_{\mathrm{gas}}(P_{\mathrm{tot}}, T)$ (Knudsen/Smoluchowski jump scaling), and pore radiation before fitting `BM_COMB_001` (`1 atm Ar`). Keep loose vacuum `SchreinerRegolithProperties` unchanged for loose vacuum beds.
- [ ] **`C2` — Zero-Double-Counting Adiabatic Equivalence Test:** Before fitting any kinetic parameter, prove via an automated `pytest` case that running the coupled 0D/1D solver adiabatically from $\eta = 0 \to 1$ with zero evaporation reproduces Gate 1's equilibrium $T_{\mathrm{ad}}$ within declared tolerance (`±10 K`).
- [ ] **`C3` — Coupled Fuel Inventory & `SiO` Removal:** Couple evaporation's available `Mg`/`Al` mass directly to unreacted remaining fuel $m_{\mathrm{fuel}}(x, t)$, and disable pure-liquid `SiO` boiling (replace with Gate 1 $\mathrm{Si+SiO_2}$ equilibrium if `SiO` is modeled).
- [ ] **`C4` — Explicit Parameter Bounds for Transport & Phase-Transition Data:** Upgrade `Mg`/`Al`/`Na` vapor pressures to piecewise solid/liquid Alcock (1984) correlations (or flag CC error bands explicitly), treat `D_ref` and `delta_c` as UQ random variables with documented source ranges (never silently cited as validated), and emit `EVAP-BOIL` / transition-$\mathrm{Kn}$ advisories.
- [ ] **`C5` — Full-Paper Extraction of `BM_COMB_001` & Separation Lock:** Extract exact pellet geometry, green density, particle size, and measurement uncertainties from Delgado & Shafirovich (2013) before calibrating; keep `BM_VAC_001` locked strictly for Gate 4 blind testing.

---

## 8. Final Decision

**Decision:** **`GATE_3_AUTHORIZED_WITH_CONDITIONS`**

Gates 1, 2, and 2.1 provide a clean, reproducible, conservation-verified numerical foundation. Satisfying Conditions `C1`–`C5` eliminates the exact physical modeling gaps that would otherwise disguise thermal/transport errors as fitted reaction kinetics, keeping **PHI-LUNA** scientifically defensible for doctoral review and future experimental validation.
