# PHI-LUNA Gate 2.1 Technical Report — Physical Model Audit and Closure

**Document ID:** `PHI-LUNA-DOC-GATE2.1-005`  
**Immutable Baseline:** `v0.3.0` (`441858e`, preserved untouched — no new release tag issued pending technical review)  
**Software Maturity:** `VERIFIED` (Software TRL 3 equivalent — numerical, analytical, and conservation-audited only)  
**Physical Process / Hardware TRL:** **`TRL 2`** *(Unchanged; passing verification tests does NOT establish physical accuracy or hardware readiness)*

---

## 1. Audit Findings and Severity Register

| Finding ID | Severity | Component | Defect Identified in `v0.3.0` | Corrective Action in Gate 2.1 |
|---|---|---|---|---|
| **EVAP-001** | **Critical** | `thermal/evaporation.py` | Hertz–Knudsen net flux subtracted **total ambient chamber pressure** $P_{\mathrm{amb}}$ directly from $a_j P_{\mathrm{eq},j}(T)$, falsely shutting off evaporation in inert gas ($1\text{ atm }\mathrm{Ar}$) and conflating chamber gas pressure with species vapor partial pressure. | Separated **species vapor partial pressure** $P_{v,j}$ (thermodynamic driving force) from **total chamber pressure** $P_{\mathrm{tot}}$ (Chapman–Enskog binary diffusion resistance). Added explicit `regime` switch (`"free_molecular"` vs. `"background_gas_limited"`). |
| **INV-001** | **High** | `thermal/evaporation.py`, `thermal/solver.py` | No finite volatile mass tracking; evaporation drew from an implicit infinite reservoir, allowing cumulative mass loss to exceed physical species mass and keeping latent-heat sinks active indefinitely. | Added explicit per-species `initial_inventory_kg_m2` / `initial_inventory_kg_m3` enforcement (`ValueError` if missing unless `allow_unbounded_upper_bound=True` is explicitly tagged), exact $\theta$-weighted per-step flux capping, depletion-time logging, and latent-sink shutoff on depletion. |
| **PROP-001** | **Medium** | `thermal/properties.py` | `bulk_density_kg_m3` field could imply the cubic $k_{\mathrm{eff}}(T)$ fit scales with packing density. | Documented explicitly that the 1-parameter cubic fit $1.561\times 10^{-3} + 5.426\times 10^{-11}T^3$ represents loose Apollo-like dry soil ($\sim 1400\text{–}1800\text{ kg/m}^3$) and does **not** vary with `bulk_density_kg_m3`. |
| **PROP-002** | **Medium** | `thermal/properties.py` | Setting `include_sintering_transition=True` widened `valid_temp_range_K` from `(100, 1500)` K to `(100, 2200)` K without independent validation. | Restored fixed `(100.0, 1500.0)` K envelope regardless of sintering flag, added `has_unvalidated_sintering_assumption`, and emitted an explicit `UNVALIDATED_ENGINEERING_ASSUMPTION` advisory when active. |
| **NUM-001** | **Medium** | `thermal/solver.py` | Independent energy reconstruction from `T_ref = 100 K` revealed a `0.2%` (`3077 J/m^2`) datum-dependence discrepancy in the 8-panel Simpson quadrature crossing the `[335, 365] K` $c_p(T)$ blend and Stebbins $1/T^2$ curvature. | Replaced 8-panel Simpson rule with **piecewise-split composite Simpson quadrature** across `[335.0, 365.0]` K knots with `n_seg = 64` subintervals per smooth segment, reducing datum-dependence error below `5e-8` relative error (test now passes `rtol = 1e-6`). |
| **DIAG-001** | **Low** | `thermal/solver.py` | `ThermalResult` reported cell-center `final_temperature_K[0]` rather than exact skin temperature $T_s$ solved at `vacuum_radiation` boundaries, and lacked boiling-regime warnings. | Added `surface_temperature_left_K`, `surface_temperature_right_K`, `species_mass_balance`, and `EVAP-BOIL` advisory when $a_j P_{\mathrm{eq},j}(T) > P_{\mathrm{tot}}$. |

---

## 2. Governing Equations — Before vs. After Correction

### 2.1 Evaporative Mass & Latent-Heat Flux (`EVAP-001`)

**Before (`v0.3.0` — incorrect pressure coupling):**
$$J_j(T) = \alpha_{\mathrm{evap},j}\sqrt{\frac{M_j}{2\pi R T}}\max\!\left(0,\; a_j P_{\mathrm{eq},j}(T) - P_{\mathrm{amb}}\right)$$

**After (`Gate 2.1` — separate thermodynamic & transport pressures):**
$$\Delta P_j(T) = \max\!\left(0,\; a_j P_{\mathrm{eq},j}(T) - P_{v,j}\right)$$
$$J_{\mathrm{HK},j}(T) = \alpha_{\mathrm{evap},j}\sqrt{\frac{M_j}{2\pi R T}}\,\Delta P_j(T) \qquad \text{(free-molecular upper bound, } Kn \gg 1\text{)}$$
$$D_j(T, P_{\mathrm{tot}}) = D_{\mathrm{ref},j}\left(\frac{T}{300\text{ K}}\right)^{3/2}\left(\frac{101\,325\text{ Pa}}{P_{\mathrm{tot}}}\right), \qquad J_{\mathrm{diff},j} = \frac{M_j D_j}{R T \delta_c}\,\Delta P_j(T)$$
$$J_{\mathrm{eff},j} = \begin{cases} J_{\mathrm{HK},j}, & \text{regime = \texttt{free\_molecular}} \\ \left(J_{\mathrm{HK},j}^{-1} + J_{\mathrm{diff},j}^{-1}\right)^{-1}, & \text{regime = \texttt{background\_gas\_limited}} \end{cases}$$

- As $P_{\mathrm{tot}} \to 0$, $J_{\mathrm{diff},j} \to \infty$ and $J_{\mathrm{eff},j} \to J_{\mathrm{HK},j}$ smoothly.
- In inert $1\text{ atm }\mathrm{Ar}$ ($P_{\mathrm{tot}} = 101\,325\text{ Pa}$, $P_{v,j} = 0\text{ Pa}$), evaporation remains **strictly positive** (diffusion-limited, $>10^3\times$ lower than free-molecular vacuum effusion), rather than falsely zeroed.
- At true vapor-liquid equilibrium ($P_{v,j} \ge a_j P_{\mathrm{eq},j}(T)$), $J_{\mathrm{eff},j} \equiv 0$ identically under both regimes.
- When $a_j P_{\mathrm{eq},j}(T) > P_{\mathrm{tot}}$, an explicit `EVAP-BOIL` advisory flags that continuum boiling/bubbling may supersede stagnant-film diffusion.

### 2.2 Finite Volatile-Inventory Cap (`INV-001`)

For each species $j$, available mass remaining at step start is $m_{\mathrm{rem},j}^{n}$ (`kg/m^2` surface or `kg/m^3` per cell). With implicit $\theta$-weighting:
$$J_j^{n} \le \frac{m_{\mathrm{rem},j}^{n}}{\Delta t}, \qquad J_j^{n+1} \le \max\!\left(0,\; \frac{m_{\mathrm{rem},j}^{n}/\Delta t - (1 - \theta) J_j^{n}}{\theta}\right)$$
$$m_{\mathrm{rem},j}^{n+1} = \max\!\left(0,\; m_{\mathrm{rem},j}^{n} - \Delta t\left[\theta J_j^{n+1} + (1 - \theta) J_j^{n}\right]\right)$$

Both mass flux and latent-heat sink vanish identically when $m_{\mathrm{rem},j} = 0$.

---

## 3. Thermophysical Property Traceability & Applicability Audit

| Correlation | Primary Reference | Implemented Formula (SI) | Verified Material & Validity Limits |
|---|---|---|---|
| Loose vacuum $k_{\mathrm{eff}}(T)$ | Schreiner et al. (2016), *Adv. Space Res.* 57(5), 1209–1222 | $1.561\times 10^{-3} + 5.426\times 10^{-11}T^3\;\text{W/(m}\cdot\text{K)}$ | Dry loose Apollo-like lunar regolith ($\sim 1400\text{–}1800\text{ kg/m}^3$), hard vacuum, **$100\text{–}1500\text{ K}$**. Does not scale explicitly with density. |
| Low-$T$ $c_p(T)$ | Hemingway, Robie, & Wilson (1973), compiled in Schreiner et al. (2016) | $-23.173 + 2.1270T + 1.5009\times 10^{-2}T^2 - 7.3699\times 10^{-5}T^3 + 9.6552\times 10^{-8}T^4\;\text{J/(kg}\cdot\text{K)}$ | Apollo soil samples, **$100\text{–}350\text{ K}$** (invalid below $\sim 90\text{–}100\text{ K}$ Debye $T^3$ regime). |
| High-$T$ $c_p(T)$ | Stebbins, Carmichael, & Moret (1984), compiled in Schreiner et al. (2016) | $953.0 + 0.2524T - 2.645\times 10^7 T^{-2}\;\text{J/(kg}\cdot\text{K)}$ | Silicate glasses/minerals, **$350\text{–}1500\text{ K}$**. Linearly blended over $[335, 365]\text{ K}$ ($\sim 2.8\%$ junction difference at $350\text{ K}$). |
| Sintering conductivity sigmoid | Engineering placeholder | Smooth step from $k_{\mathrm{cond},0}$ to $k_{\mathrm{sinter}}$ around $1350\text{ K}$ | **`UNVALIDATED_ENGINEERING_ASSUMPTION`**. Does **not** expand `valid_temp_range_K` beyond `(100, 1500) K`. |
| Vapor pressures $P_{\mathrm{eq},j}(T)$ | NIST-JANAF (1998) $T_b$, $\Delta h_{\mathrm{vap}}$ + Clausius–Clapeyron | $101\,325\exp[-\frac{\Delta h_{\mathrm{vap}}}{R}(T^{-1} - T_b^{-1})]\;\text{Pa}$ | Constant-$\Delta h_{\mathrm{vap}}$ approximation for pure liquid `Mg`, `Al`, `Na`, `SiO`; alloy activity depression requires Gate 3 thermochemistry coupling. |

---

## 4. Separation of Radiative Mechanisms & Independent Energy Audit (`EN-001`)

1. **No double counting:**
   - **Internal pore-scale radiative conductivity** $k_{\mathrm{rad}}(T) = B_{\mathrm{rad}}T^3$ enters *only* the interior harmonic-mean face conduction term $-k_{\mathrm{eff}}(T)\,\partial T/\partial x$.
   - **External vacuum surface radiation** $\varepsilon\sigma(T_s^4 - T_\infty^4)$ enters *only* the single boundary skin balance at `vacuum_radiation` boundaries.
2. **Independent checks verified in [`tests/test_gate2_1_audit.py`](../tests/test_gate2_1_audit.py):**
   - Setting boundary $\varepsilon = 0.0$ while internal $B_{\mathrm{rad}}T^3 > 0$ yields identically zero external loss (`0.0 J/m^2`) and preserves uniform $T = 1200.000000\text{ K}$ (`|ΔT| < 1e-8 K`).
   - Reconstructing $\Delta E$ independently from raw `temperature_history_K[0]` and `[-1]` with datum $T_{\mathrm{ref}} = 100\text{ K}$ agrees with solver-reported $\Delta E$ (computed with datum $T_{\mathrm{ref}} = 1200\text{ K}$) within **`rtol < 1e-6`** after fixing `NUM-001`.
   - Final skin temperature $T_s$ satisfies $k(T_0)(T_0 - T_s)/(\Delta x/2) = \varepsilon\sigma(T_s^4 - T_\infty^4)$ within **`rtol < 1e-4`**.

---

## 5. Audited `LUNA-EXP-005` Results (Illustrative Finite `Mg` Inventory = `0.05 kg/m^2`, $P_{v,\mathrm{Mg}} = 0\text{ Pa}$)

> [!NOTE]
> The `0.05 kg/m^2` $\mathrm{Mg}$ surface inventory is explicitly tagged `ILLUSTRATIVE_ASSUMPTION_NOT_FEEDSTOCK_DATA` to demonstrate finite-inventory conservation and depletion shutoff without inventing regolith feedstock concentrations.

| Case | $P_{\mathrm{tot}}$ (Pa) | $T_{\mathrm{surf,f}}$ (K) | $T_{\mathrm{cell0,f}}$ (K) | Rad. Loss ($\text{MJ/m}^2$) | Evap. Loss ($\text{MJ/m}^2$) | Evap. `Mg` ($\text{kg/m}^2$) | Rem. `Mg` ($\text{kg/m}^2$) | Mass Bal. Err. ($\text{kg/m}^2$) | Energy Res. | Advisories |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `vacuum_radiation_only` | `1e-6` | 520.002 | 624.899 | 4.1707 | 0.0000 | — | — | — | `4.12e-7` | None |
| `hard_vacuum_1e-4Pa_mg_finite_inventory` | `1e-4` | 519.622 | 624.425 | 3.9206 | 0.2633 | **0.0500** *(depleted @ 6.0 s)* | **0.0000** | **`0.0`** | `1.72e-6` | `EVAP-BOIL` |
| `rough_vacuum_200Pa_inert_bg_mg_finite_inventory` | `200.0` | 519.865 | 624.729 | 4.0653 | 0.1100 | **0.0209** | **0.0291** | **`-6.94e-18`** | `5.68e-7` | `EVAP-BOIL` |
| `inert_1atm_argon_mg_diffusion_limited` | `101325.0` | 520.002 | 624.898 | 4.1703 | 0.0005 | **8.70e-5** | **0.0499** | **`-1.39e-17`** | `4.13e-7` | None |

---

## 6. Test Suite, Benchmark Registry & Evidence Separation

- **Automated Verification (`pytest -v`):** **`31 passed`** (18 Gate 1 + 8 Gate 2 + 5 Gate 2.1 audit tests; zero Gate 1 files or benchmarks modified).
- **MMS Spatial Convergence (`Crank-Nicolson`):** Orders **`1.90`**, **`2.01`**, **`1.95`** ($N = 16 \to 32 \to 64 \to 128$), energy residuals `1.0e-15 – 4.0e-15`.
- **Benchmark Registry (`phi-luna audit-benchmarks`):**
  - `BM_REG_001_JSC1A_FERRIC_BIAS`: **PASSED** (Reference verification, Gate 1)
  - `BM_THERMO_001_FE2O3_AL_JANAF`: **PASSED** (Reference verification, Gate 1)
  - `BM_THERMO_002_JSC1A_MG26_SHAFIROVICH`: **PASSED** (Reference verification, Gate 1)
  - `BM_THERM_001_SCHREINER_2016_VACUUM_KEFF`: **PASSED** (Reference correlation check, Gate 2)
  - `BM_COMB_001_DELGADO_2013_ARGON_BURN`: `DEFERRED_TO_LATER_GATE` (Calibration set, Gate 3)
  - `BM_VAC_001_MACROBBIE_2025_ROUGH_VACUUM`: `BLIND_LOCKED` (Independent blind hold-out, Gate 4)

### Evidence Category Separation
| Category | Current Status |
|---|---|
| **Numerical Verification** | Complete for Gates 0, 1, 2, and 2.1 (31/31 automated tests, MMS, conservation, depletion). |
| **Reference-Data Agreement** | 4/4 active Gate 1–2 published reference checks pass (`BM_REG_001`, `BM_THERMO_001`, `BM_THERMO_002`, `BM_THERM_001`). |
| **Parameter Calibration** | **Not yet performed** (reserved for Gate 3 on `BM_COMB_001`). |
| **Independent Experimental Validation** | **Not yet performed** (reserved for Gate 4 blind test on `BM_VAC_001` and future lab breadboard). |

---

## 7. Remaining Physical Uncertainties (Carried Forward to Gate 3+)

1. **Stagnant-film diffusivity $D_{\mathrm{ref},j}$ and boundary layer $\delta_c$:** Currently illustrative defaults ($10^{-5}\text{ m}^2/\text{s}$, $0.01\text{ m}$); requires geometry- and gas-specific calibration or experimental characterization.
2. **Boiling / bubbling transition (`EVAP-BOIL`):** Above $P_{\mathrm{eq},j}(T) > P_{\mathrm{tot}}$, advective vapor release and melt spattering are unmodeled.
3. **Sintering/melting conductivity jump above $1500\text{ K}$:** Requires independent experimental data for lunar mare/highlands simulants before widening validity limits.
4. **Pure-species Clausius–Clapeyron vs. alloy/slag activity $a_j(T, \mathbf{x})$:** Requires coupling to Gate 1 thermochemistry in Gate 3.
5. **1D continuum assumption:** Excludes Darcy pore-gas flow, internal vapor re-condensation, and 2D/3D radial wall heat loss.
