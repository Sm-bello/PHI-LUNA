# PHI-LUNA Gate 2 Technical Report — 1D Transient Finite-Volume Thermal Engine

**Document ID:** `PHI-LUNA-DOC-GATE2-004`  
**Release:** `v0.3.0`  
**Software Maturity:** `VERIFIED` (Software TRL 3 equivalent — numerical & analytical verification complete)  
**Physical Process / Hardware TRL:** **`TRL 2`** *(Unchanged; numerical verification does NOT constitute physical or experimental validation)*  
**Architectural Independence:** `phi_luna.thermal` has **zero imports** from `phi_luna.thermo` (enforced by automated AST test).

---

## 1. Governing Equation & Physical Sub-Models

The solver integrates 1D transient energy conservation over a porous lunar regolith processing bed $x \in [0, L]$ in strict SI units ($\text{m, s, K, Pa, kg, J, W}$):

$$\rho(T)\,c_p(T)\,\frac{\partial T}{\partial t} = \frac{\partial}{\partial x}\!\left( k_{\mathrm{eff}}(T)\,\frac{\partial T}{\partial x} \right) + \dot{q}'''_{\mathrm{src}}(x, t) - \dot{q}'''_{\mathrm{evap}}(T, P_{\mathrm{amb}})$$

### 1.1 Thermophysical Properties — Schreiner et al. (2016)
Implemented in [`src/phi_luna/thermal/properties.py`](../src/phi_luna/thermal/properties.py) citing Schreiner, Dominguez, Sibille, & Hoffman (2016), *Advances in Space Research* 57(5), 1209–1222:

- **Loose Vacuum Regolith Effective Conductivity ($100\text{–}1500\text{ K}$, hard vacuum):**
  $$k_{\mathrm{eff}}(T) = k_{\mathrm{cond},0} + B_{\mathrm{rad}}\,T^3 \quad [\text{W/(m}\cdot\text{K)}]$$
  with $k_{\mathrm{cond},0} = 1.561 \times 10^{-3}\text{ W/(m}\cdot\text{K)}$ and $B_{\mathrm{rad}} = 5.426 \times 10^{-11}\text{ W/(m}\cdot\text{K}^4)$.
  - At $T = 300\text{ K}$, $k_{\mathrm{eff}} = 3.026 \times 10^{-3}\text{ W/(m}\cdot\text{K)}$ (benchmark `BM_THERM_001` reference: $2.2 \pm 1.0 \times 10^{-3}\text{ W/(m}\cdot\text{K)}$ — **PASSED**).
  - Above $\sim 1500\text{ K}$, the loose-regolith fit becomes invalid because sintering/melting raises solid contact conductivity by $10\text{–}100\times$; the solver explicitly emits `FalsificationFlag.OUT_OF_DOMAIN` unless an optional smooth sintering transition (`include_sintering_transition=True`) is enabled.
- **Piecewise Specific Heat Capacity $c_p(T)$ ($\text{J/(kg}\cdot\text{K)}$):**
  - Low-$T$ branch ($100 \le T \le 350\text{ K}$, Hemingway et al., 1973):
    $$c_p(T) = 1000\left(-2.3173\times 10^{-2} + 2.1270\times 10^{-3}T + 1.5009\times 10^{-5}T^2 - 7.3699\times 10^{-8}T^3 + 9.6552\times 10^{-11}T^4\right)$$
  - High-$T$ branch ($350 < T \le 1500\text{ K}$, Stebbins et al., 1984):
    $$c_p(T) = 953.0 + 0.2524\,T - 2.645\times 10^{7}\,T^{-2}$$
  - Linearly blended across $[335, 365]\text{ K}$ for $C^0$ Newton–Raphson continuity.

### 1.2 Vacuum Radiative Boundary Conditions
At an exposed boundary (`vacuum_radiation`), surface temperature $T_s$ satisfies the exact local skin energy balance:

$$\frac{k_{\mathrm{cell}}}{\Delta x/2}\left(T_s - T_{\mathrm{cell}}\right) + \varepsilon\sigma\left(T_s^4 - T_\infty^4\right) + q''_{\mathrm{evap}}(T_s, P_{\mathrm{amb}}) = q''_{\mathrm{ext}}(t)$$

solved via 1D safeguarded Newton–Raphson on every residual evaluation.

### 1.3 Hertz–Knudsen Evaporative Mass & Latent-Heat Loss
Implemented in [`src/phi_luna/thermal/evaporation.py`](../src/phi_luna/thermal/evaporation.py) using Clausius–Clapeyron vapor pressures anchored to NIST-JANAF normal boiling points (`Mg`, `Al`, `Na`, `SiO`):

$$P_{\mathrm{eq},j}(T) = P_{\mathrm{ref}}\exp\!\left[-\frac{\Delta h_{\mathrm{vap},j}}{R}\left(\frac{1}{T} - \frac{1}{T_{b,j}}\right)\right], \qquad J_{\mathrm{HK},j} = \alpha_{\mathrm{evap},j}\sqrt{\frac{M_j}{2\pi R T}}\max\!\left(0,\, a_j P_{\mathrm{eq},j}(T) - P_{\mathrm{amb}}\right)$$

- **Validity Regime:** Free-molecular effusion upper bound ($Kn \gg 1$, negligible vapor re-condensation). Clamped to zero when $P_{\mathrm{amb}} \ge a_j P_{\mathrm{eq},j}(T)$.
- **Explicit Exclusion:** Does *not* model Darcy porous-gas advection, vapor re-condensation inside cold layers, or melt spattering.

---

## 2. Numerical Discretization

- **Space:** Uniform cell-centered 1D finite volumes ($N$ cells, $\Delta x = L/N$) with **harmonic-mean face conductivities** $k_{i+1/2} = \frac{2 k_i k_{i+1}}{k_i + k_{i+1}}$.
- **Time:** Implicit $\theta$-method supporting `crank_nicolson` ($\theta = 0.5$, 2nd-order) and `backward_euler` ($\theta = 1.0$, 1st-order, unconditionally monotone/positive).
- **Nonlinear Solve:** Damped Newton–Raphson per time step with 3-color finite-difference tridiagonal Jacobian (3 RHS evaluations regardless of $N$) and exact $O(N)$ Thomas algorithm.
- **Exact Cumulative Energy Ledger:** Integrates boundary fluxes, volumetric sources, and volumetric/surface evaporation sinks with the identical $\theta$-weighting; stored energy uses composite Simpson quadrature over piecewise $c_p(T)$.

---

## 3. Quantitative Verification Results (`pytest -v`: 26/26 Passed)

Reproduce via:
```bash
pytest -v
python experiments/LUNA_EXP_005_thermal_vacuum/run_experiment.py
```

### 3.1 Analytical Benchmarks
| Benchmark | Metric | Result |
|---|---|---|
| 1D Slab Dirichlet Cooling (Fourier Series) | $L_2$ error / energy residual | `< 0.08 K` / `< 1e-10` |
| Semi-Infinite Solid Heating (`erfc`) | $L_2$ error / energy residual | `< 0.5 K` / `< 1e-10` |
| Pure Vacuum Radiative Cooling ($1500\text{ K}, 60\text{ s}$) | Exact vs. Numeric ($L_2$) / energy res. | `950.676 K` vs `950.908 K` (`0.232 K`) / `3.39e-16` |
| Steady-State Rad–Cond Wall Balance | $L_2$ error / energy residual | `< 0.2 K` / `< 1e-8` |
| Stiff Fourier Stability ($\mathrm{Fo} = 250$, BE) | Positivity & monotonicity | Strictly bounded & monotone |
| `BM_THERM_001` Schreiner (2016) $k_{\mathrm{eff}}(300\text{ K})$ | Predicted vs. reference | `0.0030 W/(m*K)` vs `0.0022 ± 0.0010` (**PASSED**) |

### 3.2 Method of Manufactured Solutions — Nonlinear $k(T) = k_0 + k_{\mathrm{rad}} T^3$

**Spatial Mesh Convergence (`Crank-Nicolson`, $\Delta t = 0.5\text{ s}$, $t_{\mathrm{end}} = 40\text{ s}$):**

| $N$ cells | $\Delta x$ (m) | $L_2$ Error (K) | Observed Order $p_x$ | Energy Residual |
|---:|---:|---:|---:|---:|
| 16 | 0.006250 | 0.105110 | — | `3.99e-15` |
| 32 | 0.003125 | 0.028092 | **1.90** | `2.29e-15` |
| 64 | 0.001563 | 0.006971 | **2.01** | `1.00e-15` |
| 128 | 0.000781 | 0.001804 | **1.95** | `1.29e-15` |

**Temporal Step Convergence ($N = 120$, $t_{\mathrm{end}} = 40\text{ s}$):**

| $\Delta t$ (s) | CN $L_2$ Error (K) | CN Order $p_t$ | BE $L_2$ Error (K) | BE Order $p_t$ |
|---:|---:|---:|---:|---:|
| 10.00 | 0.177368 | — | 12.298610 | — |
| 5.00 | 0.044442 | **2.00** | 6.202035 | **0.99** |
| 2.50 | 0.011345 | **1.97** | 3.114249 | **0.99** |
| 1.25 | 0.003475 | **1.71*** | 1.560408 | **1.00** |

*\*At $\Delta t = 1.25\text{ s}$, Crank–Nicolson approaches the spatial discretization error floor ($N = 120$, $\approx 0.002\text{ K}$).*

### 3.3 Reproducible Experiment — `LUNA-EXP-005` ($5\text{ cm}$ Bed, $T_0 = 1200\text{ K}$, $t_{\mathrm{end}} = 600\text{ s}$)

| Case | $P_{\mathrm{amb}}$ (Pa) | $T_{\mathrm{surf,f}}$ (K) | $T_{\mathrm{back,f}}$ (K) | Rad. Loss ($\text{MJ/m}^2$) | Evap. Loss ($\text{MJ/m}^2$) | Mg Evap. ($\text{kg/m}^2$) | Energy Residual |
|---|---:|---:|---:|---:|---:|---:|---:|
| `vacuum_radiation_only` | `1e-6` | 624.90 | 1200.00 | 4.171 | 0.000 | 0.0000 | `7.16e-7` |
| `vacuum_radiation_plus_mg_evap_hard_vac` | `1e-4` | 623.56 | 1200.00 | 3.529 | 0.671 | 0.1275 | `1.64e-6` |
| `rough_vacuum_200Pa_plus_mg_evap` | `200.0` | 624.77 | 1200.00 | 4.091 | 0.083 | 0.0158 | `9.49e-7` |
| `confined_1atm_mg_suppressed` | `101325.0` | 624.90 | 1200.00 | 4.171 | 0.000 | 0.0000 | `7.16e-7` |

**Physical Interpretation:** In loose vacuum regolith over $600\text{ s}$, the surface cools rapidly from $1200\text{ K}$ to $\sim 624\text{ K}$ while the insulated rear face at $x = 5\text{ cm}$ remains at $1200.0\text{ K}$ due to ultra-low vacuum thermal diffusivity. Suppressing ambient pressure from $101.3\text{ kPa}$ to $200\text{ Pa}$ enables initial $\mathrm{Mg}$ volatilization ($0.016\text{ kg/m}^2$); dropping to $10^{-4}\text{ Pa}$ amplifies free-molecular loss by **$8\times$** ($0.128\text{ kg/m}^2$, $16\%$ of total heat loss).

---

## 4. Known Assumptions & Limitations

1. **No exothermic reaction kinetics yet:** Coupling Gate 1 thermochemistry with Gate 2 transport via macro-kinetics belongs to **Gate 3**.
2. **1D planar geometry only:** Radial crucible wall losses, self-crucible "skull" shapes, and 2D/3D radiative view factors are excluded.
3. **Homogenized continuum $k_{\mathrm{rad}} \propto T^3$:** Optically thin cavity radiation inside macroscopic cracks/pores requires DOM/P1 transport (not yet implemented).
4. **No experimental validation yet:** Software maturity is `VERIFIED` (`Software TRL 3 equivalent`); physical lunar process/hardware readiness remains **`TRL 2`**.
