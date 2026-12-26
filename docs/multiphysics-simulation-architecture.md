# Coupled Multiphysics Simulation Architecture for Lunar Regolith Thermite Systems

**Document ID:** `PHI-LUNA-DOC-ARCH-002`  
**Scope:** Simulation-first multi-scale computational stack (Thermochemistry $\rightarrow$ Kinetics & Microstructure $\rightarrow$ Porous-Bed Heat Transfer & Melt Flow $\rightarrow$ Reactor Scale-Up $\rightarrow$ Terrestrial Validation Ladder).

---

## 1. Coupled Model Block Diagram

```mermaid
flowchart TD
    subgraph L0["Layer 0: Provenance-Tracked Feedstock & Property DB"]
        DB1["Lunar Regolith Mineralogy DB<br/>(Mare / Highlands / Beneficiated Ilmenite)"]
        DB2["Thermophysical & Slag Property Models<br/>(Schreiner 2016 + Urbain/Browning Viscosity)"]
    end

    subgraph L1["Layer 1: Multi-Phase Chemical Thermodynamics (0D Equilibrium)"]
        EQ["Gibbs Free Energy Minimization<br/>min G(T, P, n) s.t. A·n = b"]
        SLAG["Non-Ideal Solution Models<br/>(FactSage FToxid MQM / pycalphad + FactPS/JANAF)"]
    end

    subgraph L2["Layer 2: Meso-Scale Kinetics & Microstructure (10 µm – 5 mm)"]
        KIN["Heterogeneous SHS Rate Laws<br/>(Core-Shell Al2O3 Diffusion + Silicate Dissolution)"]
        PF["Phase-Field / Cellular Automaton<br/>(Melt-Front, Alloy Droplet Nucleation, Coalescence)"]
    end

    subgraph L3["Layer 3: Continuum Heat, Mass & Momentum Transport (Pellet / Bed)"]
        HT["Radiative-Conductive Porous Heat Transfer<br/>(Kunii-Smith + Rosseland/P1 Radiation + Knudsen Evap)"]
        CFD["Two-Fluid / VOF Melt-Slag Separation<br/>(1/6 g Buoyancy vs. Marangoni Thermocapillarity)"]
    end

    subgraph L4["Layer 4: Reactor Scale-Up, Radiation & System Digital Twin"]
        REACT["Reactor CFD / Effective Porous Media + Recuperator<br/>(Self-Crucible Skull Melting & TES Extraction)"]
        RAD["Monte-Carlo Radiation Transport (Geant4 / PHITS)<br/>(GCR/SEP Reactant Stability & Cermet Shielding)"]
        ROM["Physics-Constrained Surrogates & UQ<br/>(POD-Galerkin / Neural Operators / Sobol & Bayesian Opt)"]
    end

    DB1 --> EQ
    DB2 --> HT
    DB2 --> CFD
    EQ -->|"ΔH_rxn(T), T_ad, Phase Activities, P_vap"| KIN
    SLAG --> EQ
    KIN -->|"Volumetric Heat & Species Source Q_rxn, ω_i"| HT
    PF -->|"Effective Permeability K(φ), Droplet PSD r_d"| CFD
    HT <-->|"T(x,t), ∇T, Melt Fraction φ_L"| CFD
    HT -->|"Feedback T(x,t)"| KIN
    CFD -->|"Metal Yield η_m, Slag Porosity"| REACT
    HT -->|"Exhaust / Radiative Flux"| REACT
    REACT --> RAD
    REACT --> ROM
```

---

## 2. Sub-Model Specifications and Database / Solver Audit

### 2.1 Block 1 — Thermochemistry (Gibbs Free Energy Minimization)

At fixed $(T, P)$ or adiabatic $(H = H_0, P)$ constraints, equilibrium species moles $\mathbf{n} = (n_1, \dots, n_N)^\top \ge \mathbf{0}$ minimize total Gibbs free energy subject to elemental conservation $\mathbf{A}\mathbf{n} = \mathbf{b}$:

$$\min_{\mathbf{n} \ge \mathbf{0}} G(T, P, \mathbf{n}) = \sum_{\alpha} \sum_{i \in \alpha} n_i^\alpha \left( \mu_i^{\circ,\alpha}(T, P) + R T \ln a_i^\alpha(\mathbf{x}^\alpha, T) \right)$$

#### Critical Audit of Thermodynamic Databases for Lunar Glass & Ilmenite

| Tool / Database | Solution Model Formalism | Coverage of Lunar Regolith Phases | Where It Fails / Requires Correction |
|---|---|---|---|
| **FactSage (`FToxid` + `FactPS` + `FTlite`/`FSstel`)** | **Modified Quasichemical Model (MQM)** in pair/quadruplet approximation for short-range ordering (SRO) in molten silicates/titanates. | **Gold standard for lunar ISRU.** Explicitly resolves $\mathrm{SiO_2\text{-}Al_2O_3\text{-}FeO\text{-}Fe_2O_3\text{-}MgO\text{-}CaO\text{-}TiO_2\text{-}Ti_2O_3\text{-}Na_2O\text{-}K_2O}$ liquid slag (`FToxid-SLAG`), ilmenite, armalcolite, pseudobrookite ($\mathrm{FeTi_2O_5\text{-}Ti_3O_5}$), spinel, olivine, pyroxene, and liquid $\mathrm{Fe\text{-}Si\text{-}Ti\text{-}Al}$ alloy solutions. | 1. **Amorphous agglutinitic glass** ($30\text{–}60\text{ wt\%}$ of mature regolith) must be initialized as a supercooled liquid phase (`SLAG` extrapolated to $T_g \approx 950\text{ K}$) + dispersed $\mathrm{np\text{-}Fe^0}$ rather than equilibrium crystalline anorthite/pyroxene ($\Delta H_{\mathrm{vit}} \approx +15\text{ to }+35\text{ kJ/mol}$ higher initial enthalpy, *aiding* exothermic output!).<br/>2. Extreme reducing regimes ($p_{\mathrm{O_2}} < 10^{-20}\text{ atm}$) with simultaneous high-$\mathrm{Al}$ + high-$\mathrm{Ti}$ oxy-intermetallics ($\alpha\text{-}\mathrm{Ti(O)}$ solid solution) require coupling `FToxid` with metallic sublattice databases. |
| **GTT `GTOx` (FactSage / ChemApp)** | Associate / sublattice polynomial models for multi-oxide melts. | Independent CALPHAD assessment of $\mathrm{CaO\text{-}Al_2O_3\text{-}SiO_2\text{-}FeO\text{-}TiO_x\text{-}MgO}$. | Valuable "second-opinion" epistemic check on liquidus temperatures ($\pm 25\text{–}60\text{ K}$ discrepancy vs. `FToxid` in high-$\mathrm{TiO_2}$ melts). Commercial license required. |
| **Thermo-Calc (`TCOX` + `TCFE`/`TCAL`)** | **Compound Energy Formalism (CEF)** & ionic two-sublattice liquid model $(\mathrm{Fe^{2+}, Al^{3+}, Ti^{4+}, Mg^{2+}, Ca^{2+}})_P(\mathrm{O^{2-}, SiO_4^{4-}, Va})_Q$. | Strong unified coupling between liquid metal/intermetallics ($\mathrm{Fe\text{-}Si\text{-}Ti\text{-}Al}$) and ionic oxide slag in a single ionic liquid phase; Python API (`TC-Python`) supports batch UQ. | Slower convergence near miscibility gaps at very low $P$; commercial license required. |
| **Cantera / NASA CEA (with NASA-9 / JANAF polynomials)** | Ideal gas + **pure stoichiometric condensed species** (standard distribution lacks non-ideal molten silicate solution models). | Fast, free, open-source Python/C++ integration; covers pure stoichiometric $\mathrm{FeO, Fe_2O_3, Al_2O_3, SiO_2, TiO_2, MgO, CaO, FeTiO_3}$, mullite, anorthite, forsterite, and vapor species ($\mathrm{Al, Al_2O, SiO, Mg, Na, O}$). | **Fails to capture non-ideal slag mixing enthalpy and activity depression ($a_{\mathrm{SiO_2}}, a_{\mathrm{FeO}} < x_i$)** in molten $\mathrm{CaO\text{-}Al_2O_3\text{-}SiO_2}$ slags and liquid $\mathrm{Fe\text{-}Si\text{-}Ti}$ alloys ($\Delta H_{\mathrm{mix,Fe-Si}} \approx -38\text{ kJ/mol}$). Pure-species CEA/Cantera typically mispredicts $T_{\mathrm{ad}}$ by $80\text{–}220\text{ K}$ and misses eutectic slag melting ($1550\text{–}1750\text{ K}$ vs. $2327\text{ K}$ pure $\mathrm{Al_2O_3}$). |
| **`pycalphad` + Open `.tdb` Assessments** | Open-source Python CEF / sublattice Gibbs minimizer (`pycalphad` / `espei`). | Full transparency, reproducible CI/CD execution, custom parameterization of published ternary/quaternary `.tdb` assessments (e.g., $\mathrm{CaO\text{-}Al_2O_3\text{-}SiO_2\text{-}FeO}$, $\mathrm{Fe\text{-}Si\text{-}Ti\text{-}Al}$). | No single public open-source `.tdb` currently spans the full 8-oxide lunar system seamlessly; requires assembling validated sub-system `.tdb` files and benchmarking against published FactSage `FToxid` points. |

**Recommended PHI-LUNA Strategy:** Implement a **two-tier open + benchmarked architecture**:
- **Tier 1A (Open Reproducible Baseline in Repository):** `Cantera` / `pycalphad` using NIST-JANAF pure condensed/gas species + open CALPHAD binary/ternary solution `.tdb` assessments ($\mathrm{Fe\text{-}Si\text{-}Al\text{-}Ti}$ + $\mathrm{CaO\text{-}Al_2O_3\text{-}SiO_2\text{-}FeO}$) + explicit glassy enthalpy offset $\Delta H_{\mathrm{glass}}$.
- **Tier 1B (University License Calibration):** University FactSage (`FToxid` + `FactPS`) or Thermo-Calc (`TCOX`) equilibrium tables exported across $(T, P, \mathbf{w}_{\mathrm{regolith}}, \phi_{\mathrm{Al/Mg}})$ to calibrate activity coefficients $\gamma_i(T, \mathbf{x})$ in the open Python engine.

---

### 2.2 Block 2 — Reaction Kinetics & Meso-Scale Microstructure

Heterogeneous condensed-phase thermite combustion is **transport-limited**, not elementary-gas-kinetic limited. Reaction progresses through sequential physical regimes:

1. **Core-Shell Oxide Diffusion & Melt-Dispersion ($650\text{–}1350\text{ K}$):** Aluminum particles carry a native $2\text{–}5\text{ nm}$ amorphous $\mathrm{Al_2O_3}$ passivation shell. Upon $\mathrm{Al}$ core melting ($933.5\text{ K}$, $\Delta V/V \approx +6\%$), outward $\mathrm{Al^{3+}}$ / inward $\mathrm{O^{2-}}$ diffusion (Cabrera-Mott / Deal-Grove shrinking-core kinetics) or shell rupture feeds liquid $\mathrm{Al}$ capillary spreading over mineral grains.
2. **Macro-Kinetic Heterogeneous SHS Rate Law (Merzhanov–Khaikin Formalism):**
   For conversion degree $\eta_k \in [0, 1]$ of reducible oxide class $k \in \{\mathrm{FeO}, \mathrm{TiO_2}, \mathrm{SiO_2}\}$:
   $$\frac{\partial \eta_k}{\partial t} = A_k \, f_k(\eta_k) \, S_{\mathrm{int}}(r_{\mathrm{Al}}, r_{\mathrm{reg}}, \phi_L) \exp\!\left(-\frac{E_{a,k}}{R T}\right)$$
   where the deceleration function $f_k(\eta_k)$ captures product-layer diffusion barrier thickening (Jander / Ginstling-Brounshtein 3D spherical diffusion or exponential SHS retardation):
   $$f_{\mathrm{GB}}(\eta_k) = \frac{3}{2}\left[(1-\eta_k)^{-1/3} - 1\right]^{-1} \quad \text{or} \quad f_{\mathrm{SHS}}(\eta_k) = (1-\eta_k)^n \exp(-m_k \eta_k)$$
   coupled to a liquid-phase acceleration switch $\Phi(\phi_L)$ once temperature exceeds $\mathrm{Al}$ melting ($933\text{ K}$) and silicate solidus ($\sim 1420\text{ K}$).
3. **Meso-Scale Microstructure & Droplet Coalescence (`Phase-Field` vs. `Cellular Automaton`):**
   - **Cahn–Hilliard / Allen–Cahn + Navier–Stokes Phase-Field (`MOOSE` or `OpenFOAM` multiphase VOF):** Solves immiscible metallic melt ($\psi = +1$) vs. oxide slag ($\psi = -1$) separation on a $2\text{ mm} \times 2\text{ mm} \times 10\text{ mm}$ Representative Volume Element (RVE), resolving capillary trapping, wetting angle $\theta_{ms}$, Ostwald ripening, and **Stokes buoyancy vs. Marangoni drift**:
     $$\mathbf{u}_{\mathrm{drift}} = \underbrace{\frac{2(\rho_m - \rho_s) \mathbf{g}_{\mathrm{Moon}} r_d^2}{9 \mu_s \left(\frac{2\mu_s + 3\mu_m}{3\mu_s + 3\mu_m}\right)}}_{\text{Hadamard–Rybczynski buoyancy (1/6 g)}} - \underbrace{\frac{2 r_d \left|\frac{\partial \sigma_{ms}}{\partial T}\right| \nabla T}{(2\mu_s + 3\mu_m)(2 + k_m/k_s)}}_{\text{Young–Goldstein–Block Marangoni drift}}$$
   - **Cellular Automaton (CA):** Fast rule-based percolation model on reconstructed 3D micro-CT regolith packings to map ignition percolation thresholds vs. fuel volume fraction $\phi_{\mathrm{Al}}$ before running expensive phase-field RVEs.

---

### 2.3 Block 3 — Coupled Porous-Bed Heat Transfer & Vacuum Boundary Conditions

Energy conservation over the reacting porous/molten regolith bed:

$$\overline{\rho c_p}_{\mathrm{eff}} \frac{\partial T}{\partial t} + (\rho_L c_{p,L} \mathbf{u}_L + \rho_g c_{p,g} \mathbf{u}_g)\cdot \nabla T = \nabla \cdot \left( k_{\mathrm{eff}}(T, \varepsilon, \phi_L) \nabla T - \mathbf{q}_{\mathrm{rad}} \right) + \sum_k \rho_{k,0} (-\Delta H_{r,k}) \frac{\partial \eta_k}{\partial t} - \sum_j \dot{m}_{\mathrm{evap},j} \Delta h_{\mathrm{vap},j} - \sum_\alpha \rho_\alpha L_{f,\alpha} \frac{\partial \phi_{L,\alpha}}{\partial t}$$

- **Vacuum Effective Thermal Conductivity $k_{\mathrm{eff}}(T)$:** Below optical breakdown, Schreiner et al. (2016) / Cremers vacuum regolith correlation combines solid Hertzian contact conduction $k_{\mathrm{cond}}(\rho_b)$ and pore-scale radiation ($T^3$):
  $$k_{\mathrm{eff}}(T) = k_{\mathrm{cond}}(\rho_b, \phi_L) + 4 E_{\mathrm{rad}} \sigma d_p T^3$$
  During sintering and melting ($\phi_L \rightarrow 1$), $k_{\mathrm{cond}}$ jumps by **$10^2\times$** (from $\sim 0.01\text{ W/(m}\cdot\text{K)}$ powder to $\sim 1.5\text{–}2.5\text{ W/(m}\cdot\text{K)}$ molten silicate/cermet), creating a strongly nonlinear thermal front! In optically semi-transparent slag zones or open cavities, solve the **P1 or Discrete Ordinates (DOM)** radiative transfer equation rather than purely local Rosseland diffusion.
- **Vacuum & Hertz–Knudsen Evaporative Boundary Conditions:**
  - External radiative sink to lunar surface/space ($T_\infty \in [50\text{ K}, 390\text{ K}]$): $-k_{\mathrm{eff}} \nabla T \cdot \mathbf{n} = \varepsilon_{\mathrm{surf}} \sigma (T^4 - T_\infty^4) + \sum_j J_{\mathrm{HK},j} \Delta h_{\mathrm{vap},j}$.
  - Hertz–Knudsen evaporative mass flux of volatile metals/suboxides ($j \in \{\mathrm{Mg, Al, SiO, Na, K}\}$):
    $$J_{\mathrm{HK},j} = \alpha_{\mathrm{evap},j} \sqrt{\frac{M_j}{2 \pi R T}} \left( P_{\mathrm{eq},j}(T, a_j) - P_j \right)$$
- **Gravity Scaling ($1\,g$ vs. $1/6\,g$):** Track three dimensionless groups across terrestrial ($9.81\text{ m/s}^2$) and lunar ($1.62\text{ m/s}^2$) runs:
  - **Bond number:** $\mathrm{Bo} = \Delta \rho g r_d^2 / \sigma_{ms}$ (droplet detachment from solid skeleton).
  - **Dynamic Bond / Marangoni ratio:** $\mathrm{Bo}_{\mathrm{dyn}} = \frac{\Delta \rho g r_d}{|\partial \sigma_{ms}/\partial T| |\nabla T|}$ (determines whether droplets settle downward or migrate back into the hot combustion front!).
  - **Melt Rayleigh number:** $\mathrm{Ra}_L = \frac{g \beta_L \Delta T H_L^3}{\nu_L \alpha_L}$ (natural convection heat transfer inside the molten pool drops by $6\times$ in $\mathrm{Ra}$, reducing convective Nusselt number $\mathrm{Nu} \propto \mathrm{Ra}^{1/4}$ by $\sim 36\%$).

---

### 2.4 Block 4 — System Scale-Up (Pellet $\rightarrow$ Reactor Digital Twin)

Running grain-resolved CFD-DEM + phase-field across a $50\text{ kg}$ batch reactor ($>10^{10}$ particles) is computationally intractable. Scale-up uses **hierarchical homogenization**:
1. **Granular Charging & Packing (`LIGGGHTS` / `Yade` DEM at $1/6\,g$):** Simulates cold regolith + $\mathrm{Al/Mg}$ powder mixing, segregation during $1/6\,g$ hopper discharge, and green compaction to output spatial porosity $\varepsilon(\mathbf{x})$ and coordination-number fields $Z(\mathbf{x})$.
2. **Homogenized Reactive Porous-Media Reactor Solver (`OpenFOAM` / `FEniCSx`):** Uses effective transport tensors $(k_{\mathrm{eff}}, K_{\mathrm{Darcy}}(\varepsilon, \phi_L), S_{\mathrm{int}})$ upscaled from DEM + RVE phase-field runs to simulate full $3\text{D}$ batch/semi-continuous crucible reactors ($1\text{–}100\text{ kg}$), self-crucible "skull" thickness, and radiative/packed-bed heat-exchanger recuperation.
3. **0D/1D System Digital Twin (`Python` / `SciPy` +Physics-Constrained Surrogate):** Integrates reactor mass/exergy yields into lunar settlement flow-sheets (coupled to solar power, MRE/FFC reagent regeneration, or ASI/PoliMi carbothermal $\mathrm{O_2}$ plants).

---

## 3. Tool Selection & Licensing Matrix

| Block | Primary Open-Source Choice (Reproducible Default) | High-Fidelity Academic / Commercial Option | Compute Cost | Rationale |
|---|---|---|---|---|
| **1. Thermochemistry** | `Cantera` + `pycalphad` (BSD / MIT) | **FactSage** (`FToxid` + `FactPS`) or **Thermo-Calc** (`TCOX`) | Seconds (CPU) | FactSage `FToxid` is unmatched for $\mathrm{TiO_x\text{-}FeO\text{-}SiO_2\text{-}Al_2O_3\text{-}CaO\text{-}MgO}$ slag activities; calibrate open `pycalphad`/`Cantera` tables against university FactSage runs. |
| **2. Meso Microstructure** | **MOOSE Framework** (LGPL) or **OpenFOAM** `interFoam`/multiphase VOF (GPL) | COMSOL Phase-Field | 10–100 CPU-hrs / RVE | MOOSE natively couples Allen–Cahn/Cahn–Hilliard phase-field with heat conduction and thermochemistry; OpenFOAM VOF handles $1/6\,g$ Stokes + Marangoni droplet coalescence cleanly. |
| **3. Porous Heat & Reaction** | **FEniCSx** / Custom **Python (`JAX`/`SciPy`)** 1D-2D + **OpenFOAM** 3D (DOM radiation) | COMSOL Multiphysics (Heat Transfer + Surface-to-Surface Radiation) | Minutes (1D) to 20 CPU-hrs (3D) | 1D/2D `JAX`/`SciPy` finite-volume solver enables $10^4$-sample Sobol UQ and auto-differentiated sensitivity; OpenFOAM DOM handles 3D crucible cavity radiation without license bottlenecks. |
| **4. Granular DEM** | **Yade** or **LIGGGHTS-PUBLIC** (GPL) | Rocky DEM / EDEM | 5–40 CPU-hrs | Needed only for cold-feed segregation & compaction mapping at $1/6\,g$ (decoupled from fast ms–s SHS wave!). *Do not waste compute on fully coupled reactive CFD-DEM.* |
| **5. Radiation Transport** | **Geant4** / **TOPAS** or **OpenMC** (Open source) | PHITS / MCNP | 5–20 CPU-hrs | Evaluates GCR/SEP secondary neutron production & shielding effectiveness of Fe-depleted slag vs. raw regolith bricks. |
| **6. UQ & Surrogates** | **SALib**, **PyTorch**, **BoTorch / GPyTorch** (MIT/BSD) | — | Minutes–1 GPU-hr | Open Python ML/UQ ecosystem is strictly superior to commercial wrappers. |

---

## 4. Sub-Model Epistemic Uncertainty Ranking (Highest $\rightarrow$ Lowest)

| Uncertainty Rank | Sub-Model | Dominant Source of Epistemic Error | Quantitative Impact on Predictions | Mitigation Strategy |
|:---:|---|---|---|---|
| **1 (Highest)** | **Multi-Mineral Heterogeneous Kinetics & Ignition Threshold** | Unknown competitive activation energies $E_{a,k}$ and interfacial contact area $S_{\mathrm{int}}$ between core-shell $\mathrm{Al/Mg}$ and polymineralic/glassy regolith grains in vacuum. | $2\times\text{–}5\times$ uncertainty in flame propagation speed $v_f$ and sharp bifurcation near the quenching limit. | Global Sobol sensitivity + DSC/TGA kinetic deconvolution on single minerals (ilmenite, anorthite, basaltic glass) before bulk mixtures. |
| **2** | **Slag Viscosity $\mu_s(T, \mathbf{x}, \phi_{\mathrm{cryst}})$ & Interfacial Tension $\sigma_{ms}$** | Sub-liquidus crystal suspension rheology (Einstein–Roscoe crystal-fraction divergence) and unknown $\partial \sigma_{ms}/\partial T$ in $\mathrm{TiO_x}$-bearing aluminosilicate melts. | Order-of-magnitude ($10^1\text{–}10^2\times$) variance in $1/6\,g$ droplet settling velocity $u_{\mathrm{Stokes}}$ and Marangoni reversal threshold. | Bound viscosity with Urbain + Browning + Einstein–Roscoe suspension models; measure contact angles & solidified droplet PSD in quenched vacuum pellets. |
| **3** | **Vacuum Fuel/Suboxide Evaporation & Pore Gas Percolation** | Unknown evaporation accommodation coefficients $\alpha_{\mathrm{evap},j}$ and transient local pore pressure inside compacting/melting beds. | $5\text{–}40\%$ fuel loss for $\mathrm{Mg}$ (and $1\text{–}12\%$ for $\mathrm{Al}$ at peak $T$) plus potential spattering blow-off. | Couple Knudsen effusion model with quasi-1D Darcy gas pressure solver; validate mass loss via post-burn gravimetry + QMS in vacuum chamber. |
| **4** | **Thermodynamic Excess Properties of Agglutinitic Glass & Oxy-Intermetallics** | Variable glass fraction ($25\text{–}60\text{ wt\%}$), $\mathrm{np\text{-}Fe^0}$, and non-ideal $\mathrm{Fe\text{-}Si\text{-}Ti\text{-}Al\text{-}O}$ metallic solution activities. | $\pm 100\text{–}220\text{ K}$ shift in adiabatic temperature $T_{\mathrm{ad}}$ and alloy impurity content ($\mathrm{Al, O}$ dissolved in $\mathrm{Fe\text{-}Si}$). | Cross-benchmark `FToxid` vs. `GTOx` vs. `TCOX` and treat glass vitrification enthalpy $\Delta H_{\mathrm{vit}}$ as an explicit UQ random variable. |
| **5 (Lowest)** | **Solid/Radiative Heat Transfer in Dry Regolith & Crucible Walls** | Well-constrained Apollo/Diviner/simulant $c_p(T)$ and $k_{\mathrm{eff}}(T)$ correlations up to $1500\text{ K}$ (Schreiner et al., 2016), with moderate emissivity ($\varepsilon \in [0.75, 0.95]$) uncertainty above liquidus. | $\pm 10\text{–}20\%$ variance in post-burn cooling time constant $\tau_{\mathrm{cool}}$ and recuperator efficiency. | Analytic benchmark verification + infrared pyrometry calibration in terrestrial vacuum chamber. |

---

## 5. Minimum Credible Validation Ladder Without Lunar Hardware

To prevent unvalidated simulation extrapolation while avoiding multi-million-euro spaceflight costs, validation follows a **5-rung terrestrial physics-isolation ladder**:

1. **Rung 0 — Code Verification & Thermodynamic Benchmarks (Zero Hardware):**
   - Method of Manufactured Solutions (MMS) for nonlinear radiative–conductive PDEs; strict machine-precision elemental ($\|\mathbf{A}\mathbf{n}-\mathbf{b}\|_\infty < 10^{-12}$) and enthalpy closure ($|\Delta E|/E_0 < 10^{-6}$).
   - Benchmark 0D equilibrium and 1D SHS wave speed against published $1\text{ atm }\mathrm{Ar}$ data of White et al. (2011), Delgado & Shafirovich (2013), and MacRobbie et al. (2025).
2. **Rung 1 — Thermal Analysis & Pre-Conditioned Simulant Kinetics (Benchtop):**
   - Simultaneous **DSC/TGA-MS** ($300\text{–}1773\text{ K}$ under ultra-high-purity $\mathrm{Ar}$ and $10^{-3}\text{ Pa}$ vacuum) on vacuum-baked, $\mathrm{Fe^{3+}}$-corrected LMS-1 (mare), LHS-1 (highlands), and pure ilmenite ($\mathrm{FeTiO_3}$) + $\mathrm{Al/Mg}$ to extract apparent $E_{a,k}$, onset $T_{\mathrm{ign}}$, and volatile mass loss.
3. **Rung 2 — High-Vacuum Combustion Chamber ($10^{-3}\text{ to }10^{-5}\text{ Pa}$, $1\,g$):**
   - Pellet tests ($10\text{–}50\text{ g}$) in an optical vacuum bell jar with CW laser ignition, calibrated two-color pyrometry / high-speed IR imaging (measuring flame speed $v_f$ and peak $T$), load-cell / pressure transducer (spattering & vapor burst), and post-mortem **XRD + SEM-EDS + X-ray micro-CT** (quantifying conversion $\eta_k$ and 3D metal droplet size distribution $f(r_d)$ at $1\,g$).
4. **Rung 3 — Gravity-Vector Orientation & Variable-$g$ Scaling ($1\,g$ Upward/Downward/Horizontal + Drop Tower):**
   - Burning pellets **upward vs. downward vs. horizontally** at $1\,g$ in vacuum reverses the sign of $\mathbf{g}\cdot\nabla T$ (aligning vs. opposing buoyancy and Marangoni thermocapillary drift!), directly isolating $\mathrm{Bo}_{\mathrm{dyn}}$ without leaving the lab.
   - Short-duration ($2.2\text{–}4.7\text{ s}$, e.g., ZARM Bremen catapult/drop tower) or **lunar-gravity ($0.16\,g$) parabolic flight** ($20\text{–}25\text{ s}$ window—sufficient for a complete $3\text{–}8\text{ mm/s}$ burn and initial melt freezing of a $30\text{ mm}$ pellet!) provides the definitive micro-CT droplet-coalescence validation point before TRL 5 lunar payload design.
5. **Rung 4 — Recuperative Sub-Scale Reactor Prototype ($0.2\text{–}0.5\text{ kg}$ Batch in Vacuum Chamber):**
   - Validates radiative heat-recovery efficiency $\eta_{\mathrm{th}}$ and self-crucible skull thickness against Layer 4 reactor digital-twin predictions.
