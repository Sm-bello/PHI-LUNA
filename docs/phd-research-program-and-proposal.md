# Doctoral Research Program and Aerospace Engineering R&D Proposal
### Physics-Based Simulation of Lunar Regolith Thermite Reactions for Material Extraction and Thermal Energy Generation

**Document ID:** `PHI-LUNA-DOC-PROP-003`  
**Academic Format:** 36-Month Aerospace Engineering Doctorate (Politecnico di Milano DAER / Italian Space Agency — ASI ISRU Alignment)  
**Principal Philosophy:** Establish feasibility—or rigorously bound infeasibility—from first principles before hardware commitment.

---

## Part I — Proposed Doctoral Identity & Scientific Core

### 1. Proposed PhD-Level Research Title
> **"Multiphysics Modelling, Uncertainty Quantification, and System Optimisation of Lunar Regolith Metallothermic Reactions for In-Situ Alloy Extraction and Dispatchable Thermal Energy Generation"**

### 2. Defensible Scientific Research Gap
Existing lunar ISRU research bifurcates into two disconnected regimes:
1. **Endothermic high-infrastructure oxygen-extraction processes**—hydrogen reduction of ilmenite, carbothermal reduction (e.g., ASI/PoliMi *ORACLE*, NASA *CaRD*), molten regolith electrolysis (MRE), and FFC-Cambridge molten-salt electrolysis—which require continuous kilowatt-scale electrical or concentrated-solar power and struggle with lunar-night thermal survival.
2. **Empirical terrestrial "geothermite" sintering demonstrations** (Faierson et al., 2010; White et al., 2011; Delgado & Shafirovich, 2013; MacRobbie et al., 2025; reviewed by MacRobbie, Assi, & Wen, 2026), which demonstrated that regolith simulants mixed with $\mathrm{Al}$ or $\mathrm{Mg}$ can self-propagate in $1\text{ atm}$ inert gas and rough vacuum ($<200\text{ Pa}$, measuring $\sim 400\text{ J/g}$ partial-conversion release at $20\text{ wt\% }\mathrm{Mg}$) to form cermet bricks, **but left four foundational physics questions unresolved**:
   - No multi-oxide non-ideal CALPHAD equilibrium mapping accounting for native lunar $\mathrm{Fe^{2+}}$ (absence of $\mathrm{Fe_2O_3}$), space-weathered agglutinitic glass enthalpy, and vacuum volatilization losses ($\mathrm{Mg, Al, SiO, Na, K}$);
   - No predictive continuum/meso-scale model of vacuum ignition, radiative–conductive flame propagation, and quenching boundaries across mare vs. highlands feedstocks;
   - No quantitative fluid-mechanical resolution of whether molten $\mathrm{Fe\text{-}Si\text{-}Ti}$ droplets can overcome high aluminosilicate slag viscosity and Marangoni thermocapillary forces to macroscopically separate under lunar gravity ($1.62\text{ m/s}^2$);
   - No closed-loop mass and exergy circularity audit evaluating whether Earth-imported, spacecraft-scrap-recycled, or daytime-electrolytically-regenerated $\mathrm{Al/Mg}$ yields a net positive lunar logistics payback.

### 3. Falsifiable Research Hypothesis
> **Central Hypothesis:** *From ambient temperature ($298\text{ K}$), unbeneficiated bulk lunar regolith + $\mathrm{Al}$ is capped by inert $\mathrm{Al_2O_3\text{-}CaO\text{-}MgO}$ dilution to $\sim 1.3\text{ MJ/kg}_{\mathrm{batch}}$ (highlands) to $\sim 1.7\text{ MJ/kg}_{\mathrm{batch}}$ (mare) theoretical total reaction enthalpy and $T_{\mathrm{ad}} \lesssim 1700\text{ K}$, failing to achieve self-propagating combustion with macroscopic liquid-metal separation under lunar hard vacuum and $1/6\,g$ ($\mathrm{Bo}_{\mathrm{dyn}} < 1$); however, ilmenite-enriched mare feedstocks ($\ge 40\text{ wt\% }\mathrm{FeO + TiO_2}$) or radiatively preheated mare charges ($T_{\mathrm{preheat}} \ge 750\text{ K}$, raising $T_{\mathrm{ad}}$ above $2000\text{ K}$) reacted with lander-scrap or electrolytically regenerated $\mathrm{Al}$ inside a quasi-confined reactor ($P_{\mathrm{vessel}} \ge 10^3\text{ Pa}$) satisfy self-propagation and deliver $0.8\text{–}1.2\text{ MJ/kg}_{\mathrm{batch}}$ ($220\text{–}330\text{ Wh}_{\mathrm{th}}\text{/kg}_{\mathrm{batch}}$, or $>1400\text{ Wh}_{\mathrm{th}}\text{/kg}_{\mathrm{Al}}$) of recoverable useful process heat above $400\text{ K}$ with quantifiable mass-payback boundaries.*

*(Note: This hypothesis is explicitly falsifiable at each stage of the simulation campaign—negative results define hard thermodynamic and fluid-dynamic operational boundaries for lunar ISRU architectures.)*

---

## Part II — 3-Year Doctoral Research Hierarchy (Politecnico di Milano Format)

### Year 1 (Months 1–12): Thermochemical & Vacuum Ignition Fundamentals
**Theme:** *Which thermite systems does authentic lunar regolith chemistry sustain, and under what vacuum ignition/confinement conditions?*

- **Sharp Research Questions:**
  - **RQ1.1:** How do realistic lunar mineralogies—specifically $\mathrm{Fe^{2+}}$ silicates, ilmenite ($\mathrm{FeTiO_3}$), and amorphous agglutinitic glass ($\Delta H_{\mathrm{vit}} > 0$) vs. $\mathrm{Fe^{3+}}$-contaminated terrestrial simulants—alter adiabatic reaction temperature $T_{\mathrm{ad}}$, equilibrium alloy composition ($\mathrm{Fe\text{-}Si\text{-}Ti\text{-}Al}$), and slag liquidus across mare and highlands terrains?
  - **RQ1.2:** At what pressure–temperature–fuel boundary ($P \in [10^{-10}, 10^5]\text{ Pa}$, $\mathrm{Al}$ vs. $\mathrm{Mg}$ vs. $\mathrm{Al\text{-}Mg}$ alloy) does fuel/suboxide volatilization ($\mathrm{Mg(g), Al(g), SiO(g)}$) quench condensed-phase heat release, and what minimum reactor confinement pressure suppresses evaporative loss below $2\text{ wt\%}$?
  - **RQ1.3:** How do vacuum particle-contact resistance and $T^3$ radiative preheating govern minimum laser/resistive ignition energy $E_{\mathrm{ign}}$ as a function of green compaction porosity $\varepsilon \in [0.25, 0.55]$ and particle size distribution?
  - **RQ1.4:** What degree of electrostatic/magnetic ilmenite or glass beneficiation is strictly necessary to move highlands and low-Ti mare feedstocks across the self-sustaining SHS threshold ($T_{\mathrm{ad}} > T_{\mathrm{crit}}$)?
- **Methods:**
  - Non-ideal CALPHAD Gibbs free energy minimization (`FactSage FToxid` / `Thermo-Calc TCOX` benchmarked with open `Cantera` + `pycalphad` workflows) over Apollo 11, 12, 15, 16, 17 and polar regolith compositional simplexes.
  - 1D transient radiative–conductive ignition and Hertz–Knudsen evaporation PDE solver (`Python` / `JAX` finite-volume) with temperature-dependent Schreiner et al. (2016) thermophysical properties.
- **Approach-Killing Failure Modes ("Kill Criteria"):**
  - *Kill Mode 1A:* Even at optimal stoichiometry and $800\text{ K}$ preheat, unbeneficiated mare and highlands regolith + $\mathrm{Al}$ yields $T_{\mathrm{ad}} < T_{\mathrm{solidus,slag}}$ ($\sim 1550\text{ K}$), preventing liquid-phase formation altogether $\implies$ mandates upfront mineral beneficiation ($\mathrm{FeTiO_3}$ enrichment) before Year 2 modeling.
  - *Kill Mode 1B:* $\mathrm{Mg}$-based formulations vaporize $>30\%$ of $\mathrm{Mg}$ prior to silicate reduction unless pressurized above $0.1\text{ MPa}$ $\implies$ eliminates open-bed $\mathrm{Mg}$ thermite and restricts $\mathrm{Mg}$ strictly to sealed pressure-vessel architectures.
- **Must-Cite Foundational Papers:**
  1. White, C., Alvarez, F., & Shafirovich, E. (2011). Combustible mixtures of lunar regolith with metals: Thermodynamic analysis and combustion experiments. *J. Thermophysics and Heat Transfer*, 25(4), 620–625.
  2. Delgado, A., & Shafirovich, E. (2013). Towards better combustion of lunar regolith with magnesium. *Combustion and Flame*, 160(9), 1876–1882.
  3. Schreiner, S. S., Dominguez, J. A., Sibille, L., & Hoffman, J. A. (2016). Thermophysical property models for lunar regolith. *Advances in Space Research*, 57(5), 1209–1222.

---

### Year 2 (Months 13–24): Multi-Scale Kinetics, Melt Separation at $1/6\,g$, and UQ
**Theme:** *Can multi-scale simulation (thermochemistry $\rightarrow$ meso-kinetics $\rightarrow$ porous-bed CFD) predict metal yield, slag separation, and heat release with quantified error bounds?*

- **Sharp Research Questions:**
  - **RQ2.1:** How accurately does a two-stage competitive heterogeneous kinetic model (fast $\mathrm{FeO}$ reduction + melt-wetting-accelerated $\mathrm{TiO_2/SiO_2}$ dissolution-reduction) reproduce measured SHS wave speeds and quenching limits across particle-size ratios $d_{\mathrm{Al}}/d_{\mathrm{reg}} \in [0.05, 2.0]$?
  - **RQ2.2:** Under lunar gravity ($g = 1.62\text{ m/s}^2$), what is the quantitative phase boundary in $(\mu_s, r_d, |\nabla T|, t_{\mathrm{cool}})$ space separating **macroscopic metallic ingot settling** ($\mathrm{Bo}_{\mathrm{dyn}} \gg 1$, $t_{\mathrm{settle}} < t_{\mathrm{solidify}}$) from **Marangoni/capillary cermet trapping**?
  - **RQ2.3:** Can in-situ calcium-rich highlands regolith blending ($\mathrm{CaO}$ self-fluxing into eutectic $\mathrm{CaO\text{-}Al_2O_3\text{-}SiO_2}$ slag) or low-speed crucible rotation ($\omega \approx 30\text{–}100\text{ rpm}$, artificial $0.5\text{–}2\,g$) raise alloy recovery from $<15\%$ to $>75\%$ without external Earth fluxes?
  - **RQ2.4:** Which epistemic parameters (activation energy $E_{a,k}$, sub-liquidus slag viscosity $\mu_s$, contact conductivity $k_{\mathrm{cond}}$, glass fraction) dominate variance in predicted metal yield $\eta_m$ and usable thermal output $Q_{\mathrm{out}}$ under Sobol global sensitivity analysis?
- **Methods:**
  - Meso-scale two-phase VOF / Allen–Cahn phase-field RVE simulations (`OpenFOAM` / `MOOSE`) with temperature-dependent Urbain/Browning slag viscosity and Young–Goldstein–Block Marangoni stress.
  - Homogenized 2D/3D reactive porous-media solver (`OpenFOAM` / `FEniCSx`) coupled with `SALib` polynomial chaos / Sobol UQ ($N \ge 2000$ realizations via physics-constrained surrogate acceleration).
  - Rung 1 & Rung 2 benchtop validation: DSC/TGA kinetics + small-pellet ($10\text{–}30\text{ g}$) vacuum-chamber ($10^{-4}\text{ Pa}$) upward/downward/horizontal $1\,g$ orientation burns on pre-conditioned LMS-1/LHS-1 simulants with post-burn X-ray micro-CT droplet tomography.
- **Approach-Killing Failure Modes ("Kill Criteria"):**
  - *Kill Mode 2A:* Slag viscosity at $T_{\mathrm{ad}}$ remains $>50\text{ Pa}\cdot\text{s}$ across all self-fluxed regolith blends, trapping $>85\%$ of reduced $\mathrm{Fe\text{-}Si\text{-}Ti}$ as $<50\text{ }\mu\text{m}$ droplets at $1/6\,g$ $\implies$ pivots primary material product from *bulk separated metal* to *net-shape structural cermet casting + high-grade heat* (or mandates low-RPM centrifugal crucible).
  - *Kill Mode 2B:* Uncontrolled pulsating/spin instabilities in vacuum granular beds cause $>40\%$ unburned pockets without $>50\text{ MPa}$ green pellet compaction.
- **Must-Cite Foundational Papers:**
  1. Faierson, E. J., Logan, K. V., Stewart, B. K., & Hunt, M. P. (2010). Demonstration of concept for fabrication of lunar physical assets utilizing lunar regolith simulant and a geothermite reaction. *Acta Astronautica*, 67(1–2), 38–45.
  2. Mukasyan, A. S., & Rogachev, A. S. (2008). Discrete reaction waves: Gasless combustion of solid powder mixtures. *Progress in Energy and Combustion Science*, 34(3), 377–416. https://doi.org/10.1016/j.pecs.2007.09.002
  3. MacRobbie, C. J., Wang, A., Hickey, J.-P., & Wen, J. Z. (2025). In-situ thermite combustion of micro magnesium fuel and lunar regolith simulant nanoparticles. *Fuel*, 382, 133722.

---

### Year 3 (Months 25–36): Reactor Architecture, Circularity Digital Twin & TRL Roadmap
**Theme:** *What reactor architecture maximizes alloy/cermet recovery AND harvestable process heat, how circular is the lunar ISRU ecosystem, and what is the TRL 3 $\rightarrow$ TRL 6 maturation roadmap?*

- **Sharp Research Questions:**
  - **RQ3.1:** What batch or cascaded-cartridge reactor geometry (self-crucible "skull" insulation + radiative cavity / $\mathrm{He\text{-}Xe}$ tube recuperator) maximizes simultaneously second-law exergy recovery ($\eta_{\mathrm{ex}}$) for preheating fresh feed / lunar-night TES and metallic phase separation?
  - **RQ3.2:** Under a dynamic material- and energy-flow digital twin, what is the **ISRU Mass Payback Ratio ($\mathrm{MPR}$)** and **Circularity Index ($\eta_{\mathrm{circ}}$)** across three fuel-sourcing architectures: (a) Earth-imported $\mathrm{Al/Mg}$, (b) comminuted lunar-lander structural $\mathrm{Al}$ scrap, and (c) closed-loop daytime MRE/FFC electrolytic regeneration of $\mathrm{Al/Mg}$ from thermite $\mathrm{Al_2O_3\text{-}CaO / MgO}$ slag?
  - **RQ3.3:** How can physics-constrained reduced-order / neural-operator surrogates compress 3D reactor evaluations from hours to milliseconds with guaranteed mass/energy conservation ($|\Delta E|/E_0 < 10^{-4}$) for settlement-level multi-objective Pareto trade studies (coupling with ASI/PoliMi *ORACLE*-class carbothermal $\mathrm{O_2}$ units)?
  - **RQ3.4:** Using Monte-Carlo radiation transport (`Geant4`), how does GCR/SEP exposure affect stored powdered reactants and how does metallic-iron depletion vs. cermet densification ($\rho \approx 3.0\text{–}3.4\text{ g/cm}^3$) alter secondary neutron dose behind post-reaction thermite slag/cermet habitat shielding bricks?
- **Methods:**
  - 3D reactor thermal-fluid optimization (`OpenFOAM` + Bayesian optimization via `BoTorch` over physics-informed ROMs).
  - Dynamic Settlement Flow-Footprint Digital Twin (`Python`) coupling solar array duty cycles ($354\text{ h}$ day / $354\text{ h}$ night), electrolysis regeneration power, lander scrap inventory, and endothermic carbothermal heat demand.
  - `Geant4` / `OpenMC` lunar GCR + Carrington-class SEP slab attenuation benchmarks comparing raw regolith ($1.5\text{ g/cm}^3$), sintered regolith ($2.6\text{ g/cm}^3$), depleted aluminosilicate slag ($2.8\text{ g/cm}^3$), and $\mathrm{Fe\text{-}Si}$ cermet ($3.3\text{ g/cm}^3$).
  - Sub-scale vacuum recuperative reactor demonstration (**Physical Hardware TRL 3–4**, strictly tracked separately from **Software Maturity** `PLANNED` $\rightarrow$ `IMPLEMENTED` $\rightarrow$ `VERIFIED` $\rightarrow$ `VALIDATED_FOR_DEFINED_USE`; passing blind published benchmarks validates predictive software within that domain, not TRL 5 physical process hardware).
- **Approach-Killing Failure Modes ("Kill Criteria"):**
  - *Kill Mode 3A:* Closed-loop electrolytic regeneration of $\mathrm{Al}$ from thermite slag + thermite discharge exhibits round-trip thermal/electrical utility inferior to simple electrically heated sintered-regolith thermal energy storage bricks (unless lander-scrap $\mathrm{Al}$ is used or simultaneous $\mathrm{Fe\text{-}Si}$ alloy + $>1900\text{ K}$ peak temperature is strictly required). *Quantifying this exact crossover boundary is a high-impact publication regardless of direction.*
- **Must-Cite Foundational Papers:**
  1. Lomax, B. A., Conti, M., Khan, N., Bennett, N. S., Ganin, A. Y., & Symes, M. D. (2020). Proving the viability of an electrochemical process for the simultaneous extraction of oxygen and production of metal alloys from lunar regolith. *Planetary and Space Science*, 180, 104748.
  2. Sibille, L., Dominick, J., Sadoway, D., Standish, E., Stefanescu, D., Curreri, P., & Poizeau, S. (2009/2010). Molten Regolith Electrolysis for oxygen and metals production on the Moon (AIAA Aerospace Sciences / NASA KSC-MSFC ISRU architecture).
  3. Schreiner, S. S., Sibille, L., Dominguez, J. A., & Hoffman, J. A. (2016). A parametric sizing model for Molten Regolith Electrolysis reactors to produce oxygen on the Moon. *Advances in Space Research*, 57(7), 1585–1603. https://doi.org/10.1016/j.asr.2016.01.006

---

## Part III — Resolution of the 7 Core Aerospace Research Questions

| RQ # | Core Question Focus | Simulation-First Method & Governing Metric | Validation & Expected Challenge |
|:---:|---|---|---|
| **1** | **High-fidelity multiphysics framework under lunar vacuum, $1/6\,g$, thermal cycling, radiation** | Operator-split coupling: CALPHAD Gibbs lookup $\rightarrow$ 2-step heterogeneous SHS kinetics $\rightarrow$ radiative–conductive porous-media energy PDE + Knudsen evaporation $\rightarrow$ VOF/phase-field Stokes–Marangoni melt separation. | *Validation:* MMS + $1\text{ atm}$ literature + $10^{-4}\text{ Pa}$ vacuum bell-jar pyrometry/micro-CT.<br/>*Challenge:* Stiff coupling between ms–s reaction fronts and min–hr radiative cooling/settling. |
| **2** | **Optimal regolith-derived formulations (ratios, PSD, additives) for circularity** | Constrained multi-objective Bayesian Optimization over `(terrain/beneficiation grade, wt% Al/Mg, d_fuel/d_reg, CaO self-flux ratio, green porosity)` maximizing $(Q_{\mathrm{harvest}}, \eta_{\mathrm{alloy}}, \eta_{\mathrm{circ}})$. | *Validation:* Simplex screening via DSC/TGA + $20\text{ g}$ vacuum pellets.<br/>*Challenge:* Avoiding non-indigenous additives ($\mathrm{CaF_2}$, $\mathrm{PTFE}$, $\mathrm{KClO_4}$) that break lunar circularity. |
| **3** | **Quantitative alteration by lunar vacuum, $1/6\,g$, extreme $T_0 \in [100, 390]\text{ K}$** | Factorial perturbation study isolating $\Delta_{\mathrm{vac}}$ ($k_g \rightarrow 0$, $J_{\mathrm{HK}} > 0$), $\Delta_{g}$ ($9.81 \rightarrow 1.62\text{ m/s}^2$, $\mathrm{Bo}_{\mathrm{dyn}}$), and $\Delta_{T_0}$ ($100\text{ K}$ polar shadow vs. $390\text{ K}$ subsolar, shifting $T_{\mathrm{ad}}$ by $\sim 200\text{ K}$!). | *Validation:* Cryo-cooled ($100\text{ K}$ $\mathrm{LN_2}$ shroud) vs. preheated ($400\text{–}700\text{ K}$) vacuum burns + upward/downward $1\,g$ orientation inversion.<br/>*Challenge:* Cold polar feedstock ($100\text{ K}$) can quench marginal formulations unless solar/recuperatively preheated. |
| **4** | **Digital-twin / flow-footprint circularity & Earth-reagent independence** | Dynamic conserved mass/exergy network model computing $\eta_{\mathrm{circ}} = 1 - \frac{\dot{m}_{\mathrm{Earth,consumables}}}{\dot{m}_{\mathrm{useful,products}}}$ and **Equivalent Mass Payback Time** $t_{\mathrm{payback}}$ vs. direct Earth delivery. | *Validation:* Cross-check subsystem mass/power regressions against NASA MRE (Schreiner 2016), FFC (Lomax 2020), and ASI/PoliMi *ORACLE* published budgets.<br/>*Challenge:* Accounting honestly for anode wear, milling wear, and slag recycling losses. |
| **5** | **Most promising scalable application concept & de-risking maturation plan** | Trade-matrix scoring 5 candidate architectures: (A) **Lunar-night chemical thermal battery + sintered TES**, (B) **Lander-scrap $\mathrm{Al}$ $\rightarrow$ cermet construction + $\mathrm{Fe\text{-}Si}$ alloy**, (C) **Endothermic ISRU reactor startup/eclipse heater**, (D) Bulk $\mathrm{O_2}$ precursor, (E) Emergency power. | *Expected Winner:* **Concept A + B hybrid** (lander-scrap $\mathrm{Al}$ initially, transitioning to MRE/FFC-regenerated $\mathrm{Al}$ thermal battery + cast cermet/alloy co-products; thermite alone does *not* release free $\mathrm{O_2(g)}$, it transfers $\mathrm{O}$ into tighter oxides!). |
| **6** | **Monte-Carlo radiation transport + thermite material performance** | `Geant4` (QGSP_BERT_HP physics list) simulating Galactic Cosmic Ray (GCR, Badhwar–O'Neill) and Solar Energetic Particle (SEP) transport through thermite product slabs; defect-energy storage check on $\mathrm{Al/Al_2O_3}$ passivation shells ($<1\text{ J/g}$ Wigner energy—negligible vs. $\sim 3000\text{ J/g}$ reaction enthalpy, whereas secondary neutron moderation/production in high-$\mathrm{Fe}$ cermet vs. $\mathrm{Fe}$-depleted slag bricks differs measurably!). | *Validation:* Benchmark `Geant4` against Apollo/LRO CRaTER lunar regolith depth-dose curves.<br/>*Challenge:* High-$Z$ $\mathrm{Fe}$ enrichments can *increase* spallation secondary neutrons under GeV GCRs—making **$\mathrm{Fe}$-depleted low-$Z$ $\mathrm{CaO\text{-}Al_2O_3\text{-}SiO_2}$ thermite slag** potentially *better* GCR shielding per $\text{g/cm}^2$ than raw high-Fe mare regolith! |
| **7** | **Physics-informed reduced-order / surrogate models for rapid settlement trade studies** | Hybrid **POD-Galerkin / Fourier Neural Operator (FNO)** with hard stoichiometric projection ($\mathbf{A}\hat{\mathbf{n}} = \mathbf{b}$) and enthalpy-conservation layer ($\hat{H}_{\mathrm{out}} = H_{\mathrm{in}} - \hat{Q}_{\mathrm{loss}}$), wrapped in Gaussian Process / Deep Ensemble epistemic uncertainty bounds. | *Validation:* Held-out out-of-distribution test compositions ($R^2 > 0.99$, max conservation residual $<10^{-6}$, $10^4\times$ speedup over 3D OpenFOAM). |

---

## Part IV — Physics-Informed Intelligence Assessment: Where ML Helps vs. Where Solvers Win

Do **not** replace fast, exact physics solvers with black-box neural networks where conventional numerics are already cheap and exact:

| Candidate Method | Honest Scientific Assessment for PHI-LUNA | Verdict |
|---|---|---|
| **Vanilla PINNs (soft PDE residual loss for single forward burn)** | Stiff Arrhenius SHS fronts ($\exp(-E_a/RT)$ with $500\text{ K/mm}$ gradients and Stefan phase-change discontinuities) cause severe spectral bias and gradient pathology in vanilla PINNs; a 1D `JAX`/`SciPy` finite-volume solver runs in **$<0.5\text{ s}$** with machine-precision conservation. | **Reject** for forward PDE solving (inferior to FVM/FEM). |
| **Hard-Constrained Neural Surrogates / Operator Learning (FNO / DeepONet + Projection Layer)** | Mapping 12D input vectors `(oxide wt%, fuel ratio, PSD, porosity, P_vessel, T_0, g)` directly to 3D reactor outputs `(metal recovery η_m, peak T, harvestable heat Q_out(t), skull thickness)` across $10^4$ Monte-Carlo / settlement-optimization calls reduces runtime from **$20\text{ CPU-hrs/run}$ to $<2\text{ ms/run}$**. Enforcing linear stoichiometric projection $\mathbf{n}_{\mathrm{proj}} = \mathbf{n}_{\mathrm{NN}} - \mathbf{A}^\top(\mathbf{A}\mathbf{A}^\top)^{-1}(\mathbf{A}\mathbf{n}_{\mathrm{NN}}-\mathbf{b})$ guarantees exact mass conservation. | **Adopt (Stage 5)** — genuine $10^4\times$ computational advantage. |
| **POD-Galerkin / Proper Orthogonal Decomposition ROM** | Projects transient 3D radiative–conductive reactor cooling & TES discharge fields ($t \in [10\text{ s}, 354\text{ h}]$) onto 10–25 spatial modes while preserving structure of heat-balance ODEs. | **Adopt (Stage 5)** for real-time lunar-night TES controller digital twin. |
| **Constrained Bayesian Optimization (`BoTorch` / GP with Physics Priors)** | Guides expensive 3D multiphase CFD and future lab vacuum-pellet campaigns toward Pareto-optimal formulations in $<40\text{–}60$ evaluations, incorporating analytical $T_{\mathrm{ad}}$ prior mean functions. | **Adopt (Stages 4–7)** — cuts simulation and lab campaign size by $5\times$. |

---

## Part V — Governing Mathematical Equations

1. **Thermochemical Equilibrium (Constrained Gibbs Minimization):**
   $$\min_{\mathbf{n} \ge \mathbf{0}} G(T,P,\mathbf{n}) = \sum_{\alpha}\sum_{i \in \alpha} n_i^\alpha \left(\mu_i^{\circ,\alpha}(T,P) + RT \ln(\gamma_i^\alpha x_i^\alpha)\right) \quad \text{s.t.} \quad \sum_\alpha \sum_{i \in \alpha} a_{ei} n_i^\alpha = b_e \;\; \forall e \in \{\mathrm{O, Si, Al, Fe, Ti, Mg, Ca, Na, K}\}$$
2. **Competitive Multi-Oxide Condensed-Phase Kinetics:**
   $$\frac{\partial \eta_k}{\partial t} = A_k \, f_k(\eta_k) \, \Phi(\phi_L) \, S_{\mathrm{int}}(r_{\mathrm{fuel}}, r_{\mathrm{reg}}) \exp\!\left(-\frac{E_{a,k}}{RT}\right), \qquad k \in \{\mathrm{FeO, TiO_2, SiO_2}\}$$
3. **Enthalpy-Porosity Energy Balance with Radiative Transfer & Knudsen Volatilization:**
   $$\frac{\partial (\overline{\rho h})}{\partial t} + \nabla \cdot (\rho_L h_L \mathbf{u}_L + \rho_g h_g \mathbf{u}_g) = \nabla \cdot (k_{\mathrm{eff}}(T,\varepsilon,\phi_L)\nabla T) - \nabla \cdot \mathbf{q}_{\mathrm{rad}} + \sum_k \rho_{k,0}(-\Delta H_{r,k})\frac{\partial \eta_k}{\partial t} - \sum_j a_v J_{\mathrm{HK},j}\Delta h_{\mathrm{vap},j}$$
   $$\mathbf{u}\cdot\nabla I_\lambda(\mathbf{x},\mathbf{\Omega}) \approx 0 \implies \mathbf{\Omega}\cdot\nabla I(\mathbf{x},\mathbf{\Omega}) = \kappa(I_b(T) - I) - \sigma_s I + \frac{\sigma_s}{4\pi}\int_{4\pi} I(\mathbf{x},\mathbf{\Omega}')\,\Psi(\mathbf{\Omega}'\cdot\mathbf{\Omega})\,\mathrm{d}\Omega'$$
4. **Two-Phase Melt–Slag Momentum with $1/6\,g$ Buoyancy and Marangoni Interface Stress:**
   $$\frac{\partial (\rho \mathbf{u})}{\partial t} + \nabla \cdot (\rho \mathbf{u}\otimes\mathbf{u}) = -\nabla p + \nabla \cdot \left[\mu(T,\mathbf{x},\phi_{\mathrm{cryst}})(\nabla \mathbf{u} + \nabla \mathbf{u}^\top)\right] + \rho \mathbf{g}_{\mathrm{Moon}} + \left(\sigma_{ms}\kappa_c \mathbf{n}_{ms} + \frac{\partial \sigma_{ms}}{\partial T}\nabla_s T\right)\delta_s - \frac{\mu}{K(\phi_L)}\mathbf{u}$$

---

## Part VI — 8-Stage Engineering Development Roadmap

| Stage | Engineering Objectives | Mathematical Models | Required Input Data | Software & Tools | Expected Outputs | Validation Criteria | Major Technical Risks |
|---|---|---|---|---|---|---|---|
| **Stage 1: Literature & Thermodynamic DB Construction** | Curate provenance-tracked lunar regolith compositions & thermophysical correlations. | Oxide-to-mineral normative inversion; glass enthalpy offset $\Delta H_{\mathrm{vit}}$; Schreiner $c_p(T), k(T)$ regressions. | Apollo 11/12/15/16/17 assays; LMS-1/LHS-1 XRF/XRD certificates; NIST-JANAF & CALPHAD parameters. | `Python`, `pandas`, `pyyaml`, JSON Schema, `pytest`. | Versioned `data/processed/` feedstock catalog & property API (`LUNA-EXP-001`). | $100\%$ mass-fraction closure ($100.0 \pm 0.1\text{ wt\%}$); exact reproduction of Schreiner (2016) curves. | Conflating terrestrial simulant $\mathrm{Fe_2O_3}$ with lunar $\mathrm{FeO}$ + $\mathrm{np\text{-}Fe^0}$. |
| **Stage 2: Reaction Equilibrium & Energy Modelling** | Map $\Delta_r G(T)$, $T_{\mathrm{ad}}$, phase yields, and vapor losses across terrain $\times$ fuel space. | Constrained Gibbs minimization + adiabatic $(H,P)$ flash + Knudsen vapor equilibrium. | Stage 1 DB; `FactPS`/JANAF polynomials; `FToxid`/`pycalphad` solution parameters. | `Cantera`, `pycalphad`, university `FactSage` calibration, `SciPy`. | Feasibility ternary maps, $T_{\mathrm{ad}}$ contours, volatility boundaries (`LUNA-EXP-002/003/004`). | Elemental residual $<10^{-12}$; $T_{\mathrm{ad}}$ within $\pm 25\text{ K}$ of White et al. (2011) benchmarks. | Pure-species ideal approximation mispredicting slag liquidus if non-ideal solution activities omitted. |
| **Stage 3: Thermal & Multiphysics Simulation** | Predict vacuum ignition $E_{\mathrm{ign}}$, 1D/2D SHS wave propagation, and $1/6\,g$ droplet coalescence. | Enthalpy-porosity FVM + P1/DOM radiation + VOF/phase-field Stokes–Marangoni Navier–Stokes. | Kinetic parameters $(A_k, E_{a,k})$; Urbain/Browning slag viscosity $\mu_s(T,\mathbf{x})$; $\sigma_{ms}(T)$. | `JAX`/`SciPy` (1D/2D FVM), `OpenFOAM` / `MOOSE` (3D VOF & radiation). | Flame speed $v_f$, quenching maps, alloy coalescence efficiency $\eta_m(g)$ (`LUNA-EXP-005/007/008`). | MMS convergence order $\ge 1.9$; energy closure $<10^{-5}$; agreement with $1\text{ atm}$ burn speeds. | Stiff temperature gradients causing numerical dispersion or unphysical droplet parasitic currents in VOF. |
| **Stage 4: Virtual Experimental Campaigns** | Screen feedstock variability, beneficiation grade, polar cryo-$T_0$, and crucible confinement. | Full factorial + Latin Hypercube design of experiments across Stages 2–3 models; `Geant4` GCR/SEP slab transport. | Parameter ranges for mare/highlands/ilmenite, $T_0 \in [100, 700]\text{ K}$, $P \in [10^{-6}, 10^5]\text{ Pa}$. | `Python`, `OpenFOAM` batch runner, `Geant4` / `OpenMC`, `Parquet`/`HDF5`. | 12-experiment virtual dataset (`LUNA-EXP-001` to `012`) & shielding attenuation curves. | Grid-independent rankings across coarse/fine meshes; reproducible seeds. | Combinatorial explosion of 3D CFD runs if unguided by 1D screening filters. |
| **Stage 5: Physics-Informed Surrogate Development** | Compress 3D multiphysics reactor runs by $10^4\times$ with hard conservation laws. | POD-Galerkin thermal ROM; FNO / GP surrogate with stoichiometric & enthalpy projection layers. | Stage 4 high-fidelity simulation archive ($300\text{–}1000$ converged runs). | `PyTorch`, `GPyTorch`, `BoTorch`, `scikit-learn`. | Fast digital-twin inference module (`<2 ms/call`) with calibrated predictive variance. | Out-of-distribution $R^2 > 0.98$; mass/energy conservation violation $<10^{-6}$. | Overfitting outside convex hull of simulated oxide compositions. |
| **Stage 6: Sensitivity Analysis & UQ** | Identify dominant epistemic uncertainties and bound failure probabilities $P(T_{\mathrm{peak}} < T_{\mathrm{liq}})$. | Variance-based Sobol indices ($S_i, S_{Ti}$); Monte-Carlo / Polynomial Chaos propagation. | Epistemic priors on $E_{a,k}$, $\mu_s$, $\Delta H_{\mathrm{vit}}$, $k_{\mathrm{cond}}$, $\varepsilon_{\mathrm{rad}}$. | `SALib`, `Chaospy`, Stage 5 physics-constrained surrogate. | Ranked Tornado plots, $95\%$ credible intervals on $\eta_m$ and $Q_{\mathrm{harvest}}$ (`LUNA-EXP-006`). | Bootstrap CI convergence of Sobol indices within $\pm 0.02$. | Unaccounted model-form discrepancy between homogenized Darcy flow and discrete pore channeling. |
| **Stage 7: Simulant Lab Validation (Safety-Controlled)** | Falsify/validate ignition, vacuum propagation, and $1\,g$ orientation-inverted droplet settling on Earth. | Bayesian model calibration (Kennedy–O'Hagan discrepancy framework) without blind curve-fitting. | Vacuum-baked LMS-1 & LHS-1 simulants ($10\text{–}30\text{ g}$ pellets), micro-$\mathrm{Al}$ ($15\text{–}45\text{ }\mu\text{m}$). | Benchtop DSC/TGA; $10^{-4}\text{ Pa}$ vacuum chamber, CW laser igniter, 2-color pyrometer, XRD, micro-CT. | Measured $E_{\mathrm{ign}}$, $v_f$, mass loss, and 3D solidified droplet PSD vs. prior UQ bands. | Blind predictions bracketed within $95\%$ UQ credible intervals or discrepancy mechanism isolated. | Pyrophoric/overpressure hazard if moisture isn't vacuum-baked out or if nano-powders/unvented vessels are misused (*strictly follow EHS controls: micron-scale powders, blast shield, remote ignition, relief valve*). |
| **Stage 8: Scalable ISRU Process Architecture** | Synthesize optimal lunar reactor + recuperator + settlement circularity blueprint & TRL 4–6 roadmap. | Dynamic settlement mass/exergy network flow-sheet & Pareto multi-objective optimization. | Validated Stage 7 ROMs; MRE/FFC & *ORACLE* subsystem mass/power scaling laws. | `Python` (`digital_twin` module), `BoTorch` Pareto solver. | Conceptual reactor CAD/sizing, Circularity Index $\eta_{\mathrm{circ}}$, and TRL 6 flight-demo roadmap. | Closed $24\text{-month}$ lunar-day/night mass & energy ledger with $<0.1\%$ balance residual. | Negative mass payback if virgin fuel is imported from Earth instead of lander-scrap or solar-regenerated $\mathrm{Al}$. |

---

## Part VII — Computational Experiment Matrix (`LUNA-EXP-001` to `LUNA-EXP-012`)

| Exp ID | Experiment Title | Varied Inputs | Fixed / Controlled Boundary | Primary Outputs | Data Status |
|---|---|---|---|---|---|
| `LUNA-EXP-001` | Feedstock Mineralogy & Simulant Bias Baseline | Apollo 11, 12, 16, 17, Polar vs. LMS-1, LHS-1, JSC-1A | Normative conversion & $\mathrm{Fe^{3+}/Fe^{2+}}$ audit | Reducible oxide index, ballast wt%, $\Delta H_{\mathrm{vit}}$ range | Literature data |
| `LUNA-EXP-002` | Stoichiometric Reaction Balancing & Screening | $\mathrm{Al, Mg, Ca, Si}$ reducers $\times$ $\mathrm{FeO, FeTiO_3, TiO_2, SiO_2}$ | Exact elemental conservation ($\mathbf{A}\mathbf{n}=\mathbf{b}$) | Specific fuel consumption, theoretical alloy/slag mass ratios | Exact stoichiometry |
| `LUNA-EXP-003` | Non-Ideal Equilibrium & $T_{\mathrm{ad}}$ Mapping | Terrain wt% $\times$ fuel $\phi \in [5, 35]\text{ wt\%}$ $\times$ $T_0 \in [100, 900]\text{ K}$ | Adiabatic $(H,P)$ at $P \in [10^{-6}, 10^5]\text{ Pa}$ | $T_{\mathrm{ad}}$, alloy phases ($\mathrm{Fe\text{-}Si\text{-}Ti}$), slag liquidus, vapor loss | CALPHAD / JANAF |
| `LUNA-EXP-004` | Beneficiation & Self-Fluxing Threshold Study | Ilmenite enrichment ($5 \rightarrow 80\text{ wt\%}$) + highlands $\mathrm{CaO}$ flux blend | $P = 10^3\text{ Pa}$, $\mathrm{Al}$ reducer | Minimum beneficiation grade for $T_{\mathrm{ad}} > T_{\mathrm{liq,slag}} + 100\text{ K}$ | CALPHAD + viscosity correlation |
| `LUNA-EXP-005` | Vacuum Ignition & 1D SHS Wave Quenching | Green porosity $\varepsilon \in [0.25, 0.55]$, $d_p \in [10, 200]\text{ }\mu\text{m}$, $q''_{\mathrm{laser}}$ | Vacuum radiative BC ($T_\infty = 100\text{ K}$ & $350\text{ K}$) | $E_{\mathrm{ign}}$, burn speed $v_f$, vacuum extinction curve | Literature $k_{\mathrm{eff}}(T)$ + kinetic priors |
| `LUNA-EXP-006` | Global Sobol Sensitivity & UQ Campaign | $E_{a,k}, \mu_s, \Delta H_{\mathrm{vit}}, k_{\mathrm{cond}}, \varepsilon_{\mathrm{rad}}, \alpha_{\mathrm{evap}}$ ($N = 4096$) | Mare + $18\text{ wt\% }\mathrm{Al}$ baseline pellet | First-order $S_i$ & total $S_{Ti}$ indices; $P(\text{quench})$ | Epistemic UQ distributions |
| `LUNA-EXP-007` | Meso-Scale $1/6\,g$ vs. $1\,g$ Slag–Metal Separation | $g \in \{1.62, 9.81\}\text{ m/s}^2$ (+ inverted $-9.81$), $\mu_s \in [0.5, 50]\text{ Pa}\cdot\text{s}$ | 2D/3D RVE ($5 \times 10\text{ mm}$) cooling history | Coalesced droplet PSD $f(r_d)$, metal yield $\eta_m$, $\mathrm{Bo}_{\mathrm{dyn}}$ map | VOF / Phase-Field physics |
| `LUNA-EXP-008` | Low-RPM Centrifugal Crucible Assist Trade | $\omega \in [0, 120]\text{ rpm}$ during $60\text{ s}$ post-burn liquid hold | $g_{\mathrm{Moon}} = 1.62\text{ m/s}^2$, $R_{\mathrm{cruc}} = 0.15\text{ m}$ | Minimum $\omega$ for $>80\%$ $\mathrm{Fe\text{-}Si\text{-}Ti}$ separation vs. motor mass penalty | Multiphase CFD |
| `LUNA-EXP-009` | Self-Crucible Skull & Radiative Recuperator 3D | Batch mass $1\text{–}50\text{ kg}$, skull thickness, cavity view factor | Vacuum exterior + counter-current feed preheater | Harvestable thermal exergy $\eta_{\mathrm{ex}}$, preheat $\Delta T_{\mathrm{feed}}$, wall peak $T$ | 3D DOM-FVM |
| `LUNA-EXP-010` | Monte-Carlo GCR/SEP Shielding & Reactant Stability | Raw regolith vs. sintered vs. $\mathrm{Fe}$-depleted slag vs. $\mathrm{Fe}$ cermet ($10\text{–}100\text{ g/cm}^2$) | Badhwar–O'Neill GCR + 1972-class SEP spectrum | Dose equivalent ($\text{mSv/yr}$), secondary neutron flux | `Geant4` / nuclear cross-sections |
| `LUNA-EXP-011` | Physics-Constrained Surrogate Benchmark | POD-Galerkin & FNO/GP vs. held-out 3D CFD test set | Hard stoichiometric & enthalpy projection | Inference speedup, $L_2$ error, conservation residual | Stage 4 synthetic archive |
| `LUNA-EXP-012` | Lunar Settlement Circularity & Thermal-Battery Digital Twin | Imported $\mathrm{Al}$ vs. Lander-Scrap $\mathrm{Al}$ vs. Daytime MRE/FFC-Regenerated $\mathrm{Al}$ | $354\text{ h}$ lunar night + *ORACLE*-class heat coupling | $\eta_{\mathrm{circ}}$, Mass Payback Ratio ($\mathrm{MPR}$), specific Wh$_{\mathrm{th}}$/kg | Validated ROMs + literature plant regressions |

---

## Part VIII — Realistic 36-Month Schedule, Publications, and Small-Lab Feasibility

### 1. 36-Month Milestone Timeline

| Quarter | Months | Primary Deliverables & Gate Reviews |
|---|---|---|
| **Y1 Q1–Q2** | M1–M6 | Stage 1 feedstock/property DB (`regolith` module) + Stage 2 open thermodynamic engine (`reactions`, `thermodynamics`) verified against FactSage `FToxid` & JANAF (`LUNA-EXP-001` to `004`). **Paper 1 drafted.** |
| **Y1 Q3–Q4** | M7–M12 | 1D transient vacuum ignition, Knudsen volatilization & radiative–conductive SHS solver (`thermal` module, `LUNA-EXP-005`). **PoliMi Year-1 Qualifying Review.** |
| **Y2 Q1–Q2** | M13–M18 | Meso-scale $1/6\,g$ Stokes–Marangoni VOF/phase-field melt-separation campaign (`LUNA-EXP-007/008`) + Global Sobol UQ (`uncertainty` module, `LUNA-EXP-006`). **Paper 2 submitted.** |
| **Y2 Q3–Q4** | M19–M24 | Stage 7 Rung 1–3 safety-reviewed benchtop DSC/TGA & small-pellet ($10\text{–}25\text{ g}$) vacuum bell-jar tests (including upward/downward $1\,g$ orientation inversion & micro-CT) at university lab / partner facility. |
| **Y3 Q1–Q2** | M25–M30 | Stage 4/5 3D recuperative reactor CFD (`LUNA-EXP-009`), `Geant4` radiation transport (`LUNA-EXP-010`), and physics-constrained ROM/surrogate (`surrogates` module, `LUNA-EXP-011`). **Paper 3 submitted.** |
| **Y3 Q3–Q4** | M31–M36 | Stage 8 Settlement Circularity Digital Twin (`digital_twin`, `LUNA-EXP-012`), ASI/ORACLE synergy trade study, TRL 3 $\rightarrow$ 6 lunar demonstrator roadmap, **Paper 4 + Doctoral Thesis Defense.** |

### 2. Target Peer-Reviewed Publication Contributions

1. **Journal Paper 1 (*Acta Astronautica* or *Planetary and Space Science*):** *"Thermodynamic Limits, Amorphous-Glass Energetics, and Vacuum Volatilization Boundaries of Aluminothermic and Magnesiothermic Reduction Across Lunar Mare and Highlands Terrains."*
2. **Journal Paper 2 (*Combustion and Flame* or *International Journal of Heat and Mass Transfer*):** *"Radiative–Conductive Flame Propagation and Buoyancy–Marangoni Slag–Metal Separation Dynamics in Lunar Regolith Thermites Under Vacuum and Reduced Gravity."*
3. **Journal Paper 3 (*Advances in Space Research* or *Journal of Spacecraft and Rockets*):** *"Circularity and Exergy Assessment of Recycled- and Electrolytically-Regenerated Aluminum Regolith Thermite as a Dual Alloy-Extraction and Lunar-Night Thermal Battery System."*
4. **Open-Source Software & Dataset Release (JOSS / Zenodo DOI via `PHI-LUNA`):** Provenance-tracked Python/OpenFOAM/CALPHAD benchmark suite for planetary metallothermic ISRU modeling.

### 3. Feasibility Assessment for a Small Aerospace Research Laboratory

- **Computational Feasibility (High — Immediate Start):** Every simulation stage in Years 1–3 runs comfortably on a **single modern workstation ($16\text{–}32\text{ CPU cores}$, $64\text{–}128\text{ GB RAM}$, $1\times\text{ RTX-class GPU}$)** or standard university HPC allocation ($<15{,}000\text{ core-hours}$ total). Open-source solvers (`Python`, `Cantera`, `pycalphad`, `FEniCSx`, `OpenFOAM`, `MOOSE`, `Geant4`, `PyTorch`, `SALib`) cover $100\%$ of runtime execution, requiring at most short-term academic access to `FactSage` (`FToxid`) or `Thermo-Calc` in a partner metallurgy department for slag-activity calibration.
- **Experimental Validation Feasibility & Laboratory Safety (High at Gram-Scale, Zero Flight-Hardware Dependency):**
  - Rung 1–3 validation requires only commercial high-fidelity lunar simulants (**Exolith Lab LMS-1 / LHS-1**, $\sim €50\text{–}100/\text{kg}$), standard micron-scale ($15\text{–}45\text{ }\mu\text{m}$, **non-nanopowder** to eliminate electrostatic pyrophoricity) $\mathrm{Al}$ powder, existing university **DSC/TGA** and **XRD/micro-CT** core facilities, and a benchtop stainless-steel vacuum chamber ($10^{-3}\text{–}10^{-4}\text{ Pa}$ turbopump) fitted with an optical viewport, $50\text{–}100\text{ W}$ fiber-coupled diode laser igniter, and replaceable alumina/graphite crucibles ($10\text{–}25\text{ g}$ charge cap).
  - **Mandatory Safety Controls:** Pre-bake all simulants under vacuum at $473\text{–}673\text{ K}$ to eliminate adsorbed $\mathrm{H_2O}$ (preventing steam-ejection explosions), cap batch charges strictly below institutional energetic-material review thresholds ($<25\text{ g}$), include overpressure relief and replaceable sacrificial sapphire/quartz window shields against vapor deposition, and perform all ignitions remotely inside an interlocked enclosure.
