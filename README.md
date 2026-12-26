# PHI-LUNA
### Physics-Based Digital Twin for Lunar Regolith Thermochemical Processing and In-Situ Resource Utilization

<p align="left">
  <img src="https://img.shields.io/badge/Research-Active%20Development-blue" alt="Research status">
  <img src="https://img.shields.io/badge/Approach-Physics--First-orange" alt="Physics first">
  <img src="https://img.shields.io/badge/Validation-Simulation--First-lightgrey" alt="Simulation first">
  <img src="https://img.shields.io/badge/Organization-PHI%20Lab-111111" alt="PHI Lab">
</p>

<img width="1408" height="640" alt="Screenshot 2026-12-26 173545" src="https://github.com/user-attachments/assets/bd016f0b-381f-4d60-997a-d1cee2744ace" />


**PHI-LUNA** is a research and engineering initiative focused on developing a physics-based computational framework for assessing thermochemical material extraction and heat-generation pathways using lunar regolith—specifically investigating **aluminothermic and magnesiothermic (thermite / geothermite / self-propagating high-temperature synthesis, SHS) reactions** across lunar mare, highlands, and beneficiated ilmenite ($\mathrm{FeTiO_3}$) feedstocks.

The project investigates whether selected thermite-type or coupled thermochemical reduction pathways can be modelled as candidate processes for lunar in-situ resource utilization (ISRU), metal/cermet extraction, and dispatchable high-grade process heat (including lunar-night thermal energy storage and endothermic ISRU coupling). It combines regolith mineralogical characterization, non-ideal CALPHAD / Gibbs reaction thermodynamics, radiative–conductive vacuum heat-transfer modelling, reduced-gravity ($1/6\,g$) slag–metal separation physics, Monte-Carlo radiation transport, uncertainty quantification, and—where justified—physics-constrained surrogate models.

> **Research status:** This repository is a simulation-first research framework under development. The presence of a model, workflow, or proposed module does not imply that a process has been experimentally demonstrated or established as viable for lunar operations.

---

## Research Documentation & Technical Monographs

| Document | Scope & Deliverables |
|---|---|
| [`docs/state-of-the-art-and-gap-analysis.md`](docs/state-of-the-art-and-gap-analysis.md) | Mare vs. highlands oxide/mineralogy audit ($\mathrm{Fe^{2+}}$ vs. terrestrial $\mathrm{Fe_2O_3}$, amorphous agglutinitic glass), thermodynamic Ellingham/enthalpy hierarchy, NASA/ESA/JAXA/ASI (*ORACLE*, MRE, FFC-Cambridge, CaRD) audit, vacuum & $1/6\,g$ physics gaps, and **P1–P10 criticality-ranked PhD gap table**. |
| [`docs/multiphysics-simulation-architecture.md`](docs/multiphysics-simulation-architecture.md) | Coupled 5-layer simulation stack (`FactSage FToxid` / `Cantera` / `pycalphad` $\rightarrow$ heterogeneous SHS kinetics & phase-field/VOF Stokes–Marangoni melt coalescence $\rightarrow$ vacuum radiative–conductive porous-bed heat transfer & Knudsen volatilization $\rightarrow$ reactor scale-up & 5-rung terrestrial validation ladder). |
| [`docs/phd-research-program-and-proposal.md`](docs/phd-research-program-and-proposal.md) | 36-month aerospace engineering doctoral research hierarchy (Years 1–3 RQs, methods, kill criteria, foundational literature), resolution of 7 core PhD research questions, governing PDEs, 8-stage engineering deliverables roadmap, and small-lab feasibility assessment. |
| [`docs/research-objectives.md`](docs/research-objectives.md) | Primary and supporting research questions, scope exclusions, and strict 5-tier evidence classification standard. |
| [`docs/scientific-foundations.md`](docs/scientific-foundations.md) | First-principles conventions for regolith composition bases, reaction stoichiometry, equilibrium limits, vacuum thermal transport, and epistemic uncertainty separation. |
| [`docs/system-architecture.md`](docs/system-architecture.md) | Modular software contracts, verification gates, data-exchange schemas, and model maturity states (`planned` $\rightarrow$ `validated_for_defined_use`). |
| [`docs/verification-and-validation.md`](docs/verification-and-validation.md) | Code verification checklist (conservation closure, MMS, mesh convergence) and terrestrial simulant validation protocol. |
| [`docs/data-governance.md`](docs/data-governance.md) | Provenance, licensing, unit traceability, and checksum rules for lunar regolith and thermochemical datasets. |
| [`docs/roadmap.md`](docs/roadmap.md) | Phase-by-phase implementation checklist from scientific definition to safety-reviewed simulant validation. |

---

## 1. Research motivation

Future lunar surface infrastructure may benefit from the ability to use locally available materials rather than relying exclusively on supplies transported from Earth. Lunar regolith is a heterogeneous mineral resource whose composition varies with location, depth, maturity, and geological history.

Thermochemical processing may offer pathways for extracting useful materials or generating process heat. However, feasibility cannot be inferred from reaction equations alone. A credible assessment must account for:

- The mineralogical and elemental composition of the selected regolith feedstock.
- Reaction pathways, reactant availability, and thermodynamic equilibrium.
- Energy requirements, heat losses, and thermal management.
- The lunar vacuum environment and relevant boundary conditions.
- Product phases, separation requirements, and material recovery.
- Process constraints, uncertainty, and scale-up considerations.

PHI-LUNA is intended to provide a traceable computational environment in which these questions can be examined before committing to physical experimentation.

## 2. Research question

**Under what feedstock, thermodynamic, thermal, and process conditions could selected thermochemical pathways applied to lunar-regolith-derived materials produce useful material products and/or process heat, and what are the principal limitations?**

The project does not assume that a particular thermite formulation is suitable for lunar use. Candidate reactions must be selected and evaluated from documented chemistry and defensible feedstock assumptions.

## 3. Objectives

1. Establish a traceable representation of candidate lunar-regolith compositions from published datasets.
2. Identify and screen candidate thermochemical reaction pathways.
3. Evaluate reaction feasibility using thermodynamic calculations and equilibrium analysis.
4. Estimate heat release or demand and model transient thermal behaviour.
5. Assess product phases, material recovery constraints, and process-level losses.
6. Quantify sensitivity to feedstock composition, operating assumptions, and model uncertainty.
7. Develop a modular digital-twin architecture that can later incorporate experimental measurements.
8. Investigate physics-informed surrogate models only after the governing physics and baseline simulations are established.

## 4. Scope and research boundaries

### Included

- Literature-grounded regolith composition and mineralogical data.
- Thermochemical reaction screening and equilibrium calculations.
- Mass and energy balances.
- Heat-transfer and thermal-process modelling.
- Parametric and uncertainty studies.
- Reproducible computational experiments.
- Optional reduced-order and physics-informed surrogate modelling.
- A documented pathway toward future laboratory validation using appropriate simulants.

### Not assumed

- That lunar regolith has one universal composition.
- That terrestrial reaction performance transfers directly to lunar conditions.
- That thermodynamic favourability guarantees useful reaction rates or practical recovery.
- That vacuum or reduced gravity can be represented by a single correction factor.
- That simulation results constitute experimental validation.
- That any proposed process is flight-ready or operationally qualified.

## 5. System architecture

```text
Published lunar data and literature
              |
              v
     Regolith composition model
              |
              v
   Candidate reaction definition
              |
              v
 Thermodynamic / equilibrium engine
              |
              v
   Mass and energy-balance model
              |
              v
     Thermal process simulation
              |
              v
 Sensitivity and uncertainty analysis
              |
              v
 Digital-twin data and model layer
              |
              v
 Optional physics-informed surrogates
              |
              v
 Reproducible reports and visualisation
```

The architecture is modular. Each model should expose its assumptions, input data, units, numerical method, and validation status.

## 6. Proposed research modules

| Module | Purpose | Initial output |
|---|---|---|
| `regolith` | Represent candidate feedstock compositions and provenance | Versioned composition records |
| `reactions` | Define and screen candidate reaction pathways | Balanced reaction definitions |
| `thermodynamics` | Calculate equilibrium and thermochemical quantities | Feasibility and equilibrium reports |
| `thermal` | Model heat transfer and thermal response | Temperature and energy histories |
| `process` | Connect reaction, feed, product, and energy balances | Process-level model |
| `uncertainty` | Evaluate parameter sensitivity and uncertainty | Sensitivity and uncertainty reports |
| `surrogates` | Explore reduced-order or physics-informed approximations | Benchmarkable surrogate models |
| `digital_twin` | Organise model state, data, and future sensor inputs | Modular digital-twin interface |

These are planned module boundaries, not claims that all modules are implemented.

## 7. Computational approach

The project follows a physics-first sequence:

1. Define the scientific question and system boundary.
2. Identify governing equations and thermochemical data sources.
3. Implement transparent analytical or numerical baselines.
4. Verify conservation laws, units, and limiting cases.
5. Compare calculations against published reference data where possible.
6. Conduct sensitivity and uncertainty analysis.
7. Introduce surrogate modelling only where it provides a measurable computational or operational benefit.

### Candidate tools

Tools will be selected according to the modelling task and available data. Candidate options include:

- **Python:** orchestration, data processing, numerical analysis, testing.
- **NumPy / SciPy:** numerical computation and optimisation.
- **Cantera:** chemical kinetics and thermodynamic calculations where the required species and phases are supported.
- **NASA CEA:** equilibrium calculations where its thermochemical database and assumptions are appropriate.
- **OpenFOAM or COMSOL:** selected heat-transfer or multiphysics studies, subject to model requirements and licensing.
- **PyVista / ParaView:** scientific visualisation.
- **PyTorch:** optional surrogate and physics-informed modelling.
- **HDF5 / Parquet / CSV:** structured experiment and simulation outputs.

No tool is mandatory merely because it appears in this list. Suitability must be documented for each use.

## 8. Initial experiments

The first computational studies should be small, interpretable, and reproducible.

| ID | Experiment | Main question |
|---|---|---|
| LUNA-EXP-001 | Feedstock composition & simulant bias baseline | How do published mare, highlands, and polar compositions differ from terrestrial simulants ($\mathrm{Fe^{3+}/Fe^{2+}}$, glass)? |
| LUNA-EXP-002 | Reaction balancing and stoichiometric screening | Which aluminothermic and magnesiothermic reduction pathways are chemically well-defined across lunar minerals? |
| LUNA-EXP-003 | Non-ideal thermodynamic equilibrium baseline | Under what $(T_0, P, \phi_{\mathrm{fuel}})$ conditions are candidate pathways thermodynamically plausible vs. volatilization-quenched? |
| LUNA-EXP-004 | Beneficiation & $\mathrm{CaO}$ self-fluxing study | What ilmenite ($\mathrm{FeTiO_3}$) enrichment or highlands blending ensures $T_{\mathrm{ad}} > T_{\mathrm{liq,slag}}$? |
| LUNA-EXP-005 | Vacuum ignition & 1D SHS thermal response | How sensitive are minimum ignition energy $E_{\mathrm{ign}}$ and wave extinction to vacuum radiative–conductive BCs? |
| LUNA-EXP-006 | Global Sobol sensitivity & uncertainty study | Which epistemic inputs ($E_{a,k}, \mu_s, \Delta H_{\mathrm{vit}}, k_{\mathrm{cond}}$) dominate output variation? |
| LUNA-EXP-007 | Meso-scale $1/6\,g$ slag–metal separation | When does Stokes buoyancy overcome slag viscosity and Marangoni drift to coalesce $\mathrm{Fe\text{-}Si\text{-}Ti}$ alloy ingots? |
| LUNA-EXP-008 | Low-RPM centrifugal crucible trade | What minimal rotational assist unlocks $>80\%$ alloy coalescence in viscous aluminosilicate slags? |
| LUNA-EXP-009 | 3D self-crucible skull & radiative recuperator | How much high-grade process heat can be recuperated to preheat green feed or charge lunar-night TES? |
| LUNA-EXP-010 | Monte-Carlo GCR/SEP radiation & shielding | How do post-reaction $\mathrm{Fe}$-depleted slags vs. cermet bricks perform under lunar GCR/SEP spectra? |
| LUNA-EXP-011 | Physics-constrained surrogate benchmark | Can stoichiometric/enthalpy-projected ROMs accelerate 3D reactor evaluations by $10^4\times$ without conservation drift? |
| LUNA-EXP-012 | Settlement circularity & thermal-battery twin | What is the ISRU Mass Payback Ratio for imported vs. lander-scrap vs. electrolytically-regenerated $\mathrm{Al}$? |

Each experiment should have a configuration file, source-data record, executable procedure, and results summary.

## 9. Repository structure

```text
PHI-LUNA/
├── README.md
├── CITATION.cff
├── codemeta.json
├── .zenodo.json
├── LICENSE-STATUS.md
├── CONTRIBUTING.md
├── CODE_OF_CONDUCT.md
├── SECURITY.md
├── .gitignore
├── .editorconfig
├── requirements.txt
├── docs/
│   ├── state-of-the-art-and-gap-analysis.md
│   ├── multiphysics-simulation-architecture.md
│   ├── phd-research-program-and-proposal.md
│   ├── research-objectives.md
│   ├── scientific-foundations.md
│   ├── system-architecture.md
│   ├── data-governance.md
│   ├── verification-and-validation.md
│   └── roadmap.md
├── data/
│   └── README.md
├── simulations/
│   └── README.md
├── src/
│   └── README.md
├── experiments/
│   └── README.md
├── models/
│   └── README.md
├── results/
│   └── README.md
└── tests/
    └── README.md
```

## 10. Reproducibility and scientific integrity

Every reported result should be traceable to:

- A clearly identified model version and experiment ID.
- Input data and its source, version, licence, and retrieval date.
- Explicit assumptions, units, and boundary conditions.
- Solver settings, numerical tolerances, and software versions.
- Verification checks and comparison data, where available.
- A distinction between computed outputs, literature values, estimates, and experimental observations.

Do not publish fabricated, unverified, or selectively presented performance metrics. Negative and inconclusive results are valid research outcomes.

## 11. Verification and validation strategy

Verification asks whether the equations are implemented and solved correctly. Validation asks whether the model represents the physical system adequately for its intended use.

Planned checks include:

- Dimensional consistency and unit tests.
- Elemental and mass conservation.
- Energy-balance closure.
- Reaction stoichiometry checks.
- Limiting-case and sensitivity checks.
- Comparison with published thermochemical reference data.
- Independent review of assumptions and data provenance.
- Future comparison with suitable laboratory measurements, if the project reaches that stage.

A simulation matching another simulation is not, by itself, physical validation.

## 12. Roadmap

### Phase 1 — Scientific definition
- Review lunar-regolith datasets and thermochemical ISRU literature.
- Define candidate feedstocks and a defensible system boundary.
- Document assumptions, reaction candidates, and data provenance.

### Phase 2 — Physics-based baseline
- Implement composition and reaction data structures.
- Build thermodynamic and equilibrium calculations.
- Establish mass and energy balances.
- Add unit tests and verification cases.

### Phase 3 — Thermal and process modelling
- Implement heat-transfer models.
- Evaluate relevant environmental boundary conditions.
- Examine product phases, separation, and process-level constraints.

### Phase 4 — Uncertainty and reduced-order modelling
- Perform sensitivity and uncertainty studies.
- Identify computational bottlenecks.
- Benchmark any surrogate against the physics-based baseline.

### Phase 5 — Experimental pathway
- Define candidate simulant requirements.
- Identify measurable quantities and instrumentation needs.
- Design a safe, appropriately reviewed laboratory validation plan.

## 13. Contributing

Contributions are welcome in literature review, thermochemical data curation, numerical modelling, software testing, visualisation, and reproducibility.

Before submitting a contribution:

1. Explain the scientific or engineering purpose.
2. State assumptions and data sources.
3. Include units and tests.
4. Distinguish proposed functionality from validated functionality.
5. Avoid uploading restricted, confidential, or third-party data without permission.

See [CONTRIBUTING.md](CONTRIBUTING.md).

## 14. About PHI Lab

**PHI Lab — Physics Hybrid Integrity Lab** is an engineering research organisation working at the intersection of physics-based modelling, intelligent systems, simulation, and deployment-oriented engineering.

The lab's research approach emphasises component- and problem-specific architectures, validation on appropriate engineering testbeds, and transparent evidence of technical readiness.

- Website / research profile: https://smbello.vercel.app
- GitHub: https://github.com/Sm-bello

## 15. Citation & Academic Indexing

If you reference the **PHI-LUNA** research framework, thermochemical screening architecture, or gap taxonomy in academic publications, please cite [`CITATION.cff`](CITATION.cff):

```bibtex
@software{sani2026philuna,
  author       = {Sani, Mohammed Bello},
  title        = {{PHI-LUNA: Physics-Based Digital Twin for Lunar Regolith Thermochemical and Metallothermic Processing}},
  year         = {2026},
  publisher    = {Physics Hybrid Integrity Lab (PHI Lab)},
  version      = {0.1.0},
  url          = {https://github.com/Sm-bello/PHI-LUNA}
}
```

**Indexing & Research Keywords:** Lunar ISRU, In-Situ Resource Utilization, Lunar Regolith Thermite, Aluminothermic Reduction, Magnesiothermic Reduction, Geothermite, Self-Propagating High-Temperature Synthesis (SHS), Ilmenite ($\mathrm{FeTiO_3}$), Anorthite, Mare vs. Highlands Regolith, CALPHAD Gibbs Free Energy Minimization, Vacuum Radiative-Conductive Heat Transfer, Reduced-Gravity ($1/6\,g$) Slag-Metal Separation, Marangoni Thermocapillary Flow, Lunar Night Thermal Energy Storage (TES), Physics-Informed Digital Twin.

## 16. Disclaimer

PHI-LUNA is an independent research project. It is not an operational lunar resource-extraction system, and it does not claim demonstrated lunar process performance. All engineering conclusions must be limited to the assumptions, data, and validation evidence documented for the relevant model.

---

*Status: Research framework under development. Update this README as modules, datasets, and validation evidence become available.*
