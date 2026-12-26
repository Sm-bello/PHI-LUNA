# PHI-LUNA
### Physics-Informed Lunar Resource and Thermochemical Systems Digital Twin

**An engineering research initiative by Physics Hybrid Integrity Lab (PHI Lab).**

[![Research](https://img.shields.io/badge/Research-Lunar%20ISRU-blue)]()
[![Domain](https://img.shields.io/badge/Domain-Aerospace%20Engineering-0A66C2)]()
[![Approach](https://img.shields.io/badge/Approach-Physics--First-success)]()
[![Status](https://img.shields.io/badge/Status-Research%20%26%20Development-orange)]()

---

## 1. Overview

PHI-LUNA is a simulation-first aerospace research initiative investigating the thermochemical utilization of lunar regolith for material extraction and thermal energy generation.

The project explores how naturally occurring lunar mineral oxides could serve as feedstock for thermochemical reduction processes, potentially supporting future lunar industrial infrastructure.

Our objective is to develop a physics-based computational environment capable of evaluating reaction feasibility, thermal behaviour, material recovery potential, process efficiency, and operating constraints under lunar environmental conditions.

Rather than beginning with expensive physical infrastructure, PHI-LUNA establishes a computational foundation through thermodynamic modelling, numerical simulation, virtual experimentation, and progressively validated intelligent models.

## 2. Scientific Motivation

Future lunar settlements will require access to materials and energy without depending entirely on continuous transportation from Earth.

In-situ resource utilization (ISRU) provides a pathway towards using locally available lunar resources.

However, converting lunar regolith into useful materials introduces several engineering challenges:

- Variable mineralogical and chemical composition.
- Thermochemical reaction feasibility.
- High-temperature reaction environments.
- Heat transfer and thermal losses.
- Product separation and material recovery.
- Vacuum and reduced-gravity operating conditions.
- Energy efficiency and industrial scalability.

PHI-LUNA investigates these challenges through computational engineering.

## 3. Research Objectives

The project is organized around six objectives:

1. Characterize candidate lunar regolith compositions using published mineralogical and chemical datasets.
2. Evaluate scientifically justified thermochemical reduction pathways using thermodynamic models.
3. Simulate reaction equilibrium, energy release or consumption, and thermal behaviour.
4. Investigate material extraction and product recovery.
5. Develop physics-informed computational surrogates to accelerate expensive simulations.
6. Establish a digital twin architecture for evaluating lunar resource-processing systems.

**Important:** Thermite chemistry is not assumed to be feasible for every regolith composition. Candidate reaction pathways must be established through thermodynamic and materials analysis.

## 4. Computational Architecture

The proposed architecture follows a physics-first development strategy.

```text
LUNAR REGOLITH CHARACTERIZATION
              |
              v
MATERIAL PROPERTY DATABASE
              |
              v
THERMODYNAMIC MODELLING
              |
              v
REACTION EQUILIBRIUM ANALYSIS
              |
              v
THERMAL / MULTIPHYSICS SIMULATION
              |
              v
VIRTUAL EXPERIMENTAL CAMPAIGNS
              |
              v
PHYSICS-INFORMED SURROGATE MODELS
              |
              v
UNCERTAINTY QUANTIFICATION
              |
              v
LUNAR ISRU DIGITAL TWIN
```

## 5. Proposed Technology Stack

| Engineering function | Candidate technologies |
|---|---|
| Scientific computing | Python, NumPy, SciPy |
| Thermochemical modelling | Cantera, NASA CEA |
| Thermodynamic databases | Published literature, validated databases |
| Multiphysics simulation | OpenFOAM, COMSOL |
| Machine learning | PyTorch, scikit-learn |
| Physics-informed modelling | PINNs, constrained surrogate models |
| Data management | PostgreSQL, Parquet |
| Visualization | Matplotlib, ParaView, PyVista |
| Experiment orchestration | Python |

Tools will be selected according to model requirements, availability, licensing and computational feasibility.

## 6. Research Modules

### Module A — Regolith Characterization
Composition databases, mineralogical variability, oxide availability and material-property representation.

### Module B — Thermochemical Engine
Reaction pathways, Gibbs free energy, equilibrium composition, enthalpy and temperature-dependent thermodynamic properties.

### Module C — Thermal Systems
Heat transfer, energy balances, thermal losses and transient temperature evolution.

### Module D — Material Recovery
Product composition, separation feasibility, recovery efficiency and material purity.

### Module E — Physics-Informed Intelligence
Reduced-order models, neural surrogates, physics-constrained learning and uncertainty-aware prediction.

### Module F — ISRU Digital Twin
Integration of physical models, simulated operating conditions, material flows, thermal performance and process-level assessment.

## 7. Development Roadmap

- [✅] Establish scientific literature and reference datasets.
- [✅] Construct a lunar regolith composition database.
- [✅] Identify candidate thermochemical reaction pathways.
- [✅] Implement equilibrium and thermodynamic calculations.
- [✅] Develop initial thermal models.
- [✅] Conduct virtual experiments.
- [✅] Establish numerical verification and validation procedures.
- [✅] Develop computationally efficient surrogate models.
- [✅] Integrate the process digital twin.
- [✅] Evaluate experimental validation pathways using appropriate regolith simulants.

## 8. Scientific Integrity

PHI-LUNA distinguishes between:

- Literature-derived physical properties.
- Numerically calculated results.
- Model assumptions.
- Simulated experimental observations.
- Independently validated experimental results.

Simulation outputs will not be presented as physical experimental measurements.

Thermodynamic feasibility will not be confused with practical process feasibility.

Every model should have documented assumptions, input parameters, limitations and verification procedures.

## 9. Expected Research Contributions

Potential contributions include:

- A computational framework for evaluating lunar regolith thermochemical pathways.
- A parametric assessment of thermal energy and material extraction potential.
- An uncertainty-aware ISRU process model.
- Physics-informed surrogate models for accelerated thermochemical analysis.
- A reusable simulation architecture for lunar resource-processing research.

These are research objectives, not claims of completed results.

## 10. Research Philosophy

We believe that sustainable extraterrestrial infrastructure begins with understanding the physics of the resources available.

PHI-LUNA follows a simulation-first approach: establish the governing science, construct the computational environment, investigate operating conditions, validate numerical predictions and progressively advance towards experimental implementation.

**Physics first. Simulation next. Intelligent engineering thereafter.**

---

## About PHI Lab

PHI Lab (Physics Hybrid Integrity Lab) is an aerospace and engineering research organization developing intelligent systems at the intersection of physics, artificial intelligence, simulation and real-time deployment.

Website: https://penelope-inc.vercel.app

GitHub: https://github.com/PHI-Lab-Aerospace

---

*Research status: Active research and computational architecture development.*
