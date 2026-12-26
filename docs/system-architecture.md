# System Architecture

## Design principle

PHI-LUNA uses a modular, physics-first architecture. Each component should be independently testable and should expose its inputs, outputs, assumptions, units, and provenance.

## Logical flow

```text
Data sources
   -> Feedstock representation
   -> Reaction definitions
   -> Thermodynamic calculations
   -> Mass / energy balances
   -> Thermal process model
   -> Sensitivity and uncertainty
   -> Results and visualisation
   -> Optional surrogate models
```

## Module contracts

### Feedstock model
Input: sourced composition records and metadata.
Output: normalised composition with original values preserved.
Checks: units, basis, missing values, provenance.

### Reaction model
Input: candidate species and reaction definitions.
Output: balanced reaction representation.
Checks: elemental conservation and phase labels.

### Thermodynamic engine
Input: reaction, species data, temperature, pressure, and model assumptions.
Output: thermodynamic quantities and/or equilibrium composition.
Checks: data coverage, valid state, solver convergence.

### Process model
Input: feed, reaction outputs, process configuration, and boundary conditions.
Output: stream tables and mass/energy balances.
Checks: closure residuals and unit consistency.

### Thermal model
Input: geometry or lumped parameters, material properties, heat sources, and boundary conditions.
Output: temperature histories and heat-transfer quantities.
Checks: mesh/time-step sensitivity where applicable and energy consistency.

### Uncertainty layer
Input: distributions or ranges for uncertain parameters.
Output: output distributions, sensitivity rankings, and confidence intervals where justified.
Checks: reproducible random seeds and convergence of sampling statistics.

## Data exchange

Prefer documented, versioned formats such as CSV, JSON, HDF5, or Parquet. Include a schema and units. Avoid storing derived values without retaining the source data and transformation record.

## Model status

Each module should declare one of:
- `planned`
- `prototype`
- `verified`
- `validated_for_defined_use`

Use `validated_for_defined_use` only when validation evidence and the intended domain are documented.
