# Source Code (`src/phi_luna`)

`src/phi_luna` implements the Gate 0–1 verified thermochemical, energy-accounting, uncertainty-quantification, and benchmark-falsification engine under **Apache-2.0**:

- `constants.py`: CODATA/IUPAC SI physical constants and oxide stoichiometry maps.
- `governance.py`: `ModelMaturity` state guard, separate Software vs. Physical Hardware TRL tracking, `OperatingEnvelope`, and `evaluate_experimental_falsification`.
- `regolith.py`: Provenance-tracked `RegolithComposition` loader, normalization, elemental conversion, $\mathrm{Fe^{3+}/Fe^{2+}}$ simulant bias metric, and glass vitrification enthalpy offset.
- `thermo/base.py`: Abstract `ThermodynamicBackend` and four separated phase protocols (`GasPhaseModel`, `SolidPhaseModel`, `MoltenSlagPhaseModel`, `MetalAlloyPhaseModel`).
- `thermo/nist_calphad_backend.py`: Homotopy Gordon–McBride (RAND) multi-phase Gibbs minimizer with NIST-JANAF / Robie & Hemingway / Barin data and Gibbs–Duhem-consistent subregular molten silicate slag & alloy mixing.
- `thermo/cantera_backend.py`: Optional `cantera` pure-condensed adapter implementing `ThermodynamicBackend`.
- `energy.py`: Three-tier energy ledger separating Theoretical Reaction Energy, Retained Thermal Energy, and Recoverable Useful Energy above $T_{\mathrm{pinch}}$.
- `uq.py`: Three-source uncertainty propagation (parameter, calibration, and ideal vs. non-ideal model-form discrepancy) with Saltelli–Jansen Sobol global sensitivity indices.
- `benchmarks.py` & `cli.py`: Independent YAML benchmark registry loader, blind hold-out guard, and `phi-luna` CLI.
