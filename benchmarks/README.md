# PHI-LUNA Independent Benchmark Registry

Every quantitative claim in PHI-LUNA is anchored to an auditable benchmark record in one of five domain directories:

```text
benchmarks/
├── regolith/        # Mineralogical, oxide-to-element, and simulant Fe3+/Fe2+ bias checks
├── thermodynamics/  # NIST-JANAF and published regolith-thermite equilibrium T_ad & enthalpy
├── thermal/         # Vacuum radiative-conductive heat-transfer & MMS benchmarks (Gate 2)
├── combustion/      # 1 atm inert-gas propagation calibration datasets (Gate 3)
└── vacuum/          # Held-out rough/high-vacuum blind validation datasets (Gate 4)
```

## Split Discipline

Each YAML benchmark declares a YAML `split_role` used by the runner:
- `REFERENCE_VERIFICATION`: Active Gate 1–2 checks (note: self-encoded checks are classified as `SANITY_CHECK` or `ANALYTICAL_VERIFICATION`, not experimental validation).
- `CALIBRATION_SET`: Designated dataset permitted for fitting macro-kinetic parameters (Gate 3) once full-paper provenance is verified.
- `BLIND_HOLD_OUT`: Runner lock flag keeping a dataset out of Gate 1–3 development and calibration. **Terminology note (Gate 2.2 Audit):** a published dataset whose target value is already known to the development team is **`HELD_OUT_VALIDATION`**, *not* genuinely blind validation.

## Gate 2.2 Primary Classification Taxonomy

See [`docs/benchmark-registry-audit.md`](../docs/benchmark-registry-audit.md) for the authoritative classification and acceptance-criteria audit across all 6 registered benchmarks:
- `ANALYTICAL_VERIFICATION` — Exact analytical / stoichiometric identity check.
- `NUMERICAL_VERIFICATION` — Convergence, MMS, or solver-accuracy check (unit/pytest suite).
- `SANITY_CHECK` — Self-consistency check evaluating inputs already encoded in the repo.
- `CROSS_MODEL_COMPARISON` — Comparison against another computational model (NOT experimental validation).
- `EXPERIMENTAL_VALIDATION` — Comparison against verified independent laboratory measurements.
- `HELD_OUT_VALIDATION` — Excluded from calibration, evaluated without retuning (known to team ≠ genuinely blind).

Values lacking full-paper verification are marked `UNVERIFIED_SOURCE`. Benchmarks without an empirically defended pass/fail threshold are flagged `INFORMATIONAL_ONLY`.

Run all active benchmarks with:
```bash
phi-luna audit-benchmarks
```
