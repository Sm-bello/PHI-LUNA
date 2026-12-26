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

Each YAML benchmark declares a strict `split_role`:
- `REFERENCE_VERIFICATION`: Fundamental thermochemical or analytical verification cases (Gate 1–2).
- `CALIBRATION_SET`: Designated dataset permitted for fitting macro-kinetic parameters (Gate 3).
- `BLIND_HOLD_OUT`: Locked out-of-sample experimental dataset excluded from Gate 1–3 development and calibration; evaluated without parameter re-tuning in Gate 4. If prediction intervals miss the measured range, `phi_luna.governance` flags `MODEL_FALSIFIED`.

Run all active benchmarks with:
```bash
phi-luna audit-benchmarks
```
