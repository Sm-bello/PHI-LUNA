# Verification and Validation Plan

## Definitions

**Verification:** evidence that the computational implementation correctly solves the equations and numerical problem it claims to solve.

**Validation:** evidence that the model adequately represents the physical system for a stated purpose and domain.

## Verification checklist

- [ ] Unit and dimensional consistency checks.
- [ ] Reaction stoichiometry and elemental conservation.
- [ ] Mass-balance closure.
- [ ] Energy-balance closure.
- [ ] Numerical solver convergence checks.
- [ ] Limiting-case tests.
- [ ] Time-step or mesh sensitivity, where applicable.
- [ ] Reproducible execution from a clean environment.

## Validation pathway

1. Compare thermochemical calculations against trusted published references.
2. Compare thermal model outputs against analytical solutions or benchmark cases where possible.
3. Document discrepancies and model limitations.
4. If laboratory work is pursued, define suitable simulant properties, measurable outputs, instrumentation, and uncertainty before testing.
5. Compare measurements with model predictions without tuning away unexplained discrepancies.

A model is not validated merely because it produces plausible plots or agrees with another unvalidated model.
