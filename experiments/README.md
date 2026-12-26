# Experiments

This directory contains reproducible computational experiment definitions corresponding to the staged virtual campaign in [`docs/phd-research-program-and-proposal.md`](../docs/phd-research-program-and-proposal.md).

Use a separate folder or configuration file for each experiment. Standard identifiers:
- `LUNA-EXP-001`: feedstock mineralogy & simulant bias baseline ($\mathrm{Fe^{2+}}$ vs. $\mathrm{Fe^{3+}}$, agglutinitic glass).
- `LUNA-EXP-002`: stoichiometric reaction balancing and reducer screening ($\mathrm{Al, Mg, Ca, Si}$).
- `LUNA-EXP-003`: non-ideal thermodynamic equilibrium, $T_{\mathrm{ad}}$, and vacuum volatilization baseline.
- `LUNA-EXP-004`: ilmenite ($\mathrm{FeTiO_3}$) beneficiation & $\mathrm{CaO}$ self-fluxing threshold study.
- `LUNA-EXP-005`: vacuum ignition energy & 1D SHS radiative–conductive wave quenching study.
- `LUNA-EXP-006`: global Sobol sensitivity and epistemic uncertainty quantification study.
- `LUNA-EXP-007`: meso-scale $1/6\,g$ vs. $1\,g$ Stokes–Marangoni slag–metal droplet separation study.
- `LUNA-EXP-008`: low-RPM centrifugal crucible assist trade study.
- `LUNA-EXP-009`: 3D self-crucible skull melting & radiative heat-recuperation reactor study.
- `LUNA-EXP-010`: Monte-Carlo (`Geant4`) GCR/SEP radiation transport & thermite slag/cermet shielding study.
- `LUNA-EXP-011`: physics-constrained reduced-order / neural-operator surrogate benchmark.
- `LUNA-EXP-012`: lunar settlement circularity, lander-scrap/electrolytic $\mathrm{Al}$ regeneration, and lunar-night thermal-battery digital twin.

Every experiment must state its objective, inputs, methods, assumptions, outputs, verification checks, and limitations.
