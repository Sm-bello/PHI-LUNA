"""PHI-LUNA: Benchmark-driven, uncertainty-aware lunar regolith thermochemical framework."""

from phi_luna.governance import (
    FalsificationFlag,
    FalsificationReport,
    ModelMaturity,
    OperatingEnvelope,
    ReadinessAssessment,
)
from phi_luna.regolith import (
    RegolithComposition,
    load_reference_regolith,
    list_reference_regoliths,
)
from phi_luna.energy import EnergyAccountingReport, compute_three_tier_energy
from phi_luna.thermo.base import EquilibriumRequest, EquilibriumResult, ThermodynamicBackend
from phi_luna.thermo.nist_calphad_backend import NistCalphadBackend
from phi_luna.thermo.cantera_backend import CanteraBackend
from phi_luna.uq import UQConfig, UQReport, run_thermochemical_uq

__version__ = "0.3.0"

__all__ = [
    "__version__",
    "CanteraBackend",
    "EnergyAccountingReport",
    "EquilibriumRequest",
    "EquilibriumResult",
    "FalsificationFlag",
    "FalsificationReport",
    "ModelMaturity",
    "NistCalphadBackend",
    "OperatingEnvelope",
    "ReadinessAssessment",
    "RegolithComposition",
    "ThermodynamicBackend",
    "UQConfig",
    "UQReport",
    "compute_three_tier_energy",
    "list_reference_regoliths",
    "load_reference_regolith",
    "run_thermochemical_uq",
]
