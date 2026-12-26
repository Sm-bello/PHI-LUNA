"""Thermodynamic backend abstraction separating gas, solid, molten slag, and metal alloy phases."""

from phi_luna.thermo.base import (
    EquilibriumRequest,
    EquilibriumResult,
    GasPhaseModel,
    MetalAlloyPhaseModel,
    MoltenSlagPhaseModel,
    SolidPhaseModel,
    ThermodynamicBackend,
)
from phi_luna.thermo.nist_calphad_backend import NistCalphadBackend
from phi_luna.thermo.cantera_backend import CanteraBackend

__all__ = [
    "CanteraBackend",
    "EquilibriumRequest",
    "EquilibriumResult",
    "GasPhaseModel",
    "MetalAlloyPhaseModel",
    "MoltenSlagPhaseModel",
    "NistCalphadBackend",
    "SolidPhaseModel",
    "ThermodynamicBackend",
]
