"""PHI-LUNA Gate 2: Independent 1D transient finite-volume thermal physics engine.

Strictly decoupled from `phi_luna.thermo` so thermal transport, vacuum radiation,
and evaporative mass/latent-heat losses can be verified independently against
analytical solutions, Method of Manufactured Solutions (MMS), and physical limits.
"""

from phi_luna.thermal.evaporation import (
    CoupledFuelInventory,
    DEFAULT_VOLATILE_SPECIES,
    EvaporationModel,
    EvaporationSpecies,
    SpeciesMassBalance,
    TransportUncertaintyBounds,
    VaporPressurePiece,
)
from phi_luna.thermal.properties import (
    CompositePelletProperties,
    ConstantThermalProperties,
    NonlinearPolynomialProperties,
    SchreinerRegolithProperties,
    ThermalPropertyModel,
)
from phi_luna.thermal.solver import (
    BoundaryCondition,
    ThermalResult,
    ThermalSolverConfig,
    solve_thermal_1d,
)

__all__ = [
    "BoundaryCondition",
    "CompositePelletProperties",
    "ConstantThermalProperties",
    "CoupledFuelInventory",
    "DEFAULT_VOLATILE_SPECIES",
    "EvaporationModel",
    "EvaporationSpecies",
    "NonlinearPolynomialProperties",
    "SchreinerRegolithProperties",
    "SpeciesMassBalance",
    "ThermalPropertyModel",
    "ThermalResult",
    "ThermalSolverConfig",
    "TransportUncertaintyBounds",
    "VaporPressurePiece",
    "solve_thermal_1d",
]
