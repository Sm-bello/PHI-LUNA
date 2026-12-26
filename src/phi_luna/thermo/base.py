"""Abstract interfaces and schemas for PHI-LUNA multi-phase thermodynamic backends.

Separates four physical phase domains so backends (NIST-CALPHAD, Cantera, FactSage/pycalphad
adapters) can be swapped or cross-compared for model-form uncertainty without rewriting
downstream thermal, UQ, or digital-twin modules:
1. GasPhaseModel          : volatile vapors, suboxides (SiO, Al2O, Mg, Al, Na, O2, Ar)
2. SolidPhaseModel        : stoichiometric minerals, oxides, spinels, and intermetallics
3. MoltenSlagPhaseModel   : non-ideal molten silicate/aluminate/titanate oxide melt
4. MetalAlloyPhaseModel   : ideal or non-ideal molten metallic Fe-Si-Ti-Al-Mg alloy melt
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from typing import Literal
import numpy as np
from pydantic import BaseModel, Field

from phi_luna.governance import FalsificationReport, OperatingEnvelope, ReadinessAssessment
from phi_luna.regolith import RegolithComposition


class PhaseModel(ABC):
    """Base protocol for an individual physical phase domain."""

    @property
    @abstractmethod
    def phase_domain(self) -> Literal["gas", "solid", "molten_slag", "metal_alloy"]:
        """Canonical phase domain identifier."""

    @property
    @abstractmethod
    def model_description(self) -> str:
        """Human-readable thermodynamic formalism name (e.g. 'Subregular Silicate Melt')."""

    @property
    @abstractmethod
    def species_names(self) -> list[str]:
        """Ordered species names belonging to this phase."""

    @abstractmethod
    def standard_gibbs_over_rt(self, temperature_K: float, pressure_Pa: float) -> np.ndarray:
        """Dimensionless standard chemical potential mu_i^0(T, P) / (R * T) for each species."""

    @abstractmethod
    def partial_molar_enthalpy_J_mol(
        self, temperature_K: float, moles: np.ndarray
    ) -> np.ndarray:
        """Partial molar enthalpy H_bar_i(T, x) [J/mol] including excess mixing enthalpy."""

    @abstractmethod
    def ln_activity_coefficients(
        self, temperature_K: float, moles: np.ndarray
    ) -> np.ndarray:
        """Natural log of activity coefficients ln(gamma_i(T, x)) (zeros for ideal/pure phases)."""


class GasPhaseModel(PhaseModel):
    @property
    def phase_domain(self) -> Literal["gas"]:
        return "gas"


class SolidPhaseModel(PhaseModel):
    @property
    def phase_domain(self) -> Literal["solid"]:
        return "solid"


class MoltenSlagPhaseModel(PhaseModel):
    @property
    def phase_domain(self) -> Literal["molten_slag"]:
        return "molten_slag"


class MetalAlloyPhaseModel(PhaseModel):
    @property
    def phase_domain(self) -> Literal["metal_alloy"]:
        return "metal_alloy"


class EquilibriumRequest(BaseModel):
    """SI-typed specification for a 0D thermochemical equilibrium calculation (1 kg batch basis)."""

    regolith: RegolithComposition | None = None
    custom_reactant_masses_kg: dict[str, float] | None = None
    reducer: Literal["Al", "Mg", "Al80Mg20"] = "Al"
    fuel_wt_pct: float = Field(default=20.0, ge=0.0, le=100.0)
    initial_temperature_K: float = Field(default=298.15, gt=50.0, le=3000.0)
    pressure_Pa: float = Field(default=101_325.0, gt=0.0)
    inert_argon_mass_fraction: float = Field(
        default=0.0,
        ge=0.0,
        le=0.5,
        description="Optional background Ar mass per kg condensed charge (e.g. 0.02 in closed Ar vessel).",
    )
    mode: Literal["adiabatic_HP", "isothermal_TP"] = "adiabatic_HP"
    target_temperature_K: float | None = None
    include_glass_enthalpy_offset: bool = True
    enthalpy_perturbation_J_per_kg: float = Field(
        default=0.0,
        description="Optional epistemic perturbation to initial/reaction enthalpy for UQ.",
    )


class EquilibriumResult(BaseModel):
    """Traceable, conservation-checked output of a multi-phase equilibrium calculation."""

    backend_name: str
    gas_model: str
    solid_model: str
    slag_model: str
    alloy_model: str
    mode: str
    initial_temperature_K: float
    equilibrium_temperature_K: float
    equilibrium_temperature_C: float
    pressure_Pa: float
    converged: bool
    phase_moles_per_kg_batch: dict[str, dict[str, float]]
    phase_masses_kg_per_kg_batch: dict[str, float]
    reduced_metal_extracted_kg_per_kg_batch: float
    unreacted_fuel_kg_per_kg_batch: float
    volatile_gas_mass_fraction: float
    initial_enthalpy_J_per_kg_batch: float
    equilibrium_enthalpy_J_per_kg_batch: float
    standard_reaction_enthalpy_298_J_per_kg_batch: float
    falsification: FalsificationReport
    readiness: ReadinessAssessment


class ThermodynamicBackend(ABC):
    """Pluggable multi-phase thermodynamic equilibrium engine interface."""

    @property
    @abstractmethod
    def backend_name(self) -> str:
        """Unique identifier for the thermodynamic backend."""

    @property
    @abstractmethod
    def operating_envelope(self) -> OperatingEnvelope:
        """Valid thermodynamic operating bounds."""

    @property
    @abstractmethod
    def readiness(self) -> ReadinessAssessment:
        """Current verification/validation readiness metadata."""

    @abstractmethod
    def solve_equilibrium(self, request: EquilibriumRequest) -> EquilibriumResult:
        """Solve constrained multi-phase Gibbs equilibrium (isothermal TP or adiabatic HP)."""
