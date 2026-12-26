"""Hertz-Knudsen free-molecular evaporative mass and latent-heat loss model.

Models vacuum volatilization of metallic reducers (Mg, Al) and volatile lunar
species/suboxides (Na, SiO) using Clausius-Clapeyron vapor-pressure correlations
anchored to NIST-JANAF normal boiling points (101,325 Pa).

Physical regime & explicit assumptions:
- Valid upper-bound effusion flux when Knudsen number Kn >> 1 (hard/rough vacuum
  with negligible vapor re-condensation boundary layer, P_amb << P_eq(T)).
- When P_amb >= P_eq(T), net evaporation is clamped to 0.0 (no unphysical negative
  evaporation / spontaneous condensation without vapor inventory tracking).
- Does NOT resolve viscous Darcy pore-gas flow or spattering ejection; those belong
  to post-Gate-2/3 multiphase extensions.
"""

from __future__ import annotations

import math
import numpy as np
from pydantic import BaseModel, Field

from phi_luna.constants import R_GAS_J_MOL_K


class EvaporationSpecies(BaseModel):
    """Vaporization parameterization for a single volatile species (SI units)."""

    name: str
    molar_mass_kg_mol: float = Field(gt=0.0)
    normal_boiling_point_K: float = Field(gt=0.0)
    delta_h_vap_J_mol: float = Field(gt=0.0)
    activity_fraction: float = Field(
        default=1.0,
        ge=0.0,
        le=1.0,
        description="Effective surface activity / exposed volatile area fraction.",
    )
    accommodation_coefficient: float = Field(
        default=1.0,
        ge=0.0,
        le=1.0,
        description="Hertz-Knudsen evaporation coefficient alpha_evap in [0, 1].",
    )
    reference_pressure_Pa: float = 101_325.0
    source: str = "NIST-JANAF normal boiling point + Clausius-Clapeyron"

    def equilibrium_vapor_pressure_Pa(self, T: np.ndarray | float) -> np.ndarray:
        """Clausius-Clapeyron equilibrium vapor pressure P_eq(T) [Pa]."""
        t_arr = np.maximum(np.asarray(T, dtype=float), 50.0)
        exponent = -(self.delta_h_vap_J_mol / R_GAS_J_MOL_K) * (
            1.0 / t_arr - 1.0 / self.normal_boiling_point_K
        )
        # Guard float64 overflow at extreme hypothetical temperatures
        exponent = np.clip(exponent, -700.0, 50.0)
        return self.reference_pressure_Pa * np.exp(exponent)

    def mass_flux_kg_m2_s(
        self, T: np.ndarray | float, ambient_pressure_Pa: float
    ) -> np.ndarray:
        """Net evaporative mass flux J_HK [kg/(m^2*s)] >= 0."""
        t_arr = np.maximum(np.asarray(T, dtype=float), 50.0)
        p_eq = self.activity_fraction * self.equilibrium_vapor_pressure_Pa(t_arr)
        dp = np.maximum(0.0, p_eq - max(0.0, ambient_pressure_Pa))
        prefactor = self.accommodation_coefficient * np.sqrt(
            self.molar_mass_kg_mol / (2.0 * math.pi * R_GAS_J_MOL_K * t_arr)
        )
        return prefactor * dp

    def latent_heat_flux_W_m2(
        self, T: np.ndarray | float, ambient_pressure_Pa: float
    ) -> np.ndarray:
        """Evaporative latent-heat loss flux q''_evap [W/m^2] >= 0."""
        j_mass = self.mass_flux_kg_m2_s(T, ambient_pressure_Pa)
        dh_J_kg = self.delta_h_vap_J_mol / self.molar_mass_kg_mol
        return j_mass * dh_J_kg


# Standard volatile species relevant to lunar regolith thermites (NIST-JANAF reference constants)
DEFAULT_VOLATILE_SPECIES: dict[str, EvaporationSpecies] = {
    "Mg": EvaporationSpecies(
        name="Mg",
        molar_mass_kg_mol=0.024305,
        normal_boiling_point_K=1363.0,
        delta_h_vap_J_mol=128_000.0,
        source="NIST-JANAF (1998) liquid Mg vaporization",
    ),
    "Al": EvaporationSpecies(
        name="Al",
        molar_mass_kg_mol=0.026981538,
        normal_boiling_point_K=2792.0,
        delta_h_vap_J_mol=293_000.0,
        source="NIST-JANAF (1998) liquid Al vaporization",
    ),
    "Na": EvaporationSpecies(
        name="Na",
        molar_mass_kg_mol=0.02298977,
        normal_boiling_point_K=1156.0,
        delta_h_vap_J_mol=97_400.0,
        source="NIST-JANAF (1998) liquid Na vaporization",
    ),
    "SiO": EvaporationSpecies(
        name="SiO",
        molar_mass_kg_mol=0.0440845,
        normal_boiling_point_K=2153.0,
        delta_h_vap_J_mol=326_000.0,
        source="NIST-JANAF / condensed SiO suboxide reference",
    ),
}


class EvaporationModel(BaseModel):
    """Multi-species surface and optional distributed porous-bed evaporative sink."""

    species: list[EvaporationSpecies] = Field(default_factory=list)
    ambient_pressure_Pa: float = Field(default=1.0e-6, ge=0.0)
    specific_surface_area_m2_m3: float = Field(
        default=0.0,
        ge=0.0,
        description="Optional internal porous-bed volumetric evaporating area a_v [1/m].",
    )
    max_flux_cap_W_m2: float = Field(
        default=1.0e9,
        gt=0.0,
        description="Numerical overflow guard capping extreme flux spikes during Newton trials.",
    )

    def total_mass_flux_kg_m2_s(self, T: np.ndarray | float) -> np.ndarray:
        t_arr = np.asarray(T, dtype=float)
        if not self.species:
            return np.zeros_like(t_arr, dtype=float)
        total = np.zeros_like(t_arr, dtype=float)
        for sp in self.species:
            total = total + sp.mass_flux_kg_m2_s(t_arr, self.ambient_pressure_Pa)
        return total

    def total_surface_heat_flux_W_m2(self, T: np.ndarray | float) -> np.ndarray:
        t_arr = np.asarray(T, dtype=float)
        if not self.species:
            return np.zeros_like(t_arr, dtype=float)
        total = np.zeros_like(t_arr, dtype=float)
        for sp in self.species:
            total = total + sp.latent_heat_flux_W_m2(t_arr, self.ambient_pressure_Pa)
        return np.minimum(total, self.max_flux_cap_W_m2)

    def volumetric_heat_sink_W_m3(self, T: np.ndarray) -> np.ndarray:
        if not self.species or self.specific_surface_area_m2_m3 <= 0.0:
            return np.zeros_like(np.asarray(T, dtype=float), dtype=float)
        return self.specific_surface_area_m2_m3 * self.total_surface_heat_flux_W_m2(T)

    def volumetric_mass_sink_kg_m3_s(self, T: np.ndarray) -> np.ndarray:
        if not self.species or self.specific_surface_area_m2_m3 <= 0.0:
            return np.zeros_like(np.asarray(T, dtype=float), dtype=float)
        return self.specific_surface_area_m2_m3 * self.total_mass_flux_kg_m2_s(T)
