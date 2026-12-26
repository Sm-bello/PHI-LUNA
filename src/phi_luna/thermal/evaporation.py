"""Audited Hertz-Knudsen and background-gas-limited evaporation model (Gate 2.1).

Strictly distinguishes:
1. Species-specific vapor partial pressure P_{v,j} [Pa] at the evaporating surface / far-field
   (which drives thermodynamic equilibrium: Delta P_j = max(0, a_j * P_{eq,j}(T) - P_{v,j})).
2. Total chamber background pressure P_tot [Pa] (e.g., inert Ar purge gas), which does NOT
   enter the equilibrium vapor-pressure difference, but suppresses mass-transfer rate via
   binary gas diffusion resistance when Kn <= 1.

Explicit regimes:
- `"free_molecular"` : Upper-bound Hertz-Knudsen effusion (valid when Kn >> 1, hard vacuum).
- `"background_gas_limited"` : Harmonic resistance coupling free-molecular Hertz-Knudsen
  kinetics with stagnant-film Chapman-Enskog binary diffusion through background gas:
      J_eff,j = (1 / J_HK,j + 1 / J_diff,j)^(-1)
  Smoothly recovers exact free-molecular effusion as P_tot -> 0 and finite diffusion-limited
  evaporation (~ 1 / P_tot) in inert gas without falsely subtracting P_tot from P_eq.

Finite volatile-inventory accounting:
- Every volatile species requires an explicit `initial_inventory_kg_m2` (surface) and/or
  `initial_inventory_kg_m3` (volumetric porous bed), unless the caller explicitly sets
  `allow_unbounded_upper_bound=True` (tagged `ILLUSTRATIVE_UNBOUNDED_UPPER_BOUND`).
- No feedstock concentrations are invented inside this module.
"""

from __future__ import annotations

import math
from typing import Literal
import numpy as np
from pydantic import BaseModel, Field

from phi_luna.constants import R_GAS_J_MOL_K


class EvaporationSpecies(BaseModel):
    """Vaporization, transport, and finite inventory parameterization for one volatile species."""

    name: str
    molar_mass_kg_mol: float = Field(gt=0.0)
    normal_boiling_point_K: float = Field(gt=0.0)
    delta_h_vap_J_mol: float = Field(gt=0.0)
    activity_fraction: float = Field(
        default=1.0,
        ge=0.0,
        le=1.0,
        description="Effective thermodynamic activity / exposed surface area fraction a_j in [0, 1].",
    )
    accommodation_coefficient: float = Field(
        default=1.0,
        ge=0.0,
        le=1.0,
        description="Hertz-Knudsen evaporation coefficient alpha_evap,j in [0, 1].",
    )
    surface_vapor_partial_pressure_Pa: float = Field(
        default=0.0,
        ge=0.0,
        description=(
            "Opposing species-specific vapor partial pressure P_{v,j} [Pa] above the surface "
            "(NOT total inert chamber pressure). Defaults to 0.0 Pa (open vacuum / purged sink)."
        ),
    )
    ref_binary_diffusivity_m2_s: float = Field(
        default=1.0e-5,
        gt=0.0,
        description=(
            "Illustrative binary diffusivity D_{ref,j} [m^2/s] in background gas at "
            "(T_ref=300 K, P_ref=101325 Pa); scaled as T^(3/2) / P_tot (Chapman-Enskog)."
        ),
    )
    reference_pressure_Pa: float = 101_325.0
    # Finite volatile inventory (explicit; never invented silently)
    initial_inventory_kg_m2: float | None = Field(
        default=None,
        ge=0.0,
        description="Initial available species mass per unit exposed boundary area [kg/m^2].",
    )
    initial_inventory_kg_m3: float | None = Field(
        default=None,
        ge=0.0,
        description="Initial available species mass per unit porous-bed volume [kg/m^3].",
    )
    allow_unbounded_upper_bound: bool = Field(
        default=False,
        description="Explicit opt-in allowing infinite reservoir solely for upper-bound checks.",
    )
    inventory_basis_label: str = Field(
        default="USER_SPECIFIED",
        description="Provenance label (e.g. 'USER_SPECIFIED', 'ILLUSTRATIVE_ASSUMPTION').",
    )
    source: str = "NIST-JANAF normal boiling point + Clausius-Clapeyron"

    @property
    def latent_heat_J_kg(self) -> float:
        return self.delta_h_vap_J_mol / self.molar_mass_kg_mol

    def equilibrium_vapor_pressure_Pa(self, T: np.ndarray | float) -> np.ndarray:
        """Clausius-Clapeyron equilibrium vapor pressure P_eq,j(T) [Pa]."""
        t_arr = np.maximum(np.asarray(T, dtype=float), 50.0)
        exponent = -(self.delta_h_vap_J_mol / R_GAS_J_MOL_K) * (
            1.0 / t_arr - 1.0 / self.normal_boiling_point_K
        )
        exponent = np.clip(exponent, -700.0, 50.0)
        return self.reference_pressure_Pa * np.exp(exponent)

    def driving_pressure_diff_Pa(self, T: np.ndarray | float) -> np.ndarray:
        """Thermodynamic vapor-pressure driving force max(0, a_j * P_eq,j(T) - P_{v,j}) [Pa]."""
        p_eq_eff = self.activity_fraction * self.equilibrium_vapor_pressure_Pa(T)
        return np.maximum(0.0, p_eq_eff - self.surface_vapor_partial_pressure_Pa)

    def free_molecular_mass_flux_kg_m2_s(self, T: np.ndarray | float) -> np.ndarray:
        """Hertz-Knudsen free-molecular effusion flux J_HK,j [kg/(m^2*s)] (Kn >> 1 upper bound)."""
        t_arr = np.maximum(np.asarray(T, dtype=float), 50.0)
        dp = self.driving_pressure_diff_Pa(t_arr)
        prefactor = self.accommodation_coefficient * np.sqrt(
            self.molar_mass_kg_mol / (2.0 * math.pi * R_GAS_J_MOL_K * t_arr)
        )
        return prefactor * dp

    def diffusion_limited_mass_flux_kg_m2_s(
        self,
        T: np.ndarray | float,
        total_chamber_pressure_Pa: float,
        boundary_layer_thickness_m: float,
    ) -> np.ndarray:
        """Stagnant-film continuum diffusion flux J_diff,j [kg/(m^2*s)] for inert background gas."""
        t_arr = np.maximum(np.asarray(T, dtype=float), 50.0)
        dp = self.driving_pressure_diff_Pa(t_arr)
        if total_chamber_pressure_Pa <= 1.0e-12:
            # Vacuum limit: infinite diffusivity -> no continuum gas resistance
            return np.where(dp > 0.0, 1.0e30, 0.0)
        # Chapman-Enskog scaling D(T, P_tot) = D_ref * (T / 300)^1.5 * (101325 / P_tot)
        d_bg = (
            self.ref_binary_diffusivity_m2_s
            * (t_arr / 300.0) ** 1.5
            * (self.reference_pressure_Pa / total_chamber_pressure_Pa)
        )
        return (self.molar_mass_kg_mol * d_bg / (R_GAS_J_MOL_K * t_arr * boundary_layer_thickness_m)) * dp

    def mass_flux_kg_m2_s(
        self,
        T: np.ndarray | float,
        *,
        regime: Literal["free_molecular", "background_gas_limited"] = "background_gas_limited",
        total_chamber_pressure_Pa: float = 1.0e-6,
        boundary_layer_thickness_m: float = 0.01,
    ) -> np.ndarray:
        """Net species evaporative mass flux J_j [kg/(m^2*s)] >= 0 under explicit transport regime."""
        j_hk = self.free_molecular_mass_flux_kg_m2_s(T)
        if regime == "free_molecular":
            return j_hk
        j_diff = self.diffusion_limited_mass_flux_kg_m2_s(
            T, total_chamber_pressure_Pa, boundary_layer_thickness_m
        )
        denom = j_hk + j_diff
        return np.where(denom > 1.0e-35, (j_hk * j_diff) / np.maximum(denom, 1.0e-35), 0.0)

    def boiling_regime_exceeded(
        self, T: np.ndarray | float, total_chamber_pressure_Pa: float
    ) -> bool:
        """True if effective equilibrium vapor pressure exceeds total chamber pressure."""
        p_eq_max = float(np.max(self.activity_fraction * self.equilibrium_vapor_pressure_Pa(T)))
        return p_eq_max > total_chamber_pressure_Pa

    def with_inventory(
        self,
        *,
        initial_inventory_kg_m2: float | None = None,
        initial_inventory_kg_m3: float | None = None,
        surface_vapor_partial_pressure_Pa: float = 0.0,
        activity_fraction: float = 1.0,
        allow_unbounded_upper_bound: bool = False,
        inventory_basis_label: str = "USER_SPECIFIED",
    ) -> "EvaporationSpecies":
        """Create a configured copy with explicit finite inventory and vapor partial pressure."""
        return self.model_copy(
            update={
                "initial_inventory_kg_m2": initial_inventory_kg_m2,
                "initial_inventory_kg_m3": initial_inventory_kg_m3,
                "surface_vapor_partial_pressure_Pa": surface_vapor_partial_pressure_Pa,
                "activity_fraction": activity_fraction,
                "allow_unbounded_upper_bound": allow_unbounded_upper_bound,
                "inventory_basis_label": (
                    "ILLUSTRATIVE_UNBOUNDED_UPPER_BOUND"
                    if allow_unbounded_upper_bound
                    else inventory_basis_label
                ),
            }
        )


# Pure thermochemical vaporization constants ONLY (no invented feedstock inventories!).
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


class SpeciesMassBalance(BaseModel):
    """Per-species finite-inventory conservation ledger [kg/m^2 bed-area basis]."""

    species_name: str
    inventory_basis_label: str
    initial_inventory_kg_m2: float | None
    cumulative_evaporated_kg_m2: float
    remaining_inventory_kg_m2: float | None
    mass_balance_error_kg_m2: float
    depleted: bool
    depletion_time_s: float | None = None
    boiling_regime_exceeded: bool = False


class EvaporationModel(BaseModel):
    """Multi-species evaporation model separating P_{v,j} from total chamber pressure P_tot."""

    species: list[EvaporationSpecies] = Field(default_factory=list)
    regime: Literal["free_molecular", "background_gas_limited"] = "background_gas_limited"
    total_chamber_pressure_Pa: float = Field(
        default=1.0e-6,
        ge=0.0,
        description="Total chamber background gas pressure P_tot [Pa] (NOT species partial pressure).",
    )
    boundary_layer_thickness_m: float = Field(
        default=0.01,
        gt=0.0,
        description="Characteristic stagnant-film diffusion thickness delta_c [m] for background gas.",
    )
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

    def validate_inventories(self, *, surface_active: bool) -> None:
        """Enforce explicit finite volatile inventories (no silent infinite reservoirs)."""
        vol_active = self.specific_surface_area_m2_m3 > 0.0
        for sp in self.species:
            if surface_active and sp.initial_inventory_kg_m2 is None and not sp.allow_unbounded_upper_bound:
                raise ValueError(
                    f"Volatile species '{sp.name}' enabled for surface evaporation without "
                    "`initial_inventory_kg_m2`. Specify an explicit inventory (or set "
                    "`allow_unbounded_upper_bound=True` explicitly for upper-bound effusion checks)."
                )
            if vol_active and sp.initial_inventory_kg_m3 is None and not sp.allow_unbounded_upper_bound:
                raise ValueError(
                    f"Volatile species '{sp.name}' enabled for volumetric porous-bed evaporation "
                    "without `initial_inventory_kg_m3`. Specify an explicit inventory (or set "
                    "`allow_unbounded_upper_bound=True` explicitly)."
                )

    def species_flux_kg_m2_s(self, sp: EvaporationSpecies, T: np.ndarray | float) -> np.ndarray:
        return sp.mass_flux_kg_m2_s(
            T,
            regime=self.regime,
            total_chamber_pressure_Pa=self.total_chamber_pressure_Pa,
            boundary_layer_thickness_m=self.boundary_layer_thickness_m,
        )

    def total_mass_flux_kg_m2_s(self, T: np.ndarray | float) -> np.ndarray:
        t_arr = np.asarray(T, dtype=float)
        if not self.species:
            return np.zeros_like(t_arr, dtype=float)
        total = np.zeros_like(t_arr, dtype=float)
        for sp in self.species:
            total = total + self.species_flux_kg_m2_s(sp, t_arr)
        return total

    def total_surface_heat_flux_W_m2(self, T: np.ndarray | float) -> np.ndarray:
        t_arr = np.asarray(T, dtype=float)
        if not self.species:
            return np.zeros_like(t_arr, dtype=float)
        total = np.zeros_like(t_arr, dtype=float)
        for sp in self.species:
            total = total + self.species_flux_kg_m2_s(sp, t_arr) * sp.latent_heat_J_kg
        return np.minimum(total, self.max_flux_cap_W_m2)
