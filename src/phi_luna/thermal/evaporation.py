"""Audited Hertz-Knudsen and background-gas-limited evaporation model (Gate 2.1 + C3/C4).

Gate 2.1 guarantees:
1. Strictly separates species-specific vapor partial pressure P_{v,j} [Pa] (equilibrium driving
   force max(0, a_j * P_{eq,j}(T) - P_{v,j})) from total background pressure P_tot [Pa].
2. Enforces explicit finite volatile inventories (never silently invents feedstock concentrations).

Conditions C3 & C4 upgrades:
- **C3 (SiO removal & coupled fuel depletion):**
  - Pure-liquid `"SiO"` boiling is REMOVED from `DEFAULT_VOLATILE_SPECIES` (bulk condensed SiO
    disproportionates: 2 SiO -> Si + SiO2; SiO(g) must come from Gate 1 Si + SiO2 <-> 2 SiO(g)
    equilibrium, not pure-liquid boiling). Attempting to use `"SiO"` raises `ValueError`.
  - `CoupledFuelInventory` enforces joint fuel depletion `dm_fuel/dt = -m_dot_rxn - m_dot_evap`,
    clamping step-wise loss cleanly so `m_fuel >= 0` and halting both sinks at depletion.
- **C4 (Alcock 1984 piecewise vapor pressures, transition-Kn advisory, & D_ref/delta_c bounds):**
  - `Mg`, `Al`, and `Na` use piecewise solid/liquid Alcock, Itkin, & Horrigan (1984) correlations
    (`log10(P/atm) = A + B/T + C*log10(T)`), with Kubaschewski & Alcock liquid `Mg` extension.
  - `knudsen_number()` and `is_transition_knudsen()` emit `EVAP-KN-TRANSITION` when `0.01 <= Kn <= 10`.
  - `TransportUncertaintyBounds` exposes `D_ref` and `delta_c` as explicit UQ bounds labeled
    `ILLUSTRATIVE_UNVALIDATED_RANGE` (never silently claimed as validated).
"""

from __future__ import annotations

import math
from typing import Literal
import numpy as np
from pydantic import BaseModel, Field

from phi_luna.constants import R_GAS_J_MOL_K

_K_BOLTZMANN_J_K = 1.380649e-23
_LOG10_ATM_TO_PA = math.log10(101_325.0)
_LOG10_TORR_TO_PA = math.log10(133.32236842105263)


class VaporPressurePiece(BaseModel):
    """Single solid or liquid phase correlation: log10(P / unit) = A + B/T + C*log10(T)."""

    A: float
    B: float
    C: float = 0.0
    unit: Literal["atm", "Torr", "Pa"] = "atm"
    T_min_K: float = Field(gt=0.0)
    T_max_K: float = Field(gt=0.0)
    source: str

    def pressure_Pa(self, T: np.ndarray) -> np.ndarray:
        t_safe = np.maximum(T, 50.0)
        offset = (
            _LOG10_ATM_TO_PA
            if self.unit == "atm"
            else (_LOG10_TORR_TO_PA if self.unit == "Torr" else 0.0)
        )
        log10_p = offset + self.A + (self.B / t_safe) + self.C * np.log10(t_safe)
        log10_p = np.clip(log10_p, -300.0, 20.0)
        return 10.0**log10_p


class TransportUncertaintyBounds(BaseModel):
    """Explicit UQ parameter bounds for illustrative background-gas transport inputs (C4)."""

    d_ref_min_m2_s: float = Field(default=5.0e-6, gt=0.0)
    d_ref_max_m2_s: float = Field(default=5.0e-5, gt=0.0)
    delta_c_min_m: float = Field(default=2.0e-3, gt=0.0)
    delta_c_max_m: float = Field(default=3.0e-2, gt=0.0)
    provenance_label: str = "ILLUSTRATIVE_UNVALIDATED_RANGE"
    notes: str = (
        "D_ref (at 300 K, 1 atm) and stagnant-film thickness delta_c are NOT experimentally "
        "validated constants; propagate across these bounds in UQ studies."
    )


class EvaporationSpecies(BaseModel):
    """Vaporization, transport, and finite inventory parameterization for one volatile species."""

    name: str
    molar_mass_kg_mol: float = Field(gt=0.0)
    normal_boiling_point_K: float = Field(gt=0.0)
    delta_h_vap_J_mol: float = Field(gt=0.0)
    vapor_pressure_model: Literal["clausius_clapeyron", "alcock_piecewise"] = "clausius_clapeyron"
    melting_point_K: float | None = Field(default=None, gt=0.0)
    solid_vp_piece: VaporPressurePiece | None = None
    liquid_vp_piece: VaporPressurePiece | None = None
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
            "ILLUSTRATIVE binary diffusivity D_{ref,j} [m^2/s] in background gas at "
            "(T_ref=300 K, P_ref=101325 Pa); scaled as T^(3/2) / P_tot (Chapman-Enskog). "
            "Not experimentally validated; expose via TransportUncertaintyBounds in UQ."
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
        """Equilibrium vapor pressure P_eq,j(T) [Pa] (Alcock piecewise when configured)."""
        t_arr = np.maximum(np.asarray(T, dtype=float), 50.0)
        if (
            self.vapor_pressure_model == "alcock_piecewise"
            and self.melting_point_K is not None
            and self.solid_vp_piece is not None
            and self.liquid_vp_piece is not None
        ):
            p_s = self.solid_vp_piece.pressure_Pa(t_arr)
            p_l = self.liquid_vp_piece.pressure_Pa(t_arr)
            return np.where(t_arr < self.melting_point_K, p_s, p_l)

        exponent = -(self.delta_h_vap_J_mol / R_GAS_J_MOL_K) * (
            1.0 / t_arr - 1.0 / self.normal_boiling_point_K
        )
        exponent = np.clip(exponent, -700.0, 50.0)
        return self.reference_pressure_Pa * np.exp(exponent)

    def vapor_pressure_extrapolated(self, T: np.ndarray | float) -> bool:
        """True if T falls outside the declared Alcock/Kubaschewski correlation bounds."""
        if (
            self.vapor_pressure_model != "alcock_piecewise"
            or self.solid_vp_piece is None
            or self.liquid_vp_piece is None
        ):
            return False
        t_arr = np.asarray(T, dtype=float)
        return bool(
            np.any(t_arr < self.solid_vp_piece.T_min_K)
            or np.any(t_arr > self.liquid_vp_piece.T_max_K)
        )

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
        *,
        d_ref_override_m2_s: float | None = None,
    ) -> np.ndarray:
        """Stagnant-film continuum diffusion flux J_diff,j [kg/(m^2*s)] for inert background gas."""
        t_arr = np.maximum(np.asarray(T, dtype=float), 50.0)
        dp = self.driving_pressure_diff_Pa(t_arr)
        if total_chamber_pressure_Pa <= 1.0e-12:
            return np.where(dp > 0.0, 1.0e30, 0.0)
        d_ref = d_ref_override_m2_s if d_ref_override_m2_s is not None else self.ref_binary_diffusivity_m2_s
        d_bg = (
            d_ref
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
        d_ref_override_m2_s: float | None = None,
    ) -> np.ndarray:
        """Net species evaporative mass flux J_j [kg/(m^2*s)] >= 0 under explicit transport regime."""
        j_hk = self.free_molecular_mass_flux_kg_m2_s(T)
        if regime == "free_molecular":
            return j_hk
        j_diff = self.diffusion_limited_mass_flux_kg_m2_s(
            T,
            total_chamber_pressure_Pa,
            boundary_layer_thickness_m,
            d_ref_override_m2_s=d_ref_override_m2_s,
        )
        denom = j_hk + j_diff
        return np.where(denom > 1.0e-35, (j_hk * j_diff) / np.maximum(denom, 1.0e-35), 0.0)

    def flux_uncertainty_envelope(
        self,
        T: float,
        *,
        total_chamber_pressure_Pa: float,
        bounds: TransportUncertaintyBounds | None = None,
    ) -> dict[str, float | str]:
        """Propagate illustrative (D_ref, delta_c) bounds to [min, nominal, max] mass flux (C4)."""
        b = bounds or TransportUncertaintyBounds()
        j_min = float(
            self.mass_flux_kg_m2_s(
                T,
                regime="background_gas_limited",
                total_chamber_pressure_Pa=total_chamber_pressure_Pa,
                boundary_layer_thickness_m=b.delta_c_max_m,
                d_ref_override_m2_s=b.d_ref_min_m2_s,
            )
        )
        j_nom = float(
            self.mass_flux_kg_m2_s(
                T,
                regime="background_gas_limited",
                total_chamber_pressure_Pa=total_chamber_pressure_Pa,
                boundary_layer_thickness_m=0.01,
            )
        )
        j_max = float(
            self.mass_flux_kg_m2_s(
                T,
                regime="background_gas_limited",
                total_chamber_pressure_Pa=total_chamber_pressure_Pa,
                boundary_layer_thickness_m=b.delta_c_min_m,
                d_ref_override_m2_s=b.d_ref_max_m2_s,
            )
        )
        return {
            "flux_min_kg_m2_s": j_min,
            "flux_nominal_kg_m2_s": j_nom,
            "flux_max_kg_m2_s": j_max,
            "provenance_label": b.provenance_label,
        }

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


# Condition C3: Pure-liquid "SiO" boiling intentionally REMOVED.
# Condensed bulk SiO disproportionates (2 SiO -> Si + SiO2); SiO(g) must be computed from
# Gate 1 equilibrium Si(s/l) + SiO2(s/l) <-> 2 SiO(g), NOT pure-liquid Clausius-Clapeyron.
#
# Condition C4: Piecewise solid/liquid Alcock, Itkin, & Horrigan (1984), Canadian Metallurgical
# Quarterly 23(3), 309-313, with Kubaschewski & Alcock liquid Mg extension.
DEFAULT_VOLATILE_SPECIES: dict[str, EvaporationSpecies] = {
    "Mg": EvaporationSpecies(
        name="Mg",
        molar_mass_kg_mol=0.024305,
        normal_boiling_point_K=1363.0,
        delta_h_vap_J_mol=128_000.0,
        vapor_pressure_model="alcock_piecewise",
        melting_point_K=923.0,
        solid_vp_piece=VaporPressurePiece(
            A=8.489,
            B=-7813.0,
            C=-0.8253,
            unit="atm",
            T_min_K=298.0,
            T_max_K=923.0,
            source="Alcock, Itkin, & Horrigan (1984), Can. Metall. Q. 23(3), 309-313 (Mg solid)",
        ),
        liquid_vp_piece=VaporPressurePiece(
            A=12.79,
            B=-7550.0,
            C=-1.41,
            unit="Torr",
            T_min_K=923.0,
            T_max_K=1363.0,
            source="Kubaschewski & Alcock, Metallurgical Thermochemistry (Mg liquid)",
        ),
        source="Alcock et al. (1984) Mg(s) / Kubaschewski & Alcock Mg(l)",
    ),
    "Al": EvaporationSpecies(
        name="Al",
        molar_mass_kg_mol=0.026981538,
        normal_boiling_point_K=2792.0,
        delta_h_vap_J_mol=293_000.0,
        vapor_pressure_model="alcock_piecewise",
        melting_point_K=933.47,
        solid_vp_piece=VaporPressurePiece(
            A=9.459,
            B=-17342.0,
            C=-0.7927,
            unit="atm",
            T_min_K=298.0,
            T_max_K=933.47,
            source="Alcock, Itkin, & Horrigan (1984), Can. Metall. Q. 23(3), 309-313 (Al solid)",
        ),
        liquid_vp_piece=VaporPressurePiece(
            A=5.911,
            B=-16211.0,
            C=0.0,
            unit="atm",
            T_min_K=933.47,
            T_max_K=1800.0,
            source="Alcock, Itkin, & Horrigan (1984), Can. Metall. Q. 23(3), 309-313 (Al liquid)",
        ),
        source="Alcock et al. (1984) piecewise Al(s/l)",
    ),
    "Na": EvaporationSpecies(
        name="Na",
        molar_mass_kg_mol=0.02298977,
        normal_boiling_point_K=1156.0,
        delta_h_vap_J_mol=97_400.0,
        vapor_pressure_model="alcock_piecewise",
        melting_point_K=370.95,
        solid_vp_piece=VaporPressurePiece(
            A=5.298,
            B=-5603.0,
            C=0.0,
            unit="atm",
            T_min_K=298.0,
            T_max_K=370.95,
            source="Alcock, Itkin, & Horrigan (1984), Can. Metall. Q. 23(3), 309-313 (Na solid)",
        ),
        liquid_vp_piece=VaporPressurePiece(
            A=4.704,
            B=-5377.0,
            C=0.0,
            unit="atm",
            T_min_K=370.95,
            T_max_K=700.0,
            source="Alcock, Itkin, & Horrigan (1984), Can. Metall. Q. 23(3), 309-313 (Na liquid)",
        ),
        source="Alcock et al. (1984) piecewise Na(s/l)",
    ),
}


class CoupledFuelInventory(BaseModel):
    """Condition C3: Joint mass ledger coupling reaction consumption & evaporative loss.

    Enforces:
        dm_fuel / dt = -m_dot_rxn - m_dot_evap
    stopping both sinks cleanly at `m_fuel == 0` so cumulative consumption + evaporation
    never exceeds initial unreacted fuel inventory.
    """

    species_name: str
    initial_fuel_kg_m2: float = Field(ge=0.0)
    remaining_fuel_kg_m2: float = Field(ge=0.0)
    cumulative_reacted_kg_m2: float = Field(default=0.0, ge=0.0)
    cumulative_evaporated_kg_m2: float = Field(default=0.0, ge=0.0)

    @property
    def depleted(self) -> bool:
        return self.remaining_fuel_kg_m2 <= 1.0e-15 * max(self.initial_fuel_kg_m2, 1.0e-12)

    @property
    def mass_balance_error_kg_m2(self) -> float:
        return (
            self.initial_fuel_kg_m2
            - self.remaining_fuel_kg_m2
            - self.cumulative_reacted_kg_m2
            - self.cumulative_evaporated_kg_m2
        )

    def step(
        self,
        *,
        dt_s: float,
        reaction_rate_kg_m2_s: float,
        evaporation_rate_kg_m2_s: float,
    ) -> tuple[float, float]:
        """Advance inventory by dt_s; returns actual (reacted_kg_m2, evaporated_kg_m2) taken."""
        if dt_s < 0.0:
            raise ValueError("dt_s must be non-negative.")
        r_req = max(0.0, reaction_rate_kg_m2_s) * dt_s
        e_req = max(0.0, evaporation_rate_kg_m2_s) * dt_s
        tot_req = r_req + e_req
        if self.depleted or tot_req <= 0.0:
            return 0.0, 0.0
        scale = 1.0 if tot_req <= self.remaining_fuel_kg_m2 else (self.remaining_fuel_kg_m2 / tot_req)
        r_act = r_req * scale
        e_act = e_req * scale
        self.cumulative_reacted_kg_m2 += r_act
        self.cumulative_evaporated_kg_m2 += e_act
        self.remaining_fuel_kg_m2 = max(0.0, self.remaining_fuel_kg_m2 - (r_act + e_act))
        return r_act, e_act


class SpeciesMassBalance(BaseModel):
    """Per-species finite-inventory conservation ledger [kg/m^2 bed-area basis]."""

    species_name: str
    inventory_basis_label: str
    initial_inventory_kg_m2: float | None
    cumulative_reacted_kg_m2: float = 0.0
    cumulative_evaporated_kg_m2: float
    remaining_inventory_kg_m2: float | None
    mass_balance_error_kg_m2: float
    depleted: bool
    depletion_time_s: float | None = None
    boiling_regime_exceeded: bool = False
    vapor_pressure_extrapolated: bool = False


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
        description=(
            "ILLUSTRATIVE stagnant-film diffusion thickness delta_c [m] for background gas. "
            "Not experimentally validated; expose via TransportUncertaintyBounds in UQ."
        ),
    )
    background_gas_diameter_m: float = Field(
        default=3.4e-10,
        gt=0.0,
        description="Kinetic collision diameter of background gas [m] (Ar default: 3.4e-10 m).",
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
    transport_bounds: TransportUncertaintyBounds = Field(default_factory=TransportUncertaintyBounds)

    def knudsen_number(self, T: float) -> float:
        """Knudsen number Kn = lambda(T, P_tot) / delta_c for background gas transport (C4)."""
        if self.total_chamber_pressure_Pa <= 0.0:
            return float("inf")
        t_safe = max(float(T), 50.0)
        lam = (_K_BOLTZMANN_J_K * t_safe) / (
            math.sqrt(2.0) * math.pi * (self.background_gas_diameter_m**2) * self.total_chamber_pressure_Pa
        )
        return lam / self.boundary_layer_thickness_m

    def is_transition_knudsen(self, T: float) -> bool:
        """True in transition regime (0.01 <= Kn <= 10), e.g., rough vacuum 1-200 Pa."""
        kn = self.knudsen_number(T)
        return 0.01 <= kn <= 10.0

    def validate_inventories(self, *, surface_active: bool) -> None:
        """Enforce finite inventories and block pure-liquid SiO boiling (C3)."""
        vol_active = self.specific_surface_area_m2_m3 > 0.0
        for sp in self.species:
            if sp.name.strip().upper() == "SIO":
                raise ValueError(
                    "Pure-liquid 'SiO' boiling is disabled (Condition C3): condensed bulk SiO "
                    "disproportionates (2 SiO -> Si + SiO2). Evaluate SiO(g) via Gate 1 "
                    "equilibrium (Si + SiO2 <-> 2 SiO(g)) instead."
                )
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
