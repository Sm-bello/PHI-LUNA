"""Temperature-dependent thermophysical property models for lunar regolith in vacuum.

Primary model implements Schreiner, Dominguez, Sibille, & Hoffman (2016),
"Thermophysical property models for lunar regolith", Advances in Space Research
57(5), 1209-1222 (https://doi.org/10.1016/j.asr.2015.12.035), synthesizing
Hemingway et al. (1973) low-T Apollo soil Cp, Stebbins et al. (1984) high-T
silicate Cp, and vacuum loose-regolith solid + T^3 pore-radiative conductivity.

Units: SI throughout (K, kg/m^3, J/(kg*K), W/(m*K)).
"""

from __future__ import annotations

from abc import ABC, abstractmethod
import math
from typing import Literal
import numpy as np
from pydantic import BaseModel, Field

_K_BOLTZMANN_J_K = 1.380649e-23


class ThermalPropertyModel(ABC):
    """Abstract protocol for temperature-dependent thermal properties."""

    @property
    @abstractmethod
    def model_name(self) -> str:
        """Human-readable property model identifier."""

    @property
    @abstractmethod
    def valid_temp_range_K(self) -> tuple[float, float]:
        """Declared (min_T_K, max_T_K) validity envelope."""

    @abstractmethod
    def density_kg_m3(self, T: np.ndarray) -> np.ndarray:
        """Bulk density rho(T) [kg/m^3]."""

    @abstractmethod
    def specific_heat_J_kg_K(self, T: np.ndarray) -> np.ndarray:
        """Specific heat capacity c_p(T) [J/(kg*K)]."""

    @abstractmethod
    def conductive_conductivity_W_m_K(self, T: np.ndarray) -> np.ndarray:
        """Solid/contact conductive term k_cond(T) [W/(m*K)]."""

    @abstractmethod
    def radiative_conductivity_W_m_K(self, T: np.ndarray) -> np.ndarray:
        """Pore-scale Rosseland/cubic radiative term k_rad(T) [W/(m*K)]."""

    def effective_conductivity_W_m_K(self, T: np.ndarray) -> np.ndarray:
        """Total effective thermal conductivity k_eff(T) = k_cond(T) + k_rad(T) [W/(m*K)]."""
        return self.conductive_conductivity_W_m_K(T) + self.radiative_conductivity_W_m_K(T)


class SchreinerRegolithProperties(BaseModel, ThermalPropertyModel):
    """Schreiner et al. (2016) vacuum lunar regolith effective conductivity and Cp model.

    Equations & literature audit (Gate 2.1):
      - Loose dry vacuum regolith conductivity (valid 100-1500 K, hard vacuum):
            k_eff(T) = k_cond_0 + B_rad * T^3    [W/(m*K)]
        where default coefficients compiled from Schreiner et al. (2016) literature fits are:
            k_cond_0 = 1.561e-3 W/(m*K)
            B_rad    = 5.426e-11 W/(m*K^4)
        AUDIT NOTE (PROP-001): This 1-parameter cubic fit does NOT vary explicitly with
        `bulk_density_kg_m3`; it represents loose Apollo-like dry granular soil (~1400-1800 kg/m^3).
        Above ~1250-1500 K, sintering/melting increases k_cond by 10x-100x. The optional
        `include_sintering_transition=True` sigmoid is strictly an UNVALIDATED_ENGINEERING_ASSUMPTION
        and does NOT expand the primary Schreiner loose-regolith validity envelope (100-1500 K).
      - Piecewise specific heat capacity c_p(T) [J/(kg*K)]:
            100 <= T <= 350 K : Hemingway, Robie, & Wilson (1973) Apollo 4th-order polynomial:
                -23.173 + 2.1270*T + 1.5009e-2*T^2 - 7.3699e-5*T^3 + 9.6552e-8*T^4
                (NOT valid below ~90-100 K where Debye T^3 behavior dominates.)
            350 <  T <= 1500 K: Stebbins, Carmichael, & Moret (1984) high-T silicate regression:
                953.0 + 0.2524*T - 2.645e7*T^-2
        Blended smoothly over [335, 365] K (~2.8% junction mismatch at 350 K) for C^0 stability.
    """

    bulk_density_kg_m3: float = Field(default=1500.0, gt=500.0, le=3500.0)
    k_cond_0_W_m_K: float = Field(default=1.561e-3, gt=0.0)
    b_rad_W_m_K4: float = Field(default=5.426e-11, ge=0.0)
    emissivity: float = Field(default=0.90, ge=0.0, le=1.0)
    include_sintering_transition: bool = False
    sintered_conductivity_W_m_K: float = Field(default=1.2, gt=0.0)
    t_sinter_onset_K: float = Field(default=1350.0, gt=500.0)
    t_sinter_width_K: float = Field(default=80.0, gt=1.0)
    include_pore_radiation: bool = True

    @property
    def model_name(self) -> str:
        return "Schreiner_2016_Vacuum_Lunar_Regolith"

    @property
    def valid_temp_range_K(self) -> tuple[float, float]:
        # Audit PROP-002: Never silently widen validity limits via an unvalidated sintering sigmoid.
        return (100.0, 1500.0)

    @property
    def has_unvalidated_sintering_assumption(self) -> bool:
        return self.include_sintering_transition

    def density_kg_m3(self, T: np.ndarray) -> np.ndarray:
        return np.full_like(np.asarray(T, dtype=float), self.bulk_density_kg_m3, dtype=float)

    def _cp_low(self, T: np.ndarray) -> np.ndarray:
        # Hemingway et al. (1973) fit compiled by Schreiner et al. (2016), converted to J/(kg*K)
        return 1000.0 * (
            -2.3173e-2
            + 2.1270e-3 * T
            + 1.5009e-5 * T**2
            - 7.3699e-8 * T**3
            + 9.6552e-11 * T**4
        )

    def _cp_high(self, T: np.ndarray) -> np.ndarray:
        # Stebbins et al. (1984) high-T silicate regression compiled by Schreiner et al. (2016)
        return 953.0 + 0.2524 * T - 2.645e7 / (T**2)

    def specific_heat_J_kg_K(self, T: np.ndarray) -> np.ndarray:
        t_arr = np.asarray(T, dtype=float)
        t_clamped = np.clip(t_arr, 100.0, 3500.0)
        cp_l = self._cp_low(np.clip(t_clamped, 100.0, 380.0))
        cp_h = self._cp_high(np.clip(t_clamped, 320.0, 3500.0))
        # Smooth C^0 blend across [335, 365] K
        w = np.clip((t_clamped - 335.0) / 30.0, 0.0, 1.0)
        cp = (1.0 - w) * cp_l + w * cp_h
        return np.maximum(cp, 200.0)

    def conductive_conductivity_W_m_K(self, T: np.ndarray) -> np.ndarray:
        t_arr = np.asarray(T, dtype=float)
        k_c = np.full_like(t_arr, self.k_cond_0_W_m_K, dtype=float)
        if self.include_sintering_transition:
            z = np.clip((t_arr - self.t_sinter_onset_K) / self.t_sinter_width_K, -40.0, 40.0)
            frac = 1.0 / (1.0 + np.exp(-z))
            k_c = k_c + frac * max(0.0, self.sintered_conductivity_W_m_K - self.k_cond_0_W_m_K)
        return k_c

    def radiative_conductivity_W_m_K(self, T: np.ndarray) -> np.ndarray:
        t_arr = np.asarray(T, dtype=float)
        if not self.include_pore_radiation:
            return np.zeros_like(t_arr, dtype=float)
        t_pos = np.maximum(t_arr, 0.0)
        return self.b_rad_W_m_K4 * (t_pos**3)


class ConstantThermalProperties(BaseModel, ThermalPropertyModel):
    """Constant isotropic properties for analytical conduction & radiation benchmarks."""

    rho_kg_m3: float = Field(gt=0.0)
    cp_J_kg_K: float = Field(gt=0.0)
    k_W_m_K: float = Field(gt=0.0)
    valid_min_K: float = 1.0
    valid_max_K: float = 5000.0

    @property
    def model_name(self) -> str:
        return "Constant_Isotropic_Verification"

    @property
    def valid_temp_range_K(self) -> tuple[float, float]:
        return (self.valid_min_K, self.valid_max_K)

    def density_kg_m3(self, T: np.ndarray) -> np.ndarray:
        return np.full_like(np.asarray(T, dtype=float), self.rho_kg_m3, dtype=float)

    def specific_heat_J_kg_K(self, T: np.ndarray) -> np.ndarray:
        return np.full_like(np.asarray(T, dtype=float), self.cp_J_kg_K, dtype=float)

    def conductive_conductivity_W_m_K(self, T: np.ndarray) -> np.ndarray:
        return np.full_like(np.asarray(T, dtype=float), self.k_W_m_K, dtype=float)

    def radiative_conductivity_W_m_K(self, T: np.ndarray) -> np.ndarray:
        return np.zeros_like(np.asarray(T, dtype=float), dtype=float)


class NonlinearPolynomialProperties(BaseModel, ThermalPropertyModel):
    """k(T) = k0 + k_rad * T^3 with constant rho*cp for nonlinear MMS PDE verification."""

    rho_kg_m3: float = Field(gt=0.0)
    cp_J_kg_K: float = Field(gt=0.0)
    k0_W_m_K: float = Field(gt=0.0)
    k_rad_W_m_K4: float = Field(ge=0.0)

    @property
    def model_name(self) -> str:
        return "Nonlinear_K0_Plus_KradT3_MMS"

    @property
    def valid_temp_range_K(self) -> tuple[float, float]:
        return (1.0, 5000.0)

    def density_kg_m3(self, T: np.ndarray) -> np.ndarray:
        return np.full_like(np.asarray(T, dtype=float), self.rho_kg_m3, dtype=float)

    def specific_heat_J_kg_K(self, T: np.ndarray) -> np.ndarray:
        return np.full_like(np.asarray(T, dtype=float), self.cp_J_kg_K, dtype=float)

    def conductive_conductivity_W_m_K(self, T: np.ndarray) -> np.ndarray:
        return np.full_like(np.asarray(T, dtype=float), self.k0_W_m_K, dtype=float)

    def radiative_conductivity_W_m_K(self, T: np.ndarray) -> np.ndarray:
        t_pos = np.maximum(np.asarray(T, dtype=float), 0.0)
        return self.k_rad_W_m_K4 * (t_pos**3)


# Reference room-temperature metallic filler & gas properties (documented engineering constants;
# NOT fitted parameters).
_FUEL_REF_PROPS: dict[str, dict[str, float]] = {
    "Mg": {"rho_kg_m3": 1738.0, "k_W_m_K": 156.0, "cp_J_kg_K": 1023.0},
    "Al": {"rho_kg_m3": 2700.0, "k_W_m_K": 237.0, "cp_J_kg_K": 897.0},
}

_GAS_REF_PROPS: dict[str, dict[str, float]] = {
    # Argon: k_Ar(T) = 0.0177 * (T / 300)^0.81 W/(m*K), d_Ar = 3.4e-10 m, beta = 1.65 (monatomic jump)
    "Ar": {"k_ref_W_m_K": 0.0177, "T_ref_K": 300.0, "exp_T": 0.81, "d_mol_m": 3.4e-10, "beta_jump": 1.65},
    # Air/N2 background (for rough-vacuum residual-air screening): k_air(300 K) ~ 0.0262 W/(m*K)
    "air": {"k_ref_W_m_K": 0.0262, "T_ref_K": 300.0, "exp_T": 0.81, "d_mol_m": 3.7e-10, "beta_jump": 1.95},
}


class CompositePelletProperties(BaseModel, ThermalPropertyModel):
    """Condition C1 composite porous pellet thermal property model.

    Combines four physically separate mechanisms without altering loose vacuum
    `SchreinerRegolithProperties`:
      1. Solid skeleton mixture: Maxwell-Eucken dispersion of metallic fuel filler (`Mg`/`Al`)
         inside continuous silicate regolith matrix (`k_reg_solid_W_m_K`):
             k_solid = k_reg * [k_f + 2*k_reg + 2*phi_m*(k_f - k_reg)]
                             / [k_f + 2*k_reg - phi_m*(k_f - k_reg)]
      2. Interstitial gas conduction with Knudsen/Smoluchowski temperature-jump scaling:
             lambda(T, P_tot) = k_B * T / (sqrt(2) * pi * d_mol^2 * P_tot)
             Kn_p             = lambda / d_pore
             k_gas_eff(T, P)  = k_gas_0(T) / (1 + 2 * beta_jump * Kn_p)
         Smoothly gives `k_gas_eff -> 0` as `P_tot -> 0` and `k_gas_0(T)` at continuum pressure.
      3. Packed porous bed conduction: Maxwell-Eucken with interstitial gas as continuous phase
         and the solid skeleton as dispersed phase (plus the loose solid-contact baseline
         `k_contact_W_m_K`, recovering Schreiner loose-bed conduction in hard vacuum).
         In the zero-porosity limit (`porosity -> 0`), returns `k_solid` directly.
      4. Pore-scale radiative conductivity: `k_rad(T) = b_rad_W_m_K4 * T^3` (strictly distinct
         from external surface vacuum radiation boundary emissivity).

    Note: Model represents a *green/unreacted* composite pellet mixture (no kinetic fitting).
    """

    fuel_species: Literal["Mg", "Al"] = "Mg"
    fuel_wt_pct: float = Field(default=20.0, ge=0.0, le=100.0)
    porosity: float = Field(default=0.35, ge=0.0, lt=1.0)
    total_pressure_Pa: float = Field(default=101_325.0, ge=0.0)
    gas_species: Literal["Ar", "air"] = "Ar"
    pore_diameter_m: float = Field(default=20.0e-6, gt=0.0)
    regolith_solid_density_kg_m3: float = Field(default=3000.0, gt=500.0, le=5000.0)
    regolith_solid_k_W_m_K: float = Field(default=1.5, gt=0.0)
    k_contact_W_m_K: float = Field(default=1.561e-3, ge=0.0)
    b_rad_W_m_K4: float = Field(default=5.426e-11, ge=0.0)
    emissivity: float = Field(default=0.90, ge=0.0, le=1.0)
    include_pore_radiation: bool = True
    # Optional explicit overrides for UQ / sensitivity studies
    fuel_solid_k_override_W_m_K: float | None = Field(default=None, gt=0.0)
    fuel_cp_override_J_kg_K: float | None = Field(default=None, gt=0.0)

    @property
    def model_name(self) -> str:
        return f"Composite_Pellet_{self.fuel_species}_{self.gas_species}_Smoluchowski_ME"

    @property
    def valid_temp_range_K(self) -> tuple[float, float]:
        return (150.0, 2000.0)

    @property
    def fuel_volume_fraction_in_solid(self) -> float:
        """Volume fraction phi_m of metallic filler within the dense solid skeleton."""
        w_f = self.fuel_wt_pct / 100.0
        w_r = 1.0 - w_f
        rho_f = _FUEL_REF_PROPS[self.fuel_species]["rho_kg_m3"]
        rho_r = self.regolith_solid_density_kg_m3
        v_f = w_f / rho_f
        v_r = w_r / rho_r
        return v_f / max(v_f + v_r, 1.0e-30)

    @property
    def solid_skeleton_k_W_m_K(self) -> float:
        """Maxwell-Eucken effective conductivity of the dense regolith + metal solid skeleton."""
        k_r = self.regolith_solid_k_W_m_K
        k_f = (
            self.fuel_solid_k_override_W_m_K
            if self.fuel_solid_k_override_W_m_K is not None
            else _FUEL_REF_PROPS[self.fuel_species]["k_W_m_K"]
        )
        phi = self.fuel_volume_fraction_in_solid
        if phi <= 0.0:
            return k_r
        if phi >= 1.0:
            return k_f
        return k_r * (k_f + 2.0 * k_r + 2.0 * phi * (k_f - k_r)) / (
            k_f + 2.0 * k_r - phi * (k_f - k_r)
        )

    @property
    def bulk_density_value_kg_m3(self) -> float:
        w_f = self.fuel_wt_pct / 100.0
        w_r = 1.0 - w_f
        rho_f = _FUEL_REF_PROPS[self.fuel_species]["rho_kg_m3"]
        rho_r = self.regolith_solid_density_kg_m3
        rho_solid = 1.0 / max((w_f / rho_f) + (w_r / rho_r), 1.0e-30)
        return (1.0 - self.porosity) * rho_solid

    def pore_knudsen_number(self, T: np.ndarray | float) -> np.ndarray:
        """Pore-scale Knudsen number Kn_p = lambda(T, P_tot) / d_pore."""
        t_arr = np.maximum(np.asarray(T, dtype=float), 50.0)
        if self.total_pressure_Pa <= 0.0:
            return np.full_like(t_arr, np.inf, dtype=float)
        d_mol = _GAS_REF_PROPS[self.gas_species]["d_mol_m"]
        lam = (_K_BOLTZMANN_J_K * t_arr) / (
            math.sqrt(2.0) * math.pi * (d_mol**2) * self.total_pressure_Pa
        )
        return lam / self.pore_diameter_m

    def interstitial_gas_conductivity_W_m_K(self, T: np.ndarray | float) -> np.ndarray:
        """Smoluchowski Knudsen-jump effective interstitial gas conductivity k_gas,eff(T, P_tot)."""
        t_arr = np.maximum(np.asarray(T, dtype=float), 50.0)
        if self.total_pressure_Pa <= 0.0 or self.porosity <= 0.0:
            return np.zeros_like(t_arr, dtype=float)
        gp = _GAS_REF_PROPS[self.gas_species]
        k_g0 = gp["k_ref_W_m_K"] * (t_arr / gp["T_ref_K"]) ** gp["exp_T"]
        kn_p = self.pore_knudsen_number(t_arr)
        return k_g0 / (1.0 + 2.0 * gp["beta_jump"] * kn_p)

    def density_kg_m3(self, T: np.ndarray) -> np.ndarray:
        return np.full_like(np.asarray(T, dtype=float), self.bulk_density_value_kg_m3, dtype=float)

    def specific_heat_J_kg_K(self, T: np.ndarray) -> np.ndarray:
        t_arr = np.asarray(T, dtype=float)
        w_f = self.fuel_wt_pct / 100.0
        cp_reg = SchreinerRegolithProperties().specific_heat_J_kg_K(t_arr)
        cp_f = (
            self.fuel_cp_override_J_kg_K
            if self.fuel_cp_override_J_kg_K is not None
            else _FUEL_REF_PROPS[self.fuel_species]["cp_J_kg_K"]
        )
        return (1.0 - w_f) * cp_reg + w_f * cp_f

    def conductive_conductivity_W_m_K(self, T: np.ndarray) -> np.ndarray:
        t_arr = np.asarray(T, dtype=float)
        k_s = self.solid_skeleton_k_W_m_K
        if self.porosity <= 0.0:
            return np.full_like(t_arr, k_s, dtype=float)
        phi_s = 1.0 - self.porosity
        k_g = self.interstitial_gas_conductivity_W_m_K(t_arr)
        # Maxwell-Eucken with interstitial gas as continuous phase and solid skeleton dispersed;
        # reduces cleanly to 0 in hard vacuum (leaving k_contact_W_m_K) and to k_s as eps -> 0.
        denom = k_s + 2.0 * k_g - phi_s * (k_s - k_g)
        num = k_s + 2.0 * k_g + 2.0 * phi_s * (k_s - k_g)
        k_bed_gas = np.where(k_g > 0.0, k_g * (num / np.maximum(denom, 1.0e-30)), 0.0)
        return self.k_contact_W_m_K + k_bed_gas

    def radiative_conductivity_W_m_K(self, T: np.ndarray) -> np.ndarray:
        t_arr = np.asarray(T, dtype=float)
        if not self.include_pore_radiation or self.porosity <= 0.0:
            return np.zeros_like(t_arr, dtype=float)
        return self.b_rad_W_m_K4 * (np.maximum(t_arr, 0.0) ** 3)
