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
import numpy as np
from pydantic import BaseModel, Field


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
