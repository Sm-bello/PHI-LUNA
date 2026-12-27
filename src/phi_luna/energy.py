"""Three-tier thermochemical and process energy accounting (Enhancement #4).

Strictly separates:
1. Theoretical reaction energy : Maximum thermochemical enthalpy release (-Delta_r H_298)
                                 assuming equilibrium conversion cooled back to 298.15 K.
2. Retained thermal energy     : Thermal enthalpy actually retained inside the condensed
                                 product bed after accounting for incomplete conversion,
                                 vapor-phase volatilization loss, and burn-window heat loss.
3. Recoverable useful energy   : Energy practically transferable across a heat exchanger
                                 above a downstream process pinch temperature T_pinch
                                 (e.g., 400 K rover/habitat survival or 1273 K carbothermal).
"""

from __future__ import annotations

from pydantic import BaseModel, Field

from phi_luna.constants import J_PER_MJ, J_PER_WH, T_REF_K
from phi_luna.thermo.base import EquilibriumRequest, EquilibriumResult, ThermodynamicBackend


class EnergyAccountingConfig(BaseModel):
    """Process loss and heat-recovery boundary parameters for 3-tier energy accounting."""

    conversion_completeness: float = Field(
        default=1.0,
        ge=0.0,
        le=1.0,
        description="Reaction completeness fraction (1.0 = equilibrium upper bound; <1.0 partial burn).",
    )
    burn_window_radiative_loss_fraction: float = Field(
        default=0.12,
        ge=0.0,
        le=1.0,
        description="Fraction of released heat lost to surroundings/walls during reaction wave transit.",
    )
    process_pinch_temperature_K: float = Field(
        default=400.0,
        ge=200.0,
        le=2500.0,
        description="Minimum downstream useful temperature [K] below which heat cannot be harvested.",
    )
    heat_exchanger_effectiveness: float = Field(
        default=0.70,
        ge=0.0,
        le=1.0,
        description="Recuperator / TES heat-transfer effectiveness epsilon_HX in [0, 1].",
    )
    ambient_sink_temperature_K: float = Field(
        default=100.0,
        gt=10.0,
        le=500.0,
        description="Lunar night / radiator cold-sink temperature [K] for second-law exergy reference.",
    )


class EnergyAccountingReport(BaseModel):
    """Explicit separation of theoretical, retained, and recoverable useful energy."""

    # Tier 1: Theoretical reaction energy (maximum thermochemical release at T_ref = 298.15 K)
    theoretical_reaction_energy_J_per_kg_batch: float
    theoretical_reaction_energy_MJ_per_kg_batch: float
    theoretical_reaction_energy_Wh_per_kg_batch: float
    theoretical_reaction_energy_Wh_per_kg_fuel: float

    # Tier 2: Retained thermal energy (condensed sensible+latent enthalpy after vapor & burn losses)
    volatile_enthalpy_loss_J_per_kg_batch: float
    retained_thermal_energy_J_per_kg_batch: float
    retained_thermal_energy_MJ_per_kg_batch: float
    retained_thermal_energy_Wh_per_kg_batch: float

    # Tier 3: Recoverable useful energy (transferable above T_pinch with epsilon_HX)
    process_pinch_temperature_K: float
    heat_exchanger_effectiveness: float
    recoverable_useful_energy_J_per_kg_batch: float
    recoverable_useful_energy_MJ_per_kg_batch: float
    recoverable_useful_energy_Wh_per_kg_batch: float
    recoverable_useful_energy_Wh_per_kg_fuel: float
    recoverable_carnot_exergy_Wh_per_kg_batch: float

    # Diagnostic summary
    overall_thermal_utilization_ratio: float


def compute_three_tier_energy(
    backend: ThermodynamicBackend,
    request: EquilibriumRequest,
    eq_result: EquilibriumResult | None = None,
    config: EnergyAccountingConfig | None = None,
) -> EnergyAccountingReport:
    """Compute theoretical, retained, and recoverable useful energy for a batch charge."""
    cfg = config or EnergyAccountingConfig()
    res = eq_result or backend.solve_equilibrium(request)

    # Tier 1: Maximum thermochemical heat release (-Delta_r H_298 > 0 for exothermic reactions)
    q_theo_J = max(0.0, -res.standard_reaction_enthalpy_298_J_per_kg_batch)

    # Evaluate condensed-product enthalpy at T_eq, T_pinch, and T_ref to separate gas losses
    # and sub-pinch unrecoverable sensible heat accurately.
    req_tref = request.model_copy(
        update={"mode": "isothermal_TP", "target_temperature_K": T_REF_K}
    )
    res_tref = backend.solve_equilibrium(req_tref)

    # Volatile escape loss: sensible + latent vaporization energy carried away by escaping gas
    # if vapor leaves the open/vented reaction zone at T_eq rather than condensing internally.
    req_high_p = request.model_copy(
        update={
            "mode": "isothermal_TP",
            "target_temperature_K": res.equilibrium_temperature_K,
            "pressure_Pa": max(res.pressure_Pa, 5.0e6),
        }
    )
    res_condensed_at_teq = backend.solve_equilibrium(req_high_p)
    volatile_loss_J = max(
        0.0,
        res.equilibrium_enthalpy_J_per_kg_batch
        - res_condensed_at_teq.equilibrium_enthalpy_J_per_kg_batch,
    )

    # Available condensed thermal enthalpy above 298.15 K at equilibrium conversion
    condensed_sensible_latent_above_298 = max(
        0.0,
        res_condensed_at_teq.equilibrium_enthalpy_J_per_kg_batch
        - res_tref.equilibrium_enthalpy_J_per_kg_batch,
    )

    # First-Law energy partition at T_eq:
    #   condensed_sensible_latent_above_298 + volatile_loss_J == q_theo_J
    # Therefore `condensed_sensible_latent_above_298` ALREADY excludes the enthalpy carried away
    # by escaping vapor! Subtracting `volatile_loss_J` again would double-count vapor loss.
    gross_after_conv = cfg.conversion_completeness * max(
        0.0, min(q_theo_J, condensed_sensible_latent_above_298)
    )
    q_retained_J = max(0.0, gross_after_conv * (1.0 - cfg.burn_window_radiative_loss_fraction))

    # Tier 3: Recoverable useful energy above T_pinch
    T_eff_peak = T_REF_K + (res.equilibrium_temperature_K - T_REF_K) * (
        q_retained_J / max(condensed_sensible_latent_above_298, 1.0)
    )
    if T_eff_peak <= cfg.process_pinch_temperature_K:
        q_recoverable_J = 0.0
        carnot_factor = 0.0
    else:
        req_pinch = request.model_copy(
            update={
                "mode": "isothermal_TP",
                "target_temperature_K": cfg.process_pinch_temperature_K,
                "pressure_Pa": max(res.pressure_Pa, 5.0e6),
            }
        )
        res_pinch = backend.solve_equilibrium(req_pinch)
        unrecoverable_below_pinch_J = max(
            0.0,
            res_pinch.equilibrium_enthalpy_J_per_kg_batch
            - res_tref.equilibrium_enthalpy_J_per_kg_batch,
        )
        available_above_pinch_J = max(0.0, q_retained_J - unrecoverable_below_pinch_J)
        q_recoverable_J = cfg.heat_exchanger_effectiveness * available_above_pinch_J

        # Log-mean effective temperature between T_eff_peak and T_pinch for Carnot exergy bound
        t_hi = max(T_eff_peak, cfg.process_pinch_temperature_K + 1.0)
        t_lo = cfg.process_pinch_temperature_K
        t_lm = (t_hi - t_lo) / max(1.0e-9, (t_hi / t_lo) - 1.0) if abs(t_hi - t_lo) < 1.0 else (
            (t_hi - t_lo) / __import__("math").log(t_hi / t_lo)
        )
        carnot_factor = max(0.0, 1.0 - (cfg.ambient_sink_temperature_K / max(t_lm, 1.0)))

    w_fuel = max(request.fuel_wt_pct / 100.0, 1.0e-9)
    theo_wh = q_theo_J / J_PER_WH
    ret_wh = q_retained_J / J_PER_WH
    rec_wh = q_recoverable_J / J_PER_WH

    return EnergyAccountingReport(
        theoretical_reaction_energy_J_per_kg_batch=float(q_theo_J),
        theoretical_reaction_energy_MJ_per_kg_batch=float(q_theo_J / J_PER_MJ),
        theoretical_reaction_energy_Wh_per_kg_batch=float(theo_wh),
        theoretical_reaction_energy_Wh_per_kg_fuel=float(theo_wh / w_fuel),
        volatile_enthalpy_loss_J_per_kg_batch=float(volatile_loss_J),
        retained_thermal_energy_J_per_kg_batch=float(q_retained_J),
        retained_thermal_energy_MJ_per_kg_batch=float(q_retained_J / J_PER_MJ),
        retained_thermal_energy_Wh_per_kg_batch=float(ret_wh),
        process_pinch_temperature_K=cfg.process_pinch_temperature_K,
        heat_exchanger_effectiveness=cfg.heat_exchanger_effectiveness,
        recoverable_useful_energy_J_per_kg_batch=float(q_recoverable_J),
        recoverable_useful_energy_MJ_per_kg_batch=float(q_recoverable_J / J_PER_MJ),
        recoverable_useful_energy_Wh_per_kg_batch=float(rec_wh),
        recoverable_useful_energy_Wh_per_kg_fuel=float(rec_wh / w_fuel),
        recoverable_carnot_exergy_Wh_per_kg_batch=float(rec_wh * carnot_factor),
        overall_thermal_utilization_ratio=float(q_recoverable_J / q_theo_J) if q_theo_J > 0 else 0.0,
    )
