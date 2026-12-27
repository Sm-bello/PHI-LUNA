"""Constrained lunar feedstock, stoichiometry & vacuum-pressure screening engine.

Directly evaluates PHI-LUNA's differentiating engineering questions across reference feedstocks:
1. Tier 1 theoretical vs. Tier 2 retained vs. Tier 3 recoverable useful energy (`Wh_th/kg_batch`
   and `Wh_th/kg_Earth_fuel`).
2. Vacuum volatilization penalty across pressures (`1e-4 Pa` -> `200 Pa` -> `101325 Pa`).
3. Theoretically reduced metal vs. conservatively unseparated recoverable metal.
4. Literature-grounded combustion stability guardrails (MacRobbie et al. 2025, Sec. 3.2.2,
   `JSC-1A + Mg`: `< 30 wt% Mg` steady deflagration vs. `>= 30 wt% Mg` explosion/spallation risk)
   explicitly tagged `EMPIRICAL_LITERATURE_GUARDRAIL_JSC1A_MG` (NOT a universal validated law).
5. Non-dominated Pareto frontier on (`recoverable_Wh_th_per_kg_earth`, `reduced_metal_kg_per_kg_batch`).
"""

from __future__ import annotations

from typing import Literal
from pydantic import BaseModel, Field

from phi_luna.energy import EnergyAccountingConfig, compute_three_tier_energy
from phi_luna.regolith import load_reference_regolith
from phi_luna.thermo.base import EquilibriumRequest, ThermodynamicBackend
from phi_luna.thermo.nist_calphad_backend import NistCalphadBackend

DEFAULT_SCREENING_FEEDSTOCKS = (
    "APOLLO_11_10084_HIGH_TI_MARE",
    "APOLLO_12_12070_LOW_TI_MARE",
    "APOLLO_16_62231_HIGHLANDS",
    "MARE_ILMENITE_ENRICHED_60",
    "JSC_1A_MACROBBIE_2025",
)


class ScreeningPoint(BaseModel):
    """Single evaluated `(feedstock, reducer, fuel_wt_pct, pressure_Pa)` design point."""

    feedstock_id: str
    is_simulant: bool
    reducer: str
    fuel_wt_pct: float
    pressure_Pa: float
    equilibrium_temperature_K: float
    tier1_theoretical_MJ_kg: float
    tier2_retained_MJ_kg: float
    tier3_recoverable_Wh_kg_batch: float
    tier3_recoverable_Wh_kg_earth_fuel: float
    volatile_gas_mass_fraction: float
    volatile_enthalpy_loss_J_kg: float
    theoretical_reduced_metal_kg_kg_batch: float
    conservative_recoverable_metal_kg_kg_batch: float
    stability_guardrail: Literal[
        "NOMINAL_CANDIDATE",
        "EXPLOSION_SPALLATION_RISK_HIGH_MG",
        "LOW_TEMPERATURE_QUENCH_RISK",
    ]
    guardrail_provenance: str
    is_pareto_optimal: bool = False


class ScreeningReport(BaseModel):
    """Aggregated screening campaign and Pareto frontier."""

    points: list[ScreeningPoint]
    pareto_points: list[ScreeningPoint]
    pressure_sweep_summary: list[dict[str, float | str]] = Field(default_factory=list)
    beneficiation_caveat: str = (
        "MARE_ILMENITE_ENRICHED_60 omits beneficiation equipment mass, energy, and yield losses; "
        "do NOT compare directly to raw unbeneficiated regolith without charging preprocessing."
    )


def _classify_stability_guardrail(
    reducer: str, fuel_wt_pct: float, t_eq_K: float
) -> tuple[
    Literal[
        "NOMINAL_CANDIDATE",
        "EXPLOSION_SPALLATION_RISK_HIGH_MG",
        "LOW_TEMPERATURE_QUENCH_RISK",
    ],
    str,
]:
    if reducer == "Mg" and fuel_wt_pct >= 30.0:
        return (
            "EXPLOSION_SPALLATION_RISK_HIGH_MG",
            "EMPIRICAL_LITERATURE_GUARDRAIL_JSC1A_MG (MacRobbie 2025 Sec. 3.2.2: 30-40 wt% Mg exploded)",
        )
    if t_eq_K < 1400.0:
        return (
            "LOW_TEMPERATURE_QUENCH_RISK",
            "ENGINEERING_SCREENING_HEURISTIC (T_ad < 1400 K may suffer radiative quenching; requires Gate 3 kinetics)",
        )
    return (
        "NOMINAL_CANDIDATE",
        "WITHIN_THERMODYNAMIC_SCREENING_WINDOW (NOT proof of ignition or sustained combustion)",
    )


def run_feedstock_screening(
    *,
    feedstocks: tuple[str, ...] = DEFAULT_SCREENING_FEEDSTOCKS,
    reducers: tuple[Literal["Al", "Mg"], ...] = ("Al", "Mg"),
    fuel_wt_pcts: tuple[float, ...] = (18.0, 20.0, 26.0, 30.0),
    pressure_Pa: float = 200.0,
    conversion_completeness: float = 0.85,
    pinch_temperature_K: float = 400.0,
    backend: ThermodynamicBackend | None = None,
) -> ScreeningReport:
    """Screen feedstocks, reducers, and fuel loadings; extract conservative Pareto frontier."""
    engine = backend or NistCalphadBackend()
    e_cfg = EnergyAccountingConfig(
        conversion_completeness=conversion_completeness,
        process_pinch_temperature_K=pinch_temperature_K,
    )

    points: list[ScreeningPoint] = []
    for fid in feedstocks:
        reg = load_reference_regolith(fid)
        for red in reducers:
            for pct in fuel_wt_pcts:
                req = EquilibriumRequest(
                    regolith=reg,
                    reducer=red,
                    fuel_wt_pct=pct,
                    initial_temperature_K=298.15,
                    pressure_Pa=pressure_Pa,
                )
                eq = engine.solve_equilibrium(req)
                eng = compute_three_tier_energy(engine, req, eq, e_cfg)
                flag, prov = _classify_stability_guardrail(red, pct, eq.equilibrium_temperature_K)
                points.append(
                    ScreeningPoint(
                        feedstock_id=fid,
                        is_simulant=reg.is_simulant,
                        reducer=red,
                        fuel_wt_pct=pct,
                        pressure_Pa=pressure_Pa,
                        equilibrium_temperature_K=round(eq.equilibrium_temperature_K, 2),
                        tier1_theoretical_MJ_kg=round(eng.theoretical_reaction_energy_MJ_per_kg_batch, 4),
                        tier2_retained_MJ_kg=round(eng.retained_thermal_energy_MJ_per_kg_batch, 4),
                        tier3_recoverable_Wh_kg_batch=round(eng.recoverable_useful_energy_Wh_per_kg_batch, 2),
                        tier3_recoverable_Wh_kg_earth_fuel=round(eng.recoverable_useful_energy_Wh_per_kg_fuel, 2),
                        volatile_gas_mass_fraction=round(eq.volatile_gas_mass_fraction, 5),
                        volatile_enthalpy_loss_J_kg=round(eng.volatile_enthalpy_loss_J_per_kg_batch, 1),
                        theoretical_reduced_metal_kg_kg_batch=round(eq.reduced_metal_extracted_kg_per_kg_batch, 4),
                        conservative_recoverable_metal_kg_kg_batch=0.0,
                        stability_guardrail=flag,
                        guardrail_provenance=prov,
                    )
                )

    # Compute Pareto frontier among authentic lunar NOMINAL_CANDIDATE points on
    # (tier3_recoverable_Wh_kg_earth_fuel, theoretical_reduced_metal_kg_kg_batch)
    cands = [p for p in points if (not p.is_simulant and p.stability_guardrail == "NOMINAL_CANDIDATE")]
    pareto: list[ScreeningPoint] = []
    for i, a in enumerate(cands):
        dominated = False
        for j, b in enumerate(cands):
            if i == j:
                continue
            if (
                b.tier3_recoverable_Wh_kg_earth_fuel >= a.tier3_recoverable_Wh_kg_earth_fuel
                and b.theoretical_reduced_metal_kg_kg_batch >= a.theoretical_reduced_metal_kg_kg_batch
                and (
                    b.tier3_recoverable_Wh_kg_earth_fuel > a.tier3_recoverable_Wh_kg_earth_fuel
                    or b.theoretical_reduced_metal_kg_kg_batch > a.theoretical_reduced_metal_kg_kg_batch
                )
            ):
                dominated = True
                break
        if not dominated:
            a.is_pareto_optimal = True
            pareto.append(a)

    # Pressure sweep across 1e-4 Pa -> 1 Pa -> 200 Pa -> 101325 Pa for JSC-1A + 20% Mg & Apollo 11 + 20% Al
    pressure_rows: list[dict[str, float | str]] = []
    for fid, red, pct in (
        ("APOLLO_11_10084_HIGH_TI_MARE", "Al", 20.0),
        ("JSC_1A_MACROBBIE_2025", "Mg", 20.0),
    ):
        reg = load_reference_regolith(fid)
        for p_pa in (1.0e-4, 1.0, 200.0, 101_325.0):
            req = EquilibriumRequest(
                regolith=reg, reducer=red, fuel_wt_pct=pct, initial_temperature_K=298.15, pressure_Pa=p_pa
            )
            eq = engine.solve_equilibrium(req)
            eng = compute_three_tier_energy(engine, req, eq, e_cfg)
            pressure_rows.append(
                {
                    "feedstock_id": fid,
                    "reducer": red,
                    "fuel_wt_pct": pct,
                    "pressure_Pa": p_pa,
                    "T_eq_K": round(eq.equilibrium_temperature_K, 2),
                    "volatile_gas_mass_fraction": round(eq.volatile_gas_mass_fraction, 5),
                    "volatile_enthalpy_loss_kJ_kg": round(eng.volatile_enthalpy_loss_J_per_kg_batch / 1000.0, 2),
                    "tier3_Wh_kg_batch": round(eng.recoverable_useful_energy_Wh_per_kg_batch, 2),
                    "reduced_metal_kg_kg_batch": round(eq.reduced_metal_extracted_kg_per_kg_batch, 4),
                }
            )

    return ScreeningReport(points=points, pareto_points=pareto, pressure_sweep_summary=pressure_rows)
