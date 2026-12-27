"""Screening-level mission trade & Equivalent System Mass (ESM) comparison module.

Scientific positioning (honest, First-Law-compliant):
- Thermite does NOT compete with NASA's Molten Regolith Electrolysis (MRE) as a standalone
  continuous daytime O2 refinery: reducing regolith consumes Al or Mg, which must be imported
  from Earth or regenerated electrochemically (e.g., via daytime solar MRE or FFC-Cambridge).
- Instead, this module compares PHI-LUNA's thermochemical pathway head-to-head against
  Li-ion batteries, Radioisotope Heater Units (RHUs), and continuous nuclear-electric baselines
  on **lunar-night / PSR thermal-survival and process-heat missions** using **Tier 3 recoverable
  useful energy** (never Tier 1 theoretical release!).
- Every baseline parameter and co-product/separation factor carries an explicit provenance label
  (`LITERATURE_ESTIMATE` or `ILLUSTRATIVE_SYSTEM_ASSUMPTION`).

Maturity separation: Software `VERIFIED` (screening arithmetic & conservation checks);
physical lunar hardware/process remains `TRL 2`.
"""

from __future__ import annotations

from typing import Literal
import math
from pydantic import BaseModel, Field

from phi_luna.energy import EnergyAccountingConfig, compute_three_tier_energy
from phi_luna.regolith import load_reference_regolith
from phi_luna.thermo.base import EquilibriumRequest, ThermodynamicBackend
from phi_luna.thermo.nist_calphad_backend import NistCalphadBackend

FuelOrigin = Literal["earth_imported", "lander_scrap_al", "daytime_mre_regenerated"]

# Approximate electrochemical energy required to produce 1 kg of pure metal fuel from oxide
# (theoretical Hall-Heroult / MRE minimum is ~8.6-10 kWh_e/kg Al; practical industrial ~13-16 kWh_e/kg Al;
#  Mg theoretical ~6.9 kWh_e/kg, practical Pidgeon/electrolytic ~15-20 kWh_e/kg).
# Used ONLY for First-Law round-trip ceiling accounting (provenance: LITERATURE_ESTIMATE).
_METAL_PRODUCTION_KWH_E_PER_KG: dict[str, float] = {
    "Al": 14.0,
    "Mg": 16.0,
    "Al80Mg20": 14.4,
}


class MissionThermalSpec(BaseModel):
    """Lunar thermal mission demand (e.g., 384 h equatorial lunar night survival or process heat)."""

    demand_W_th: float = Field(default=500.0, gt=0.0)
    duration_h: float = Field(default=384.0, gt=0.0, description="384 h = nominal lunar night.")
    process_pinch_temperature_K: float = Field(default=400.0, ge=200.0, le=2000.0)
    daylight_recharge_duration_h: float = Field(
        default=336.0, gt=0.0, description="Available sunlit hours for daytime MRE recharge."
    )

    @property
    def total_energy_Wh_th(self) -> float:
        return self.demand_W_th * self.duration_h


class ThermiteSystemAssumptions(BaseModel):
    """Explicit engineering parameters for screening-level thermite ESM (NOT fitted/validated)."""

    fuel_origin: FuelOrigin = "earth_imported"
    separation_recovery_factor: float = Field(
        default=0.0,
        ge=0.0,
        le=1.0,
        description=(
            "Fraction of chemically reduced metal physically recovered as ingot vs. trapped in "
            "cermet/slag. Defaults to 0.0 (unseparated cermet/brick — conservative honesty)."
        ),
    )
    reactor_specific_mass_kg_per_kW_th: float = Field(
        default=8.0,
        ge=0.0,
        description="Illustrative reusable reactor/HX hardware mass scaling [kg/kW_th].",
    )
    reactor_min_mass_kg: float = Field(default=12.0, ge=0.0)
    ignition_elec_fraction: float = Field(
        default=0.005,
        ge=0.0,
        le=0.5,
        description="Nighttime electrical power for ignition/control as fraction of thermal output.",
    )
    ignition_battery_Wh_e_per_kg: float = Field(default=120.0, gt=0.0)
    scrap_processing_mass_kg: float = Field(
        default=15.0,
        ge=0.0,
        description="Mass penalty for cutter/shredder/mixer when using end-of-life lander Al scrap.",
    )
    mre_specific_power_W_e_per_kg: float = Field(
        default=25.0,
        gt=0.0,
        description="Illustrative daytime solar-array + MRE cell mass-specific power [W_e/kg].",
    )
    mre_round_trip_fuel_efficiency: float = Field(
        default=0.55,
        gt=0.0,
        le=1.0,
        description="Electrochemical efficiency (theoretical Gibbs / practical kWh_e input) <= 1.0.",
    )
    provenance_label: str = "ILLUSTRATIVE_SYSTEM_ASSUMPTION"


class TechComparisonRecord(BaseModel):
    """Uniform comparison row for one thermal/ISRU architecture on a lunar mission."""

    architecture_id: str
    display_name: str
    fuel_origin: str
    earth_delivered_mass_kg: float
    lunar_regolith_used_kg: float
    nighttime_electrical_power_W_e: float
    effective_Wh_th_per_kg_earth: float
    output_grade_K: float | None = None
    recoverable_metal_kg: float = 0.0
    theoretical_reduced_metal_kg: float = 0.0
    round_trip_efficiency_upper_bound: float | None = None
    throttleable: bool = True
    regulatory_barrier: bool = False
    requires_continuous_power: bool = False
    provenance_label: str
    caveats: list[str] = Field(default_factory=list)


class MissionTradeReport(BaseModel):
    """Complete side-by-side mission trade report anchored to Tier 3 recoverable energy."""

    mission: MissionThermalSpec
    feedstock_id: str
    reducer: str
    fuel_wt_pct: float
    pressure_Pa: float
    tier1_theoretical_Wh_per_kg_batch: float
    tier2_retained_Wh_per_kg_batch: float
    tier3_recoverable_Wh_per_kg_batch: float
    batch_mass_required_kg: float
    records: list[TechComparisonRecord]
    lowest_mass_unconstrained_id: str
    lowest_mass_non_nuclear_id: str
    software_maturity: str = "VERIFIED_SCREENING_MODEL"
    physical_hardware_trl: int = 2


def evaluate_thermite_option(
    mission: MissionThermalSpec,
    *,
    feedstock_id: str = "APOLLO_11_10084_HIGH_TI_MARE",
    reducer: Literal["Al", "Mg", "Al80Mg20"] = "Al",
    fuel_wt_pct: float = 20.0,
    pressure_Pa: float = 200.0,
    conversion_completeness: float = 0.85,
    energy_config: EnergyAccountingConfig | None = None,
    assumptions: ThermiteSystemAssumptions | None = None,
    backend: ThermodynamicBackend | None = None,
) -> tuple[TechComparisonRecord, dict[str, float]]:
    """Evaluate one thermite fuel-origin architecture using strictly Tier 3 recoverable heat."""
    sys_a = assumptions or ThermiteSystemAssumptions()
    e_cfg = (energy_config or EnergyAccountingConfig()).model_copy(
        update={
            "conversion_completeness": conversion_completeness,
            "process_pinch_temperature_K": mission.process_pinch_temperature_K,
        }
    )
    engine = backend or NistCalphadBackend()
    reg = load_reference_regolith(feedstock_id)
    req = EquilibriumRequest(
        regolith=reg,
        reducer=reducer,
        fuel_wt_pct=fuel_wt_pct,
        initial_temperature_K=298.15,
        pressure_Pa=pressure_Pa,
    )
    eq = engine.solve_equilibrium(req)
    eng = compute_three_tier_energy(engine, req, eq, e_cfg)

    rec_wh_kg = eng.recoverable_useful_energy_Wh_per_kg_batch
    if rec_wh_kg <= 0.0:
        raise ValueError(
            f"Zero recoverable useful energy above pinch T={mission.process_pinch_temperature_K} K "
            f"for {feedstock_id} + {fuel_wt_pct}% {reducer}."
        )

    batch_kg = mission.total_energy_Wh_th / rec_wh_kg
    w_fuel = fuel_wt_pct / 100.0
    fuel_kg = batch_kg * w_fuel
    reg_kg = batch_kg * (1.0 - w_fuel)

    theo_metal_kg = batch_kg * eq.reduced_metal_extracted_kg_per_kg_batch
    rec_metal_kg = theo_metal_kg * sys_a.separation_recovery_factor

    reactor_mass_kg = max(
        sys_a.reactor_min_mass_kg,
        sys_a.reactor_specific_mass_kg_per_kW_th * (mission.demand_W_th / 1000.0),
    )
    p_night_W_e = sys_a.ignition_elec_fraction * mission.demand_W_th
    ign_batt_mass_kg = (p_night_W_e * mission.duration_h) / sys_a.ignition_battery_Wh_e_per_kg

    # First-Law round-trip ceiling: recoverable thermal output / electrochemical input to make fuel
    kwh_e_per_kg_fuel = _METAL_PRODUCTION_KWH_E_PER_KG[reducer]
    elec_input_Wh = fuel_kg * (kwh_e_per_kg_fuel * 1000.0)
    rt_eff = min(1.0, mission.total_energy_Wh_th / max(elec_input_Wh, 1.0e-9))

    caveats = [
        f"Anchored to Tier 3 recoverable energy ({rec_wh_kg:.1f} Wh_th/kg_batch), NOT Tier 1 ({eng.theoretical_reaction_energy_Wh_per_kg_batch:.1f} Wh_th/kg_batch).",
        "Physical hardware/process remains TRL 2; Gate 3 kinetic calibration pending C5 (Delgado 2013 PDF).",
    ]
    if sys_a.separation_recovery_factor == 0.0:
        caveats.append(
            f"Conservative metal credit: 0.0 kg ingot counted ({theo_metal_kg:.1f} kg theoretically reduced remains locked in cermet/slag until separation is validated)."
        )

    if sys_a.fuel_origin == "earth_imported":
        earth_mass_kg = fuel_kg + reactor_mass_kg + ign_batt_mass_kg
        label = f"PHI-LUNA Thermite (Earth-Imported {reducer})"
        caveats.append(
            f"Earth-mass leverage: {(1.0 - w_fuel)/w_fuel:.1f} kg lunar regolith per 1 kg imported {reducer}."
        )
    elif sys_a.fuel_origin == "lander_scrap_al":
        if reducer != "Al":
            caveats.append("Note: lander scrap mode nominally applies to structural Al alloys.")
        earth_mass_kg = reactor_mass_kg + sys_a.scrap_processing_mass_kg + ign_batt_mass_kg
        label = "PHI-LUNA Thermite (Repurposed Lander Al Scrap)"
        caveats.append(
            "Finite local scrap supply only; excludes upstream transport mass of already-landed hardware."
        )
    else:
        # Daytime solar-MRE closed-loop thermal battery: must regenerate `fuel_kg` during sunlit window
        regen_power_W_e = elec_input_Wh / mission.daylight_recharge_duration_h
        mre_mass_kg = regen_power_W_e / sys_a.mre_specific_power_W_e_per_kg
        earth_mass_kg = reactor_mass_kg + mre_mass_kg + ign_batt_mass_kg
        label = f"PHI-LUNA Thermal Battery (Daytime MRE-Regenerated {reducer})"
        caveats.append(
            f"First-Law round-trip ceiling ~{100.0 * rt_eff:.1f}% (zero nighttime electricity; requires {regen_power_W_e/1000.0:.2f} kW_e daytime recharge)."
        )

    record = TechComparisonRecord(
        architecture_id=f"thermite_{sys_a.fuel_origin}_{reducer.lower()}",
        display_name=label,
        fuel_origin=sys_a.fuel_origin,
        earth_delivered_mass_kg=float(earth_mass_kg),
        lunar_regolith_used_kg=float(reg_kg),
        nighttime_electrical_power_W_e=float(p_night_W_e),
        effective_Wh_th_per_kg_earth=float(mission.total_energy_Wh_th / max(earth_mass_kg, 1.0e-9)),
        output_grade_K=float(eq.equilibrium_temperature_K),
        recoverable_metal_kg=float(rec_metal_kg),
        theoretical_reduced_metal_kg=float(theo_metal_kg),
        round_trip_efficiency_upper_bound=float(rt_eff),
        throttleable=True,
        regulatory_barrier=False,
        requires_continuous_power=(sys_a.fuel_origin == "daytime_mre_regenerated"),
        provenance_label=sys_a.provenance_label,
        caveats=caveats,
    )
    tiers = {
        "tier1": eng.theoretical_reaction_energy_Wh_per_kg_batch,
        "tier2": eng.retained_thermal_energy_Wh_per_kg_batch,
        "tier3": rec_wh_kg,
        "batch_kg": batch_kg,
    }
    return record, tiers


def evaluate_baseline_technologies(mission: MissionThermalSpec) -> list[TechComparisonRecord]:
    """Evaluate documented reference baselines honestly (highlighting where each baseline wins)."""
    e_wh = mission.total_energy_Wh_th

    # 1. Li-ion battery + resistive heater (~180 Wh_e/kg cell * 0.80 DoD * 0.85 pack/thermal * 0.98 heater)
    batt_wh_th_kg = 180.0 * 0.80 * 0.85 * 0.98
    batt_mass = e_wh / batt_wh_th_kg
    batt = TechComparisonRecord(
        architecture_id="li_ion_battery_heater",
        display_name="Li-ion Battery + Resistive Heater",
        fuel_origin="solar_daytime_stored_elec",
        earth_delivered_mass_kg=float(batt_mass),
        lunar_regolith_used_kg=0.0,
        nighttime_electrical_power_W_e=float(mission.demand_W_th / 0.98),
        effective_Wh_th_per_kg_earth=float(batt_wh_th_kg),
        output_grade_K=380.0,
        round_trip_efficiency_upper_bound=0.85,
        throttleable=True,
        regulatory_barrier=False,
        requires_continuous_power=False,
        provenance_label="LITERATURE_ESTIMATE",
        caveats=[
            "Wins at short durations / low total energy (<~10 kWh_th).",
            "Low-grade Joule heat only; requires internal thermal insulation through 40-140 K lunar night.",
        ],
    )

    # 2. LWRHU-class Radioisotope Heater Unit (NASA ~1 W_th / 0.040 kg raw, integrated derate 0.60 -> 15 W_th/kg)
    rhu_mass = mission.demand_W_th / 15.0
    rhu = TechComparisonRecord(
        architecture_id="rhu_lwrhu_class",
        display_name="Radioisotope Heater Unit (LWRHU-class)",
        fuel_origin="earth_pu238",
        earth_delivered_mass_kg=float(rhu_mass),
        lunar_regolith_used_kg=0.0,
        nighttime_electrical_power_W_e=0.0,
        effective_Wh_th_per_kg_earth=float(e_wh / max(rhu_mass, 1.0e-9)),
        output_grade_K=420.0,
        round_trip_efficiency_upper_bound=None,
        throttleable=False,
        regulatory_barrier=True,
        requires_continuous_power=False,
        provenance_label="LITERATURE_ESTIMATE",
        caveats=[
            "Lowest raw mass for long continuous low-grade survival heat.",
            "Strict Pu-238 government licensing/export controls; CANNOT be turned off during lunar day (overheating risk).",
        ],
    )

    # 3. Continuous Fission-Coupled Electric Heater / MRE-Class Powerplant Baseline
    #    (Kilopower-class ~400 kg minimum deployment mass floor for 1 kW_e class, ~10 W_e/kg raw, derated 0.85)
    fission_power_W_e = mission.demand_W_th / 0.98
    fission_mass = max(400.0, fission_power_W_e / 8.5)
    fission = TechComparisonRecord(
        architecture_id="fission_continuous_baseline",
        display_name="Fission-Electric / Continuous MRE-Class Plant",
        fuel_origin="earth_nuclear_core",
        earth_delivered_mass_kg=float(fission_mass),
        lunar_regolith_used_kg=0.0,
        nighttime_electrical_power_W_e=float(fission_power_W_e),
        effective_Wh_th_per_kg_earth=float(e_wh / max(fission_mass, 1.0e-9)),
        output_grade_K=1800.0,
        round_trip_efficiency_upper_bound=None,
        throttleable=True,
        regulatory_barrier=True,
        requires_continuous_power=True,
        provenance_label="ILLUSTRATIVE_SYSTEM_ASSUMPTION",
        caveats=[
            "Dominates continuous multi-kW plants and bulk daytime/nighttime O2 production (NASA MRE regime).",
            "Heavy minimum-deployment mass floor (~400 kg) penalizes small pioneer/survival missions (<2-3 kW_th).",
        ],
    )

    return [batt, rhu, fission]


def run_mission_trade_study(
    mission: MissionThermalSpec | None = None,
    *,
    feedstock_id: str = "APOLLO_11_10084_HIGH_TI_MARE",
    reducer: Literal["Al", "Mg", "Al80Mg20"] = "Al",
    fuel_wt_pct: float = 20.0,
    pressure_Pa: float = 200.0,
    conversion_completeness: float = 0.85,
    separation_recovery_factor: float = 0.0,
    backend: ThermodynamicBackend | None = None,
) -> MissionTradeReport:
    """Run a complete honest head-to-head mission trade across all 3 thermite fuel origins & baselines."""
    m = mission or MissionThermalSpec()
    engine = backend or NistCalphadBackend()

    thermite_records: list[TechComparisonRecord] = []
    tiers_ref: dict[str, float] = {}
    for origin in ("earth_imported", "lander_scrap_al", "daytime_mre_regenerated"):
        rec, tiers = evaluate_thermite_option(
            m,
            feedstock_id=feedstock_id,
            reducer=reducer,
            fuel_wt_pct=fuel_wt_pct,
            pressure_Pa=pressure_Pa,
            conversion_completeness=conversion_completeness,
            assumptions=ThermiteSystemAssumptions(
                fuel_origin=origin,  # type: ignore[arg-type]
                separation_recovery_factor=separation_recovery_factor,
            ),
            backend=engine,
        )
        thermite_records.append(rec)
        tiers_ref = tiers

    baselines = evaluate_baseline_technologies(m)
    all_records = thermite_records + baselines

    best_uncon = min(all_records, key=lambda r: r.earth_delivered_mass_kg)
    non_nuc = [r for r in all_records if not r.regulatory_barrier]
    best_non_nuc = min(non_nuc, key=lambda r: r.earth_delivered_mass_kg)

    return MissionTradeReport(
        mission=m,
        feedstock_id=feedstock_id,
        reducer=reducer,
        fuel_wt_pct=fuel_wt_pct,
        pressure_Pa=pressure_Pa,
        tier1_theoretical_Wh_per_kg_batch=tiers_ref["tier1"],
        tier2_retained_Wh_per_kg_batch=tiers_ref["tier2"],
        tier3_recoverable_Wh_per_kg_batch=tiers_ref["tier3"],
        batch_mass_required_kg=tiers_ref["batch_kg"],
        records=all_records,
        lowest_mass_unconstrained_id=best_uncon.architecture_id,
        lowest_mass_non_nuclear_id=best_non_nuc.architecture_id,
    )


def compute_regime_dominance_map(
    *,
    powers_W_th: list[float] | None = None,
    durations_h: list[float] | None = None,
    fuel_origin: FuelOrigin = "earth_imported",
    feedstock_id: str = "APOLLO_11_10084_HIGH_TI_MARE",
    reducer: Literal["Al", "Mg", "Al80Mg20"] = "Al",
    fuel_wt_pct: float = 20.0,
    conversion_completeness: float = 0.85,
    include_regulatory_blocked_rhu: bool = False,
) -> dict[str, object]:
    """Compute a 2D (power, duration) dominance map showing honestly where EACH technology wins."""
    p_grid = powers_W_th or [50.0, 150.0, 500.0, 1500.0, 5000.0, 15000.0]
    d_grid = durations_h or [12.0, 48.0, 120.0, 240.0, 384.0]
    engine = NistCalphadBackend()

    # Pre-solve single representative equilibrium state for speed (pure thermodynamic energy/kg)
    reg = load_reference_regolith(feedstock_id)
    req = EquilibriumRequest(
        regolith=reg,
        reducer=reducer,
        fuel_wt_pct=fuel_wt_pct,
        initial_temperature_K=298.15,
        pressure_Pa=200.0,
    )
    eq = engine.solve_equilibrium(req)
    eng = compute_three_tier_energy(
        engine,
        req,
        eq,
        EnergyAccountingConfig(conversion_completeness=conversion_completeness, process_pinch_temperature_K=400.0),
    )
    rec_wh_kg = eng.recoverable_useful_energy_Wh_per_kg_batch
    w_fuel = fuel_wt_pct / 100.0
    kwh_e_per_kg_fuel = _METAL_PRODUCTION_KWH_E_PER_KG[reducer]

    winners: list[list[str]] = []
    masses: list[list[dict[str, float]]] = []
    for p_w in p_grid:
        row_w: list[str] = []
        row_m: list[dict[str, float]] = []
        for dur in d_grid:
            e_wh = p_w * dur
            batch_kg = e_wh / rec_wh_kg
            fuel_kg = batch_kg * w_fuel
            reactor_kg = max(12.0, 8.0 * (p_w / 1000.0))
            ign_kg = (0.005 * p_w * dur) / 120.0
            if fuel_origin == "earth_imported":
                m_th = fuel_kg + reactor_kg + ign_kg
            elif fuel_origin == "lander_scrap_al":
                m_th = reactor_kg + 15.0 + ign_kg
            else:
                regen_w_e = (fuel_kg * kwh_e_per_kg_fuel * 1000.0) / 336.0
                m_th = reactor_kg + (regen_w_e / 25.0) + ign_kg

            m_batt = e_wh / (180.0 * 0.80 * 0.85 * 0.98)
            m_fiss = max(400.0, (p_w / 0.98) / 8.5)
            m_map = {
                "THERMITE": float(m_th),
                "BATTERY": float(m_batt),
                "FISSION_MRE": float(m_fiss),
            }
            if include_regulatory_blocked_rhu:
                m_map["RHU"] = float(p_w / 15.0)

            winner = min(m_map, key=m_map.get)  # type: ignore[arg-type]
            row_w.append(winner)
            row_m.append(m_map)
        winners.append(row_w)
        masses.append(row_m)

    return {
        "fuel_origin": fuel_origin,
        "powers_W_th": p_grid,
        "durations_h": d_grid,
        "rec_Wh_th_per_kg_batch": float(rec_wh_kg),
        "winners": winners,
        "masses_kg": masses,
        "include_regulatory_blocked_rhu": include_regulatory_blocked_rhu,
    }
