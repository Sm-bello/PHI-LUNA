"""Audited screening-level mission trade & Equivalent System Mass (ESM) comparison module.

Post-`LUNA-EXP-012` integrity revision (`LUNA-EXP-013`):
- Fixes the `energy.py` vapor-enthalpy double subtraction (open vacuum `1e-4 Pa` retains
  ~98 Wh_th/kg_batch on `Apollo 11 + 20% Al`, NOT zero!).
- Removes unsupported `"7x lighter than Li-ion"` and `"must be contained"` claims.
- Explicitly charges:
  1. `storage_loss_fraction` (thermal standby/insulation loss over the `384 h` lunar night).
  2. `containment_mass_kg` (pressure vessel + cover-gas/leakage allowance when operating above
     lunar vacuum; `0.0 kg` only for open-vacuum operation).
  3. `regolith_handling_mass_kg` (excavation, batch-feed, mixing, and spent-slag ejection).
  4. `reactor_mass_kg` (reusable reaction chamber + recuperator/HX hardware).
- Reports **`[low, nominal, high]` mass ranges** via `evaluate_thermite_range()`, NOT single
  point estimates.
- Explicitly labels `lander_scrap_al` and `daytime_mre_regenerated` as **`SPECULATIVE`**
  (in the daytime-MRE case, spent Al remains locked in slag and thermal round-trip is only ~7%).

Maturity separation: Software `VERIFIED` (screening arithmetic & First-Law accounting);
physical lunar hardware/process remains `TRL 2`.
"""

from __future__ import annotations

from typing import Literal
from pydantic import BaseModel, Field

from phi_luna.energy import EnergyAccountingConfig, compute_three_tier_energy
from phi_luna.regolith import load_reference_regolith
from phi_luna.thermo.base import EquilibriumRequest, ThermodynamicBackend
from phi_luna.thermo.nist_calphad_backend import NistCalphadBackend

FuelOrigin = Literal["earth_imported", "lander_scrap_al", "daytime_mre_regenerated"]

# Approximate electrochemical energy required to produce 1 kg of pure metal fuel from oxide
# (Hall-Heroult / MRE practical industrial range ~13-16 kWh_e/kg Al; Mg ~15-20 kWh_e/kg).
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
    """Explicit engineering parameters including storage loss, containment & handling mass."""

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
    storage_loss_fraction: float = Field(
        default=0.25,
        ge=0.0,
        lt=0.95,
        description=(
            "Fraction of Tier 3 heat lost during 384 h lunar-night thermal storage/standby "
            "between batch burns (default 25%; swept over [10%, 45%])."
        ),
    )
    reactor_specific_mass_kg_per_kW_th: float = Field(default=12.0, ge=0.0)
    reactor_min_mass_kg: float = Field(default=20.0, ge=0.0)
    containment_mass_kg: float = Field(
        default=60.0,
        ge=0.0,
        description=(
            "Pressure-vessel, seal, valve, and cover-gas/leakage hardware mass [kg] for "
            "contained operation (e.g., 200 Pa). Set 0.0 for open-vacuum operation."
        ),
    )
    containment_cover_gas_kg_per_100kg_batch: float = Field(
        default=1.0,
        ge=0.0,
        description="Illustrative makeup inert gas & tankage mass per 100 kg batch processed.",
    )
    regolith_handling_mass_kg: float = Field(
        default=65.0,
        ge=0.0,
        description="Excavation, sieving, batch-feed auger, mixer, and slag-ejection hardware [kg].",
    )
    ignition_elec_fraction: float = Field(default=0.005, ge=0.0, le=0.5)
    ignition_battery_Wh_e_per_kg: float = Field(default=120.0, gt=0.0)
    scrap_processing_mass_kg: float = Field(default=25.0, ge=0.0)
    mre_specific_power_W_e_per_kg: float = Field(default=25.0, gt=0.0)
    metal_production_kWh_e_per_kg_override: float | None = Field(default=None, gt=0.0)
    provenance_label: str = "ILLUSTRATIVE_SYSTEM_ASSUMPTION"


class TechComparisonRecord(BaseModel):
    """Uniform comparison row for one thermal/ISRU architecture on a lunar mission."""

    architecture_id: str
    display_name: str
    fuel_origin: str
    scenario_status: Literal["BASELINE_SCREENING", "SPECULATIVE"] = "BASELINE_SCREENING"
    earth_delivered_mass_kg: float
    lunar_regolith_used_kg: float
    nighttime_electrical_power_W_e: float
    effective_Wh_th_per_kg_earth: float
    output_grade_K: float | None = None
    recoverable_metal_kg: float = 0.0
    theoretical_reduced_metal_kg: float = 0.0
    round_trip_efficiency_upper_bound: float | None = None
    mass_breakdown_kg: dict[str, float] = Field(default_factory=dict)
    throttleable: bool = True
    regulatory_barrier: bool = False
    requires_continuous_power: bool = False
    provenance_label: str
    caveats: list[str] = Field(default_factory=list)


class MassRangeSummary(BaseModel):
    """Explicit [low, nominal, high] Earth-delivered mass range (never one cherry-picked number)."""

    architecture_id: str
    scenario_status: Literal["BASELINE_SCREENING", "SPECULATIVE"]
    pressure_Pa: float
    low_mass_kg: float
    nominal_mass_kg: float
    high_mass_kg: float
    round_trip_efficiency_nominal: float | None = None
    notes: str = ""


class MissionTradeReport(BaseModel):
    """Complete side-by-side mission trade report anchored to fixed Tier 3 recoverable energy."""

    mission: MissionThermalSpec
    feedstock_id: str
    reducer: str
    fuel_wt_pct: float
    pressure_Pa: float
    tier1_theoretical_Wh_per_kg_batch: float
    tier2_retained_Wh_per_kg_batch: float
    tier3_recoverable_Wh_per_kg_batch: float
    net_delivered_after_storage_Wh_per_kg_batch: float
    batch_mass_required_kg: float
    records: list[TechComparisonRecord]
    mass_ranges: list[MassRangeSummary] = Field(default_factory=list)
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
    """Evaluate one thermite fuel-origin architecture using fixed Tier 3 recoverable heat."""
    sys_a = assumptions or ThermiteSystemAssumptions(
        containment_mass_kg=(0.0 if pressure_Pa <= 1.0e-2 else 60.0),
        containment_cover_gas_kg_per_100kg_batch=(0.0 if pressure_Pa <= 1.0e-2 else 1.0),
    )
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
    net_wh_kg = rec_wh_kg * (1.0 - sys_a.storage_loss_fraction)
    if net_wh_kg <= 0.0:
        raise ValueError(
            f"Zero net delivered energy above pinch T={mission.process_pinch_temperature_K} K "
            f"for {feedstock_id} + {fuel_wt_pct}% {reducer} at {pressure_Pa} Pa."
        )

    batch_kg = mission.total_energy_Wh_th / net_wh_kg
    w_fuel = fuel_wt_pct / 100.0
    fuel_kg = batch_kg * w_fuel
    reg_kg = batch_kg * (1.0 - w_fuel)

    theo_metal_kg = batch_kg * eq.reduced_metal_extracted_kg_per_kg_batch
    rec_metal_kg = theo_metal_kg * sys_a.separation_recovery_factor

    reactor_mass_kg = max(
        sys_a.reactor_min_mass_kg,
        sys_a.reactor_specific_mass_kg_per_kW_th * (mission.demand_W_th / 1000.0),
    )
    cover_gas_mass_kg = (batch_kg / 100.0) * sys_a.containment_cover_gas_kg_per_100kg_batch
    containment_total_kg = sys_a.containment_mass_kg + cover_gas_mass_kg
    handling_mass_kg = sys_a.regolith_handling_mass_kg
    p_night_W_e = sys_a.ignition_elec_fraction * mission.demand_W_th
    ign_batt_mass_kg = (p_night_W_e * mission.duration_h) / sys_a.ignition_battery_Wh_e_per_kg

    # First-Law round-trip ceiling: net thermal output / electrochemical input to make fuel
    kwh_e_per_kg_fuel = (
        sys_a.metal_production_kWh_e_per_kg_override
        if sys_a.metal_production_kWh_e_per_kg_override is not None
        else _METAL_PRODUCTION_KWH_E_PER_KG[reducer]
    )
    elec_input_Wh = fuel_kg * (kwh_e_per_kg_fuel * 1000.0)
    rt_eff = min(1.0, mission.total_energy_Wh_th / max(elec_input_Wh, 1.0e-9))

    caveats = [
        f"Anchored to fixed Tier 3 energy ({rec_wh_kg:.1f} Wh_th/kg_batch; net after "
        f"{100*sys_a.storage_loss_fraction:.0f}% 384 h storage loss = {net_wh_kg:.1f} Wh_th/kg_batch).",
        "Physical hardware/process remains TRL 2; Gate 3 kinetic calibration pending C5 (Delgado 2013 PDF).",
    ]
    if sys_a.separation_recovery_factor == 0.0:
        caveats.append(
            f"Conservative metal credit: 0.0 kg ingot counted ({theo_metal_kg:.1f} kg reduced stays locked in slag/cermet)."
        )

    breakdown: dict[str, float] = {
        "reactor_hx_kg": float(reactor_mass_kg),
        "containment_and_gas_kg": float(containment_total_kg),
        "regolith_handling_kg": float(handling_mass_kg),
        "ignition_battery_kg": float(ign_batt_mass_kg),
    }

    if sys_a.fuel_origin == "earth_imported":
        status: Literal["BASELINE_SCREENING", "SPECULATIVE"] = "BASELINE_SCREENING"
        breakdown["imported_fuel_kg"] = float(fuel_kg)
        earth_mass_kg = sum(breakdown.values())
        label = f"PHI-LUNA Thermite (Earth-Imported {reducer}, incl. handling/containment)"
        caveats.append(
            f"Earth-mass leverage on consumables: {(1.0 - w_fuel)/w_fuel:.1f} kg regolith per 1 kg {reducer} "
            "(hardware + storage losses included; NOT a proven '7x lighter than Li-ion' claim)."
        )
    elif sys_a.fuel_origin == "lander_scrap_al":
        status = "SPECULATIVE"
        breakdown["scrap_processing_kg"] = float(sys_a.scrap_processing_mass_kg)
        earth_mass_kg = sum(breakdown.values())
        label = "PHI-LUNA Thermite (SPECULATIVE: Repurposed Lander Al Scrap)"
        caveats.append(
            "SPECULATIVE: assumes finite, accessible, separable lander Al scrap; excludes upstream transport mass."
        )
    else:
        status = "SPECULATIVE"
        regen_power_W_e = elec_input_Wh / mission.daylight_recharge_duration_h
        mre_mass_kg = regen_power_W_e / sys_a.mre_specific_power_W_e_per_kg
        breakdown["daytime_mre_solar_alloc_kg"] = float(mre_mass_kg)
        earth_mass_kg = sum(breakdown.values())
        label = f"PHI-LUNA Thermal Battery (SPECULATIVE: Daytime MRE {reducer})"
        caveats.append(
            f"SPECULATIVE: spent {reducer} stays locked in slag; thermal round-trip is only "
            f"{100.0 * rt_eff:.1f}% (requires {regen_power_W_e/1000.0:.2f} kW_e daytime recharge; "
            "omits full electrolysis plant BOP/storage losses)."
        )

    record = TechComparisonRecord(
        architecture_id=f"thermite_{sys_a.fuel_origin}_{reducer.lower()}",
        display_name=label,
        fuel_origin=sys_a.fuel_origin,
        scenario_status=status,
        earth_delivered_mass_kg=float(earth_mass_kg),
        lunar_regolith_used_kg=float(reg_kg),
        nighttime_electrical_power_W_e=float(p_night_W_e),
        effective_Wh_th_per_kg_earth=float(mission.total_energy_Wh_th / max(earth_mass_kg, 1.0e-9)),
        output_grade_K=float(eq.equilibrium_temperature_K),
        recoverable_metal_kg=float(rec_metal_kg),
        theoretical_reduced_metal_kg=float(theo_metal_kg),
        round_trip_efficiency_upper_bound=float(rt_eff),
        mass_breakdown_kg=breakdown,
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
        "net_delivered": net_wh_kg,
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
        mass_breakdown_kg={"battery_pack_kg": float(batt_mass)},
        throttleable=True,
        regulatory_barrier=False,
        requires_continuous_power=False,
        provenance_label="LITERATURE_ESTIMATE",
        caveats=[
            "Wins at short durations / low total energy (<~15-25 kWh_th).",
            "Low-grade Joule heat only; requires thermal control through 40-140 K lunar night.",
        ],
    )

    # 2. LWRHU-class Radioisotope Heater Unit (~1 W_th / 0.040 kg raw, integrated derate 0.60 -> 15 W_th/kg)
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
        mass_breakdown_kg={"rhu_integrated_kg": float(rhu_mass)},
        throttleable=False,
        regulatory_barrier=True,
        requires_continuous_power=False,
        provenance_label="LITERATURE_ESTIMATE",
        caveats=[
            "Lowest raw mass for long continuous low-grade survival heat.",
            "Strict Pu-238 government licensing/export controls; CANNOT turn off during lunar day.",
        ],
    )

    # 3. Fission-Electric / Continuous MRE-class baseline (illustrative 400 kg floor, NOT universal benchmark)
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
        mass_breakdown_kg={"fission_system_kg": float(fission_mass)},
        throttleable=True,
        regulatory_barrier=True,
        requires_continuous_power=True,
        provenance_label="ILLUSTRATIVE_SYSTEM_ASSUMPTION",
        caveats=[
            "Dominates continuous multi-kW plants and bulk O2 production (NASA MRE regime).",
            "400 kg floor is an ILLUSTRATIVE assumption (Kilopower-class), not a universal fission benchmark.",
        ],
    )

    return [batt, rhu, fission]


def evaluate_mass_ranges(
    mission: MissionThermalSpec,
    *,
    feedstock_id: str = "APOLLO_11_10084_HIGH_TI_MARE",
    reducer: Literal["Al", "Mg", "Al80Mg20"] = "Al",
    fuel_wt_pct: float = 20.0,
    backend: ThermodynamicBackend | None = None,
) -> list[MassRangeSummary]:
    """Compute honest [low, nominal, high] Earth-delivered mass ranges across key uncertainties."""
    engine = backend or NistCalphadBackend()
    out: list[MassRangeSummary] = []

    # Preset [low_mass (optimistic), nominal, high_mass (conservative)] assumption bundles
    bundles_200 = [
        (0.92, 0.10, 12.0, 8.0, 25.0, 0.5, 25.0, 0.80),   # optimistic / low mass
        (0.85, 0.25, 20.0, 12.0, 60.0, 1.0, 65.0, 0.70),  # nominal
        (0.60, 0.45, 35.0, 20.0, 120.0, 2.5, 140.0, 0.55),  # conservative / high mass
    ]
    bundles_vac = [
        (0.92, 0.10, 12.0, 8.0, 0.0, 0.0, 25.0, 0.80),
        (0.85, 0.25, 20.0, 12.0, 0.0, 0.0, 65.0, 0.70),
        (0.60, 0.45, 35.0, 20.0, 0.0, 0.0, 140.0, 0.55),
    ]

    for origin, status, note in (
        ("earth_imported", "BASELINE_SCREENING", "Includes storage loss, containment (at 200 Pa), and regolith handling."),
        ("lander_scrap_al", "SPECULATIVE", "SPECULATIVE finite scrap; excludes upstream landed mass."),
        ("daytime_mre_regenerated", "SPECULATIVE", "SPECULATIVE closed-loop thermal battery (~7% round-trip; spent Al in slag)."),
    ):
        for p_pa, bundles in ((200.0, bundles_200), (1.0e-4, bundles_vac)):
            masses: list[float] = []
            rt_nom: float | None = None
            for idx, (conv, sloss, rmin, rspec, cont, cgas, hand, hx) in enumerate(bundles):
                rec, _ = evaluate_thermite_option(
                    mission,
                    feedstock_id=feedstock_id,
                    reducer=reducer,
                    fuel_wt_pct=fuel_wt_pct,
                    pressure_Pa=p_pa,
                    conversion_completeness=conv,
                    energy_config=EnergyAccountingConfig(
                        process_pinch_temperature_K=mission.process_pinch_temperature_K,
                        heat_exchanger_effectiveness=hx,
                    ),
                    assumptions=ThermiteSystemAssumptions(
                        fuel_origin=origin,  # type: ignore[arg-type]
                        storage_loss_fraction=sloss,
                        reactor_min_mass_kg=rmin,
                        reactor_specific_mass_kg_per_kW_th=rspec,
                        containment_mass_kg=cont,
                        containment_cover_gas_kg_per_100kg_batch=cgas,
                        regolith_handling_mass_kg=hand,
                    ),
                    backend=engine,
                )
                masses.append(rec.earth_delivered_mass_kg)
                if idx == 1:
                    rt_nom = rec.round_trip_efficiency_upper_bound
            out.append(
                MassRangeSummary(
                    architecture_id=f"thermite_{origin}_{reducer.lower()}_{'200Pa' if p_pa > 1 else 'vac'}",
                    scenario_status=status,  # type: ignore[arg-type]
                    pressure_Pa=p_pa,
                    low_mass_kg=round(min(masses), 1),
                    nominal_mass_kg=round(masses[1], 1),
                    high_mass_kg=round(max(masses), 1),
                    round_trip_efficiency_nominal=(round(rt_nom, 4) if rt_nom is not None else None),
                    notes=note,
                )
            )

    # Li-ion range: 220 Wh_e/kg optimistic -> 180 nominal -> 130 conservative (same derates)
    e_wh = mission.total_energy_Wh_th
    batt_masses = [e_wh / (sp * 0.80 * 0.85 * 0.98) for sp in (220.0, 180.0, 130.0)]
    out.append(
        MassRangeSummary(
            architecture_id="li_ion_battery_heater",
            scenario_status="BASELINE_SCREENING",
            pressure_Pa=0.0,
            low_mass_kg=round(min(batt_masses), 1),
            nominal_mass_kg=round(batt_masses[1], 1),
            high_mass_kg=round(max(batt_masses), 1),
            round_trip_efficiency_nominal=0.85,
            notes="130-220 Wh_e/kg cell range, DoD=0.80, pack derate=0.85, heater=0.98.",
        )
    )
    return out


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
    """Run a complete audited head-to-head mission trade with mass ranges & speculative labels."""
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
                containment_mass_kg=(0.0 if pressure_Pa <= 1.0e-2 else 60.0),
                containment_cover_gas_kg_per_100kg_batch=(0.0 if pressure_Pa <= 1.0e-2 else 1.0),
            ),
            backend=engine,
        )
        thermite_records.append(rec)
        tiers_ref = tiers

    baselines = evaluate_baseline_technologies(m)
    all_records = thermite_records + baselines
    ranges = evaluate_mass_ranges(m, feedstock_id=feedstock_id, reducer=reducer, fuel_wt_pct=fuel_wt_pct, backend=engine)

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
        net_delivered_after_storage_Wh_per_kg_batch=tiers_ref["net_delivered"],
        batch_mass_required_kg=tiers_ref["batch_kg"],
        records=all_records,
        mass_ranges=ranges,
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
    storage_loss_fraction: float = 0.25,
    containment_mass_kg: float = 60.0,
    regolith_handling_mass_kg: float = 65.0,
    include_regulatory_blocked_rhu: bool = False,
) -> dict[str, object]:
    """Compute a 2D (power, duration) dominance map including storage loss, containment & handling."""
    p_grid = powers_W_th or [50.0, 150.0, 500.0, 1500.0, 5000.0, 15000.0]
    d_grid = durations_h or [12.0, 48.0, 120.0, 240.0, 384.0]
    engine = NistCalphadBackend()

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
    net_wh_kg = eng.recoverable_useful_energy_Wh_per_kg_batch * (1.0 - storage_loss_fraction)
    w_fuel = fuel_wt_pct / 100.0
    kwh_e_per_kg_fuel = _METAL_PRODUCTION_KWH_E_PER_KG[reducer]

    winners: list[list[str]] = []
    masses: list[list[dict[str, float]]] = []
    for p_w in p_grid:
        row_w: list[str] = []
        row_m: list[dict[str, float]] = []
        for dur in d_grid:
            e_wh = p_w * dur
            batch_kg = e_wh / net_wh_kg
            fuel_kg = batch_kg * w_fuel
            reactor_kg = max(20.0, 12.0 * (p_w / 1000.0))
            cover_gas_kg = batch_kg / 100.0
            ign_kg = (0.005 * p_w * dur) / 120.0
            fixed_hw = reactor_kg + containment_mass_kg + cover_gas_kg + regolith_handling_mass_kg + ign_kg
            if fuel_origin == "earth_imported":
                m_th = fuel_kg + fixed_hw
            elif fuel_origin == "lander_scrap_al":
                m_th = 25.0 + fixed_hw
            else:
                regen_w_e = (fuel_kg * kwh_e_per_kg_fuel * 1000.0) / 336.0
                m_th = (regen_w_e / 25.0) + fixed_hw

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
        "net_Wh_th_per_kg_batch": float(net_wh_kg),
        "winners": winners,
        "masses_kg": masses,
        "include_regulatory_blocked_rhu": include_regulatory_blocked_rhu,
    }
