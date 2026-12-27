"""Verification tests for PHI-LUNA mission trade, ESM comparison, and screening modules."""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pytest

from phi_luna.cli import main as cli_main
from phi_luna.screening import run_feedstock_screening
from phi_luna.systems import (
    MissionThermalSpec,
    ThermiteSystemAssumptions,
    compute_regime_dominance_map,
    evaluate_thermite_option,
    run_mission_trade_study,
)


def test_thermite_esm_first_law_and_honest_separation_credit() -> None:
    mission = MissionThermalSpec(demand_W_th=500.0, duration_h=384.0, process_pinch_temperature_K=400.0)
    rep = run_mission_trade_study(mission, pressure_Pa=200.0, separation_recovery_factor=0.0)

    # Strict 3-tier energy hierarchy (never reports Tier 1 as recoverable!)
    assert rep.tier1_theoretical_Wh_per_kg_batch > rep.tier2_retained_Wh_per_kg_batch > rep.tier3_recoverable_Wh_per_kg_batch > 0.0
    assert rep.physical_hardware_trl == 2

    by_id = {r.architecture_id: r for r in rep.records}
    # First-Law round-trip ceiling <= 1.0 for every architecture with defined efficiency
    for r in rep.records:
        if r.round_trip_efficiency_upper_bound is not None:
            assert 0.0 < r.round_trip_efficiency_upper_bound <= 1.0

    # Honest default separation factor = 0.0 -> 0 kg recoverable metal even when reduced metal > 0
    th_imp = by_id["thermite_earth_imported_al"]
    assert th_imp.theoretical_reduced_metal_kg > 100.0
    assert th_imp.recoverable_metal_kg == 0.0
    assert th_imp.nighttime_electrical_power_W_e < 0.02 * by_id["li_ion_battery_heater"].nighttime_electrical_power_W_e

    # Earth-imported 20% Al thermite beats Li-ion battery on 384 h night mass, while RHU beats raw mass
    assert th_imp.earth_delivered_mass_kg < by_id["li_ion_battery_heater"].earth_delivered_mass_kg
    assert by_id["rhu_lwrhu_class"].earth_delivered_mass_kg < th_imp.earth_delivered_mass_kg
    assert by_id["rhu_lwrhu_class"].regulatory_barrier is True
    assert by_id["rhu_lwrhu_class"].throttleable is False
    assert rep.lowest_mass_non_nuclear_id == "thermite_lander_scrap_al_al"

    # Raising separation_recovery_factor proportionally exposes recoverable metal credit
    rec_sep, _ = evaluate_thermite_option(
        mission,
        pressure_Pa=200.0,
        assumptions=ThermiteSystemAssumptions(separation_recovery_factor=0.5),
    )
    assert np.isclose(rec_sep.recoverable_metal_kg, 0.5 * rec_sep.theoretical_reduced_metal_kg, rtol=1.0e-12)


def test_open_hard_vacuum_flags_zero_recoverable_heat() -> None:
    """Open 1e-4 Pa hard vacuum volatilizes charge & collapses Tier 3 heat -> ValueError guard."""
    mission = MissionThermalSpec(demand_W_th=500.0, duration_h=384.0)
    with pytest.raises(ValueError, match="Zero recoverable useful energy"):
        evaluate_thermite_option(mission, pressure_Pa=1.0e-4)


def test_regime_dominance_map_honestly_shows_all_three_winners() -> None:
    rmap = compute_regime_dominance_map(fuel_origin="earth_imported")
    flat = {w for row in rmap["winners"] for w in row}  # type: ignore[union-attr]
    # Must show batteries winning short/low loads, thermite winning mid lunar-night, fission winning high continuous kW
    assert "BATTERY" in flat
    assert "THERMITE" in flat
    assert "FISSION_MRE" in flat


def test_screening_vacuum_monotonicity_and_explosion_guardrail() -> None:
    rep = run_feedstock_screening(
        feedstocks=("APOLLO_11_10084_HIGH_TI_MARE", "MARE_ILMENITE_ENRICHED_60", "JSC_1A_MACROBBIE_2025"),
        reducers=("Al", "Mg"),
        fuel_wt_pcts=(18.0, 20.0, 30.0),
        pressure_Pa=200.0,
    )
    assert len(rep.points) == 18
    assert len(rep.pareto_points) >= 1
    assert all(p.conservative_recoverable_metal_kg_kg_batch == 0.0 for p in rep.points)

    # 30 wt% Mg must trigger MacRobbie 2025 Sec. 3.2.2 guardrail
    mg30 = [p for p in rep.points if p.reducer == "Mg" and p.fuel_wt_pct == 30.0]
    assert mg30 and all(p.stability_guardrail == "EXPLOSION_SPALLATION_RISK_HIGH_MG" for p in mg30)

    # Pressure sweep: lower pressure -> strictly higher volatile gas mass fraction
    ap11_rows = [r for r in rep.pressure_sweep_summary if r["feedstock_id"] == "APOLLO_11_10084_HIGH_TI_MARE"]
    vgs = [float(r["volatile_gas_mass_fraction"]) for r in ap11_rows]
    assert vgs[0] > vgs[1] > vgs[2] > vgs[3]


def test_cli_trade_and_screen_and_artifacts_exist() -> None:
    assert cli_main(["trade", "--demand-w", "500", "--duration-h", "384"]) == 0
    assert cli_main(["screen", "--pressure", "200"]) == 0
    exp_dir = Path(__file__).resolve().parents[1] / "experiments" / "LUNA_EXP_012_mission_trade_and_screening"
    assert (exp_dir / "results_summary.json").exists()
    assert (exp_dir / "figures" / "regime_dominance_map.png").exists()
    assert (exp_dir / "figures" / "vacuum_penalty_and_pareto.png").exists()
