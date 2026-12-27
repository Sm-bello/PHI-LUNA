"""Verification tests for fixed energy.py First-Law identity & audited LUNA-EXP-013 trade."""

from __future__ import annotations

from pathlib import Path
import numpy as np

from phi_luna.cli import main as cli_main
from phi_luna.constants import T_REF_K
from phi_luna.energy import EnergyAccountingConfig, compute_three_tier_energy
from phi_luna.regolith import load_reference_regolith
from phi_luna.screening import run_feedstock_screening
from phi_luna.systems import (
    MissionThermalSpec,
    ThermiteSystemAssumptions,
    compute_regime_dominance_map,
    evaluate_thermite_option,
    run_mission_trade_study,
)
from phi_luna.thermo.base import EquilibriumRequest
from phi_luna.thermo.nist_calphad_backend import NistCalphadBackend


def test_energy_first_law_partition_identity_no_double_subtraction() -> None:
    """Bug-fix test: condensed_above_298 + volatile_loss == q_theo at EVERY pressure."""
    backend = NistCalphadBackend()
    reg = load_reference_regolith("APOLLO_11_10084_HIGH_TI_MARE")
    expected_t3_wh = {
        1.0e-4: 98.1,
        1.0: 154.9,
        200.0: 203.4,
        101_325.0: 205.1,
    }
    for p_pa, target_wh in expected_t3_wh.items():
        req = EquilibriumRequest(
            regolith=reg, reducer="Al", fuel_wt_pct=20.0, initial_temperature_K=298.15, pressure_Pa=p_pa
        )
        eq = backend.solve_equilibrium(req)
        h_tref = backend.solve_equilibrium(
            req.model_copy(update={"mode": "isothermal_TP", "target_temperature_K": T_REF_K})
        ).equilibrium_enthalpy_J_per_kg_batch
        h_cond = backend.solve_equilibrium(
            req.model_copy(
                update={
                    "mode": "isothermal_TP",
                    "target_temperature_K": eq.equilibrium_temperature_K,
                    "pressure_Pa": max(p_pa, 5.0e6),
                }
            )
        ).equilibrium_enthalpy_J_per_kg_batch
        q_theo = -eq.standard_reaction_enthalpy_298_J_per_kg_batch
        cond_298 = h_cond - h_tref
        vap_loss = eq.equilibrium_enthalpy_J_per_kg_batch - h_cond
        # Exact First-Law partition identity
        assert abs((cond_298 + vap_loss) - q_theo) <= 1.0e-3

        eng = compute_three_tier_energy(
            backend,
            req,
            eq,
            EnergyAccountingConfig(conversion_completeness=0.85, process_pinch_temperature_K=400.0),
        )
        assert abs(eng.volatile_enthalpy_loss_J_per_kg_batch - vap_loss) <= 1.0e-3
        assert abs(eng.recoverable_useful_energy_Wh_per_kg_batch - target_wh) <= 0.5
        assert eng.theoretical_reaction_energy_J_per_kg_batch >= eng.retained_thermal_energy_J_per_kg_batch >= eng.recoverable_useful_energy_J_per_kg_batch > 0.0


def test_thermite_esm_ranges_storage_containment_and_speculative_labels() -> None:
    mission = MissionThermalSpec(demand_W_th=500.0, duration_h=384.0, process_pinch_temperature_K=400.0)
    rep = run_mission_trade_study(mission, pressure_Pa=200.0, separation_recovery_factor=0.0)
    assert rep.physical_hardware_trl == 2
    assert rep.net_delivered_after_storage_Wh_per_kg_batch < rep.tier3_recoverable_Wh_per_kg_batch

    by_id = {r.architecture_id: r for r in rep.records}
    # Speculative labels required on scrap-Al and daytime-MRE
    assert by_id["thermite_earth_imported_al"].scenario_status == "BASELINE_SCREENING"
    assert by_id["thermite_lander_scrap_al_al"].scenario_status == "SPECULATIVE"
    assert by_id["thermite_daytime_mre_regenerated_al"].scenario_status == "SPECULATIVE"
    assert by_id["thermite_daytime_mre_regenerated_al"].round_trip_efficiency_upper_bound < 0.10

    # Explicit hardware + storage-loss accounting present
    mb = by_id["thermite_earth_imported_al"].mass_breakdown_kg
    assert mb["containment_and_gas_kg"] > 0.0
    assert mb["regolith_handling_kg"] > 0.0
    assert mb["reactor_hx_kg"] >= 20.0
    assert by_id["thermite_earth_imported_al"].recoverable_metal_kg == 0.0

    # Open hard vacuum (1e-4 Pa) is positive (~98 Wh_th/kg, NOT zero!)
    rec_vac, tiers_vac = evaluate_thermite_option(mission, pressure_Pa=1.0e-4)
    assert 90.0 <= tiers_vac["tier3"] <= 105.0
    assert rec_vac.mass_breakdown_kg["containment_and_gas_kg"] == 0.0

    # Mass ranges span [low < nominal < high]
    assert len(rep.mass_ranges) >= 7
    for mr in rep.mass_ranges:
        assert mr.low_mass_kg < mr.nominal_mass_kg < mr.high_mass_kg

    # Raising separation_recovery_factor proportionally exposes recoverable metal credit
    rec_sep, _ = evaluate_thermite_option(
        mission,
        pressure_Pa=200.0,
        assumptions=ThermiteSystemAssumptions(separation_recovery_factor=0.5),
    )
    assert np.isclose(rec_sep.recoverable_metal_kg, 0.5 * rec_sep.theoretical_reduced_metal_kg, rtol=1.0e-12)


def test_regime_dominance_map_honestly_shows_all_three_winners() -> None:
    rmap = compute_regime_dominance_map(fuel_origin="earth_imported")
    flat = {w for row in rmap["winners"] for w in row}  # type: ignore[union-attr]
    assert "BATTERY" in flat
    assert "THERMITE" in flat
    assert "FISSION_MRE" in flat


def test_screening_vacuum_monotonicity_beneficiation_caveat_and_guardrail() -> None:
    rep = run_feedstock_screening(
        feedstocks=("APOLLO_11_10084_HIGH_TI_MARE", "MARE_ILMENITE_ENRICHED_60", "JSC_1A_MACROBBIE_2025"),
        reducers=("Al", "Mg"),
        fuel_wt_pcts=(18.0, 20.0, 30.0),
        pressure_Pa=200.0,
    )
    assert len(rep.points) == 18
    assert "beneficiation" in rep.beneficiation_caveat.lower()
    assert all(p.conservative_recoverable_metal_kg_kg_batch == 0.0 for p in rep.points)

    mg30 = [p for p in rep.points if p.reducer == "Mg" and p.fuel_wt_pct == 30.0]
    assert mg30 and all(p.stability_guardrail == "EXPLOSION_SPALLATION_RISK_HIGH_MG" for p in mg30)

    ap11_rows = [r for r in rep.pressure_sweep_summary if r["feedstock_id"] == "APOLLO_11_10084_HIGH_TI_MARE"]
    vgs = [float(r["volatile_gas_mass_fraction"]) for r in ap11_rows]
    assert vgs[0] > vgs[1] > vgs[2] > vgs[3]


def test_cli_trade_and_screen_and_exp013_artifacts_exist() -> None:
    assert cli_main(["trade", "--demand-w", "500", "--duration-h", "384"]) == 0
    assert cli_main(["screen", "--pressure", "200"]) == 0
    exp12 = Path(__file__).resolve().parents[1] / "experiments" / "LUNA_EXP_012_mission_trade_and_screening"
    exp13 = Path(__file__).resolve().parents[1] / "experiments" / "LUNA_EXP_013_audited_trade_and_sensitivity"
    assert (exp12 / "SUPERSEDED.md").exists()
    assert (exp13 / "results_summary.json").exists()
    assert (exp13 / "figures" / "vacuum_energy_identity_fixed.png").exists()
    assert (exp13 / "figures" / "esm_range_and_sensitivity.png").exists()
