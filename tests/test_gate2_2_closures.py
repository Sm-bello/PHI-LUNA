"""Verification tests for Gate 2.2 post-audit closures: slag claim, C1, C2, C3, and C4.

No Gate 3 kinetic parameter fitting is performed here.
"""

from __future__ import annotations

import numpy as np
import pytest

from phi_luna.benchmarks import discover_benchmarks, evaluate_gate1_benchmark
from phi_luna.coupling import run_adiabatic_equivalence_check, run_coupled_adiabatic_fvm_check
from phi_luna.regolith import load_reference_regolith
from phi_luna.thermal import (
    BoundaryCondition,
    CompositePelletProperties,
    CoupledFuelInventory,
    DEFAULT_VOLATILE_SPECIES,
    EvaporationModel,
    EvaporationSpecies,
    SchreinerRegolithProperties,
    ThermalSolverConfig,
    TransportUncertaintyBounds,
    solve_thermal_1d,
)
from phi_luna.thermo.base import EquilibriumRequest
from phi_luna.thermo.nist_calphad_backend import NistCalphadBackend
from phi_luna.uq import UQConfig, run_thermochemical_uq


def test_dropped_non_ideal_slag_claim_and_honest_uq_status() -> None:
    backend = NistCalphadBackend()
    assert backend.backend_name == "nist_stoichiometric_condensed"
    assert "Disabled" in backend.slag_phase.model_description
    assert "Disabled" in backend.alloy_phase.model_description
    assert "NOT active or validated" in backend.readiness.validated_domain_statement

    reg = load_reference_regolith("JSC_1A_MACROBBIE_2025")
    rep = run_thermochemical_uq(
        EquilibriumRequest(regolith=reg, reducer="Mg", fuel_wt_pct=20.0),
        UQConfig(base_samples=8, random_seed=11),
    )
    assert rep.adiabatic_temperature_K.model_form_status == "NOT_EVALUATED_NO_VALIDATED_SLAG_MODEL"
    assert "NOT mean zero structural uncertainty" in rep.adiabatic_temperature_K.model_form_note


def test_c1_composite_pellet_conductivity_limits_and_schreiner_invariance() -> None:
    # Loose vacuum Schreiner baseline remains strictly untouched
    loose = SchreinerRegolithProperties(bulk_density_kg_m3=1500.0)
    k_loose_300 = float(loose.effective_conductivity_W_m_K(np.array([300.0]))[0])
    assert abs(k_loose_300 - 0.003026) < 1.0e-5

    # 1 atm Ar + 20 wt% Mg composite pellet is 10x-100x higher than loose vacuum soil at 300 K
    pellet_ar = CompositePelletProperties(
        fuel_species="Mg", fuel_wt_pct=20.0, porosity=0.35, total_pressure_Pa=101_325.0, gas_species="Ar"
    )
    k_ar_300 = float(pellet_ar.effective_conductivity_W_m_K(np.array([300.0]))[0])
    ratio = k_ar_300 / k_loose_300
    assert 10.0 <= ratio <= 100.0

    # Hard vacuum limit eliminates gas conduction identically
    pellet_vac = pellet_ar.model_copy(update={"total_pressure_Pa": 0.0})
    assert float(pellet_vac.interstitial_gas_conductivity_W_m_K(300.0)) == 0.0
    assert np.isclose(
        float(pellet_vac.conductive_conductivity_W_m_K(np.array([300.0]))[0]),
        pellet_vac.k_contact_W_m_K,
        rtol=1.0e-12,
    )

    # Monotonic increase with background gas pressure (vacuum < rough vac < 1 atm Ar)
    pellet_200 = pellet_ar.model_copy(update={"total_pressure_Pa": 200.0})
    k_vac_300 = float(pellet_vac.effective_conductivity_W_m_K(np.array([300.0]))[0])
    k_200_300 = float(pellet_200.effective_conductivity_W_m_K(np.array([300.0]))[0])
    assert k_vac_300 < k_200_300 < k_ar_300

    # Dense solid skeleton endpoints (phi_m = 0 -> regolith k; phi_m = 1 -> fuel k)
    p_dense_reg = CompositePelletProperties(fuel_species="Mg", fuel_wt_pct=0.0, porosity=0.0)
    assert np.isclose(p_dense_reg.solid_skeleton_k_W_m_K, p_dense_reg.regolith_solid_k_W_m_K)
    assert np.isclose(
        float(p_dense_reg.effective_conductivity_W_m_K(np.array([300.0]))[0]),
        p_dense_reg.regolith_solid_k_W_m_K,
    )
    p_dense_mg = CompositePelletProperties(fuel_species="Mg", fuel_wt_pct=100.0, porosity=0.0)
    assert np.isclose(p_dense_mg.solid_skeleton_k_W_m_K, 156.0)


def test_c2_zero_double_counting_adiabatic_equivalence() -> None:
    ap11 = load_reference_regolith("APOLLO_11_10084_HIGH_TI_MARE")
    res_al = run_adiabatic_equivalence_check(
        EquilibriumRequest(regolith=ap11, reducer="Al", fuel_wt_pct=20.0, initial_temperature_K=298.15),
        n_eta_steps=10,
        tolerance_K=10.0,
    )
    assert res_al.passed is True
    assert res_al.temperature_difference_K <= 10.0
    assert res_al.fixed_dh298_difference_K <= 10.0
    assert res_al.max_enthalpy_residual_rel < 1.0e-5

    jsc = load_reference_regolith("JSC_1A_MACROBBIE_2025")
    res_mg = run_adiabatic_equivalence_check(
        EquilibriumRequest(regolith=jsc, reducer="Mg", fuel_wt_pct=20.0, initial_temperature_K=298.15),
        n_eta_steps=10,
        tolerance_K=10.0,
    )
    assert res_mg.passed is True
    assert res_mg.temperature_difference_K <= 10.0
    assert res_mg.fixed_dh298_difference_K <= 10.0


def test_c3_sio_removed_and_coupled_fuel_depletion_conserves_mass() -> None:
    assert "SiO" not in DEFAULT_VOLATILE_SPECIES

    # Attempting to pass pure-liquid SiO boiling into solver must raise ValueError
    sio_bad = EvaporationSpecies(
        name="SiO",
        molar_mass_kg_mol=0.0440845,
        normal_boiling_point_K=2153.0,
        delta_h_vap_J_mol=326_000.0,
        initial_inventory_kg_m2=0.1,
    )
    cfg = ThermalSolverConfig(
        length_m=0.02,
        n_cells=8,
        t_end_s=5.0,
        dt_s=1.0,
        left_bc=BoundaryCondition(bc_type="vacuum_radiation", temperature_K=100.0, enable_evaporation=True),
        right_bc=BoundaryCondition(bc_type="adiabatic"),
        evaporation=EvaporationModel(species=[sio_bad]),
    )
    with pytest.raises(ValueError, match="disproportionates"):
        solve_thermal_1d(cfg, SchreinerRegolithProperties(), 1200.0)

    # Coupled fuel depletion: reaction + evaporation share one finite pool & stop at 0
    inv = CoupledFuelInventory(species_name="Mg", initial_fuel_kg_m2=0.10, remaining_fuel_kg_m2=0.10)
    r1, e1 = inv.step(dt_s=1.0, reaction_rate_kg_m2_s=0.03, evaporation_rate_kg_m2_s=0.02)
    assert np.isclose(r1, 0.03) and np.isclose(e1, 0.02)
    assert np.isclose(inv.remaining_fuel_kg_m2, 0.05)

    # Over-request clamps cleanly without going negative
    r2, e2 = inv.step(dt_s=1.0, reaction_rate_kg_m2_s=0.06, evaporation_rate_kg_m2_s=0.04)
    assert np.isclose(r2, 0.03) and np.isclose(e2, 0.02)
    assert inv.remaining_fuel_kg_m2 == 0.0 and inv.depleted is True
    assert abs(inv.mass_balance_error_kg_m2) < 1.0e-15

    # Subsequent step produces zero for both sinks
    assert inv.step(dt_s=1.0, reaction_rate_kg_m2_s=0.05, evaporation_rate_kg_m2_s=0.05) == (0.0, 0.0)


def test_c4_alcock_piecewise_vapor_pressure_transition_kn_and_bounds() -> None:
    mg = DEFAULT_VOLATILE_SPECIES["Mg"]
    al = DEFAULT_VOLATILE_SPECIES["Al"]
    na = DEFAULT_VOLATILE_SPECIES["Na"]

    # Exact Alcock (1984) checks (+/-2%)
    assert abs(float(mg.equilibrium_vapor_pressure_Pa(700.0)) - 0.9666) / 0.9666 < 0.02
    assert abs(float(mg.equilibrium_vapor_pressure_Pa(923.0)) - 358.2) / 358.2 < 0.02
    assert abs(float(al.equilibrium_vapor_pressure_Pa(1000.0)) - 5.078e-6) / 5.078e-6 < 0.02
    assert abs(float(al.equilibrium_vapor_pressure_Pa(1690.0)) - 21.11) / 21.11 < 0.02
    assert abs(float(na.equilibrium_vapor_pressure_Pa(298.15)) - 3.245e-9) / 3.245e-9 < 0.02
    assert abs(float(na.equilibrium_vapor_pressure_Pa(500.0)) - 0.09031) / 0.09031 < 0.02

    # Transition-Knudsen & EVAP-BOIL advisories at rough vacuum (150 Pa, 1200 K)
    evap = EvaporationModel(
        species=[mg.with_inventory(initial_inventory_kg_m2=1.0)],
        regime="background_gas_limited",
        total_chamber_pressure_Pa=150.0,
    )
    assert evap.is_transition_knudsen(1200.0) is True
    cfg = ThermalSolverConfig(
        length_m=0.02,
        n_cells=8,
        t_end_s=2.0,
        dt_s=1.0,
        left_bc=BoundaryCondition(bc_type="vacuum_radiation", temperature_K=100.0, enable_evaporation=True),
        right_bc=BoundaryCondition(bc_type="adiabatic"),
        evaporation=evap,
    )
    res = solve_thermal_1d(cfg, SchreinerRegolithProperties(), 1200.0)
    assert any("EVAP-BOIL" in m for m in res.falsification.messages)
    assert any("EVAP-KN-TRANSITION" in m for m in res.falsification.messages)

    # TransportUncertaintyBounds exposes D_ref and delta_c explicitly
    env = mg.flux_uncertainty_envelope(
        1200.0, total_chamber_pressure_Pa=101_325.0, bounds=TransportUncertaintyBounds()
    )
    assert env["provenance_label"] == "ILLUSTRATIVE_UNVALIDATED_RANGE"
    assert env["flux_min_kg_m2_s"] < env["flux_nominal_kg_m2_s"] < env["flux_max_kg_m2_s"]


def test_c2_through_solve_thermal_1d_and_fails_if_latent_double_counted() -> None:
    """C2 (1): Run unfitted adiabatic reacting case directly through solve_thermal_1d."""
    # High-Ti mare (Apollo 11 + 20% Al): verifies zero double counting within +/-10 K
    ap11 = load_reference_regolith("APOLLO_11_10084_HIGH_TI_MARE")
    req_mare = EquilibriumRequest(
        regolith=ap11, reducer="Al", fuel_wt_pct=20.0, initial_temperature_K=298.15
    )
    res_mare = run_coupled_adiabatic_fvm_check(
        req_mare, t_rxn_s=10.0, n_steps=40, n_cells=6, t_grid_step_K=10.0, tolerance_K=10.0
    )
    assert res_mare.double_counted_latent_heat_J_kg == 0.0
    assert res_mare.passed is True
    assert res_mare.temperature_difference_K <= 10.0
    assert res_mare.energy_balance_residual_rel < 1.0e-5

    # Highlands (Apollo 16 + 18% Al, T_ad = 1332.9 K, off melting plateau):
    # Correct enthalpy matches within 0.01 K; double-counting latent heat MUST FAIL (> 50 K drop)!
    ap16 = load_reference_regolith("APOLLO_16_62231_HIGHLANDS")
    req_high = EquilibriumRequest(
        regolith=ap16, reducer="Al", fuel_wt_pct=18.0, initial_temperature_K=298.15
    )
    res_ok = run_coupled_adiabatic_fvm_check(
        req_high, t_rxn_s=10.0, n_steps=40, n_cells=6, t_grid_step_K=10.0, tolerance_K=10.0
    )
    assert res_ok.passed is True
    assert res_ok.temperature_difference_K <= 10.0
    assert res_ok.energy_balance_residual_rel < 1.0e-5

    res_dup = run_coupled_adiabatic_fvm_check(
        req_high,
        t_rxn_s=10.0,
        n_steps=40,
        n_cells=6,
        t_grid_step_K=10.0,
        tolerance_K=10.0,
        double_count_latent_heat=True,
    )
    assert res_dup.double_counted_latent_heat_J_kg > 50_000.0
    assert res_dup.passed is False
    assert res_dup.temperature_difference_K > 10.0
    assert res_dup.solver_final_T_K < res_dup.gate1_equilibrium_T_K - 10.0


def test_solver_uses_composite_pellet_properties_ar_vs_vacuum() -> None:
    """C1 (2a): solve_thermal_1d executes with CompositePelletProperties and distinguishes Ar vs vac."""
    pellet_ar = CompositePelletProperties(
        fuel_species="Mg", fuel_wt_pct=20.0, porosity=0.35, total_pressure_Pa=101_325.0, gas_species="Ar"
    )
    pellet_vac = pellet_ar.model_copy(update={"total_pressure_Pa": 0.0})
    cfg = ThermalSolverConfig(
        length_m=0.02,
        n_cells=16,
        t_end_s=20.0,
        dt_s=0.5,
        time_scheme="crank_nicolson",
        left_bc=BoundaryCondition(bc_type="dirichlet", temperature_K=300.0),
        right_bc=BoundaryCondition(bc_type="adiabatic"),
    )
    res_ar = solve_thermal_1d(cfg, pellet_ar, 1000.0)
    res_vac = solve_thermal_1d(cfg, pellet_vac, 1000.0)

    assert res_ar.property_model_name == pellet_ar.model_name
    assert res_ar.falsification.passed_verification_checks is True
    assert res_vac.falsification.passed_verification_checks is True
    assert res_ar.energy_balance_residual_rel < 1.0e-5
    assert res_vac.energy_balance_residual_rel < 1.0e-5
    # Higher Ar-filled pellet conductivity cools the interior significantly faster than vacuum pellet
    assert np.mean(res_ar.final_temperature_K) < np.mean(res_vac.final_temperature_K) - 5.0


def test_solver_uses_coupled_fuel_inventory_joint_depletion() -> None:
    """C3 (2b): solve_thermal_1d steps CoupledFuelInventory jointly under reaction + evaporation."""
    props = CompositePelletProperties(
        fuel_species="Mg", fuel_wt_pct=20.0, porosity=0.35, total_pressure_Pa=1.0e-4, gas_species="Ar"
    )
    mg_sp = DEFAULT_VOLATILE_SPECIES["Mg"].with_inventory(
        initial_inventory_kg_m2=0.05,
        surface_vapor_partial_pressure_Pa=0.0,
        inventory_basis_label="COUPLED_SOLVER_TEST",
    )
    cfg = ThermalSolverConfig(
        length_m=0.01,
        n_cells=8,
        t_end_s=10.0,
        dt_s=0.5,
        time_scheme="backward_euler",
        left_bc=BoundaryCondition(
            bc_type="vacuum_radiation", temperature_K=100.0, emissivity=0.9, enable_evaporation=True
        ),
        right_bc=BoundaryCondition(bc_type="adiabatic"),
        evaporation=EvaporationModel(
            species=[mg_sp], regime="free_molecular", total_chamber_pressure_Pa=1.0e-4
        ),
    )

    # Run A: evaporation only (no chemical reaction consumption)
    res_evap_only = solve_thermal_1d(cfg, props, 1200.0)
    assert "Mg" in res_evap_only.coupled_fuel_inventories
    mb_a = res_evap_only.species_mass_balance["Mg"]
    assert mb_a.cumulative_reacted_kg_m2 == 0.0
    assert mb_a.cumulative_evaporated_kg_m2 > 0.0
    assert abs(mb_a.mass_balance_error_kg_m2) < 1.0e-13

    # Run B: joint evaporation + prescribed reaction consumption (0.008 kg/(m^2*s))
    res_joint = solve_thermal_1d(
        cfg,
        props,
        1200.0,
        coupled_reaction_sink_fn=lambda _t, _T: {"Mg": 0.008},
    )
    assert res_joint.falsification.passed_verification_checks is True
    cinv_b = res_joint.coupled_fuel_inventories["Mg"]
    mb_b = res_joint.species_mass_balance["Mg"]
    assert cinv_b.depleted is True
    assert mb_b.depleted is True
    assert mb_b.cumulative_reacted_kg_m2 > 0.0
    assert mb_b.cumulative_evaporated_kg_m2 > 0.0
    # Chemical consumption shrinks free Mg available for evaporation!
    assert mb_b.cumulative_evaporated_kg_m2 < mb_a.cumulative_evaporated_kg_m2
    assert abs(mb_b.cumulative_reacted_kg_m2 + mb_b.cumulative_evaporated_kg_m2 - 0.05) < 1.0e-12
    assert abs(mb_b.mass_balance_error_kg_m2) < 1.0e-13


def test_bm_vac_001_unlocked_no_typeerror_and_mock_predictions() -> None:
    """Fix (3): Unlocked BM_VAC_001 handles null uncertainty bar without TypeError."""
    by_id = {s.benchmark_id: s for s in discover_benchmarks()}
    spec = by_id["BM_VAC_001_MACROBBIE_2025_ROUGH_VACUUM"]

    # Default remains locked
    assert evaluate_gate1_benchmark(spec).status == "BLIND_LOCKED"

    # Unlocked native Gate 1 evaluation: no TypeError, honestly FALSIFIED (~1200 vs 400 J/g)
    res_native = evaluate_gate1_benchmark(spec, allow_blind_holdout=True)
    assert res_native.executed is True
    assert res_native.reference_tolerance_or_u95 is None
    assert res_native.status == "FALSIFIED"

    # Unlocked mock prediction inside pre-declared limit (420 vs 400 J/g, +/-30 J/g) -> PASSED
    res_mock_pass = evaluate_gate1_benchmark(
        spec,
        allow_blind_holdout=True,
        external_prediction={
            "predicted_value": 420.0,
            "predicted_lower_95": 390.0,
            "predicted_upper_95": 450.0,
        },
    )
    assert res_mock_pass.status == "PASSED"

    # Unlocked mock prediction outside pre-declared limit (650 vs 400 J/g) -> FALSIFIED
    res_mock_fail = evaluate_gate1_benchmark(
        spec,
        allow_blind_holdout=True,
        external_prediction={
            "predicted_value": 650.0,
            "predicted_lower_95": 610.0,
            "predicted_upper_95": 690.0,
        },
    )
    assert res_mock_fail.status == "FALSIFIED"


def test_all_benchmarks_declare_pre_run_error_limits() -> None:
    """Fix (4): Every benchmark YAML must declare error limits before running."""
    specs = discover_benchmarks()
    assert len(specs) >= 6
    for spec in specs:
        ac = spec.acceptance_criteria
        assert ac, f"{spec.benchmark_id} missing acceptance_criteria"
        assert "z_critical" in ac
        assert "max_abs_error" in ac
        assert "max_rel_error_pct" in ac
        assert isinstance(ac.get("basis"), str) and len(ac["basis"]) > 10
