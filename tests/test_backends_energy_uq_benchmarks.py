"""Tests for backend abstraction, 3-tier energy realism, 3-source UQ, and benchmark registry."""

from __future__ import annotations

import numpy as np

from phi_luna.benchmarks import discover_benchmarks, evaluate_gate1_benchmark
from phi_luna.energy import EnergyAccountingConfig, compute_three_tier_energy
from phi_luna.regolith import load_reference_regolith
from phi_luna.thermo.base import EquilibriumRequest, ThermodynamicBackend
from phi_luna.thermo.cantera_backend import CanteraBackend
from phi_luna.thermo.nist_calphad_backend import NistCalphadBackend
from phi_luna.uq import UQConfig, run_thermochemical_uq


def test_backend_abstraction_and_gibbs_duhem_consistency() -> None:
    non_ideal = NistCalphadBackend(
        slag_non_ideality_scale=1.0,
        alloy_non_ideality_scale=1.0,
        include_molten_solutions=True,
    )
    ideal = NistCalphadBackend(
        slag_non_ideality_scale=0.0,
        alloy_non_ideality_scale=0.0,
        include_molten_solutions=False,
    )
    assert isinstance(non_ideal, ThermodynamicBackend)
    assert isinstance(ideal, ThermodynamicBackend)
    assert non_ideal.backend_name != ideal.backend_name

    # Verify Euler / Gibbs-Duhem identity on SubregularMoltenSlagPhase: sum(x_i * mu_i^ex) == G^ex
    moles_slag = np.array([0.40, 0.05, 0.15, 0.12, 0.12, 0.14, 0.02], dtype=float)
    x = moles_slag / np.sum(moles_slag)
    mu_ex = non_ideal.slag_phase.excess_chemical_potential_J_mol(moles_slag)
    # Differentiate numerically to verify d(N * g_ex)/dn_i == mu_ex_i
    def total_g_ex(n_vec: np.ndarray) -> float:
        xx = n_vec / np.sum(n_vec)
        return float(np.sum(n_vec)) * float(xx @ non_ideal.slag_phase.excess_chemical_potential_J_mol(n_vec))

    eps = 1.0e-7
    for idx in range(len(moles_slag)):
        n_p = moles_slag.copy()
        n_m = moles_slag.copy()
        n_p[idx] += eps
        n_m[idx] -= eps
        d_num = (total_g_ex(n_p) - total_g_ex(n_m)) / (2.0 * eps)
        assert abs(d_num - mu_ex[idx]) < 1.0e-3

    # CanteraBackend implements the exact same interface
    ct_b = CanteraBackend()
    assert isinstance(ct_b, ThermodynamicBackend)


def test_diluted_regolith_energy_and_temperature_realism_bounds() -> None:
    """Verify Gate 0 scientific correction: diluted bulk regolith + Al does NOT exceed ~1.8 MJ/kg."""
    backend = NistCalphadBackend()
    ap11 = load_reference_regolith("APOLLO_11_10084_HIGH_TI_MARE")
    ap16 = load_reference_regolith("APOLLO_16_62231_HIGHLANDS")

    req_mare = EquilibriumRequest(
        regolith=ap11, reducer="Al", fuel_wt_pct=20.0, initial_temperature_K=298.15
    )
    eq_mare = backend.solve_equilibrium(req_mare)
    eng_mare = compute_three_tier_energy(
        backend, req_mare, eq_mare, EnergyAccountingConfig(process_pinch_temperature_K=400.0)
    )

    req_high = EquilibriumRequest(
        regolith=ap16, reducer="Al", fuel_wt_pct=18.0, initial_temperature_K=298.15
    )
    eq_high = backend.solve_equilibrium(req_high)
    eng_high = compute_three_tier_energy(
        backend, req_high, eq_high, EnergyAccountingConfig(process_pinch_temperature_K=400.0)
    )

    # 1. Strict 3-tier thermodynamic ordering: Theoretical >= Retained >= Recoverable Useful
    assert (
        eng_mare.theoretical_reaction_energy_J_per_kg_batch
        >= eng_mare.retained_thermal_energy_J_per_kg_batch
        >= eng_mare.recoverable_useful_energy_J_per_kg_batch
        > 0.0
    )
    assert (
        eng_high.theoretical_reaction_energy_J_per_kg_batch
        >= eng_high.retained_thermal_energy_J_per_kg_batch
        >= eng_high.recoverable_useful_energy_J_per_kg_batch
        > 0.0
    )

    # 2. Realistic diluted theoretical reaction energy bounds (Mare ~1.4-1.85 MJ/kg, Highlands ~1.0-1.5 MJ/kg)
    assert 1.25 <= eng_mare.theoretical_reaction_energy_MJ_per_kg_batch <= 1.90
    assert 0.95 <= eng_high.theoretical_reaction_energy_MJ_per_kg_batch <= 1.55
    assert (
        eng_mare.theoretical_reaction_energy_MJ_per_kg_batch
        > eng_high.theoretical_reaction_energy_MJ_per_kg_batch
    )
    # Recoverable batch specific energy in realistic ~180 - 450 Wh/kg_batch window (not 600-900!)
    assert 150.0 <= eng_mare.recoverable_useful_energy_Wh_per_kg_batch <= 460.0

    # 3. Room-temperature (298 K) unbeneficiated T_ad stays near ~1500-1780 K;
    #    800 K preheat lifts T_ad by ~196 K (buffered by anorthite/silicide latent heat of melting).
    assert 1450.0 <= eq_mare.equilibrium_temperature_K <= 1800.0
    eq_mare_preheat = backend.solve_equilibrium(
        req_mare.model_copy(update={"initial_temperature_K": 800.0})
    )
    assert eq_mare_preheat.equilibrium_temperature_K > eq_mare.equilibrium_temperature_K + 180.0


def test_vacuum_magnesium_volatilization_effect() -> None:
    """In low pressure (10^-3 Pa), Mg volatility creates substantial gas fraction vs 1 atm."""
    backend = NistCalphadBackend()
    reg = load_reference_regolith("JSC_1A_SHAFIROVICH_2011")
    res_1atm = backend.solve_equilibrium(
        EquilibriumRequest(regolith=reg, reducer="Mg", fuel_wt_pct=26.0, pressure_Pa=101_325.0)
    )
    res_vac = backend.solve_equilibrium(
        EquilibriumRequest(regolith=reg, reducer="Mg", fuel_wt_pct=26.0, pressure_Pa=1.0e-2)
    )
    assert res_vac.volatile_gas_mass_fraction > res_1atm.volatile_gas_mass_fraction + 0.03
    assert res_vac.equilibrium_temperature_K < res_1atm.equilibrium_temperature_K


def test_three_source_uq_and_sobol_ranking() -> None:
    reg = load_reference_regolith("JSC_1A_SHAFIROVICH_2011")
    req = EquilibriumRequest(regolith=reg, reducer="Mg", fuel_wt_pct=26.0)
    rep = run_thermochemical_uq(req, UQConfig(base_samples=12, random_seed=7))

    assert rep.num_evaluations == 12 * 7
    t_uq = rep.adiabatic_temperature_K
    assert t_uq.combined_lower_95 < t_uq.mean_prediction < t_uq.combined_upper_95
    assert t_uq.parameter_uncertainty_std > 0.0
    assert t_uq.calibration_uncertainty_std == 0.0
    assert t_uq.model_form_discrepancy_abs >= 0.0
    assert len(rep.temperature_sensitivity_ranking) == 5


def test_independent_benchmark_registry_execution_and_blind_lock() -> None:
    specs = discover_benchmarks()
    assert len(specs) >= 6
    backend = NistCalphadBackend()
    by_id = {s.benchmark_id: evaluate_gate1_benchmark(s, backend=backend) for s in specs}

    assert by_id["BM_REG_001_JSC1A_FERRIC_BIAS"].status == "PASSED"
    assert by_id["BM_THERMO_001_FE2O3_AL_JANAF"].status == "PASSED"
    assert by_id["BM_THERMO_002_JSC1A_MG26_SHAFIROVICH"].status == "PASSED"
    assert by_id["BM_THERM_001_SCHREINER_2016_VACUUM_KEFF"].status == "PASSED"
    assert by_id["BM_COMB_001_DELGADO_2013_ARGON_BURN"].status == "DEFERRED_TO_LATER_GATE"
    assert by_id["BM_VAC_001_MACROBBIE_2025_ROUGH_VACUUM"].status == "BLIND_LOCKED"
