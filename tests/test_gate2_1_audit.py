"""PHI-LUNA Mission 003 — Gate 2.1 physical model audit verification tests."""

from __future__ import annotations

import numpy as np
import pytest

from phi_luna.constants import STEFAN_BOLTZMANN_W_M2_K4
from phi_luna.governance import FalsificationFlag
from phi_luna.thermal import (
    BoundaryCondition,
    ConstantThermalProperties,
    DEFAULT_VOLATILE_SPECIES,
    EvaporationModel,
    SchreinerRegolithProperties,
    ThermalSolverConfig,
    solve_thermal_1d,
)
from phi_luna.thermal.solver import _stored_energy_J_m2


def test_vapor_partial_pressure_vs_total_chamber_pressure_physics() -> None:
    """Audit EVAP-001: Separate P_{v,j} from total inert chamber pressure P_tot."""
    t_eval = 1200.0
    mg = DEFAULT_VOLATILE_SPECIES["Mg"]
    p_eq = float(mg.equilibrium_vapor_pressure_Pa(t_eval))
    assert 1.0e4 < p_eq < 3.0e4

    # 1. Exact vapor-liquid equilibrium: P_{v,Mg} == P_eq -> zero net evaporation
    mg_eq = mg.with_inventory(
        initial_inventory_kg_m2=1.0,
        surface_vapor_partial_pressure_Pa=p_eq,
    )
    assert float(mg_eq.mass_flux_kg_m2_s(t_eval, regime="free_molecular")) == 0.0
    assert float(
        mg_eq.mass_flux_kg_m2_s(
            t_eval, regime="background_gas_limited", total_chamber_pressure_Pa=101_325.0
        )
    ) == 0.0

    # 2. Monotonic approach to zero as P_{v,Mg} approaches P_eq
    fluxes = []
    for frac in (0.0, 0.5, 0.9, 0.99, 1.0):
        sp = mg.with_inventory(
            initial_inventory_kg_m2=1.0,
            surface_vapor_partial_pressure_Pa=frac * p_eq,
        )
        fluxes.append(float(sp.mass_flux_kg_m2_s(t_eval, regime="free_molecular")))
    assert fluxes[0] > fluxes[1] > fluxes[2] > fluxes[3] > fluxes[4] == 0.0

    # 3. Inert 1 atm Ar background gas (P_tot = 101325 Pa, P_{v,Mg} = 0 Pa):
    #    MUST remain strictly positive (diffusion-limited), NOT falsely zeroed by P_eq - P_tot!
    mg_open = mg.with_inventory(initial_inventory_kg_m2=1.0, surface_vapor_partial_pressure_Pa=0.0)
    j_hk = float(mg_open.mass_flux_kg_m2_s(t_eval, regime="free_molecular"))
    j_hard_vac = float(
        mg_open.mass_flux_kg_m2_s(
            t_eval, regime="background_gas_limited", total_chamber_pressure_Pa=1.0e-5
        )
    )
    j_200pa = float(
        mg_open.mass_flux_kg_m2_s(
            t_eval, regime="background_gas_limited", total_chamber_pressure_Pa=200.0
        )
    )
    j_1atm_ar = float(
        mg_open.mass_flux_kg_m2_s(
            t_eval, regime="background_gas_limited", total_chamber_pressure_Pa=101_325.0
        )
    )
    assert np.isclose(j_hard_vac, j_hk, rtol=1.0e-5)
    assert 0.0 < j_1atm_ar < j_200pa < j_hk
    # 1 atm background gas strongly attenuates flux relative to free-molecular vacuum effusion
    assert j_1atm_ar < 1.0e-3 * j_hk


def test_missing_volatile_inventory_raises_value_error() -> None:
    """Audit INV-001: Solver must refuse to invent feedstock volatile concentrations silently."""
    props = SchreinerRegolithProperties(bulk_density_kg_m3=1500.0)
    cfg_surf = ThermalSolverConfig(
        length_m=0.02,
        n_cells=8,
        t_end_s=10.0,
        dt_s=1.0,
        left_bc=BoundaryCondition(
            bc_type="vacuum_radiation", temperature_K=100.0, enable_evaporation=True
        ),
        right_bc=BoundaryCondition(bc_type="adiabatic"),
        evaporation=EvaporationModel(species=[DEFAULT_VOLATILE_SPECIES["Mg"]]),
    )
    with pytest.raises(ValueError, match="initial_inventory_kg_m2"):
        solve_thermal_1d(cfg_surf, props, 1200.0)

    cfg_vol = cfg_surf.model_copy(
        update={
            "left_bc": BoundaryCondition(bc_type="adiabatic"),
            "evaporation": EvaporationModel(
                species=[DEFAULT_VOLATILE_SPECIES["Mg"]],
                specific_surface_area_m2_m3=0.1,
            ),
        }
    )
    with pytest.raises(ValueError, match="initial_inventory_kg_m3"):
        solve_thermal_1d(cfg_vol, props, 1200.0)


def test_finite_inventory_depletion_and_multi_species_mass_balance() -> None:
    """Audit INV-002: Cumulative evaporation never exceeds inventory; latent sink stops on depletion."""
    props = ConstantThermalProperties(rho_kg_m3=1500.0, cp_J_kg_K=1000.0, k_W_m_K=2.0)
    # Small Na inventory depletes rapidly; larger Mg inventory remains partially un-depleted
    na_sp = DEFAULT_VOLATILE_SPECIES["Na"].with_inventory(
        initial_inventory_kg_m2=0.02,
        surface_vapor_partial_pressure_Pa=0.0,
        inventory_basis_label="ILLUSTRATIVE_DEPLETION_TEST",
    )
    mg_sp = DEFAULT_VOLATILE_SPECIES["Mg"].with_inventory(
        initial_inventory_kg_m2=5.0,
        surface_vapor_partial_pressure_Pa=0.0,
        inventory_basis_label="ILLUSTRATIVE_DEPLETION_TEST",
    )
    cfg = ThermalSolverConfig(
        length_m=0.02,
        n_cells=16,
        t_end_s=20.0,
        dt_s=0.5,
        time_scheme="crank_nicolson",
        left_bc=BoundaryCondition(
            bc_type="vacuum_radiation", temperature_K=100.0, emissivity=0.9, enable_evaporation=True
        ),
        right_bc=BoundaryCondition(bc_type="adiabatic"),
        evaporation=EvaporationModel(
            species=[na_sp, mg_sp],
            regime="free_molecular",
            total_chamber_pressure_Pa=1.0e-5,
        ),
    )
    res = solve_thermal_1d(cfg, props, 1250.0)
    assert res.falsification.passed_verification_checks is True
    assert res.energy_balance_residual_rel < 1.0e-6

    na_mb = res.species_mass_balance["Na"]
    mg_mb = res.species_mass_balance["Mg"]
    assert na_mb.depleted is True
    assert na_mb.depletion_time_s is not None and na_mb.depletion_time_s <= 20.0
    assert abs(na_mb.cumulative_evaporated_kg_m2 - 0.02) < 1.0e-12
    assert na_mb.remaining_inventory_kg_m2 == 0.0
    assert abs(na_mb.mass_balance_error_kg_m2) < 1.0e-13

    assert mg_mb.depleted is False
    assert 0.0 < mg_mb.cumulative_evaporated_kg_m2 < 5.0
    assert abs(mg_mb.mass_balance_error_kg_m2) < 1.0e-12
    assert np.isclose(
        res.cumulative_evaporated_mass_kg_m2,
        na_mb.cumulative_evaporated_kg_m2 + mg_mb.cumulative_evaporated_kg_m2,
        rtol=1.0e-12,
    )


def test_sintering_assumption_does_not_widen_validity_envelope() -> None:
    """Audit PROP-002: Unvalidated sintering transition must keep (100, 1500 K) bounds and warn."""
    props_s = SchreinerRegolithProperties(include_sintering_transition=True)
    assert props_s.valid_temp_range_K == (100.0, 1500.0)
    assert props_s.has_unvalidated_sintering_assumption is True

    cfg = ThermalSolverConfig(
        length_m=0.02,
        n_cells=10,
        t_end_s=5.0,
        dt_s=1.0,
        left_bc=BoundaryCondition(bc_type="adiabatic"),
        right_bc=BoundaryCondition(bc_type="adiabatic"),
    )
    res = solve_thermal_1d(cfg, props_s, 1600.0)
    assert FalsificationFlag.OUT_OF_DOMAIN in res.falsification.flags
    assert any("UNVALIDATED_ENGINEERING_ASSUMPTION" in m for m in res.falsification.messages)


def test_independent_energy_reconstruction_and_no_radiation_double_counting() -> None:
    """Audit EN-001: Independently reconstruct global energy balance from temperature history."""
    props = SchreinerRegolithProperties(bulk_density_kg_m3=1500.0, include_pore_radiation=True)
    L = 0.05
    n_c = 40
    dx = L / n_c
    eps = 0.90
    t_inf = 100.0
    cfg = ThermalSolverConfig(
        length_m=L,
        n_cells=n_c,
        t_end_s=100.0,
        dt_s=2.0,
        time_scheme="crank_nicolson",
        left_bc=BoundaryCondition(bc_type="vacuum_radiation", temperature_K=t_inf, emissivity=eps),
        right_bc=BoundaryCondition(bc_type="adiabatic"),
        snapshot_stride=1,
    )
    res = solve_thermal_1d(cfg, props, 1200.0)

    # Independent stored-energy reconstruction from raw initial/final arrays
    t_0 = np.array(res.temperature_history_K[0], dtype=float)
    t_f = np.array(res.temperature_history_K[-1], dtype=float)
    de_indep = _stored_energy_J_m2(t_f, dx, props, 100.0) - _stored_energy_J_m2(t_0, dx, props, 100.0)
    assert np.isclose(de_indep, res.delta_stored_energy_J_m2, rtol=1.0e-6)

    # Verify single radiative boundary loss (if double counted, error would be ~100%!)
    assert abs(res.delta_stored_energy_J_m2 + res.cumulative_radiative_loss_left_J_m2) / abs(
        res.delta_stored_energy_J_m2
    ) < 1.0e-5

    # Verify internal pore radiation is strictly distinct from external boundary emissivity:
    # Setting emissivity=0.0 stops ALL external loss even when internal B_rad*T^3 > 0!
    cfg_zero_eps = cfg.model_copy(
        update={
            "left_bc": BoundaryCondition(
                bc_type="vacuum_radiation", temperature_K=t_inf, emissivity=0.0
            )
        }
    )
    res_zero = solve_thermal_1d(cfg_zero_eps, props, 1200.0)
    assert res_zero.cumulative_radiative_loss_left_J_m2 == 0.0
    assert abs(res_zero.delta_stored_energy_J_m2) < 1.0e-6
    assert max(abs(t - 1200.0) for t in res_zero.final_temperature_K) < 1.0e-8

    # Verify skin temperature check satisfies local balance at final step
    k_0 = float(props.effective_conductivity_W_m_K(np.array([t_f[0]]))[0])
    q_cond_skin = k_0 * (t_f[0] - res.surface_temperature_left_K) / (0.5 * dx)
    q_rad_skin = eps * STEFAN_BOLTZMANN_W_M2_K4 * (res.surface_temperature_left_K**4 - t_inf**4)
    assert np.isclose(q_cond_skin, q_rad_skin, rtol=1.0e-4)
