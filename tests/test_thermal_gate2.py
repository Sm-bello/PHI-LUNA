"""PHI-LUNA Gate 2 comprehensive verification suite for `phi_luna.thermal`.

Covers every required Gate 2 verification class:
1. Analytical 1D transient conduction (Fourier series & semi-infinite erfc).
2. Analytical vacuum radiation (lumped-capacitance exact integral & steady-state balance).
3. Method of Manufactured Solutions (MMS) with nonlinear k(T) = k0 + k_rad * T^3.
4. Spatial mesh convergence order (~2.0 for 2nd-order cell-centered FVM).
5. Temporal convergence order (~2.0 Crank-Nicolson, ~1.0 Backward Euler).
6. Exact energy conservation (linear, nonlinear radiation, source, and evaporation).
7. Numerical stability at large Fourier numbers (Fo >> 100).
8. Physical limiting cases (pressure suppression of evaporation, adiabatic zero-emissivity,
   equilibrium invariance, Schreiner 2016 benchmark, validity envelope OUT_OF_DOMAIN).
9. Architectural decoupling from `phi_luna.thermo` and TRL governance separation.
"""

from __future__ import annotations

import ast
import math
from pathlib import Path
import numpy as np
import pytest

from phi_luna.constants import STEFAN_BOLTZMANN_W_M2_K4
from phi_luna.governance import FalsificationFlag, ModelMaturity
from phi_luna.thermal import (
    BoundaryCondition,
    ConstantThermalProperties,
    DEFAULT_VOLATILE_SPECIES,
    EvaporationModel,
    NonlinearPolynomialProperties,
    SchreinerRegolithProperties,
    ThermalSolverConfig,
    solve_thermal_1d,
)


def _l2_error(num: np.ndarray, exact: np.ndarray) -> float:
    return float(np.sqrt(np.mean((num - exact) ** 2)))


def test_thermal_module_strictly_independent_of_thermo() -> None:
    """Gate 2 requirement: phi_luna.thermal must have zero imports from phi_luna.thermo."""
    thermal_dir = Path(__file__).resolve().parents[1] / "src" / "phi_luna" / "thermal"
    for py_file in thermal_dir.glob("*.py"):
        tree = ast.parse(py_file.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom) and node.module:
                assert not node.module.startswith("phi_luna.thermo"), (
                    f"{py_file.name} illegally imports {node.module}"
                )
            elif isinstance(node, ast.Import):
                for alias in node.names:
                    assert not alias.name.startswith("phi_luna.thermo"), (
                        f"{py_file.name} illegally imports {alias.name}"
                    )


def test_analytical_slab_conduction_fourier_series() -> None:
    """Exact 1D transient Dirichlet slab cooling benchmark: T(x,t) = Tw + dT*sin(pi*x/L)*exp(-alpha*(pi/L)^2*t)."""
    L = 0.10
    rho, cp, k = 1500.0, 900.0, 1.35
    alpha = k / (rho * cp)
    t_wall = 300.0
    amp = 400.0
    t_end = 500.0

    props = ConstantThermalProperties(rho_kg_m3=rho, cp_J_kg_K=cp, k_W_m_K=k)
    cfg = ThermalSolverConfig(
        length_m=L,
        n_cells=80,
        t_end_s=t_end,
        dt_s=2.0,
        time_scheme="crank_nicolson",
        left_bc=BoundaryCondition(bc_type="dirichlet", temperature_K=t_wall),
        right_bc=BoundaryCondition(bc_type="dirichlet", temperature_K=t_wall),
    )
    res = solve_thermal_1d(
        cfg, props, lambda x: t_wall + amp * np.sin(math.pi * x / L)
    )
    x = np.array(res.x_centers_m)
    exact = t_wall + amp * np.sin(math.pi * x / L) * math.exp(
        -alpha * (math.pi / L) ** 2 * t_end
    )
    err_l2 = _l2_error(np.array(res.final_temperature_K), exact)
    assert err_l2 < 0.08
    assert res.energy_balance_residual_rel < 1.0e-10
    assert res.falsification.passed_verification_checks is True
    assert res.readiness.software_maturity == ModelMaturity.VERIFIED
    assert res.readiness.physical_process_hardware_trl == 2


def test_analytical_semi_infinite_erfc_heating() -> None:
    """Exact semi-infinite constant-temperature boundary solution (short time, insulated far end)."""
    L = 0.20
    rho, cp, k = 1500.0, 800.0, 1.2
    alpha = k / (rho * cp)
    t0, t_wall = 300.0, 1000.0
    t_end = 400.0

    props = ConstantThermalProperties(rho_kg_m3=rho, cp_J_kg_K=cp, k_W_m_K=k)
    cfg = ThermalSolverConfig(
        length_m=L,
        n_cells=120,
        t_end_s=t_end,
        dt_s=2.0,
        time_scheme="crank_nicolson",
        left_bc=BoundaryCondition(bc_type="dirichlet", temperature_K=t_wall),
        right_bc=BoundaryCondition(bc_type="adiabatic"),
    )
    res = solve_thermal_1d(cfg, props, t0)
    x = np.array(res.x_centers_m)
    exact = t_wall + (t0 - t_wall) * np.vectorize(math.erf)(x / (2.0 * math.sqrt(alpha * t_end)))
    # Check interior up to x = 0.14 m (far from adiabatic right wall)
    mask = x < 0.14
    err_l2 = _l2_error(np.array(res.final_temperature_K)[mask], exact[mask])
    assert err_l2 < 0.5
    assert res.energy_balance_residual_rel < 1.0e-10


def test_analytical_pure_vacuum_radiative_cooling() -> None:
    """Exact analytical nonlinear ODE solution for optically thin slab radiating to T_inf=0 K.

    For Bi << 1 (high k, thin L), dT/dt = -eps*sigma/(rho*cp*L) * T^4 =>
        1/T^3 - 1/T0^3 = 3 * eps * sigma * t / (rho * cp * L)
    """
    L = 0.005
    rho, cp, k = 2000.0, 1000.0, 500.0  # Bi << 1e-4 -> uniform T(x)
    eps = 0.85
    t0 = 1500.0
    t_end = 60.0

    props = ConstantThermalProperties(rho_kg_m3=rho, cp_J_kg_K=cp, k_W_m_K=k)
    cfg = ThermalSolverConfig(
        length_m=L,
        n_cells=8,
        t_end_s=t_end,
        dt_s=0.5,
        time_scheme="crank_nicolson",
        left_bc=BoundaryCondition(bc_type="vacuum_radiation", temperature_K=1.0e-3, emissivity=eps),
        right_bc=BoundaryCondition(bc_type="adiabatic"),
    )
    res = solve_thermal_1d(cfg, props, t0)
    t_exact = (t0**-3 + 3.0 * eps * STEFAN_BOLTZMANN_W_M2_K4 * t_end / (rho * cp * L)) ** (-1.0 / 3.0)
    t_num = float(np.mean(res.final_temperature_K))
    assert abs(t_num - t_exact) < 0.25
    assert res.energy_balance_residual_rel < 1.0e-9


def test_analytical_steady_state_radiation_conduction_balance() -> None:
    """Exact steady-state balance: q_in = eps*sigma*(T_s^4 - T_inf^4) and linear T(x) profile."""
    L = 0.02
    k = 2.0
    eps = 0.9
    t_inf = 100.0
    t_back = 900.0
    # Solve steady-state flux balance analytically for T_surf
    # k*(T_back - T_surf)/L = eps*sigma*(T_surf^4 - T_inf^4)
    ts = 800.0
    for _ in range(30):
        f = k * (t_back - ts) / L - eps * STEFAN_BOLTZMANN_W_M2_K4 * (ts**4 - t_inf**4)
        df = -k / L - 4.0 * eps * STEFAN_BOLTZMANN_W_M2_K4 * ts**3
        ts -= f / df

    props = ConstantThermalProperties(rho_kg_m3=1500.0, cp_J_kg_K=800.0, k_W_m_K=k)
    cfg = ThermalSolverConfig(
        length_m=L,
        n_cells=24,
        t_end_s=2000.0,
        dt_s=20.0,
        time_scheme="backward_euler",
        left_bc=BoundaryCondition(bc_type="vacuum_radiation", temperature_K=t_inf, emissivity=eps),
        right_bc=BoundaryCondition(bc_type="dirichlet", temperature_K=t_back),
    )
    res = solve_thermal_1d(cfg, props, 800.0)
    x = np.array(res.x_centers_m)
    exact_linear = ts + (t_back - ts) * (x / L)
    assert _l2_error(np.array(res.final_temperature_K), exact_linear) < 0.2
    assert res.energy_balance_residual_rel < 1.0e-8


def test_mms_nonlinear_spatial_and_temporal_convergence() -> None:
    """Method of Manufactured Solutions with k(T) = k0 + k_rad * T^3 verifying 2nd-order space & time."""
    L = 0.10
    rho, cp = 1500.0, 900.0
    k0, kr = 0.5, 4.0e-10
    t_base, amp, omega = 800.0, 250.0, 0.02
    t_end = 40.0

    props = NonlinearPolynomialProperties(rho_kg_m3=rho, cp_J_kg_K=cp, k0_W_m_K=k0, k_rad_W_m_K4=kr)

    def t_exact(x: np.ndarray, t: float) -> np.ndarray:
        return t_base + amp * np.sin(math.pi * x / L) * math.cos(omega * t)

    def q_mms(x: np.ndarray, t: float, _T: np.ndarray) -> np.ndarray:
        s = np.sin(math.pi * x / L)
        c = np.cos(math.pi * x / L)
        cw = math.cos(omega * t)
        sw = math.sin(omega * t)
        T_e = t_base + amp * s * cw
        dT_dt = -amp * omega * s * sw
        dT_dx = amp * (math.pi / L) * c * cw
        d2T_dx2 = -amp * ((math.pi / L) ** 2) * s * cw
        k_e = k0 + kr * T_e**3
        dk_dT = 3.0 * kr * T_e**2
        return rho * cp * dT_dt - (dk_dT * dT_dx**2 + k_e * d2T_dx2)

    # 1. Spatial mesh convergence (N = 16, 32, 64) with tiny dt so spatial error dominates
    errs_x = []
    ns = [16, 32, 64]
    for n_c in ns:
        cfg = ThermalSolverConfig(
            length_m=L,
            n_cells=n_c,
            t_end_s=t_end,
            dt_s=0.5,
            time_scheme="crank_nicolson",
            left_bc=BoundaryCondition(bc_type="dirichlet", temperature_K=t_base),
            right_bc=BoundaryCondition(bc_type="dirichlet", temperature_K=t_base),
        )
        res = solve_thermal_1d(cfg, props, lambda x: t_exact(x, 0.0), source_fn=q_mms)
        errs_x.append(_l2_error(np.array(res.final_temperature_K), t_exact(np.array(res.x_centers_m), t_end)))
        assert res.energy_balance_residual_rel < 1.0e-5

    order_x_1 = math.log2(errs_x[0] / errs_x[1])
    order_x_2 = math.log2(errs_x[1] / errs_x[2])
    assert 1.85 <= order_x_1 <= 2.15
    assert 1.85 <= order_x_2 <= 2.15

    # 2. Temporal convergence (Crank-Nicolson order ~ 2.0, Backward Euler order ~ 1.0)
    dts = [10.0, 5.0, 2.5]
    errs_cn = []
    errs_be = []
    for dt in dts:
        for scheme, store in (("crank_nicolson", errs_cn), ("backward_euler", errs_be)):
            cfg = ThermalSolverConfig(
                length_m=L,
                n_cells=120,
                t_end_s=t_end,
                dt_s=dt,
                time_scheme=scheme,  # type: ignore[arg-type]
                left_bc=BoundaryCondition(bc_type="dirichlet", temperature_K=t_base),
                right_bc=BoundaryCondition(bc_type="dirichlet", temperature_K=t_base),
            )
            res = solve_thermal_1d(cfg, props, lambda x: t_exact(x, 0.0), source_fn=q_mms)
            store.append(
                _l2_error(np.array(res.final_temperature_K), t_exact(np.array(res.x_centers_m), t_end))
            )

    order_cn = math.log2(errs_cn[0] / errs_cn[1])
    order_be = math.log2(errs_be[1] / errs_be[2])
    assert 1.80 <= order_cn <= 2.20
    assert 0.85 <= order_be <= 1.15


def test_evaporation_energy_conservation_and_pressure_limits() -> None:
    """Verify surface + volumetric evaporation conserves energy and obeys P_{v,j} equilibrium cutoff."""
    props = SchreinerRegolithProperties(bulk_density_kg_m3=1500.0, include_sintering_transition=True)
    mg_eq = DEFAULT_VOLATILE_SPECIES["Mg"].with_inventory(
        initial_inventory_kg_m2=0.5,
        initial_inventory_kg_m3=5.0,
        surface_vapor_partial_pressure_Pa=101_325.0,  # P_{v,Mg} > P_eq(1200 K) -> true VLE cutoff
        inventory_basis_label="ILLUSTRATIVE_TEST_ASSUMPTION",
    )

    # Opposing species vapor partial pressure >= P_eq suppresses evaporation identically to zero
    cfg_suppressed = ThermalSolverConfig(
        length_m=0.02,
        n_cells=16,
        t_end_s=20.0,
        dt_s=1.0,
        time_scheme="backward_euler",
        left_bc=BoundaryCondition(
            bc_type="vacuum_radiation", temperature_K=100.0, emissivity=0.9, enable_evaporation=True
        ),
        right_bc=BoundaryCondition(bc_type="adiabatic"),
        evaporation=EvaporationModel(
            species=[mg_eq],
            regime="background_gas_limited",
            total_chamber_pressure_Pa=101_325.0,
        ),
    )
    res_sup = solve_thermal_1d(cfg_suppressed, props, 1200.0)
    assert res_sup.cumulative_evaporated_mass_kg_m2 == 0.0
    assert res_sup.cumulative_evaporative_heat_loss_J_m2 == 0.0
    assert res_sup.energy_balance_residual_rel < 1.0e-6

    # Hard vacuum (P_{v,Mg} = 0, P_tot = 1e-4 Pa) triggers measurable Mg evaporative loss & exact closure
    mg_vac = DEFAULT_VOLATILE_SPECIES["Mg"].with_inventory(
        initial_inventory_kg_m2=0.5,
        initial_inventory_kg_m3=5.0,
        surface_vapor_partial_pressure_Pa=0.0,
        inventory_basis_label="ILLUSTRATIVE_TEST_ASSUMPTION",
    )
    cfg_vac = cfg_suppressed.model_copy(
        update={
            "evaporation": EvaporationModel(
                species=[mg_vac],
                regime="background_gas_limited",
                total_chamber_pressure_Pa=1.0e-4,
                specific_surface_area_m2_m3=0.05,
            )
        }
    )
    res_vac = solve_thermal_1d(cfg_vac, props, 1200.0)
    assert res_vac.cumulative_evaporated_mass_kg_m2 > 0.0
    assert res_vac.cumulative_evaporative_heat_loss_J_m2 > 0.0
    assert res_vac.max_temperature_K <= 1200.0 + 1.0e-6
    assert res_vac.energy_balance_residual_rel < 1.0e-5
    assert abs(res_vac.species_mass_balance["Mg"].mass_balance_error_kg_m2) < 1.0e-12


def test_stability_large_fourier_and_physical_limiting_cases() -> None:
    """Large Fourier number stability (Fo > 200), adiabatic invariance, and OUT_OF_DOMAIN flag."""
    # 1. Adiabatic zero-emissivity wall invariance: T remains identically T0
    props = SchreinerRegolithProperties(bulk_density_kg_m3=1500.0)
    cfg_eq = ThermalSolverConfig(
        length_m=0.05,
        n_cells=20,
        t_end_s=500.0,
        dt_s=50.0,
        time_scheme="backward_euler",
        left_bc=BoundaryCondition(bc_type="vacuum_radiation", temperature_K=600.0, emissivity=0.0),
        right_bc=BoundaryCondition(bc_type="vacuum_radiation", temperature_K=600.0, emissivity=0.9),
    )
    res_eq = solve_thermal_1d(cfg_eq, props, 600.0)
    assert max(abs(t - 600.0) for t in res_eq.final_temperature_K) < 1.0e-8

    # 2. Large Fourier number stability (Fo = alpha*dt/dx^2 > 200)
    p_hi = ConstantThermalProperties(rho_kg_m3=1000.0, cp_J_kg_K=1000.0, k_W_m_K=10.0)
    # dx = 0.002 m, dt = 100 s, alpha = 1e-5 => Fo = 250!
    cfg_stiff = ThermalSolverConfig(
        length_m=0.04,
        n_cells=20,
        t_end_s=1000.0,
        dt_s=100.0,
        time_scheme="backward_euler",
        left_bc=BoundaryCondition(bc_type="dirichlet", temperature_K=200.0),
        right_bc=BoundaryCondition(bc_type="adiabatic"),
    )
    res_stiff = solve_thermal_1d(cfg_stiff, p_hi, 1200.0)
    arr = np.array(res_stiff.final_temperature_K)
    assert np.all(np.isfinite(arr))
    assert np.all((arr >= 200.0) & (arr <= 1200.0))
    # Monotone increasing away from cold wall x=0
    assert np.all(np.diff(arr) >= -1.0e-9)

    # 3. Loose Schreiner (2016) validity envelope flags OUT_OF_DOMAIN above 1500 K
    cfg_ood = ThermalSolverConfig(
        length_m=0.02,
        n_cells=10,
        t_end_s=10.0,
        dt_s=2.0,
        time_scheme="backward_euler",
        left_bc=BoundaryCondition(bc_type="adiabatic"),
        right_bc=BoundaryCondition(bc_type="adiabatic"),
    )
    res_ood = solve_thermal_1d(cfg_ood, props, 1650.0)
    assert FalsificationFlag.OUT_OF_DOMAIN in res_ood.falsification.flags
