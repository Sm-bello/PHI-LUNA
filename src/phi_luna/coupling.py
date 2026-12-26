"""Condition C2 — Zero-double-counting thermochemistry-to-thermal coupling contract.

Bridges `phi_luna.thermo` (Gate 1) and `phi_luna.thermal` (Gate 2) WITHOUT introducing any
imports from `phi_luna.thermo` inside `phi_luna.thermal` (preserving strict module decoupling)
and WITHOUT fitting any Gate 3 kinetic parameters.

Single-source-of-truth enthalpy convention:
    H(T, eta) = (1 - eta) * H_react(T) + eta * H_prod(T)   [J/kg_batch]
Advancing conversion extent eta from 0 -> 1 under adiabatic, zero-evaporation conditions enforces:
    H(T(eta), eta) == H(T_0, 0)
which guarantees zero double counting of sensible Delta c_p, phase-change latent heat, and
standard reaction enthalpy Delta_r H^0_298.
"""

from __future__ import annotations

import numpy as np
from pydantic import BaseModel, Field

from phi_luna.constants import T_REF_K
from phi_luna.thermal import (
    BoundaryCondition,
    EvaporationModel,
    ThermalPropertyModel,
    ThermalSolverConfig,
    solve_thermal_1d,
)
from phi_luna.thermo.base import EquilibriumRequest, EquilibriumResult, ThermodynamicBackend
from phi_luna.thermo.nist_calphad_backend import NistCalphadBackend


class Gate1EnthalpyProperties(ThermalPropertyModel):
    """Tabulated Gate 1 product enthalpy model for zero-double-counting FVM coupling (C2).

    Implements `specific_enthalpy_J_kg(T)` so `solve_thermal_1d` conserves enthalpy identically
    across sharp first-order melting/phase-change latent-heat plateaus without double counting
    sensible Delta c_p or fusion enthalpy.
    """

    def __init__(
        self,
        t_grid_K: np.ndarray,
        h_grid_J_kg: np.ndarray,
        rho_kg_m3: float = 1500.0,
        k_W_m_K: float = 0.25,
    ) -> None:
        self._t = np.asarray(t_grid_K, dtype=float)
        self._h = np.asarray(h_grid_J_kg, dtype=float)
        self._cp = np.maximum(np.gradient(self._h, self._t), 100.0)
        self._rho = float(rho_kg_m3)
        self._k = float(k_W_m_K)

    @property
    def model_name(self) -> str:
        return "Gate1_Tabulated_Product_Enthalpy_C2"

    @property
    def valid_temp_range_K(self) -> tuple[float, float]:
        return (float(self._t[0]), float(self._t[-1]))

    def density_kg_m3(self, T: np.ndarray) -> np.ndarray:
        return np.full_like(np.asarray(T, dtype=float), self._rho, dtype=float)

    def specific_enthalpy_J_kg(self, T: np.ndarray) -> np.ndarray:
        t_arr = np.asarray(T, dtype=float)
        return np.interp(t_arr, self._t, self._h)

    def specific_heat_J_kg_K(self, T: np.ndarray) -> np.ndarray:
        t_arr = np.asarray(T, dtype=float)
        return np.interp(t_arr, self._t, self._cp)

    def conductive_conductivity_W_m_K(self, T: np.ndarray) -> np.ndarray:
        return np.full_like(np.asarray(T, dtype=float), self._k, dtype=float)

    def radiative_conductivity_W_m_K(self, T: np.ndarray) -> np.ndarray:
        return np.zeros_like(np.asarray(T, dtype=float), dtype=float)


class CoupledFvmEquivalenceResult(BaseModel):
    """Verification record running C2 directly through `solve_thermal_1d`."""

    gate1_equilibrium_T_K: float
    solver_final_T_K: float
    temperature_difference_K: float
    double_counted_latent_heat_J_kg: float
    energy_balance_residual_rel: float
    tolerance_K: float
    passed: bool
    times_s: list[float] = Field(default_factory=list)
    mean_temperature_trajectory_K: list[float] = Field(default_factory=list)


class AdiabaticEquivalenceResult(BaseModel):
    """Verification record comparing 0D coupled adiabatic march (eta: 0->1) vs Gate 1 T_ad."""

    gate1_equilibrium_T_K: float
    coupled_final_T_K: float
    temperature_difference_K: float
    fixed_dh298_integral_T_K: float
    fixed_dh298_difference_K: float
    max_enthalpy_residual_rel: float
    tolerance_K: float
    passed: bool
    eta_trajectory: list[float] = Field(default_factory=list)
    temperature_trajectory_K: list[float] = Field(default_factory=list)


def _solve_product_enthalpy(
    backend: ThermodynamicBackend,
    request: EquilibriumRequest,
    temperature_K: float,
) -> float:
    """Product-assemblage specific enthalpy H_prod(T) [J/kg_batch] at fixed pressure."""
    req_t = request.model_copy(
        update={
            "mode": "isothermal_TP",
            "target_temperature_K": float(temperature_K),
        }
    )
    return backend.solve_equilibrium(req_t).equilibrium_enthalpy_J_per_kg_batch


def _solve_reactant_enthalpy(
    backend: ThermodynamicBackend,
    request: EquilibriumRequest,
    temperature_K: float,
) -> float:
    """Unreacted charge specific enthalpy H_react(T) [J/kg_batch] via Gate 1 state preparation."""
    req_t = request.model_copy(
        update={
            "mode": "isothermal_TP",
            "initial_temperature_K": float(temperature_K),
            "target_temperature_K": float(temperature_K),
        }
    )
    return backend.solve_equilibrium(req_t).initial_enthalpy_J_per_kg_batch


def run_adiabatic_equivalence_check(
    request: EquilibriumRequest,
    *,
    backend: ThermodynamicBackend | None = None,
    n_eta_steps: int = 20,
    tolerance_K: float = 10.0,
) -> AdiabaticEquivalenceResult:
    """Advance a 0D adiabatic, zero-evaporation cell from eta=0 -> 1 and check Gate 1 T_ad.

    Also cross-checks the Option-A reference-state formulation (fixed Delta_r H^0_298 with
    product sensible+latent enthalpy change above 298.15 K) to prove zero double counting.
    No kinetic parameters are fitted or required.
    """
    if n_eta_steps < 2:
        raise ValueError("n_eta_steps must be >= 2.")
    engine = backend or NistCalphadBackend()

    eq_req = request.model_copy(update={"mode": "adiabatic_HP"})
    eq_res: EquilibriumResult = engine.solve_equilibrium(eq_req)
    t_gate1 = eq_res.equilibrium_temperature_K
    h_init_0 = eq_res.initial_enthalpy_J_per_kg_batch

    # 1. Coupled total-enthalpy march: solve H(T, eta_k) = (1-eta_k)*H_react(T) + eta_k*H_prod(T) = H_0
    eta_grid = np.linspace(0.0, 1.0, n_eta_steps + 1)
    t_traj: list[float] = [float(request.initial_temperature_K)]
    max_res_rel = 0.0

    for eta in eta_grid[1:]:
        eta_f = float(eta)
        # Bracket search across [min(T0, T_ref), 3490 K]
        lo = max(250.0, min(request.initial_temperature_K, T_REF_K) - 20.0)
        hi = 3490.0

        def _f(t_val: float) -> float:
            h_mix = (
                (1.0 - eta_f) * _solve_reactant_enthalpy(engine, eq_req, t_val)
                + eta_f * _solve_product_enthalpy(engine, eq_req, t_val)
            )
            return h_mix - h_init_0

        f_lo = _f(lo)
        if f_lo >= 0.0:
            t_sol = lo
            res_val = abs(f_lo)
        else:
            f_hi = _f(hi)
            if f_hi <= 0.0:
                t_sol = hi
                res_val = abs(f_hi)
            else:
                f_mid = 0.0
                for _ in range(28):
                    if hi - lo < 0.05:
                        break
                    mid = 0.5 * (lo + hi)
                    f_mid = _f(mid)
                    if abs(f_mid) / max(abs(h_init_0), 1.0e4) < 1.0e-7:
                        lo = hi = mid
                        f_lo = f_hi = f_mid
                        break
                    if f_mid < 0.0:
                        lo, f_lo = mid, f_mid
                    else:
                        hi, f_hi = mid, f_mid
                # Exact two-phase coexistence linear interpolation across first-order melting plateaus
                if (hi > lo) and (f_hi > f_lo) and (f_lo <= 0.0 <= f_hi):
                    theta = (0.0 - f_lo) / (f_hi - f_lo)
                    t_sol = (1.0 - theta) * lo + theta * hi
                    res_val = 0.0
                else:
                    t_sol = 0.5 * (lo + hi)
                    res_val = abs(_f(t_sol))

        max_res_rel = max(max_res_rel, res_val / max(abs(h_init_0), 1.0e4))
        t_traj.append(float(t_sol))

    t_coupled = t_traj[-1]

    # 2. Option-A reference-state check: fixed (-Delta_r H^0_298) + reactant sensible preheat
    #    above 298.15 K balanced solely by product sensible+latent enthalpy above 298.15 K.
    h_react_298 = _solve_reactant_enthalpy(engine, eq_req, T_REF_K)
    h_prod_298 = _solve_product_enthalpy(engine, eq_req, T_REF_K)
    q_rxn_298 = h_react_298 - h_prod_298  # = -Delta_r H^0_298 > 0 for exothermic
    q_preheat_react = h_init_0 - h_react_298
    target_dh_prod = q_rxn_298 + q_preheat_react

    lo_a, hi_a = max(250.0, T_REF_K - 20.0), 3490.0
    for _ in range(28):
        if hi_a - lo_a < 0.05:
            break
        mid = 0.5 * (lo_a + hi_a)
        dh_prod = _solve_product_enthalpy(engine, eq_req, mid) - h_prod_298
        if dh_prod < target_dh_prod:
            lo_a = mid
        else:
            hi_a = mid
    t_opt_a = 0.5 * (lo_a + hi_a)

    diff_coupled = abs(t_coupled - t_gate1)
    diff_opt_a = abs(t_opt_a - t_gate1)
    passed = (diff_coupled <= tolerance_K) and (diff_opt_a <= tolerance_K)

    return AdiabaticEquivalenceResult(
        gate1_equilibrium_T_K=float(t_gate1),
        coupled_final_T_K=float(t_coupled),
        temperature_difference_K=float(diff_coupled),
        fixed_dh298_integral_T_K=float(t_opt_a),
        fixed_dh298_difference_K=float(diff_opt_a),
        max_enthalpy_residual_rel=float(max_res_rel),
        tolerance_K=float(tolerance_K),
        passed=bool(passed),
        eta_trajectory=[float(e) for e in eta_grid],
        temperature_trajectory_K=t_traj,
    )


def estimate_phase_change_latent_heat_J_kg(
    t_grid_K: np.ndarray, h_grid_J_kg: np.ndarray, t_low_K: float, t_high_K: float
) -> float:
    """Estimate total first-order latent heat steps inside [t_low_K, t_high_K] from H_prod(T)."""
    mask = (t_grid_K >= t_low_K) & (t_grid_K <= t_high_K)
    ts = t_grid_K[mask]
    hs = h_grid_J_kg[mask]
    if len(ts) < 4:
        return 0.0
    dt = np.diff(ts)
    dh = np.diff(hs)
    cp_loc = dh / np.maximum(dt, 1.0e-9)
    cp_baseline = float(np.median(cp_loc))
    # Any local step whose apparent cp exceeds 1.5x median represents latent heat of transformation
    latent_excess = np.where(cp_loc > 1.5 * cp_baseline, dh - cp_baseline * dt, 0.0)
    return float(np.sum(np.maximum(0.0, latent_excess)))


def run_coupled_adiabatic_fvm_check(
    request: EquilibriumRequest,
    *,
    backend: ThermodynamicBackend | None = None,
    t_rxn_s: float = 10.0,
    n_steps: int = 40,
    n_cells: int = 6,
    length_m: float = 0.01,
    rho_kg_m3: float = 1500.0,
    t_grid_step_K: float = 10.0,
    tolerance_K: float = 10.0,
    double_count_latent_heat: bool = False,
    extra_latent_sink_J_kg: float | None = None,
) -> CoupledFvmEquivalenceResult:
    """Run C2 directly through `solve_thermal_1d` with a prescribed, unfitted conversion rate.

    Setup:
    - Adiabatic left and right BCs, zero evaporation (strictly isolated reacting bed).
    - Prescribed constant conversion rate `d_eta/dt = 1 / t_rxn_s` (NO fitted kinetics!).
    - Volumetric heat source:
          q_rxn''' = rho_0 * (H_react(T_0) - H_prod(T_0)) / t_rxn_s
      which equals `rho_0 * (-Delta_r H^0_298) / t_rxn_s` at `T_0 = 298.15 K`.
    - Product enthalpy table `Gate1EnthalpyProperties` carries exact sensible `c_p(T)` and
      all first-order melting latent heats inside `H_prod(T)`.
    - When `double_count_latent_heat=True`, the latent heat already inside `H_prod(T)` is
      subtracted a second time from `q_rxn'''`, proving the test FAILS (`|T_end - T_ad| > 10 K`)
      if latent heat is ever double counted.
    """
    engine = backend or NistCalphadBackend()
    eq_req = request.model_copy(update={"mode": "adiabatic_HP"})
    eq_res = engine.solve_equilibrium(eq_req)
    t_gate1 = eq_res.equilibrium_temperature_K
    t0 = float(request.initial_temperature_K)

    # Tabulate Gate 1 H_prod(T) tightly around [min(T0, 250), max(T_ad + 150, 2200)]
    t_lo = max(200.0, min(t0, T_REF_K) - 20.0)
    t_hi = min(3490.0, max(t_gate1 + 150.0, 2200.0))
    t_grid = np.arange(t_lo, t_hi + 0.5 * t_grid_step_K, t_grid_step_K, dtype=float)
    h_grid = np.array(
        [_solve_product_enthalpy(engine, eq_req, float(tv)) for tv in t_grid], dtype=float
    )

    h_react_t0 = eq_res.initial_enthalpy_J_per_kg_batch
    h_prod_t0 = _solve_product_enthalpy(engine, eq_req, t0)
    q_rxn_total_J_kg = h_react_t0 - h_prod_t0

    if double_count_latent_heat:
        l_dup = (
            float(extra_latent_sink_J_kg)
            if extra_latent_sink_J_kg is not None
            else estimate_phase_change_latent_heat_J_kg(t_grid, h_grid, t0, t_gate1)
        )
    else:
        l_dup = 0.0

    # Prescribed, unfitted uniform conversion rate d_eta/dt = 1 / t_rxn_s over [0, t_rxn_s]
    q_vol_const = rho_kg_m3 * (q_rxn_total_J_kg - l_dup) / t_rxn_s

    def _source_fn(x: np.ndarray, _t: float, _T: np.ndarray) -> np.ndarray:
        return np.full_like(x, q_vol_const, dtype=float)

    props = Gate1EnthalpyProperties(t_grid, h_grid, rho_kg_m3=rho_kg_m3)
    cfg = ThermalSolverConfig(
        length_m=length_m,
        n_cells=n_cells,
        t_end_s=t_rxn_s,
        dt_s=t_rxn_s / float(n_steps),
        time_scheme="crank_nicolson",
        left_bc=BoundaryCondition(bc_type="adiabatic"),
        right_bc=BoundaryCondition(bc_type="adiabatic"),
        evaporation=EvaporationModel(species=[]),
        newton_tol_K=1.0e-7,
        max_newton_iter=40,
        snapshot_stride=max(1, n_steps // 10),
    )
    th_res = solve_thermal_1d(cfg, props, t0, source_fn=_source_fn)
    t_final = float(np.mean(th_res.final_temperature_K))
    diff_K = abs(t_final - t_gate1)
    passed = (diff_K <= tolerance_K) and th_res.falsification.passed_verification_checks

    return CoupledFvmEquivalenceResult(
        gate1_equilibrium_T_K=float(t_gate1),
        solver_final_T_K=t_final,
        temperature_difference_K=float(diff_K),
        double_counted_latent_heat_J_kg=float(l_dup),
        energy_balance_residual_rel=float(th_res.energy_balance_residual_rel),
        tolerance_K=float(tolerance_K),
        passed=bool(passed),
        times_s=th_res.times_s,
        mean_temperature_trajectory_K=[float(np.mean(row)) for row in th_res.temperature_history_K],
    )
