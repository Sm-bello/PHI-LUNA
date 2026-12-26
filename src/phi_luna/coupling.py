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
from phi_luna.thermo.base import EquilibriumRequest, EquilibriumResult, ThermodynamicBackend
from phi_luna.thermo.nist_calphad_backend import NistCalphadBackend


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
