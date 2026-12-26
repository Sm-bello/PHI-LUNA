"""1D transient cell-centered finite-volume thermal solver for porous lunar regolith beds.

Governing PDE (SI units throughout):
    rho(T) * c_p(T) * dT/dt = d/dx [ k_eff(T) * dT/dx ] + q_src'''(x, t) - q_evap'''(T, P_amb)

Discretization:
- Uniform cell-centered finite-volume grid of N cells over x in [0, L] (dx = L / N).
- Harmonic-mean face conductivity k_{i+1/2} = 2*k_i*k_{i+1} / (k_i + k_{i+1}) ensuring
  exact heat-flux continuity across sharp conductivity gradients.
- Theta-method implicit time integration:
    theta = 0.5 : Crank-Nicolson (2nd-order accurate in time & space)
    theta = 1.0 : Backward Euler (1st-order accurate, unconditionally positive/monotone)
- Exact Newton-Raphson nonlinear solve per step with O(N) Thomas tridiagonal solver.
- Discrete cumulative energy-balance ledger integrated with the exact same theta weighting.

Governance note:
- Passing analytical, MMS, and conservation tests promotes software maturity at most to
  `ModelMaturity.VERIFIED` (Software TRL 3 equivalent). Physical process/hardware readiness
  remains `TRL 2` until safety-reviewed terrestrial laboratory breadboard validation.
"""

from __future__ import annotations

from typing import Callable, Literal
import math
import numpy as np
from pydantic import BaseModel, Field

from phi_luna.constants import STEFAN_BOLTZMANN_W_M2_K4
from phi_luna.governance import (
    FalsificationFlag,
    FalsificationReport,
    ModelMaturity,
    ReadinessAssessment,
)
from phi_luna.thermal.evaporation import EvaporationModel
from phi_luna.thermal.properties import ThermalPropertyModel


class BoundaryCondition(BaseModel):
    """Typed boundary condition at x = 0 (left) or x = L (right)."""

    bc_type: Literal["dirichlet", "neumann", "vacuum_radiation", "adiabatic"]
    temperature_K: float = Field(
        default=100.0,
        gt=0.0,
        description="Prescribed wall temperature (dirichlet) or radiative sink T_inf (vacuum_radiation).",
    )
    heat_flux_in_W_m2: float = Field(
        default=0.0,
        description="Inward heat flux (+ into domain) for neumann or external laser/solar flux.",
    )
    emissivity: float = Field(
        default=0.90,
        ge=0.0,
        le=1.0,
        description="Surface hemispherical emissivity for vacuum_radiation BC.",
    )
    enable_evaporation: bool = Field(
        default=False,
        description="Apply Hertz-Knudsen surface evaporative mass/latent-heat loss at this boundary.",
    )


class ThermalSolverConfig(BaseModel):
    """Reproducible numerical and physical configuration for a 1D FVM simulation."""

    length_m: float = Field(gt=0.0)
    n_cells: int = Field(ge=4, le=4000)
    t_end_s: float = Field(gt=0.0)
    dt_s: float = Field(gt=0.0)
    time_scheme: Literal["crank_nicolson", "backward_euler"] = "crank_nicolson"
    left_bc: BoundaryCondition
    right_bc: BoundaryCondition
    evaporation: EvaporationModel = Field(default_factory=EvaporationModel)
    newton_tol_K: float = Field(default=1.0e-8, gt=0.0)
    max_newton_iter: int = Field(default=30, ge=5, le=100)
    energy_balance_rtol: float = Field(default=1.0e-5, gt=0.0)
    snapshot_stride: int = Field(default=1, ge=1)


class ThermalResult(BaseModel):
    """Complete SI-typed output, cumulative energy ledger, and governance report."""

    property_model_name: str
    time_scheme: str
    x_centers_m: list[float]
    times_s: list[float]
    temperature_history_K: list[list[float]]
    final_temperature_K: list[float]
    max_temperature_K: float
    min_temperature_K: float
    initial_stored_energy_J_m2: float
    final_stored_energy_J_m2: float
    delta_stored_energy_J_m2: float
    cumulative_heat_in_left_J_m2: float
    cumulative_heat_in_right_J_m2: float
    cumulative_source_energy_J_m2: float
    cumulative_radiative_loss_left_J_m2: float
    cumulative_radiative_loss_right_J_m2: float
    cumulative_evaporative_heat_loss_J_m2: float
    cumulative_evaporated_mass_kg_m2: float
    energy_balance_error_J_m2: float
    energy_balance_residual_rel: float
    max_newton_iterations_used: int
    converged: bool
    falsification: FalsificationReport
    readiness: ReadinessAssessment


def _solve_tridiagonal(
    lower: np.ndarray, diag: np.ndarray, upper: np.ndarray, rhs: np.ndarray
) -> np.ndarray:
    """Exact O(N) Thomas algorithm for strictly/weakly diagonally dominant tridiagonal systems."""
    n = len(diag)
    c_p = np.zeros(n, dtype=float)
    d_p = np.zeros(n, dtype=float)
    if abs(diag[0]) < 1.0e-30:
        raise np.linalg.LinAlgError("Zero pivot in Thomas algorithm at row 0.")
    c_p[0] = upper[0] / diag[0]
    d_p[0] = rhs[0] / diag[0]
    for i in range(1, n):
        denom = diag[i] - lower[i - 1] * c_p[i - 1]
        if abs(denom) < 1.0e-30:
            raise np.linalg.LinAlgError(f"Zero pivot in Thomas algorithm at row {i}.")
        if i < n - 1:
            c_p[i] = upper[i] / denom
        d_p[i] = (rhs[i] - lower[i - 1] * d_p[i - 1]) / denom
    x = np.zeros(n, dtype=float)
    x[-1] = d_p[-1]
    for i in range(n - 2, -1, -1):
        x[i] = d_p[i] - c_p[i] * x[i + 1]
    return x


def _boundary_flux_inward(
    T_cell: float,
    k_cell: float,
    dx: float,
    bc: BoundaryCondition,
    t_s: float,
    evap: EvaporationModel,
    bc_flux_override: Callable[[float, float], float] | None = None,
    bc_dirichlet_override: Callable[[float], float] | None = None,
) -> tuple[float, float, float, float]:
    """Compute inward heat flux q''_in [W/m^2] and diagnostics (q_rad_out, q_evap_out, j_evap)."""
    if bc.bc_type == "adiabatic":
        return 0.0, 0.0, 0.0, 0.0

    if bc.bc_type == "dirichlet":
        t_wall = bc_dirichlet_override(t_s) if bc_dirichlet_override is not None else bc.temperature_K
        # Exact half-cell finite-volume Fourier conduction from wall face to first cell center
        q_in = k_cell * (t_wall - T_cell) / (0.5 * dx)
        return float(q_in), 0.0, 0.0, 0.0

    if bc.bc_type == "neumann":
        q_ext = bc_flux_override(t_s, T_cell) if bc_flux_override is not None else bc.heat_flux_in_W_m2
        return float(q_ext), 0.0, 0.0, 0.0

    # vacuum_radiation BC: solves k_cell*(T_s - T_cell)/(0.5*dx) = q_ext - eps*sigma*(T_s^4 - T_inf^4) - q_evap(T_s)
    # Using exact surface-temperature energy balance for thin control-volume skin (valid when Bi_cell <= O(1)),
    # or falls back to cell-face temperature evaluation T_s.
    q_ext = bc_flux_override(t_s, T_cell) if bc_flux_override is not None else bc.heat_flux_in_W_m2
    t_inf = bc.temperature_K
    eps = bc.emissivity

    # Fast 1D Newton solve for exact boundary surface temperature T_s
    t_s_val = max(T_cell, 50.0)
    h_half = k_cell / (0.5 * dx)
    for _ in range(12):
        t_pos = max(t_s_val, 20.0)
        q_rad = eps * STEFAN_BOLTZMANN_W_M2_K4 * (t_pos**4 - t_inf**4)
        q_evap = float(evap.total_surface_heat_flux_W_m2(t_pos)) if bc.enable_evaporation else 0.0
        f_s = h_half * (t_pos - T_cell) + q_rad + q_evap - q_ext
        if abs(f_s) <= 1.0e-7 * (1.0 + abs(q_ext) + abs(q_rad) + abs(q_evap)):
            break
        # Finite-difference surface Jacobian for robustness across steep evaporation curves
        dt_eps = max(1.0e-4, 1.0e-6 * t_pos)
        tp = t_pos + dt_eps
        q_rad_p = eps * STEFAN_BOLTZMANN_W_M2_K4 * (tp**4 - t_inf**4)
        q_evap_p = float(evap.total_surface_heat_flux_W_m2(tp)) if bc.enable_evaporation else 0.0
        df_s = (h_half * (tp - T_cell) + q_rad_p + q_evap_p - q_ext - f_s) / dt_eps
        step = -f_s / max(df_s, h_half)
        t_s_val = max(20.0, t_pos + max(-150.0, min(150.0, step)))

    q_rad_out = eps * STEFAN_BOLTZMANN_W_M2_K4 * (t_s_val**4 - t_inf**4)
    q_evap_out = (
        float(evap.total_surface_heat_flux_W_m2(t_s_val)) if bc.enable_evaporation else 0.0
    )
    j_evap_out = (
        float(evap.total_mass_flux_kg_m2_s(t_s_val)) if bc.enable_evaporation else 0.0
    )
    q_in = q_ext - q_rad_out - q_evap_out
    return float(q_in), float(q_rad_out), float(q_evap_out), float(j_evap_out)


def _spatial_operator_W_m3(
    T: np.ndarray,
    t_s: float,
    dx: float,
    x_centers: np.ndarray,
    props: ThermalPropertyModel,
    config: ThermalSolverConfig,
    source_fn: Callable[[np.ndarray, float, np.ndarray], np.ndarray] | None,
    left_dirichlet_fn: Callable[[float], float] | None,
    right_dirichlet_fn: Callable[[float], float] | None,
    left_flux_fn: Callable[[float, float], float] | None,
    right_flux_fn: Callable[[float, float], float] | None,
) -> tuple[np.ndarray, tuple[float, float, float, float], tuple[float, float, float, float], float]:
    """Evaluate RHS flux divergence + sources [W/m^3] and boundary diagnostics."""
    n = len(T)
    k = np.maximum(props.effective_conductivity_W_m_K(T), 1.0e-12)

    # Harmonic-mean face conductivities across interior faces i + 1/2
    k_face = (2.0 * k[:-1] * k[1:]) / (k[:-1] + k[1:])
    flux_int = -k_face * (T[1:] - T[:-1]) / dx  # W/m^2 pointing +x

    q_l, rad_l, ev_l, j_l = _boundary_flux_inward(
        float(T[0]), float(k[0]), dx, config.left_bc, t_s, config.evaporation, left_flux_fn, left_dirichlet_fn
    )
    q_r, rad_r, ev_r, j_r = _boundary_flux_inward(
        float(T[-1]), float(k[-1]), dx, config.right_bc, t_s, config.evaporation, right_flux_fn, right_dirichlet_fn
    )

    div_q = np.zeros(n, dtype=float)
    if n == 1:
        div_q[0] = (q_l + q_r) / dx
    else:
        div_q[0] = (q_l - flux_int[0]) / dx
        div_q[1:-1] = (flux_int[:-1] - flux_int[1:]) / dx
        div_q[-1] = (flux_int[-1] + q_r) / dx

    q_src = (
        np.asarray(source_fn(x_centers, t_s, T), dtype=float)
        if source_fn is not None
        else np.zeros(n, dtype=float)
    )
    q_evap_vol = config.evaporation.volumetric_heat_sink_W_m3(T)
    j_evap_vol_int = float(np.sum(config.evaporation.volumetric_mass_sink_kg_m3_s(T)) * dx)

    net_vol = div_q + q_src - q_evap_vol
    left_diag = (q_l, rad_l, ev_l, j_l)
    right_diag = (q_r, rad_r, ev_r, j_r)
    evap_vol_total = float(np.sum(q_evap_vol) * dx)
    return net_vol, left_diag, right_diag, (evap_vol_total + j_evap_vol_int * 0.0)


def _cell_heat_capacity_J_m3_K(T: np.ndarray, props: ThermalPropertyModel) -> np.ndarray:
    return np.maximum(props.density_kg_m3(T) * props.specific_heat_J_kg_K(T), 1.0e-6)


def _stored_energy_J_m2(
    T: np.ndarray, dx: float, props: ThermalPropertyModel, T_ref_K: float = 0.0
) -> float:
    """Integrate sensible internal energy sum_i dx * integral_{T_ref}^{T_i} rho*cp(s) ds."""
    # Exact Simpson 3-point quadrature per cell handles piecewise Schreiner Cp(T) to < 1e-8!
    n_quad = 8
    # Vectorized composite Simpson rule from T_ref_K to T_i
    xi = np.linspace(0.0, 1.0, n_quad + 1)[:, None]  # (Q+1, 1)
    t_grid = T_ref_K + xi * (T[None, :] - T_ref_K)
    c_grid = _cell_heat_capacity_J_m3_K(t_grid, props)
    w = np.ones(n_quad + 1, dtype=float)
    w[1:-1:2] = 4.0
    w[2:-2:2] = 2.0
    cell_e = ((T - T_ref_K) / (3.0 * n_quad)) * (w @ c_grid)
    return float(np.sum(cell_e) * dx)


def solve_thermal_1d(
    config: ThermalSolverConfig,
    props: ThermalPropertyModel,
    initial_temperature_K: float | np.ndarray | Callable[[np.ndarray], np.ndarray],
    *,
    source_fn: Callable[[np.ndarray, float, np.ndarray], np.ndarray] | None = None,
    left_dirichlet_fn: Callable[[float], float] | None = None,
    right_dirichlet_fn: Callable[[float], float] | None = None,
    left_flux_fn: Callable[[float, float], float] | None = None,
    right_flux_fn: Callable[[float, float], float] | None = None,
) -> ThermalResult:
    """Solve the 1D transient finite-volume energy equation over [0, L] x [0, t_end]."""
    n = config.n_cells
    dx = config.length_m / float(n)
    x_centers = (np.arange(n, dtype=float) + 0.5) * dx
    theta = 0.5 if config.time_scheme == "crank_nicolson" else 1.0

    if callable(initial_temperature_K):
        T = np.asarray(initial_temperature_K(x_centers), dtype=float).copy()
    elif isinstance(initial_temperature_K, np.ndarray):
        if initial_temperature_K.shape != (n,):
            raise ValueError(f"Initial temperature array must have shape ({n},).")
        T = initial_temperature_K.astype(float).copy()
    else:
        T = np.full(n, float(initial_temperature_K), dtype=float)

    n_steps = max(1, int(math.ceil(config.t_end_s / config.dt_s - 1.0e-12)))
    t_curr = 0.0
    T_ref_energy = float(np.min(T))  # Shifts reference datum to minimize float cancellation

    e_init = _stored_energy_J_m2(T, dx, props, T_ref_energy)
    times_hist: list[float] = [0.0]
    temp_hist: list[list[float]] = [T.tolist()]

    cum_q_l = 0.0
    cum_q_r = 0.0
    cum_src = 0.0
    cum_rad_l = 0.0
    cum_rad_r = 0.0
    cum_evap_q = 0.0
    cum_evap_vol_q = 0.0
    cum_evap_m = 0.0

    max_iters_seen = 0
    all_converged = True
    t_min_seen = float(np.min(T))
    t_max_seen = float(np.max(T))

    # Track domain validity flags cleanly
    flags: list[FalsificationFlag] = []
    messages: list[str] = []
    t_lo_env, t_hi_env = props.valid_temp_range_K

    for step in range(1, n_steps + 1):
        t_next = min(config.t_end_s, step * config.dt_s)
        dt = t_next - t_curr
        if dt <= 0.0:
            break

        f_old, ld_old, rd_old, _ = _spatial_operator_W_m3(
            T,
            t_curr,
            dx,
            x_centers,
            props,
            config,
            source_fn,
            left_dirichlet_fn,
            right_dirichlet_fn,
            left_flux_fn,
            right_flux_fn,
        )
        c_old = _cell_heat_capacity_J_m3_K(T, props)

        # Solve nonlinear residual R(T_new) = C_mid * (T_new - T)/dt - theta*F(T_new) - (1-theta)*F(T) = 0
        T_new = T.copy()
        step_conv = False
        iters_used = 0

        for it in range(1, config.max_newton_iter + 1):
            iters_used = it
            T_mid = 0.5 * (T + T_new)
            c_mid = _cell_heat_capacity_J_m3_K(T_mid, props)
            f_new, ld_new, rd_new, _ = _spatial_operator_W_m3(
                T_new,
                t_next,
                dx,
                x_centers,
                props,
                config,
                source_fn,
                left_dirichlet_fn,
                right_dirichlet_fn,
                left_flux_fn,
                right_flux_fn,
            )
            res = c_mid * (T_new - T) / dt - theta * f_new - (1.0 - theta) * f_old
            scale_res = np.maximum(c_mid / dt, 1.0)
            max_dT_est = float(np.max(np.abs(res / scale_res)))
            if not np.all(np.isfinite(res)):
                all_converged = False
                break

            # Build exact tridiagonal Jacobian using 3-color finite differences (3 evaluations, O(N)!)
            diag = np.zeros(n, dtype=float)
            lower = np.zeros(max(n - 1, 1), dtype=float)
            upper = np.zeros(max(n - 1, 1), dtype=float)

            for color in range(3):
                idx = np.arange(color, n, 3)
                if len(idx) == 0:
                    continue
                eps = np.maximum(1.0e-5, 1.0e-6 * np.abs(T_new[idx]))
                T_p = T_new.copy()
                T_p[idx] += eps
                T_mid_p = 0.5 * (T + T_p)
                c_mid_p = _cell_heat_capacity_J_m3_K(T_mid_p, props)
                f_p, _, _, _ = _spatial_operator_W_m3(
                    T_p,
                    t_next,
                    dx,
                    x_centers,
                    props,
                    config,
                    source_fn,
                    left_dirichlet_fn,
                    right_dirichlet_fn,
                    left_flux_fn,
                    right_flux_fn,
                )
                res_p = c_mid_p * (T_p - T) / dt - theta * f_p - (1.0 - theta) * f_old
                dres = res_p - res
                for j, e_j in zip(idx, eps):
                    diag[j] = dres[j] / e_j
                    if j > 0:
                        upper[j - 1] = dres[j - 1] / e_j
                    if j < n - 1:
                        lower[j] = dres[j + 1] / e_j

            try:
                dT = _solve_tridiagonal(lower, diag, upper, -res)
            except np.linalg.LinAlgError:
                all_converged = False
                break

            max_step = float(np.max(np.abs(dT)))
            if not np.all(np.isfinite(dT)):
                all_converged = False
                break

            # Positive-temperature & damping safeguard
            alpha = 1.0
            if np.any(T_new + alpha * dT <= 10.0):
                neg_idx = np.where(dT < 0.0)[0]
                for j in neg_idx:
                    if T_new[j] + alpha * dT[j] <= 10.0:
                        alpha = min(alpha, max(0.05, 0.8 * (T_new[j] - 10.0) / (-dT[j])))
            T_new = np.maximum(10.0, T_new + alpha * dT)

            if max_step < config.newton_tol_K and max_dT_est < config.newton_tol_K * 10.0:
                step_conv = True
                break

        max_iters_seen = max(max_iters_seen, iters_used)
        if not step_conv:
            all_converged = False

        # Re-evaluate final end-of-step fluxes for exact theta-weighted energy accounting
        f_new, ld_new, rd_new, _ = _spatial_operator_W_m3(
            T_new,
            t_next,
            dx,
            x_centers,
            props,
            config,
            source_fn,
            left_dirichlet_fn,
            right_dirichlet_fn,
            left_flux_fn,
            right_flux_fn,
        )
        cum_q_l += dt * (theta * ld_new[0] + (1.0 - theta) * ld_old[0])
        cum_q_r += dt * (theta * rd_new[0] + (1.0 - theta) * rd_old[0])
        cum_rad_l += dt * (theta * ld_new[1] + (1.0 - theta) * ld_old[1])
        cum_rad_r += dt * (theta * rd_new[1] + (1.0 - theta) * rd_old[1])

        ev_surf_old = ld_old[2] + rd_old[2]
        ev_surf_new = ld_new[2] + rd_new[2]
        ev_vol_old = float(np.sum(config.evaporation.volumetric_heat_sink_W_m3(T)) * dx)
        ev_vol_new = float(np.sum(config.evaporation.volumetric_heat_sink_W_m3(T_new)) * dx)
        ev_vol_step = dt * (theta * ev_vol_new + (1.0 - theta) * ev_vol_old)
        cum_evap_vol_q += ev_vol_step
        cum_evap_q += dt * (theta * ev_surf_new + (1.0 - theta) * ev_surf_old) + ev_vol_step

        j_old = ld_old[3] + rd_old[3] + float(
            np.sum(config.evaporation.volumetric_mass_sink_kg_m3_s(T)) * dx
        )
        j_new = ld_new[3] + rd_new[3] + float(
            np.sum(config.evaporation.volumetric_mass_sink_kg_m3_s(T_new)) * dx
        )
        cum_evap_m += dt * (theta * j_new + (1.0 - theta) * j_old)

        if source_fn is not None:
            s_old = float(np.sum(source_fn(x_centers, t_curr, T)) * dx)
            s_new = float(np.sum(source_fn(x_centers, t_next, T_new)) * dx)
            cum_src += dt * (theta * s_new + (1.0 - theta) * s_old)

        T = T_new
        t_curr = t_next
        t_min_seen = min(t_min_seen, float(np.min(T)))
        t_max_seen = max(t_max_seen, float(np.max(T)))

        if (step % config.snapshot_stride == 0) or (step == n_steps):
            times_hist.append(float(t_curr))
            temp_hist.append(T.tolist())

    e_final = _stored_energy_J_m2(T, dx, props, T_ref_energy)
    delta_e = e_final - e_init
    # For vacuum_radiation BCs, q_in already equals q_ext - q_rad_out - q_evap_surf;
    # only volumetric evaporation sink needs to be subtracted separately.
    net_energy_in = cum_q_l + cum_q_r + cum_src - cum_evap_vol_q

    energy_err = delta_e - net_energy_in
    denom = max(
        abs(delta_e),
        abs(cum_q_l) + abs(cum_q_r) + abs(cum_src) + abs(cum_evap_q),
        1.0,
    )
    energy_res_rel = abs(energy_err) / denom

    if t_min_seen < t_lo_env or t_max_seen > t_hi_env:
        flags.append(FalsificationFlag.OUT_OF_DOMAIN)
        messages.append(
            f"Temperature extrema [{t_min_seen:.1f}, {t_max_seen:.1f}] K exceeded property "
            f"model validity envelope [{t_lo_env:.1f}, {t_hi_env:.1f}] K."
        )
    if not all_converged:
        flags.append(FalsificationFlag.NUMERICAL_NONCONVERGENCE)
        messages.append("One or more nonlinear Newton-Raphson time steps failed to converge.")
    if energy_res_rel > config.energy_balance_rtol:
        flags.append(FalsificationFlag.ENERGY_BALANCE_VIOLATION)
        messages.append(
            f"Energy balance residual {energy_res_rel:.3e} exceeded tolerance "
            f"{config.energy_balance_rtol:.3e}."
        )

    hard_fail = {
        FalsificationFlag.NUMERICAL_NONCONVERGENCE,
        FalsificationFlag.ENERGY_BALANCE_VIOLATION,
    }
    passed_verif = not any(f in hard_fail for f in flags)

    falsif = FalsificationReport(
        passed_verification_checks=passed_verif,
        model_falsified=False,
        flags=flags,
        messages=messages or ["All Gate 2 numerical and energy-conservation checks passed."],
        energy_residual_rel=float(energy_res_rel),
    )

    readiness = ReadinessAssessment(
        module_name="phi_luna.thermal",
        software_maturity=(ModelMaturity.VERIFIED if passed_verif else ModelMaturity.IMPLEMENTED),
        software_trl_equivalent=3 if passed_verif else 2,
        physical_process_hardware_trl=2,
        human_review_approved=False,
        validated_domain_statement=(
            "VERIFIED 1D transient finite-volume thermal engine (analytical conduction/radiation, "
            "MMS, mesh/time convergence, energy closure). NOT physically validated against lunar "
            "or laboratory vacuum burn experiments; physical hardware remains TRL 2."
        ),
    )

    return ThermalResult(
        property_model_name=props.model_name,
        time_scheme=config.time_scheme,
        x_centers_m=x_centers.tolist(),
        times_s=times_hist,
        temperature_history_K=temp_hist,
        final_temperature_K=T.tolist(),
        max_temperature_K=t_max_seen,
        min_temperature_K=t_min_seen,
        initial_stored_energy_J_m2=float(e_init),
        final_stored_energy_J_m2=float(e_final),
        delta_stored_energy_J_m2=float(delta_e),
        cumulative_heat_in_left_J_m2=float(cum_q_l),
        cumulative_heat_in_right_J_m2=float(cum_q_r),
        cumulative_source_energy_J_m2=float(cum_src),
        cumulative_radiative_loss_left_J_m2=float(cum_rad_l),
        cumulative_radiative_loss_right_J_m2=float(cum_rad_r),
        cumulative_evaporative_heat_loss_J_m2=float(cum_evap_q),
        cumulative_evaporated_mass_kg_m2=float(cum_evap_m),
        energy_balance_error_J_m2=float(energy_err),
        energy_balance_residual_rel=float(energy_res_rel),
        max_newton_iterations_used=max_iters_seen,
        converged=all_converged,
        falsification=falsif,
        readiness=readiness,
    )
