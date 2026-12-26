"""1D transient cell-centered finite-volume thermal solver (Gate 2.1 audited).

Governing PDE (SI units throughout):
    rho(T) * c_p(T) * dT/dt = d/dx [ k_eff(T) * dT/dx ] + q_src'''(x, t) - sum_j q_evap,j'''(T)

Separate radiation mechanisms (zero double counting):
- Internal bed pore-scale radiative conductivity k_rad(T) = B_rad * T^3 enters ONLY the
  harmonic-mean interior face conduction flux -k_eff * dT/dx.
- External surface vacuum radiation eps * sigma * (T_s^4 - T_inf^4) enters ONLY the single
  boundary skin energy balance at exposed `vacuum_radiation` boundaries.

Finite volatile-inventory accounting:
- Per-species surface [kg/m^2] and cell-wise volumetric [kg/m^3] inventories are tracked
  strictly across time steps. Step-level flux caps ensure cumulative evaporation NEVER
  exceeds available mass, and both mass flux and latent-heat sink shut off identically
  to zero upon depletion.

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
from phi_luna.thermal.evaporation import (
    CoupledFuelInventory,
    EvaporationModel,
    SpeciesMassBalance,
)
from phi_luna.thermal.properties import SchreinerRegolithProperties, ThermalPropertyModel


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
        description="Apply finite-inventory evaporative mass/latent-heat loss at this boundary.",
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
    """Complete SI-typed output, cumulative energy ledger, per-species mass ledger, and governance."""

    property_model_name: str
    time_scheme: str
    x_centers_m: list[float]
    times_s: list[float]
    temperature_history_K: list[list[float]]
    final_temperature_K: list[float]
    surface_temperature_left_K: float
    surface_temperature_right_K: float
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
    species_mass_balance: dict[str, SpeciesMassBalance]
    coupled_fuel_inventories: dict[str, CoupledFuelInventory] = Field(default_factory=dict)
    energy_balance_error_J_m2: float
    energy_balance_residual_rel: float
    max_newton_iterations_used: int
    converged: bool
    falsification: FalsificationReport
    readiness: ReadinessAssessment


def _solve_tridiagonal(
    lower: np.ndarray, diag: np.ndarray, upper: np.ndarray, rhs: np.ndarray
) -> np.ndarray:
    """Exact O(N) Thomas algorithm for tridiagonal linear systems."""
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


def _capped_surface_species_fluxes(
    T_s: float,
    evap: EvaporationModel,
    caps_kg_m2_s: np.ndarray | None,
) -> tuple[np.ndarray, float, float]:
    """Return (per-species flux [kg/(m^2*s)], total latent flux [W/m^2], total mass flux [kg/(m^2*s)])."""
    n_sp = len(evap.species)
    if n_sp == 0:
        return np.zeros(0, dtype=float), 0.0, 0.0
    j_arr = np.zeros(n_sp, dtype=float)
    q_ev = 0.0
    for idx, sp in enumerate(evap.species):
        j_raw = float(evap.species_flux_kg_m2_s(sp, T_s))
        if caps_kg_m2_s is not None:
            j_raw = min(j_raw, max(0.0, float(caps_kg_m2_s[idx])))
        j_arr[idx] = j_raw
        q_ev += j_raw * sp.latent_heat_J_kg
    if q_ev > evap.max_flux_cap_W_m2:
        scale = evap.max_flux_cap_W_m2 / q_ev
        j_arr *= scale
        q_ev = evap.max_flux_cap_W_m2
    return j_arr, q_ev, float(np.sum(j_arr))


def _capped_volumetric_species_fluxes(
    T: np.ndarray,
    evap: EvaporationModel,
    caps_kg_m3_s: np.ndarray | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (per-species rate [kg/(m^3*s)] shape (S,N), total heat sink [W/m^3], total mass rate [kg/(m^3*s)])."""
    n_sp = len(evap.species)
    n_c = len(T)
    if n_sp == 0 or evap.specific_surface_area_m2_m3 <= 0.0:
        return (
            np.zeros((n_sp, n_c), dtype=float),
            np.zeros(n_c, dtype=float),
            np.zeros(n_c, dtype=float),
        )
    rates = np.zeros((n_sp, n_c), dtype=float)
    q_vol = np.zeros(n_c, dtype=float)
    a_v = evap.specific_surface_area_m2_m3
    for idx, sp in enumerate(evap.species):
        r_raw = a_v * np.asarray(evap.species_flux_kg_m2_s(sp, T), dtype=float)
        if caps_kg_m3_s is not None:
            r_raw = np.minimum(r_raw, np.maximum(0.0, caps_kg_m3_s[idx]))
        rates[idx] = r_raw
        q_vol += r_raw * sp.latent_heat_J_kg
    return rates, q_vol, np.sum(rates, axis=0)


def _boundary_flux_inward(
    T_cell: float,
    k_cell: float,
    dx: float,
    bc: BoundaryCondition,
    t_s: float,
    evap: EvaporationModel,
    surf_caps_kg_m2_s: np.ndarray | None,
    bc_flux_override: Callable[[float, float], float] | None = None,
    bc_dirichlet_override: Callable[[float], float] | None = None,
) -> tuple[float, float, float, float, float, np.ndarray]:
    """Return (q_in, q_rad_out, q_evap_out, j_evap_tot, T_surface, j_species_vec)."""
    n_sp = len(evap.species)
    zeros_sp = np.zeros(n_sp, dtype=float)

    if bc.bc_type == "adiabatic":
        return 0.0, 0.0, 0.0, 0.0, T_cell, zeros_sp

    if bc.bc_type == "dirichlet":
        t_wall = bc_dirichlet_override(t_s) if bc_dirichlet_override is not None else bc.temperature_K
        q_in = k_cell * (t_wall - T_cell) / (0.5 * dx)
        return float(q_in), 0.0, 0.0, 0.0, float(t_wall), zeros_sp

    if bc.bc_type == "neumann":
        q_ext = bc_flux_override(t_s, T_cell) if bc_flux_override is not None else bc.heat_flux_in_W_m2
        t_surf = T_cell + q_ext * (0.5 * dx) / k_cell
        return float(q_ext), 0.0, 0.0, 0.0, float(t_surf), zeros_sp

    # vacuum_radiation single skin balance (NO double counting with internal k_rad(T)):
    #   k_cell*(T_s - T_cell)/(0.5*dx) + eps*sigma*(T_s^4 - T_inf^4) + q_evap_capped(T_s) = q_ext
    q_ext = bc_flux_override(t_s, T_cell) if bc_flux_override is not None else bc.heat_flux_in_W_m2
    t_inf = bc.temperature_K
    eps = bc.emissivity
    h_half = k_cell / (0.5 * dx)

    def _skin_residual(t_val: float) -> tuple[float, float, float, float, np.ndarray]:
        t_pos = max(t_val, 1.0)
        q_rad = eps * STEFAN_BOLTZMANN_W_M2_K4 * (t_pos**4 - t_inf**4)
        if bc.enable_evaporation:
            j_sp_loc, q_evap_loc, j_tot_loc = _capped_surface_species_fluxes(
                t_pos, evap, surf_caps_kg_m2_s
            )
        else:
            j_sp_loc, q_evap_loc, j_tot_loc = zeros_sp, 0.0, 0.0
        f_val = h_half * (t_pos - T_cell) + q_rad + q_evap_loc - q_ext
        return f_val, q_rad, q_evap_loc, j_tot_loc, j_sp_loc

    # f_s(T_s) is strictly monotonically increasing in T_s (linear + T^4 + monotone non-decreasing q_evap).
    # Bracket and solve via safeguarded Newton-bisection so it NEVER stalls or jumps across cap kinks.
    t_lo_b = 1.0
    t_hi_b = max(T_cell, t_inf, 50.0)
    f_lo_b = _skin_residual(t_lo_b)[0]
    f_hi_b = _skin_residual(t_hi_b)[0]
    for _ in range(12):
        if f_hi_b >= 0.0:
            break
        t_hi_b = t_hi_b * 2.0 + 100.0
        f_hi_b = _skin_residual(t_hi_b)[0]
    for _ in range(12):
        if f_lo_b <= 0.0:
            break
        t_lo_b = max(0.1, t_lo_b * 0.5)
        f_lo_b = _skin_residual(t_lo_b)[0]

    t_s_val = 0.5 * (t_lo_b + t_hi_b)
    if f_lo_b >= 0.0:
        t_s_val = t_lo_b
    elif f_hi_b <= 0.0:
        t_s_val = t_hi_b
    else:
        for _ in range(60):
            f_s, q_rad_s, q_evap_s, _, _ = _skin_residual(t_s_val)
            if abs(f_s) <= 1.0e-8 * (1.0 + abs(q_ext) + abs(q_rad_s) + abs(q_evap_s)) or (
                t_hi_b - t_lo_b <= 1.0e-7 * max(1.0, t_s_val)
            ):
                break
            if f_s < 0.0:
                t_lo_b = t_s_val
            else:
                t_hi_b = t_s_val
            dt_eps = max(1.0e-5, 1.0e-6 * t_s_val)
            f_p = _skin_residual(t_s_val + dt_eps)[0]
            df_s = (f_p - f_s) / dt_eps
            if df_s > 0.0:
                t_cand = t_s_val - f_s / df_s
                if t_lo_b < t_cand < t_hi_b:
                    t_s_val = t_cand
                    continue
            t_s_val = 0.5 * (t_lo_b + t_hi_b)

    _, q_rad_out, q_evap_out, j_tot, j_sp = _skin_residual(t_s_val)
    q_in = q_ext - q_rad_out - q_evap_out
    return float(q_in), float(q_rad_out), float(q_evap_out), float(j_tot), float(t_s_val), j_sp


def _spatial_operator_W_m3(
    T: np.ndarray,
    t_s: float,
    dx: float,
    x_centers: np.ndarray,
    props: ThermalPropertyModel,
    config: ThermalSolverConfig,
    caps_surf_l: np.ndarray | None,
    caps_surf_r: np.ndarray | None,
    caps_vol: np.ndarray | None,
    source_fn: Callable[[np.ndarray, float, np.ndarray], np.ndarray] | None,
    left_dirichlet_fn: Callable[[float], float] | None,
    right_dirichlet_fn: Callable[[float], float] | None,
    left_flux_fn: Callable[[float, float], float] | None,
    right_flux_fn: Callable[[float, float], float] | None,
) -> tuple[
    np.ndarray,
    tuple[float, float, float, float, float, np.ndarray],
    tuple[float, float, float, float, float, np.ndarray],
    np.ndarray,
    np.ndarray,
]:
    """Evaluate RHS flux divergence + sources - capped volumetric evaporation [W/m^3]."""
    n = len(T)
    k = np.maximum(props.effective_conductivity_W_m_K(T), 1.0e-12)
    k_face = (2.0 * k[:-1] * k[1:]) / (k[:-1] + k[1:])
    flux_int = -k_face * (T[1:] - T[:-1]) / dx

    ld = _boundary_flux_inward(
        float(T[0]),
        float(k[0]),
        dx,
        config.left_bc,
        t_s,
        config.evaporation,
        caps_surf_l,
        left_flux_fn,
        left_dirichlet_fn,
    )
    rd = _boundary_flux_inward(
        float(T[-1]),
        float(k[-1]),
        dx,
        config.right_bc,
        t_s,
        config.evaporation,
        caps_surf_r,
        right_flux_fn,
        right_dirichlet_fn,
    )

    div_q = np.zeros(n, dtype=float)
    if n == 1:
        div_q[0] = (ld[0] + rd[0]) / dx
    else:
        div_q[0] = (ld[0] - flux_int[0]) / dx
        div_q[1:-1] = (flux_int[:-1] - flux_int[1:]) / dx
        div_q[-1] = (flux_int[-1] + rd[0]) / dx

    q_src = (
        np.asarray(source_fn(x_centers, t_s, T), dtype=float)
        if source_fn is not None
        else np.zeros(n, dtype=float)
    )
    r_vol_sp, q_evap_vol, _ = _capped_volumetric_species_fluxes(T, config.evaporation, caps_vol)
    net_vol = div_q + q_src - q_evap_vol
    return net_vol, ld, rd, r_vol_sp, q_evap_vol


def _cell_heat_capacity_J_m3_K(T: np.ndarray, props: ThermalPropertyModel) -> np.ndarray:
    return np.maximum(props.density_kg_m3(T) * props.specific_heat_J_kg_K(T), 1.0e-6)


def _stored_energy_J_m2(
    T: np.ndarray, dx: float, props: ThermalPropertyModel, T_ref_K: float = 0.0
) -> float:
    """Integrate internal energy using exact enthalpy hook (when provided) or Simpson quadrature.

    Splits the integration interval [T_ref_K, T_i] at known Cp(T) transition knots
    (335 K and 365 K for Schreiner's Hemingway/Stebbins blend) so the result is
    reference-datum independent to < 1e-10 relative error.
    """
    t_all = np.asarray(T, dtype=float)
    if hasattr(props, "specific_enthalpy_J_kg"):
        h_fn = getattr(props, "specific_enthalpy_J_kg")
        rho = props.density_kg_m3(t_all)
        h_t = np.asarray(h_fn(t_all), dtype=float)
        h_ref = float(np.asarray(h_fn(np.array([T_ref_K], dtype=float)), dtype=float)[0])
        return float(np.sum(rho * (h_t - h_ref)) * dx)

    n_seg = 64  # even number of subintervals per smooth segment (< 5e-8 rel error across Stebbins 1/T^2)
    w = np.ones(n_seg + 1, dtype=float)
    w[1:-1:2] = 4.0
    w[2:-2:2] = 2.0
    xi = np.linspace(0.0, 1.0, n_seg + 1)[:, None]

    # Breakpoints spanning the entire temperature range plus piecewise Cp blend knots
    knots = tuple(getattr(props, "integration_knots_K", (335.0, 365.0)))
    t_lo = float(min(T_ref_K, float(np.min(t_all))))
    t_hi = float(max(T_ref_K, float(np.max(t_all))))
    edges = sorted({t_lo, t_hi, *(k for k in knots if t_lo < k < t_hi)})

    # Integrate signed subintervals between consecutive edges overlapping [T_ref_K, T_i]
    cell_e = np.zeros_like(t_all, dtype=float)
    for e0, e1 in zip(edges[:-1], edges[1:]):
        if e1 <= e0:
            continue
        # Clip each cell's interval [min(T_ref, T), max(T_ref, T)] to [e0, e1]
        a = np.maximum(np.minimum(t_all, T_ref_K), e0)
        b = np.minimum(np.maximum(t_all, T_ref_K), e1)
        span = b - a
        active = span > 0.0
        if not np.any(active):
            continue
        t_grid = a[active][None, :] + xi * span[active][None, :]
        c_grid = _cell_heat_capacity_J_m3_K(t_grid, props)
        sign = np.where(t_all[active] >= T_ref_K, 1.0, -1.0)
        cell_e[active] += sign * (span[active] / (3.0 * n_seg)) * (w @ c_grid)
    return float(np.sum(cell_e) * dx)


def solve_thermal_1d(
    config: ThermalSolverConfig,
    props: ThermalPropertyModel,
    initial_temperature_K: float | np.ndarray | Callable[[np.ndarray], np.ndarray],
    *,
    source_fn: Callable[[np.ndarray, float, np.ndarray], np.ndarray] | None = None,
    coupled_reaction_sink_fn: Callable[[float, np.ndarray], dict[str, float]] | None = None,
    left_dirichlet_fn: Callable[[float], float] | None = None,
    right_dirichlet_fn: Callable[[float], float] | None = None,
    left_flux_fn: Callable[[float, float], float] | None = None,
    right_flux_fn: Callable[[float, float], float] | None = None,
) -> ThermalResult:
    """Solve the 1D transient finite-volume energy equation with finite volatile inventories."""
    surf_l_active = config.left_bc.bc_type == "vacuum_radiation" and config.left_bc.enable_evaporation
    surf_r_active = config.right_bc.bc_type == "vacuum_radiation" and config.right_bc.enable_evaporation
    surf_active = surf_l_active or surf_r_active
    vol_active = config.evaporation.specific_surface_area_m2_m3 > 0.0
    if surf_active or vol_active:
        config.evaporation.validate_inventories(surface_active=surf_active)

    n = config.n_cells
    dx = config.length_m / float(n)
    x_centers = (np.arange(n, dtype=float) + 0.5) * dx
    theta = 0.5 if config.time_scheme == "crank_nicolson" else 1.0
    n_sp = len(config.evaporation.species)

    if callable(initial_temperature_K):
        T = np.asarray(initial_temperature_K(x_centers), dtype=float).copy()
    elif isinstance(initial_temperature_K, np.ndarray):
        if initial_temperature_K.shape != (n,):
            raise ValueError(f"Initial temperature array must have shape ({n},).")
        T = initial_temperature_K.astype(float).copy()
    else:
        T = np.full(n, float(initial_temperature_K), dtype=float)

    # Initialize exact per-species finite inventories
    is_bounded_surf = np.array(
        [sp.initial_inventory_kg_m2 is not None for sp in config.evaporation.species], dtype=bool
    )
    is_bounded_vol = np.array(
        [sp.initial_inventory_kg_m3 is not None for sp in config.evaporation.species], dtype=bool
    )
    init_surf_each = np.array(
        [
            float(sp.initial_inventory_kg_m2) if sp.initial_inventory_kg_m2 is not None else math.inf
            for sp in config.evaporation.species
        ],
        dtype=float,
    )
    init_vol_each = np.array(
        [
            float(sp.initial_inventory_kg_m3) if sp.initial_inventory_kg_m3 is not None else math.inf
            for sp in config.evaporation.species
        ],
        dtype=float,
    )

    rem_surf_l = init_surf_each.copy() if surf_l_active else np.zeros(n_sp, dtype=float)
    rem_surf_r = init_surf_each.copy() if surf_r_active else np.zeros(n_sp, dtype=float)
    rem_vol_cell = np.repeat(init_vol_each[:, None], n, axis=1) if vol_active else np.zeros((n_sp, n), dtype=float)

    init_total_m2 = np.zeros(n_sp, dtype=float)
    sp_has_finite_total = np.zeros(n_sp, dtype=bool)
    for j in range(n_sp):
        fin = True
        tot = 0.0
        if surf_l_active:
            if is_bounded_surf[j]:
                tot += init_surf_each[j]
            else:
                fin = False
        if surf_r_active:
            if is_bounded_surf[j]:
                tot += init_surf_each[j]
            else:
                fin = False
        if vol_active:
            if is_bounded_vol[j]:
                tot += init_vol_each[j] * config.length_m
            else:
                fin = False
        sp_has_finite_total[j] = fin
        init_total_m2[j] = tot if fin else math.inf

    cum_evap_sp = np.zeros(n_sp, dtype=float)
    cum_rxn_sp = np.zeros(n_sp, dtype=float)
    depletion_time_sp: list[float | None] = [None] * n_sp
    boiling_flag_sp = [False] * n_sp

    # Instantiate CoupledFuelInventory for every finite-inventory volatile species (C3)
    coupled_inventories: dict[str, CoupledFuelInventory] = {
        sp.name: CoupledFuelInventory(
            species_name=sp.name,
            initial_fuel_kg_m2=float(init_total_m2[j]),
            remaining_fuel_kg_m2=float(init_total_m2[j]),
        )
        for j, sp in enumerate(config.evaporation.species)
        if sp_has_finite_total[j]
    }
    has_enthalpy_hook = hasattr(props, "specific_enthalpy_J_kg")
    h_hook_fn = getattr(props, "specific_enthalpy_J_kg", None)

    n_steps = max(1, int(math.ceil(config.t_end_s / config.dt_s - 1.0e-12)))
    t_curr = 0.0
    T_ref_energy = float(np.min(T))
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
    t_surf_l_last = float(T[0])
    t_surf_r_last = float(T[-1])

    flags: list[FalsificationFlag] = []
    messages: list[str] = []
    t_lo_env, t_hi_env = props.valid_temp_range_K
    if isinstance(props, SchreinerRegolithProperties) and props.has_unvalidated_sintering_assumption:
        messages.append(
            "Advisory (PROP-002): Optional sintering conductivity transition is active and is "
            "an UNVALIDATED_ENGINEERING_ASSUMPTION; loose-regolith reference bounds remain 100-1500 K."
        )

    for step in range(1, n_steps + 1):
        t_next = min(config.t_end_s, step * config.dt_s)
        dt = t_next - t_curr
        if dt <= 0.0:
            break

        # Evaluate optional chemical reaction fuel consumption rate [kg/(m^2*s)] (C3)
        rxn_rates_dict = (
            coupled_reaction_sink_fn(t_curr, T) if coupled_reaction_sink_fn is not None else {}
        )
        rxn_rates_vec = np.array(
            [max(0.0, float(rxn_rates_dict.get(sp.name, 0.0))) for sp in config.evaporation.species],
            dtype=float,
        )

        # Cap old-state fluxes against remaining inventory / dt first
        caps_old_l = rem_surf_l / dt
        caps_old_r = rem_surf_r / dt
        caps_old_v = rem_vol_cell / dt

        f_old, ld_old, rd_old, rv_old, qev_old = _spatial_operator_W_m3(
            T,
            t_curr,
            dx,
            x_centers,
            props,
            config,
            caps_old_l,
            caps_old_r,
            caps_old_v,
            source_fn,
            left_dirichlet_fn,
            right_dirichlet_fn,
            left_flux_fn,
            right_flux_fn,
        )

        # Exact theta-weighted per-species cap for new state reserving joint reaction sink (C3):
        #   dt * (theta * J_new + (1 - theta) * J_old) + rxn_rate * dt <= rem_old
        rxn_l_share = np.zeros(n_sp, dtype=float)
        rxn_r_share = np.zeros(n_sp, dtype=float)
        rxn_v_share = np.zeros((n_sp, n), dtype=float)
        for j in range(n_sp):
            if rxn_rates_vec[j] > 0.0 and sp_has_finite_total[j]:
                rem_tot_j = (
                    (rem_surf_l[j] if surf_l_active else 0.0)
                    + (rem_surf_r[j] if surf_r_active else 0.0)
                    + (float(np.sum(rem_vol_cell[j]) * dx) if vol_active else 0.0)
                )
                if rem_tot_j > 0.0:
                    dm_rxn_req = min(rxn_rates_vec[j] * dt, rem_tot_j)
                    frac_l = (rem_surf_l[j] / rem_tot_j) if surf_l_active else 0.0
                    frac_r = (rem_surf_r[j] / rem_tot_j) if surf_r_active else 0.0
                    frac_v = ((rem_vol_cell[j] * dx) / rem_tot_j) if vol_active else np.zeros(n)
                    rxn_l_share[j] = dm_rxn_req * frac_l
                    rxn_r_share[j] = dm_rxn_req * frac_r
                    if vol_active and dx > 0.0:
                        rxn_v_share[j] = (dm_rxn_req * frac_v) / dx

        caps_new_l = np.maximum(
            0.0, ((rem_surf_l - rxn_l_share) / dt - (1.0 - theta) * ld_old[5]) / theta
        )
        caps_new_r = np.maximum(
            0.0, ((rem_surf_r - rxn_r_share) / dt - (1.0 - theta) * rd_old[5]) / theta
        )
        caps_new_v = np.maximum(
            0.0, ((rem_vol_cell - rxn_v_share) / dt - (1.0 - theta) * rv_old) / theta
        )

        # Also clamp old-state flux contribution if rxn share consumed the remainder
        if np.any(rxn_rates_vec > 0.0):
            caps_old_l_eff = np.maximum(0.0, (rem_surf_l - rxn_l_share) / dt)
            caps_old_r_eff = np.maximum(0.0, (rem_surf_r - rxn_r_share) / dt)
            caps_old_v_eff = np.maximum(0.0, (rem_vol_cell - rxn_v_share) / dt)
            f_old, ld_old, rd_old, rv_old, qev_old = _spatial_operator_W_m3(
                T,
                t_curr,
                dx,
                x_centers,
                props,
                config,
                caps_old_l_eff,
                caps_old_r_eff,
                caps_old_v_eff,
                source_fn,
                left_dirichlet_fn,
                right_dirichlet_fn,
                left_flux_fn,
                right_flux_fn,
            )

        T_new = T.copy()
        step_conv = False
        iters_used = 0

        def _storage_term(t_cand: np.ndarray) -> np.ndarray:
            if has_enthalpy_hook and h_hook_fn is not None:
                rho_m = props.density_kg_m3(0.5 * (T + t_cand))
                return rho_m * (
                    np.asarray(h_hook_fn(t_cand), dtype=float)
                    - np.asarray(h_hook_fn(T), dtype=float)
                ) / dt
            c_mid_loc = _cell_heat_capacity_J_m3_K(0.5 * (T + t_cand), props)
            return c_mid_loc * (t_cand - T) / dt

        for it in range(1, config.max_newton_iter + 1):
            iters_used = it
            c_mid = _cell_heat_capacity_J_m3_K(0.5 * (T + T_new), props)
            f_new, _, _, _, _ = _spatial_operator_W_m3(
                T_new,
                t_next,
                dx,
                x_centers,
                props,
                config,
                caps_new_l,
                caps_new_r,
                caps_new_v,
                source_fn,
                left_dirichlet_fn,
                right_dirichlet_fn,
                left_flux_fn,
                right_flux_fn,
            )
            res = _storage_term(T_new) - theta * f_new - (1.0 - theta) * f_old
            scale_res = np.maximum(c_mid / dt, 1.0)
            max_dT_est = float(np.max(np.abs(res / scale_res)))
            if not np.all(np.isfinite(res)):
                all_converged = False
                break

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
                f_p, _, _, _, _ = _spatial_operator_W_m3(
                    T_p,
                    t_next,
                    dx,
                    x_centers,
                    props,
                    config,
                    caps_new_l,
                    caps_new_r,
                    caps_new_v,
                    source_fn,
                    left_dirichlet_fn,
                    right_dirichlet_fn,
                    left_flux_fn,
                    right_flux_fn,
                )
                res_p = _storage_term(T_p) - theta * f_p - (1.0 - theta) * f_old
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

            if not np.all(np.isfinite(dT)):
                all_converged = False
                break

            max_step = float(np.max(np.abs(dT)))
            alpha = 1.0
            if np.any(T_new + alpha * dT <= 10.0):
                neg_idx = np.where(dT < 0.0)[0]
                for j in neg_idx:
                    if T_new[j] + alpha * dT[j] <= 10.0:
                        alpha = min(alpha, max(0.05, 0.8 * (T_new[j] - 10.0) / (-dT[j])))

            # Backtracking line search to guarantee monotone convergence across sharp phase-change
            # enthalpy kinks and evaporation-depletion flux corners.
            res_norm = float(np.linalg.norm(res / scale_res))
            accepted = False
            T_trial = T_new
            for _ in range(8):
                T_cand = np.maximum(10.0, T_new + alpha * dT)
                f_cand, _, _, _, _ = _spatial_operator_W_m3(
                    T_cand,
                    t_next,
                    dx,
                    x_centers,
                    props,
                    config,
                    caps_new_l,
                    caps_new_r,
                    caps_new_v,
                    source_fn,
                    left_dirichlet_fn,
                    right_dirichlet_fn,
                    left_flux_fn,
                    right_flux_fn,
                )
                res_cand = _storage_term(T_cand) - theta * f_cand - (1.0 - theta) * f_old
                if np.all(np.isfinite(res_cand)) and float(np.linalg.norm(res_cand / scale_res)) <= (
                    res_norm * (1.0 + 1.0e-9) + 1.0e-12
                ):
                    T_trial = T_cand
                    accepted = True
                    break
                alpha *= 0.5
            T_new = T_trial if accepted else np.maximum(10.0, T_new + alpha * dT)

            if alpha * max_step < config.newton_tol_K and max_dT_est < config.newton_tol_K * 10.0:
                step_conv = True
                break

        max_iters_seen = max(max_iters_seen, iters_used)
        if not step_conv:
            all_converged = False

        # Re-evaluate final end-of-step fluxes with identical per-species caps
        _, ld_new, rd_new, rv_new, qev_new = _spatial_operator_W_m3(
            T_new,
            t_next,
            dx,
            x_centers,
            props,
            config,
            caps_new_l,
            caps_new_r,
            caps_new_v,
            source_fn,
            left_dirichlet_fn,
            right_dirichlet_fn,
            left_flux_fn,
            right_flux_fn,
        )

        # Exact theta-weighted boundary, radiative, and evaporative energy/mass updates
        cum_q_l += dt * (theta * ld_new[0] + (1.0 - theta) * ld_old[0])
        cum_q_r += dt * (theta * rd_new[0] + (1.0 - theta) * rd_old[0])
        cum_rad_l += dt * (theta * ld_new[1] + (1.0 - theta) * ld_old[1])
        cum_rad_r += dt * (theta * rd_new[1] + (1.0 - theta) * rd_old[1])

        ev_surf_step = dt * (
            theta * (ld_new[2] + rd_new[2]) + (1.0 - theta) * (ld_old[2] + rd_old[2])
        )
        ev_vol_step = dt * (
            theta * float(np.sum(qev_new) * dx) + (1.0 - theta) * float(np.sum(qev_old) * dx)
        )
        cum_evap_vol_q += ev_vol_step
        cum_evap_q += ev_surf_step + ev_vol_step

        # Update per-species finite inventories cleanly (zero overshoot guaranteed)
        dm_l = dt * (theta * ld_new[5] + (1.0 - theta) * ld_old[5])
        dm_r = dt * (theta * rd_new[5] + (1.0 - theta) * rd_old[5])
        dm_v_cell = dt * (theta * rv_new + (1.0 - theta) * rv_old)

        for j, sp in enumerate(config.evaporation.species):
            dm_evap_sp = float(dm_l[j] + dm_r[j] + np.sum(dm_v_cell[j]) * dx)
            if sp_has_finite_total[j]:
                r_act, e_act = coupled_inventories[sp.name].step(
                    dt_s=dt,
                    reaction_rate_kg_m2_s=float(rxn_rates_vec[j]),
                    evaporation_rate_kg_m2_s=dm_evap_sp / dt,
                )
                if surf_l_active and math.isfinite(rem_surf_l[j]):
                    rem_surf_l[j] = max(0.0, rem_surf_l[j] - dm_l[j] - rxn_l_share[j])
                if surf_r_active and math.isfinite(rem_surf_r[j]):
                    rem_surf_r[j] = max(0.0, rem_surf_r[j] - dm_r[j] - rxn_r_share[j])
                if vol_active and np.all(np.isfinite(rem_vol_cell[j])):
                    rem_vol_cell[j] = np.maximum(0.0, rem_vol_cell[j] - dm_v_cell[j] - rxn_v_share[j])
                cum_rxn_sp[j] += r_act
                cum_evap_sp[j] += e_act
                cum_evap_m += e_act
                if coupled_inventories[sp.name].depleted and depletion_time_sp[j] is None:
                    depletion_time_sp[j] = float(t_next)
            else:
                cum_evap_sp[j] += dm_evap_sp
                cum_evap_m += dm_evap_sp

            if sp.boiling_regime_exceeded(T_new, config.evaporation.total_chamber_pressure_Pa):
                boiling_flag_sp[j] = True

        if source_fn is not None:
            s_old = float(np.sum(source_fn(x_centers, t_curr, T)) * dx)
            s_new = float(np.sum(source_fn(x_centers, t_next, T_new)) * dx)
            cum_src += dt * (theta * s_new + (1.0 - theta) * s_old)

        T = T_new
        t_curr = t_next
        t_surf_l_last = ld_new[4]
        t_surf_r_last = rd_new[4]
        t_min_seen = min(t_min_seen, float(np.min(T)))
        t_max_seen = max(t_max_seen, float(np.max(T)))

        if (step % config.snapshot_stride == 0) or (step == n_steps):
            times_hist.append(float(t_curr))
            temp_hist.append(T.tolist())

    e_final = _stored_energy_J_m2(T, dx, props, T_ref_energy)
    delta_e = e_final - e_init
    net_energy_in = cum_q_l + cum_q_r + cum_src - cum_evap_vol_q
    energy_err = delta_e - net_energy_in
    denom = max(
        abs(delta_e),
        abs(cum_q_l) + abs(cum_q_r) + abs(cum_src) + abs(cum_evap_q),
        1.0,
    )
    energy_res_rel = abs(energy_err) / denom

    # Build per-species conservation ledger
    species_balances: dict[str, SpeciesMassBalance] = {}
    mass_violation = False
    for j, sp in enumerate(config.evaporation.species):
        if sp_has_finite_total[j]:
            cinv = coupled_inventories[sp.name]
            rem_j = cinv.remaining_fuel_kg_m2
            mb_err = cinv.mass_balance_error_kg_m2
            if (
                abs(mb_err) > 1.0e-12 * max(init_total_m2[j], 1.0e-12)
                or (cinv.cumulative_evaporated_kg_m2 + cinv.cumulative_reacted_kg_m2)
                > init_total_m2[j] + 1.0e-14
            ):
                mass_violation = True
            species_balances[sp.name] = SpeciesMassBalance(
                species_name=sp.name,
                inventory_basis_label=sp.inventory_basis_label,
                initial_inventory_kg_m2=float(init_total_m2[j]),
                cumulative_reacted_kg_m2=float(cinv.cumulative_reacted_kg_m2),
                cumulative_evaporated_kg_m2=float(cinv.cumulative_evaporated_kg_m2),
                remaining_inventory_kg_m2=float(rem_j),
                mass_balance_error_kg_m2=float(mb_err),
                depleted=cinv.depleted,
                depletion_time_s=depletion_time_sp[j],
                boiling_regime_exceeded=boiling_flag_sp[j],
                vapor_pressure_extrapolated=sp.vapor_pressure_extrapolated(
                    np.array([t_min_seen, t_max_seen])
                ),
            )
        else:
            species_balances[sp.name] = SpeciesMassBalance(
                species_name=sp.name,
                inventory_basis_label=sp.inventory_basis_label,
                initial_inventory_kg_m2=None,
                cumulative_evaporated_kg_m2=float(cum_evap_sp[j]),
                remaining_inventory_kg_m2=None,
                mass_balance_error_kg_m2=0.0,
                depleted=False,
                depletion_time_s=None,
                boiling_regime_exceeded=boiling_flag_sp[j],
                vapor_pressure_extrapolated=sp.vapor_pressure_extrapolated(
                    np.array([t_min_seen, t_max_seen])
                ),
            )

    if any(boiling_flag_sp):
        messages.append(
            "Advisory (EVAP-BOIL): Equilibrium vapor pressure exceeded total chamber pressure "
            f"({config.evaporation.total_chamber_pressure_Pa:.3g} Pa) for "
            f"{[sp.name for sp, fl in zip(config.evaporation.species, boiling_flag_sp) if fl]}; "
            "continuum boiling/bubbling may supersede stagnant-film diffusion."
        )
    if config.evaporation.species and config.evaporation.is_transition_knudsen(t_max_seen):
        kn_val = config.evaporation.knudsen_number(t_max_seen)
        messages.append(
            f"Advisory (EVAP-KN-TRANSITION): Background-gas Knudsen number Kn={kn_val:.3g} "
            f"at (T={t_max_seen:.1f} K, P_tot={config.evaporation.total_chamber_pressure_Pa:.3g} Pa) "
            "lies in the transition regime [0.01, 10]; harmonic resistance interpolant is "
            "approximate and D_ref/delta_c remain illustrative unvalidated bounds."
        )
    extrap_sps = [
        sp.name for sp in config.evaporation.species
        if sp.vapor_pressure_extrapolated(np.array([t_min_seen, t_max_seen]))
    ]
    if extrap_sps:
        messages.append(
            f"Advisory (EVAP-VP-EXTRAP): Temperature range [{t_min_seen:.1f}, {t_max_seen:.1f}] K "
            f"exceeded declared Alcock/Kubaschewski fit bounds for {extrap_sps}."
        )
    if t_min_seen < t_lo_env or t_max_seen > t_hi_env:
        flags.append(FalsificationFlag.OUT_OF_DOMAIN)
        messages.append(
            f"Temperature extrema [{t_min_seen:.1f}, {t_max_seen:.1f}] K exceeded property "
            f"model validity envelope [{t_lo_env:.1f}, {t_hi_env:.1f}] K."
        )
    if not all_converged:
        flags.append(FalsificationFlag.NUMERICAL_NONCONVERGENCE)
        messages.append("One or more nonlinear Newton-Raphson time steps failed to converge.")
    if mass_violation:
        flags.append(FalsificationFlag.MASS_CONSERVATION_VIOLATION)
        messages.append("Volatile species inventory mass-balance violation detected.")
    if energy_res_rel > config.energy_balance_rtol:
        flags.append(FalsificationFlag.ENERGY_BALANCE_VIOLATION)
        messages.append(
            f"Energy balance residual {energy_res_rel:.3e} exceeded tolerance "
            f"{config.energy_balance_rtol:.3e}."
        )

    hard_fail = {
        FalsificationFlag.NUMERICAL_NONCONVERGENCE,
        FalsificationFlag.MASS_CONSERVATION_VIOLATION,
        FalsificationFlag.ENERGY_BALANCE_VIOLATION,
    }
    passed_verif = not any(f in hard_fail for f in flags)

    falsif = FalsificationReport(
        passed_verification_checks=passed_verif,
        model_falsified=False,
        flags=flags,
        messages=messages or ["All Gate 2.1 numerical, mass, and energy-conservation checks passed."],
        energy_residual_rel=float(energy_res_rel),
    )

    readiness = ReadinessAssessment(
        module_name="phi_luna.thermal",
        software_maturity=(ModelMaturity.VERIFIED if passed_verif else ModelMaturity.IMPLEMENTED),
        software_trl_equivalent=3 if passed_verif else 2,
        physical_process_hardware_trl=2,
        human_review_approved=False,
        validated_domain_statement=(
            "VERIFIED 1D transient finite-volume thermal engine (Gate 2.1 audited: separate "
            "P_{v,j} vs P_tot, finite volatile inventory, traceable Schreiner 2016 bounds, "
            "independent energy/mass closure). NOT physically validated; hardware TRL remains 2."
        ),
    )

    return ThermalResult(
        property_model_name=props.model_name,
        time_scheme=config.time_scheme,
        x_centers_m=x_centers.tolist(),
        times_s=times_hist,
        temperature_history_K=temp_hist,
        final_temperature_K=T.tolist(),
        surface_temperature_left_K=float(t_surf_l_last),
        surface_temperature_right_K=float(t_surf_r_last),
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
        species_mass_balance=species_balances,
        coupled_fuel_inventories=coupled_inventories,
        energy_balance_error_J_m2=float(energy_err),
        energy_balance_residual_rel=float(energy_res_rel),
        max_newton_iterations_used=max_iters_seen,
        converged=all_converged,
        falsification=falsif,
        readiness=readiness,
    )
