"""Reproducible runner for LUNA-EXP-005 (Gate 2) and exact MMS convergence verification."""

from __future__ import annotations

import json
import math
from pathlib import Path
import numpy as np
import yaml

from phi_luna.constants import STEFAN_BOLTZMANN_W_M2_K4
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


def _l2_err(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.sqrt(np.mean((a - b) ** 2)))


def run_mms_table() -> dict:
    L = 0.10
    rho, cp = 1500.0, 900.0
    k0, kr = 0.5, 4.0e-10
    t_base, amp, omega = 800.0, 250.0, 0.02
    t_end = 40.0
    props = NonlinearPolynomialProperties(rho_kg_m3=rho, cp_J_kg_K=cp, k0_W_m_K=k0, k_rad_W_m_K4=kr)

    def t_ex(x: np.ndarray, t: float) -> np.ndarray:
        return t_base + amp * np.sin(math.pi * x / L) * math.cos(omega * t)

    def q_mms(x: np.ndarray, t: float, _T: np.ndarray) -> np.ndarray:
        s = np.sin(math.pi * x / L)
        c = np.cos(math.pi * x / L)
        cw = math.cos(omega * t)
        sw = math.sin(omega * t)
        T_e = t_base + amp * s * cw
        return rho * cp * (-amp * omega * s * sw) - (
            3.0 * kr * T_e**2 * (amp * (math.pi / L) * c * cw) ** 2
            + (k0 + kr * T_e**3) * (-amp * (math.pi / L) ** 2 * s * cw)
        )

    spatial = []
    for n_c in (16, 32, 64, 128):
        cfg = ThermalSolverConfig(
            length_m=L,
            n_cells=n_c,
            t_end_s=t_end,
            dt_s=0.5,
            time_scheme="crank_nicolson",
            left_bc=BoundaryCondition(bc_type="dirichlet", temperature_K=t_base),
            right_bc=BoundaryCondition(bc_type="dirichlet", temperature_K=t_base),
        )
        res = solve_thermal_1d(cfg, props, lambda x: t_ex(x, 0.0), source_fn=q_mms)
        err = _l2_err(np.array(res.final_temperature_K), t_ex(np.array(res.x_centers_m), t_end))
        order = (
            math.log2(spatial[-1]["l2_error_K"] / err) if spatial else None
        )
        spatial.append(
            {
                "n_cells": n_c,
                "dx_m": L / n_c,
                "l2_error_K": err,
                "observed_order": order,
                "energy_residual_rel": res.energy_balance_residual_rel,
            }
        )

    temporal = {"crank_nicolson": [], "backward_euler": []}
    for scheme in ("crank_nicolson", "backward_euler"):
        for dt in (10.0, 5.0, 2.5, 1.25):
            cfg = ThermalSolverConfig(
                length_m=L,
                n_cells=120,
                t_end_s=t_end,
                dt_s=dt,
                time_scheme=scheme,  # type: ignore[arg-type]
                left_bc=BoundaryCondition(bc_type="dirichlet", temperature_K=t_base),
                right_bc=BoundaryCondition(bc_type="dirichlet", temperature_K=t_base),
            )
            res = solve_thermal_1d(cfg, props, lambda x: t_ex(x, 0.0), source_fn=q_mms)
            err = _l2_err(np.array(res.final_temperature_K), t_ex(np.array(res.x_centers_m), t_end))
            prev = temporal[scheme]
            order = math.log2(prev[-1]["l2_error_K"] / err) if prev else None
            prev.append(
                {
                    "dt_s": dt,
                    "l2_error_K": err,
                    "observed_order": order,
                    "energy_residual_rel": res.energy_balance_residual_rel,
                }
            )
    return {"spatial_mms": spatial, "temporal_mms": temporal}


def run_experiment() -> dict:
    here = Path(__file__).resolve().parent
    with (here / "config.yaml").open("r", encoding="utf-8") as fh:
        cfg_raw = yaml.safe_load(fh)

    bed = cfg_raw["bed"]
    ti = cfg_raw["time_integration"]
    lbc = cfg_raw["boundary_conditions"]["left"]
    props = SchreinerRegolithProperties(
        bulk_density_kg_m3=float(bed["bulk_density_kg_m3"]),
        emissivity=float(bed["emissivity"]),
        include_sintering_transition=bool(bed["include_sintering_transition"]),
    )

    case_results = []
    for case in cfg_raw["cases"]:
        ev_sp = [DEFAULT_VOLATILE_SPECIES[s] for s in case["volatiles"]]
        scfg = ThermalSolverConfig(
            length_m=float(bed["length_m"]),
            n_cells=int(bed["n_cells"]),
            t_end_s=float(ti["t_end_s"]),
            dt_s=float(ti["dt_s"]),
            time_scheme=ti["time_scheme"],
            left_bc=BoundaryCondition(
                bc_type=lbc["bc_type"],
                temperature_K=float(lbc["sink_temperature_K"]),
                heat_flux_in_W_m2=float(lbc["external_flux_W_m2"]),
                emissivity=float(bed["emissivity"]),
                enable_evaporation=bool(ev_sp),
            ),
            right_bc=BoundaryCondition(bc_type="adiabatic"),
            evaporation=EvaporationModel(
                species=ev_sp,
                ambient_pressure_Pa=float(case["ambient_pressure_Pa"]),
            ),
            snapshot_stride=30,
        )
        res = solve_thermal_1d(scfg, props, float(bed["initial_temperature_K"]))
        case_results.append(
            {
                "case_name": case["name"],
                "ambient_pressure_Pa": float(case["ambient_pressure_Pa"]),
                "surface_final_K": round(res.final_temperature_K[0], 3),
                "back_final_K": round(res.final_temperature_K[-1], 3),
                "delta_stored_energy_J_m2": round(res.delta_stored_energy_J_m2, 1),
                "radiative_loss_J_m2": round(res.cumulative_radiative_loss_left_J_m2, 1),
                "evaporative_heat_loss_J_m2": round(res.cumulative_evaporative_heat_loss_J_m2, 1),
                "evaporated_mass_kg_m2": res.cumulative_evaporated_mass_kg_m2,
                "energy_balance_residual_rel": res.energy_balance_residual_rel,
                "max_newton_iter": res.max_newton_iterations_used,
                "verification_passed": res.falsification.passed_verification_checks,
                "flags": [f.value for f in res.falsification.flags],
            }
        )

    # Analytical radiative cooling error check
    L, rho, cp, k, eps, t0, te = 0.005, 2000.0, 1000.0, 500.0, 0.85, 1500.0, 60.0
    p_c = ConstantThermalProperties(rho_kg_m3=rho, cp_J_kg_K=cp, k_W_m_K=k)
    r_c = solve_thermal_1d(
        ThermalSolverConfig(
            length_m=L,
            n_cells=8,
            t_end_s=te,
            dt_s=0.5,
            time_scheme="crank_nicolson",
            left_bc=BoundaryCondition(bc_type="vacuum_radiation", temperature_K=1e-3, emissivity=eps),
            right_bc=BoundaryCondition(bc_type="adiabatic"),
        ),
        p_c,
        t0,
    )
    t_exact_rad = (t0**-3 + 3.0 * eps * STEFAN_BOLTZMANN_W_M2_K4 * te / (rho * cp * L)) ** (-1.0 / 3.0)

    out = {
        "experiment_id": cfg_raw["experiment_id"],
        "software_version": cfg_raw["software_version"],
        "cases": case_results,
        "analytical_radiative_cooling": {
            "exact_K": t_exact_rad,
            "numeric_mean_K": float(np.mean(r_c.final_temperature_K)),
            "abs_error_K": abs(float(np.mean(r_c.final_temperature_K)) - t_exact_rad),
            "energy_residual_rel": r_c.energy_balance_residual_rel,
        },
        "mms": run_mms_table(),
    }
    print(json.dumps(out, indent=2))
    return out


if __name__ == "__main__":
    run_experiment()
