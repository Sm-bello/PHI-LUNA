"""Reproducible runner for audited LUNA-EXP-005 (Gate 2.1) and MMS convergence."""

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
        order = math.log2(spatial[-1]["l2_error_K"] / err) if spatial else None
        spatial.append(
            {
                "n_cells": n_c,
                "l2_error_K": err,
                "observed_order": order,
                "energy_residual_rel": res.energy_balance_residual_rel,
            }
        )

    return {"spatial_mms": spatial}


def run_experiment() -> dict:
    here = Path(__file__).resolve().parent
    with (here / "config.yaml").open("r", encoding="utf-8") as fh:
        cfg_raw = yaml.safe_load(fh)

    bed = cfg_raw["bed"]
    ti = cfg_raw["time_integration"]
    lbc = cfg_raw["boundary_conditions"]["left"]
    inv = cfg_raw["illustrative_volatile_inventory"]
    props = SchreinerRegolithProperties(
        bulk_density_kg_m3=float(bed["bulk_density_kg_m3"]),
        emissivity=float(bed["emissivity"]),
        include_sintering_transition=bool(bed["include_sintering_transition"]),
    )

    case_results = []
    for case in cfg_raw["cases"]:
        ev_sp = [
            DEFAULT_VOLATILE_SPECIES[s].with_inventory(
                initial_inventory_kg_m2=float(inv["initial_inventory_kg_m2"]),
                surface_vapor_partial_pressure_Pa=float(inv["surface_vapor_partial_pressure_Pa"]),
                inventory_basis_label=inv["inventory_basis_label"],
            )
            for s in case["volatiles"]
        ]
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
                regime=case["regime"],
                total_chamber_pressure_Pa=float(case["total_chamber_pressure_Pa"]),
            ),
            snapshot_stride=30,
        )
        res = solve_thermal_1d(scfg, props, float(bed["initial_temperature_K"]))
        case_results.append(
            {
                "case_name": case["name"],
                "total_chamber_pressure_Pa": float(case["total_chamber_pressure_Pa"]),
                "surface_final_K": round(res.surface_temperature_left_K, 3),
                "cell0_final_K": round(res.final_temperature_K[0], 3),
                "back_final_K": round(res.final_temperature_K[-1], 3),
                "delta_stored_energy_J_m2": round(res.delta_stored_energy_J_m2, 1),
                "radiative_loss_J_m2": round(res.cumulative_radiative_loss_left_J_m2, 1),
                "evaporative_heat_loss_J_m2": round(res.cumulative_evaporative_heat_loss_J_m2, 1),
                "species_mass_balance": {
                    k: v.model_dump() for k, v in res.species_mass_balance.items()
                },
                "energy_balance_residual_rel": res.energy_balance_residual_rel,
                "verification_passed": res.falsification.passed_verification_checks,
                "advisories": res.falsification.messages,
            }
        )

    out = {
        "experiment_id": cfg_raw["experiment_id"],
        "gate": cfg_raw["gate"],
        "cases": case_results,
        "mms": run_mms_table(),
    }
    print(json.dumps(out, indent=2))
    return out


if __name__ == "__main__":
    run_experiment()
