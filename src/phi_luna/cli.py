"""Command-line interface for reproducible PHI-LUNA thermochemical & benchmark execution."""

from __future__ import annotations

import argparse
import json
import sys

from phi_luna.benchmarks import discover_benchmarks, evaluate_gate1_benchmark
from phi_luna.energy import EnergyAccountingConfig, compute_three_tier_energy
from phi_luna.regolith import list_reference_regoliths, load_reference_regolith
from phi_luna.screening import run_feedstock_screening
from phi_luna.systems import MissionThermalSpec, run_mission_trade_study
from phi_luna.workbench import run_workbench
from phi_luna.thermal import (
    BoundaryCondition,
    DEFAULT_VOLATILE_SPECIES,
    EvaporationModel,
    SchreinerRegolithProperties,
    ThermalSolverConfig,
    solve_thermal_1d,
)
from phi_luna.thermo.base import EquilibriumRequest
from phi_luna.thermo.nist_calphad_backend import NistCalphadBackend
from phi_luna.uq import UQConfig, run_thermochemical_uq


def _cmd_audit_benchmarks(_args: argparse.Namespace) -> int:
    specs = discover_benchmarks()
    backend = NistCalphadBackend()
    print(f"PHI-LUNA Benchmark Registry Audit ({len(specs)} registered benchmarks)")
    print("-" * 88)
    any_falsified = False
    for spec in specs:
        res = evaluate_gate1_benchmark(spec, backend=backend)
        if res.executed and res.predicted_value is not None and res.reference_value is not None:
            lo, hi = res.predicted_interval_95 or (res.predicted_value, res.predicted_value)
            tol_str = (
                f"{res.reference_tolerance_or_u95:6.3f}"
                if res.reference_tolerance_or_u95 is not None
                else "  None"
            )
            print(
                f"[{res.status:7s}] {res.benchmark_id:34s} | "
                f"pred={res.predicted_value:8.3f} [{lo:8.3f}, {hi:8.3f}] vs "
                f"ref={res.reference_value:8.3f} +/- {tol_str}"
            )
            if res.status == "FALSIFIED":
                any_falsified = True
        else:
            print(f"[{res.status:22s}] {res.benchmark_id:34s} | {res.summary}")
    print("-" * 88)
    return 1 if any_falsified else 0


def _cmd_equilibrium(args: argparse.Namespace) -> int:
    reg = load_reference_regolith(args.feedstock)
    req = EquilibriumRequest(
        regolith=reg,
        reducer=args.reducer,
        fuel_wt_pct=args.fuel_wt_pct,
        initial_temperature_K=args.t0,
        pressure_Pa=args.pressure,
    )
    backend = NistCalphadBackend()
    eq = backend.solve_equilibrium(req)
    eng = compute_three_tier_energy(
        backend,
        req,
        eq,
        EnergyAccountingConfig(process_pinch_temperature_K=args.pinch_k),
    )
    payload = {
        "feedstock_id": reg.feedstock_id,
        "reducer": args.reducer,
        "fuel_wt_pct": args.fuel_wt_pct,
        "equilibrium_temperature_K": round(eq.equilibrium_temperature_K, 2),
        "equilibrium_temperature_C": round(eq.equilibrium_temperature_C, 2),
        "reduced_metal_extracted_kg_per_kg_batch": round(
            eq.reduced_metal_extracted_kg_per_kg_batch, 4
        ),
        "volatile_gas_mass_fraction": round(eq.volatile_gas_mass_fraction, 5),
        "three_tier_energy": {
            "theoretical_MJ_per_kg_batch": round(
                eng.theoretical_reaction_energy_MJ_per_kg_batch, 4
            ),
            "theoretical_Wh_per_kg_batch": round(
                eng.theoretical_reaction_energy_Wh_per_kg_batch, 2
            ),
            "retained_MJ_per_kg_batch": round(eng.retained_thermal_energy_MJ_per_kg_batch, 4),
            "retained_Wh_per_kg_batch": round(eng.retained_thermal_energy_Wh_per_kg_batch, 2),
            "recoverable_useful_MJ_per_kg_batch": round(
                eng.recoverable_useful_energy_MJ_per_kg_batch, 4
            ),
            "recoverable_useful_Wh_per_kg_batch": round(
                eng.recoverable_useful_energy_Wh_per_kg_batch, 2
            ),
            "recoverable_useful_Wh_per_kg_fuel": round(
                eng.recoverable_useful_energy_Wh_per_kg_fuel, 2
            ),
        },
        "verification_passed": eq.falsification.passed_verification_checks,
        "software_maturity": eq.readiness.software_maturity.value,
        "physical_hardware_trl": eq.readiness.physical_process_hardware_trl,
        "flags": [f.value for f in eq.falsification.flags],
    }
    print(json.dumps(payload, indent=2))
    return 0 if eq.falsification.passed_verification_checks else 1


def _cmd_uq(args: argparse.Namespace) -> int:
    reg = load_reference_regolith(args.feedstock)
    req = EquilibriumRequest(
        regolith=reg,
        reducer=args.reducer,
        fuel_wt_pct=args.fuel_wt_pct,
        initial_temperature_K=args.t0,
        pressure_Pa=args.pressure,
    )
    rep = run_thermochemical_uq(req, UQConfig(base_samples=args.samples))
    print(rep.model_dump_json(indent=2))
    return 0


def _cmd_thermal(args: argparse.Namespace) -> int:
    props = SchreinerRegolithProperties(
        bulk_density_kg_m3=args.density,
        emissivity=args.emissivity,
        include_sintering_transition=args.include_sintering,
    )
    evap_species = (
        [
            DEFAULT_VOLATILE_SPECIES[s].with_inventory(
                initial_inventory_kg_m2=args.volatile_inventory_kg_m2,
                surface_vapor_partial_pressure_Pa=args.vapor_partial_pressure,
                inventory_basis_label="CLI_USER_SPECIFIED",
            )
            for s in args.volatiles
        ]
        if args.volatiles
        else []
    )
    cfg = ThermalSolverConfig(
        length_m=args.length,
        n_cells=args.n_cells,
        t_end_s=args.t_end,
        dt_s=args.dt,
        time_scheme=args.scheme,
        left_bc=BoundaryCondition(
            bc_type="vacuum_radiation",
            temperature_K=args.t_inf,
            heat_flux_in_W_m2=args.q_in,
            emissivity=args.emissivity,
            enable_evaporation=bool(evap_species),
        ),
        right_bc=BoundaryCondition(bc_type="adiabatic"),
        evaporation=EvaporationModel(
            species=evap_species,
            regime=args.evap_regime,
            total_chamber_pressure_Pa=args.pressure,
        ),
        snapshot_stride=max(1, int(args.t_end / args.dt / 20)),
    )
    res = solve_thermal_1d(cfg, props, args.t0)
    payload = {
        "property_model": res.property_model_name,
        "time_scheme": res.time_scheme,
        "max_temperature_K": round(res.max_temperature_K, 3),
        "min_temperature_K": round(res.min_temperature_K, 3),
        "surface_final_K": round(res.final_temperature_K[0], 3),
        "back_final_K": round(res.final_temperature_K[-1], 3),
        "delta_stored_energy_J_m2": round(res.delta_stored_energy_J_m2, 2),
        "cumulative_radiative_loss_left_J_m2": round(res.cumulative_radiative_loss_left_J_m2, 2),
        "cumulative_evaporative_heat_loss_J_m2": round(res.cumulative_evaporative_heat_loss_J_m2, 2),
        "cumulative_evaporated_mass_kg_m2": res.cumulative_evaporated_mass_kg_m2,
        "species_mass_balance": {
            k: v.model_dump() for k, v in res.species_mass_balance.items()
        },
        "energy_balance_residual_rel": res.energy_balance_residual_rel,
        "converged": res.converged,
        "verification_passed": res.falsification.passed_verification_checks,
        "software_maturity": res.readiness.software_maturity.value,
        "physical_hardware_trl": res.readiness.physical_process_hardware_trl,
        "flags": [f.value for f in res.falsification.flags],
    }
    print(json.dumps(payload, indent=2))
    return 0 if res.falsification.passed_verification_checks else 1


def _cmd_trade(args: argparse.Namespace) -> int:
    mission = MissionThermalSpec(
        demand_W_th=args.demand_w,
        duration_h=args.duration_h,
        process_pinch_temperature_K=args.pinch_k,
    )
    rep = run_mission_trade_study(
        mission,
        feedstock_id=args.feedstock,
        reducer=args.reducer,
        fuel_wt_pct=args.fuel_wt_pct,
        pressure_Pa=args.pressure,
        conversion_completeness=args.completeness,
        separation_recovery_factor=args.sep_recovery,
    )
    print(rep.model_dump_json(indent=2))
    return 0


def _cmd_screen(args: argparse.Namespace) -> int:
    rep = run_feedstock_screening(
        pressure_Pa=args.pressure,
        conversion_completeness=args.completeness,
        pinch_temperature_K=args.pinch_k,
    )
    print(rep.model_dump_json(indent=2))
    return 0


def _cmd_workbench(args: argparse.Namespace) -> int:
    run_workbench(host=args.host, port=args.port, open_browser=not args.no_browser)
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="phi-luna",
        description="PHI-LUNA benchmark-driven lunar regolith thermochemical engine",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser("audit-benchmarks", help="Execute Gate 1 verification & benchmark registry")

    p_eq = sub.add_parser("equilibrium", help="Run 0D multi-phase equilibrium & 3-tier energy")
    p_eq.add_argument(
        "--feedstock",
        default="APOLLO_11_10084_HIGH_TI_MARE",
        choices=list_reference_regoliths(),
    )
    p_eq.add_argument("--reducer", default="Al", choices=["Al", "Mg", "Al80Mg20"])
    p_eq.add_argument("--fuel-wt-pct", type=float, default=20.0)
    p_eq.add_argument("--t0", type=float, default=298.15)
    p_eq.add_argument("--pressure", type=float, default=101_325.0)
    p_eq.add_argument("--pinch-k", type=float, default=400.0)

    p_uq = sub.add_parser("uq", help="Run parameter + model-form UQ & Sobol sensitivity")
    p_uq.add_argument(
        "--feedstock",
        default="JSC_1A_SHAFIROVICH_2011",
        choices=list_reference_regoliths(),
    )
    p_uq.add_argument("--reducer", default="Mg", choices=["Al", "Mg", "Al80Mg20"])
    p_uq.add_argument("--fuel-wt-pct", type=float, default=26.0)
    p_uq.add_argument("--t0", type=float, default=298.15)
    p_uq.add_argument("--pressure", type=float, default=101_325.0)
    p_uq.add_argument("--samples", type=int, default=24)

    p_th = sub.add_parser("thermal", help="Run Gate 2 1D transient vacuum thermal simulation")
    p_th.add_argument("--length", type=float, default=0.05)
    p_th.add_argument("--n-cells", type=int, default=50)
    p_th.add_argument("--t-end", type=float, default=600.0)
    p_th.add_argument("--dt", type=float, default=2.0)
    p_th.add_argument("--scheme", default="crank_nicolson", choices=["crank_nicolson", "backward_euler"])
    p_th.add_argument("--t0", type=float, default=1400.0)
    p_th.add_argument("--t-inf", type=float, default=100.0)
    p_th.add_argument("--q-in", type=float, default=0.0)
    p_th.add_argument("--density", type=float, default=1500.0)
    p_th.add_argument("--emissivity", type=float, default=0.90)
    p_th.add_argument("--pressure", type=float, default=1.0e-6)
    p_th.add_argument("--volatiles", nargs="*", default=[], choices=sorted(DEFAULT_VOLATILE_SPECIES))
    p_th.add_argument(
        "--evap-regime",
        default="background_gas_limited",
        choices=["free_molecular", "background_gas_limited"],
    )
    p_th.add_argument("--volatile-inventory-kg-m2", type=float, default=None)
    p_th.add_argument("--vapor-partial-pressure", type=float, default=0.0)
    p_th.add_argument("--include-sintering", action="store_true")

    p_tr = sub.add_parser("trade", help="Run audited mission trade & ESM ranges (LUNA-EXP-013)")
    p_tr.add_argument("--demand-w", type=float, default=500.0)
    p_tr.add_argument("--duration-h", type=float, default=384.0)
    p_tr.add_argument("--pinch-k", type=float, default=400.0)
    p_tr.add_argument(
        "--feedstock",
        default="APOLLO_11_10084_HIGH_TI_MARE",
        choices=list_reference_regoliths(),
    )
    p_tr.add_argument("--reducer", default="Al", choices=["Al", "Mg", "Al80Mg20"])
    p_tr.add_argument("--fuel-wt-pct", type=float, default=20.0)
    p_tr.add_argument("--pressure", type=float, default=200.0)
    p_tr.add_argument("--completeness", type=float, default=0.85)
    p_tr.add_argument("--sep-recovery", type=float, default=0.0)

    p_sc = sub.add_parser("screen", help="Run multi-feedstock, pressure & Pareto screening")
    p_sc.add_argument("--pressure", type=float, default=200.0)
    p_sc.add_argument("--completeness", type=float, default=0.85)
    p_sc.add_argument("--pinch-k", type=float, default=400.0)

    p_wb = sub.add_parser("workbench", help="Launch local browser-based interactive workbench")
    p_wb.add_argument("--host", default="127.0.0.1")
    p_wb.add_argument("--port", type=int, default=8765)
    p_wb.add_argument("--no-browser", action="store_true")

    ns = parser.parse_args(argv)
    if ns.command == "audit-benchmarks":
        return _cmd_audit_benchmarks(ns)
    if ns.command == "equilibrium":
        return _cmd_equilibrium(ns)
    if ns.command == "uq":
        return _cmd_uq(ns)
    if ns.command == "thermal":
        return _cmd_thermal(ns)
    if ns.command == "trade":
        return _cmd_trade(ns)
    if ns.command == "screen":
        return _cmd_screen(ns)
    if ns.command == "workbench":
        return _cmd_workbench(ns)
    return 1


if __name__ == "__main__":
    sys.exit(main())
