"""Command-line interface for reproducible PHI-LUNA thermochemical & benchmark execution."""

from __future__ import annotations

import argparse
import json
import sys

from phi_luna.benchmarks import discover_benchmarks, evaluate_gate1_benchmark
from phi_luna.energy import EnergyAccountingConfig, compute_three_tier_energy
from phi_luna.regolith import list_reference_regoliths, load_reference_regolith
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
            print(
                f"[{res.status:7s}] {res.benchmark_id:34s} | "
                f"pred={res.predicted_value:8.3f} [{lo:8.3f}, {hi:8.3f}] vs "
                f"ref={res.reference_value:8.3f} +/- {res.reference_tolerance_or_u95:6.3f}"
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

    ns = parser.parse_args(argv)
    if ns.command == "audit-benchmarks":
        return _cmd_audit_benchmarks(ns)
    if ns.command == "equilibrium":
        return _cmd_equilibrium(ns)
    if ns.command == "uq":
        return _cmd_uq(ns)
    return 1


if __name__ == "__main__":
    sys.exit(main())
