"""Independent benchmark registry loader, auditor, and falsification runner (Enhancement #2 & #5)."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal
import yaml
from pydantic import BaseModel, Field

from phi_luna.energy import compute_three_tier_energy
from phi_luna.governance import FalsificationReport, evaluate_experimental_falsification
from phi_luna.regolith import load_reference_regolith
from phi_luna.thermal.properties import SchreinerRegolithProperties
from phi_luna.thermo.base import EquilibriumRequest, ThermodynamicBackend
from phi_luna.thermo.nist_calphad_backend import NistCalphadBackend
from phi_luna.uq import UQConfig, run_thermochemical_uq

_DEFAULT_BENCHMARKS_DIR = Path(__file__).resolve().parents[2] / "benchmarks"


class BenchmarkSpec(BaseModel):
    """Structured YAML specification for an auditable literature or reference benchmark."""

    benchmark_id: str
    category: Literal["regolith", "thermodynamics", "thermal", "combustion", "vacuum"]
    title: str
    gate_target: int = Field(ge=1, le=5)
    split_role: Literal["REFERENCE_VERIFICATION", "CALIBRATION_SET", "BLIND_HOLD_OUT"]
    source_citation: str
    doi: str = ""
    input_spec: dict[str, Any]
    reference_output: dict[str, Any]
    reproduction_command: str
    notes: str = ""


class BenchmarkAuditResult(BaseModel):
    """Execution and falsification audit result for a single benchmark."""

    benchmark_id: str
    category: str
    gate_target: int
    split_role: str
    executed: bool
    status: Literal["PASSED", "FALSIFIED", "DEFERRED_TO_LATER_GATE", "BLIND_LOCKED"]
    predicted_value: float | None = None
    predicted_interval_95: tuple[float, float] | None = None
    reference_value: float | None = None
    reference_tolerance_or_u95: float | None = None
    absolute_error: float | None = None
    relative_error_pct: float | None = None
    falsification: FalsificationReport | None = None
    summary: str = ""


def discover_benchmarks(benchmarks_dir: Path | None = None) -> list[BenchmarkSpec]:
    """Load and validate all YAML benchmark files in `benchmarks/`."""
    root = benchmarks_dir or _DEFAULT_BENCHMARKS_DIR
    specs: list[BenchmarkSpec] = []
    for yml_path in sorted(root.rglob("*.yaml")):
        with yml_path.open("r", encoding="utf-8") as fh:
            data = yaml.safe_load(fh)
        specs.append(BenchmarkSpec(**data))
    return specs


def evaluate_gate1_benchmark(
    spec: BenchmarkSpec,
    backend: ThermodynamicBackend | None = None,
    *,
    allow_blind_holdout: bool = False,
) -> BenchmarkAuditResult:
    """Execute a Gate 1 benchmark (or enforce blind hold-out / gate deferral rules)."""
    if spec.split_role == "BLIND_HOLD_OUT" and not allow_blind_holdout:
        return BenchmarkAuditResult(
            benchmark_id=spec.benchmark_id,
            category=spec.category,
            gate_target=spec.gate_target,
            split_role=spec.split_role,
            executed=False,
            status="BLIND_LOCKED",
            summary=(
                f"Locked blind validation benchmark reserved for Gate {spec.gate_target}; "
                "excluded from Gate 1-3 development/calibration."
            ),
        )

    if spec.gate_target > 2 and not allow_blind_holdout:
        return BenchmarkAuditResult(
            benchmark_id=spec.benchmark_id,
            category=spec.category,
            gate_target=spec.gate_target,
            split_role=spec.split_role,
            executed=False,
            status="DEFERRED_TO_LATER_GATE",
            summary=f"Registered specification targeting Gate {spec.gate_target}.",
        )

    engine = backend or NistCalphadBackend()
    inp = spec.input_spec
    ref = spec.reference_output
    metric = ref["metric"]
    ref_val = float(ref["value"])
    ref_u95 = float(ref["uncertainty_or_tolerance_95"])

    if spec.category == "thermal":
        import numpy as np

        if metric == "effective_thermal_conductivity_W_m_K":
            props = SchreinerRegolithProperties(
                bulk_density_kg_m3=float(inp.get("bulk_density_kg_m3", 1500.0))
            )
            t_eval = np.array([float(inp["temperature_K"])], dtype=float)
            pred = float(props.effective_conductivity_W_m_K(t_eval)[0])
            p_lo, p_hi = pred - 0.0005, pred + 0.0005
        else:
            raise ValueError(f"Unsupported thermal benchmark metric '{metric}'.")
        abs_err = abs(pred - ref_val)
        rel_err = 100.0 * abs_err / max(abs(ref_val), 1.0e-12)
        falsif = evaluate_experimental_falsification(
            predicted_mean=pred,
            predicted_lower_95=p_lo,
            predicted_upper_95=p_hi,
            measured_value=ref_val,
            measured_uncertainty_95=ref_u95,
        )
        return BenchmarkAuditResult(
            benchmark_id=spec.benchmark_id,
            category=spec.category,
            gate_target=spec.gate_target,
            split_role=spec.split_role,
            executed=True,
            status="FALSIFIED" if falsif.model_falsified else "PASSED",
            predicted_value=pred,
            predicted_interval_95=(p_lo, p_hi),
            reference_value=ref_val,
            reference_tolerance_or_u95=ref_u95,
            absolute_error=abs_err,
            relative_error_pct=rel_err,
            falsification=falsif,
            summary=falsif.messages[-1],
        )

    if spec.category == "regolith":
        reg = load_reference_regolith(inp["feedstock_id"])
        if metric == "ferric_iron_atom_fraction":
            pred = reg.ferric_iron_atom_fraction
        elif metric == "reducible_mass_fraction_aluminothermic":
            pred = reg.reducible_mass_fraction_aluminothermic
        else:
            raise ValueError(f"Unsupported regolith benchmark metric '{metric}'.")
        abs_err = abs(pred - ref_val)
        rel_err = 100.0 * abs_err / max(abs(ref_val), 1.0e-12)
        falsif = evaluate_experimental_falsification(
            predicted_mean=pred,
            predicted_lower_95=pred - 1.0e-6,
            predicted_upper_95=pred + 1.0e-6,
            measured_value=ref_val,
            measured_uncertainty_95=ref_u95,
        )
        return BenchmarkAuditResult(
            benchmark_id=spec.benchmark_id,
            category=spec.category,
            gate_target=spec.gate_target,
            split_role=spec.split_role,
            executed=True,
            status="FALSIFIED" if falsif.model_falsified else "PASSED",
            predicted_value=pred,
            predicted_interval_95=(pred, pred),
            reference_value=ref_val,
            reference_tolerance_or_u95=ref_u95,
            absolute_error=abs_err,
            relative_error_pct=rel_err,
            falsification=falsif,
            summary=falsif.messages[-1],
        )

    # Thermodynamic equilibrium / energy benchmarks
    if "custom_reactant_masses_kg" in inp:
        req = EquilibriumRequest(
            custom_reactant_masses_kg=inp["custom_reactant_masses_kg"],
            reducer=inp.get("reducer", "Al"),
            fuel_wt_pct=float(inp.get("fuel_wt_pct", 25.0)),
            initial_temperature_K=float(inp.get("initial_temperature_K", 298.15)),
            pressure_Pa=float(inp.get("pressure_Pa", 101_325.0)),
            include_glass_enthalpy_offset=False,
        )
        res = engine.solve_equilibrium(req)
        if metric == "theoretical_reaction_energy_MJ_per_kg_batch":
            eng = compute_three_tier_energy(engine, req, res)
            pred = eng.theoretical_reaction_energy_MJ_per_kg_batch
            p_lo, p_hi = pred - 0.02, pred + 0.02
        elif metric == "adiabatic_temperature_K":
            pred = res.equilibrium_temperature_K
            p_lo, p_hi = pred - 35.0, pred + 35.0
        else:
            raise ValueError(f"Unsupported metric '{metric}'.")
    else:
        reg = load_reference_regolith(inp["feedstock_id"])
        req = EquilibriumRequest(
            regolith=reg,
            reducer=inp["reducer"],
            fuel_wt_pct=float(inp["fuel_wt_pct"]),
            initial_temperature_K=float(inp.get("initial_temperature_K", 298.15)),
            pressure_Pa=float(inp.get("pressure_Pa", 101_325.0)),
            inert_argon_mass_fraction=float(inp.get("inert_argon_mass_fraction", 0.0)),
            include_glass_enthalpy_offset=bool(inp.get("include_glass_enthalpy_offset", True)),
        )
        uq_rep = run_thermochemical_uq(req, UQConfig(base_samples=16))
        if metric == "adiabatic_temperature_K":
            q = uq_rep.adiabatic_temperature_K
            pred = q.nominal_prediction
            p_lo, p_hi = q.combined_lower_95, q.combined_upper_95
        elif metric == "theoretical_reaction_energy_MJ_per_kg_batch":
            res = engine.solve_equilibrium(req)
            eng = compute_three_tier_energy(engine, req, res)
            pred = eng.theoretical_reaction_energy_MJ_per_kg_batch
            p_lo, p_hi = pred * 0.92, pred * 1.08
        else:
            raise ValueError(f"Unsupported metric '{metric}'.")
        res = engine.solve_equilibrium(req)

    falsif = evaluate_experimental_falsification(
        predicted_mean=pred,
        predicted_lower_95=p_lo,
        predicted_upper_95=p_hi,
        measured_value=ref_val,
        measured_uncertainty_95=ref_u95,
        existing_report=res.falsification,
    )
    abs_err = abs(pred - ref_val)
    rel_err = 100.0 * abs_err / max(abs(ref_val), 1.0e-12)
    status = (
        "FALSIFIED"
        if (falsif.model_falsified or not falsif.passed_verification_checks)
        else "PASSED"
    )
    return BenchmarkAuditResult(
        benchmark_id=spec.benchmark_id,
        category=spec.category,
        gate_target=spec.gate_target,
        split_role=spec.split_role,
        executed=True,
        status=status,
        predicted_value=pred,
        predicted_interval_95=(p_lo, p_hi),
        reference_value=ref_val,
        reference_tolerance_or_u95=ref_u95,
        absolute_error=abs_err,
        relative_error_pct=rel_err,
        falsification=falsif,
        summary=falsif.messages[-1],
    )
