"""Model maturity governance, TRL separation, and formal model falsification engine.

Enforces three non-negotiable scientific constraints:
1. Software maturity and physical hardware TRL are tracked separately and never conflated.
2. Passing unit or conservation tests promotes a module at most to VERIFIED, never VALIDATED.
3. Out-of-domain inputs, conservation failures, solver non-convergence, or experimental
   observations outside declared prediction intervals trigger explicit falsification flags.
"""

from __future__ import annotations

from enum import Enum
from pydantic import BaseModel, Field


class ModelMaturity(str, Enum):
    """Strict software model verification & validation lifecycle state."""

    PLANNED = "PLANNED"
    IMPLEMENTED = "IMPLEMENTED"
    VERIFIED = "VERIFIED"
    VALIDATED_FOR_DEFINED_USE = "VALIDATED_FOR_DEFINED_USE"


class FalsificationFlag(str, Enum):
    """Formal failure and scientific boundary flags."""

    OUT_OF_DOMAIN = "OUT_OF_DOMAIN"
    MASS_CONSERVATION_VIOLATION = "MASS_CONSERVATION_VIOLATION"
    ELEMENTAL_CONSERVATION_VIOLATION = "ELEMENTAL_CONSERVATION_VIOLATION"
    ENERGY_BALANCE_VIOLATION = "ENERGY_BALANCE_VIOLATION"
    NUMERICAL_NONCONVERGENCE = "NUMERICAL_NONCONVERGENCE"
    PREDICTION_OUTSIDE_UNCERTAINTY_INTERVAL = "PREDICTION_OUTSIDE_UNCERTAINTY_INTERVAL"
    EQUILIBRIUM_NOT_PROOF_OF_IGNITION = "EQUILIBRIUM_NOT_PROOF_OF_IGNITION"


class OperatingEnvelope(BaseModel):
    """Declared valid operating domain for a thermochemical or thermal model."""

    min_temperature_K: float = 200.0
    max_temperature_K: float = 3500.0
    min_pressure_Pa: float = 1.0e-6
    max_pressure_Pa: float = 1.0e6
    min_fuel_wt_pct: float = 0.0
    max_fuel_wt_pct: float = 65.0
    supported_elements: tuple[str, ...] = ("O", "Si", "Ti", "Al", "Fe", "Mg", "Ca", "Na", "Ar")
    mass_conservation_rtol: float = 1.0e-10
    elemental_conservation_rtol: float = 1.0e-9
    energy_balance_rtol: float = 1.0e-5


class ReadinessAssessment(BaseModel):
    """Separate tracking of computational software maturity vs. physical process TRL."""

    module_name: str
    software_maturity: ModelMaturity
    software_trl_equivalent: int = Field(ge=1, le=9)
    physical_process_hardware_trl: int = Field(
        default=2,
        ge=1,
        le=9,
        description="Hardware/process TRL stays at 2-3 until physical laboratory breadboard testing.",
    )
    human_review_approved: bool = False
    validated_domain_statement: str = (
        "Not physically validated for lunar hard-vacuum/1/6-g hardware; "
        "equilibrium outputs represent thermodynamic limits only."
    )


class FalsificationReport(BaseModel):
    """Structured record of domain, conservation, and experimental falsification checks."""

    passed_verification_checks: bool
    model_falsified: bool = False
    flags: list[FalsificationFlag] = Field(default_factory=list)
    messages: list[str] = Field(default_factory=list)
    mass_residual_rel: float = 0.0
    elemental_residual_rel: float = 0.0
    energy_residual_rel: float = 0.0
    discrepancy_sigma: float | None = None


def promote_model_maturity(
    current: ModelMaturity,
    target: ModelMaturity,
    *,
    verification_passed: bool,
    independent_benchmark_passed: bool = False,
    human_reviewer_signoff: bool = False,
) -> ModelMaturity:
    """Guard model maturity transitions; blocks promotion to VALIDATED on unit tests alone."""
    if target == ModelMaturity.VERIFIED:
        if not verification_passed:
            raise PermissionError("Cannot promote module to VERIFIED when verification checks failed.")
        return ModelMaturity.VERIFIED

    if target == ModelMaturity.VALIDATED_FOR_DEFINED_USE:
        if not verification_passed:
            raise PermissionError("Cannot validate an unverified module.")
        if not independent_benchmark_passed:
            raise PermissionError(
                "Scientific Integrity Violation: Unit tests alone cannot establish "
                "VALIDATED_FOR_DEFINED_USE. Independent experimental/reference benchmark required."
            )
        if not human_reviewer_signoff:
            raise PermissionError(
                "Promotion to VALIDATED_FOR_DEFINED_USE requires explicit human_reviewer_signoff=True."
            )
        return ModelMaturity.VALIDATED_FOR_DEFINED_USE

    return target


def evaluate_experimental_falsification(
    *,
    predicted_mean: float,
    predicted_lower_95: float,
    predicted_upper_95: float,
    measured_value: float,
    measured_uncertainty_95: float,
    z_critical: float = 1.96,
    max_abs_error: float | None = None,
    max_rel_error_pct: float | None = None,
    existing_report: FalsificationReport | None = None,
) -> FalsificationReport:
    """Flag formal model falsification using a strict quadrature 95% z-test (Gate 2.2 fix).

    Replaces the permissive raw interval-overlap rule (which allowed discrepancies up to
    1.414 * 1.96 = 2.772 sigma to pass silently). Model is falsified whenever:
        discrepancy_sigma > z_critical   (default 1.96 -> combined 95% quadrature band)
    or when an optional pre-declared `max_abs_error` / `max_rel_error_pct` bound is exceeded.

    Never adjusts parameters silently; records discrepancy and sets model_falsified=True.
    """
    if predicted_upper_95 < predicted_lower_95:
        raise ValueError("predicted_upper_95 must be >= predicted_lower_95.")
    if measured_uncertainty_95 < 0.0:
        raise ValueError("measured_uncertainty_95 must be non-negative.")
    if z_critical <= 0.0:
        raise ValueError("z_critical must be positive.")

    pred_half = 0.5 * (predicted_upper_95 - predicted_lower_95)
    combined_half_95 = (pred_half**2 + measured_uncertainty_95**2) ** 0.5
    sigma_est = max(combined_half_95 / 1.96, 1.0e-12)
    discrepancy = abs(predicted_mean - measured_value)
    discrepancy_sigma = discrepancy / sigma_est
    rel_err_pct = 100.0 * discrepancy / max(abs(measured_value), 1.0e-12)

    flags = list(existing_report.flags) if existing_report else []
    messages = list(existing_report.messages) if existing_report else []
    passed_verif = existing_report.passed_verification_checks if existing_report else True

    reasons: list[str] = []
    if discrepancy_sigma > z_critical:
        reasons.append(
            f"quadrature discrepancy {discrepancy_sigma:.2f} sigma > z_critical={z_critical:.2f} "
            f"(|diff|={discrepancy:.4g} > combined_95={combined_half_95:.4g})"
        )
    if max_abs_error is not None and discrepancy > max_abs_error:
        reasons.append(f"|diff|={discrepancy:.4g} > max_abs_error={max_abs_error:.4g}")
    if max_rel_error_pct is not None and rel_err_pct > max_rel_error_pct:
        reasons.append(f"rel_err={rel_err_pct:.2f}% > max_rel_error_pct={max_rel_error_pct:.2f}%")

    model_falsified = bool(reasons)
    if model_falsified:
        if FalsificationFlag.PREDICTION_OUTSIDE_UNCERTAINTY_INTERVAL not in flags:
            flags.append(FalsificationFlag.PREDICTION_OUTSIDE_UNCERTAINTY_INTERVAL)
        messages.append(
            f"MODEL FALSIFIED on observation: measured={measured_value:.4g} +/- {measured_uncertainty_95:.4g} "
            f"vs predicted={predicted_mean:.4g} [{predicted_lower_95:.4g}, {predicted_upper_95:.4g}] "
            f"({'; '.join(reasons)})."
        )
    else:
        messages.append(
            f"Observation consistent with combined 95% quadrature band "
            f"(discrepancy = {discrepancy_sigma:.2f} sigma <= {z_critical:.2f})."
        )

    return FalsificationReport(
        passed_verification_checks=passed_verif,
        model_falsified=model_falsified,
        flags=flags,
        messages=messages,
        mass_residual_rel=existing_report.mass_residual_rel if existing_report else 0.0,
        elemental_residual_rel=existing_report.elemental_residual_rel if existing_report else 0.0,
        energy_residual_rel=existing_report.energy_residual_rel if existing_report else 0.0,
        discrepancy_sigma=discrepancy_sigma,
    )
