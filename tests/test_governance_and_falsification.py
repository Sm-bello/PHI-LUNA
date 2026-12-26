"""Verification tests for maturity governance, TRL separation, and formal falsification."""

from __future__ import annotations

import pytest

from phi_luna.governance import (
    FalsificationFlag,
    ModelMaturity,
    evaluate_experimental_falsification,
    promote_model_maturity,
)
from phi_luna.regolith import load_reference_regolith
from phi_luna.thermo.base import EquilibriumRequest
from phi_luna.thermo.nist_calphad_backend import NistCalphadBackend


def test_unit_tests_cannot_promote_to_validated() -> None:
    """Integrity Rule #3: Passing unit/verification checks can NEVER declare VALIDATED."""
    m_ver = promote_model_maturity(
        ModelMaturity.IMPLEMENTED,
        ModelMaturity.VERIFIED,
        verification_passed=True,
    )
    assert m_ver == ModelMaturity.VERIFIED

    with pytest.raises(PermissionError, match="Unit tests alone cannot establish"):
        promote_model_maturity(
            ModelMaturity.VERIFIED,
            ModelMaturity.VALIDATED_FOR_DEFINED_USE,
            verification_passed=True,
            independent_benchmark_passed=False,
            human_reviewer_signoff=True,
        )

    with pytest.raises(PermissionError, match="human_reviewer_signoff=True"):
        promote_model_maturity(
            ModelMaturity.VERIFIED,
            ModelMaturity.VALIDATED_FOR_DEFINED_USE,
            verification_passed=True,
            independent_benchmark_passed=True,
            human_reviewer_signoff=False,
        )


def test_software_and_hardware_trl_separated() -> None:
    """Software TRL and physical hardware/process TRL must remain separate."""
    backend = NistCalphadBackend()
    assert backend.readiness.software_maturity == ModelMaturity.VERIFIED
    assert backend.readiness.software_trl_equivalent == 3
    assert backend.readiness.physical_process_hardware_trl == 2


def test_equilibrium_always_carries_ignition_non_equivalence_guard() -> None:
    """Integrity Rule #2: Equilibrium T_ad is never reported as proof of ignition/propagation."""
    reg = load_reference_regolith("APOLLO_11_10084_HIGH_TI_MARE")
    backend = NistCalphadBackend()
    res = backend.solve_equilibrium(
        EquilibriumRequest(regolith=reg, reducer="Al", fuel_wt_pct=20.0)
    )
    assert FalsificationFlag.EQUILIBRIUM_NOT_PROOF_OF_IGNITION in res.falsification.flags


def test_out_of_domain_detection() -> None:
    """Inputs outside the declared operating envelope must flag OUT_OF_DOMAIN."""
    reg = load_reference_regolith("APOLLO_16_62231_HIGHLANDS")
    backend = NistCalphadBackend()
    res = backend.solve_equilibrium(
        EquilibriumRequest(
            regolith=reg,
            reducer="Al",
            fuel_wt_pct=85.0,  # exceeds max_fuel_wt_pct = 65%
            pressure_Pa=1.0e-9,  # below min_pressure_Pa = 1e-6 Pa
        )
    )
    assert FalsificationFlag.OUT_OF_DOMAIN in res.falsification.flags


def test_formal_falsification_trigger_when_observation_outside_interval() -> None:
    """Enhancement #5: Experimental mismatch must flag model_falsified=True without retuning."""
    # Discrepant observation well outside 95% interval
    f_bad = evaluate_experimental_falsification(
        predicted_mean=1700.0,
        predicted_lower_95=1640.0,
        predicted_upper_95=1760.0,
        measured_value=1350.0,
        measured_uncertainty_95=40.0,
    )
    assert f_bad.model_falsified is True
    assert FalsificationFlag.PREDICTION_OUTSIDE_UNCERTAINTY_INTERVAL in f_bad.flags
    assert f_bad.discrepancy_sigma is not None and f_bad.discrepancy_sigma > 5.0

    # Consistent observation inside combined 95% quadrature band
    f_ok = evaluate_experimental_falsification(
        predicted_mean=1695.0,
        predicted_lower_95=1635.0,
        predicted_upper_95=1755.0,
        measured_value=1690.15,
        measured_uncertainty_95=50.0,
    )
    assert f_ok.model_falsified is False
    assert FalsificationFlag.PREDICTION_OUTSIDE_UNCERTAINTY_INTERVAL not in f_ok.flags


def test_quadrature_rule_rejects_old_interval_overlap_false_pass() -> None:
    """Gate 2.2 fix: pred=10+/-1 vs meas=12+/-1 (2.77 sigma) previously overlapped; must FAIL now."""
    f_edge = evaluate_experimental_falsification(
        predicted_mean=10.0,
        predicted_lower_95=9.0,
        predicted_upper_95=11.0,
        measured_value=12.0,
        measured_uncertainty_95=1.0,
    )
    assert f_edge.discrepancy_sigma is not None and f_edge.discrepancy_sigma > 2.7
    assert f_edge.model_falsified is True
    assert FalsificationFlag.PREDICTION_OUTSIDE_UNCERTAINTY_INTERVAL in f_edge.flags

    # Pre-declared relative tolerance bound also triggers falsification even inside z<=1.96
    f_rel = evaluate_experimental_falsification(
        predicted_mean=0.003026,
        predicted_lower_95=0.002526,
        predicted_upper_95=0.003526,
        measured_value=0.0022,
        measured_uncertainty_95=0.0010,
        max_rel_error_pct=20.0,
    )
    assert f_rel.model_falsified is True
    assert any("max_rel_error_pct" in m for m in f_rel.messages)
