"""Smoke tests for the zero-dependency local browser workbench (no physics rewritten)."""

from __future__ import annotations

from phi_luna.workbench import (
    _build_html,
    _compute_benchmarks_payload,
    _compute_equilibrium_payload,
    _compute_thermal_payload,
    _compute_trade_payload,
)


def test_workbench_html_and_all_api_payloads() -> None:
    html = _build_html()
    assert "PHI-LUNA — Interactive Lunar ISRU Workbench" in html
    assert "TRL 2" in html
    assert "SPECULATIVE" in html

    eq = _compute_equilibrium_payload({"feedstock_id": "APOLLO_11_10084_HIGH_TI_MARE", "pressure_Pa": 1.0e-4})
    assert eq["first_law"]["identity_err_J_kg"] < 1.0e-3
    assert 90.0 <= eq["energy_tiers_Wh_kg_batch"]["tier3_recoverable"] <= 105.0

    th = _compute_thermal_payload({"model_type": "composite_ar", "t_end_s": 20.0, "dt_s": 2.0})
    assert th["converged"] is True
    assert th["energy_balance_residual_rel"] < 1.0e-4

    tr = _compute_trade_payload({"demand_W_th": 500.0, "duration_h": 384.0, "pressure_Pa": 200.0})
    assert tr["physical_hardware_trl"] == 2
    assert tr["breakeven_storage_loss_pct"] is not None
    assert 70.0 <= tr["breakeven_storage_loss_pct"] <= 90.0

    bm = _compute_benchmarks_payload()
    assert bm["count"] >= 6
