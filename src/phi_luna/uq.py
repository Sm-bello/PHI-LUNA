"""Uncertainty quantification and Saltelli/Sobol global sensitivity analysis (Enhancement #3).

Explicitly separates three uncertainty sources without conflating them:
1. Parameter uncertainty    : propagated from feedstock oxide variability, reducer concentration,
                              initial temperature, environmental pressure, and enthalpy data spreads.
2. Calibration uncertainty  : posterior variance of fitted kinetic/empirical parameters (0.0 in
                              uncalibrated first-principles Gate 1 equilibrium).
3. Model-form uncertainty   : structural discrepancy between non-ideal subregular slag/alloy
                              thermodynamics and pure ideal stoichiometric condensed phases.
"""

from __future__ import annotations

import math
import numpy as np
from pydantic import BaseModel, Field

from phi_luna.energy import EnergyAccountingConfig, compute_three_tier_energy
from phi_luna.thermo.base import EquilibriumRequest
from phi_luna.thermo.nist_calphad_backend import NistCalphadBackend


class UQConfig(BaseModel):
    """Configuration for thermochemical uncertainty propagation and Sobol GSA."""

    base_samples: int = Field(
        default=32,
        ge=8,
        le=2048,
        description="Saltelli base sample size N (total model evaluations = N * (D + 2) with D=5).",
    )
    random_seed: int = 42
    feedstock_oxide_rel_halfwidth: float = Field(
        default=0.05,
        ge=0.0,
        le=0.35,
        description="+/- relative variation in reducible FeO/SiO2/TiO2 vs ballast ratio.",
    )
    fuel_wt_pct_abs_halfwidth: float = Field(default=1.5, ge=0.0, le=10.0)
    initial_temp_K_abs_halfwidth: float = Field(default=25.0, ge=0.0, le=200.0)
    log10_pressure_Pa_halfwidth: float = Field(default=0.5, ge=0.0, le=3.0)
    thermo_enthalpy_J_kg_halfwidth: float = Field(
        default=45_000.0,
        ge=0.0,
        le=250_000.0,
        description="Epistemic uncertainty in standard mineral/glass formation enthalpies [J/kg].",
    )
    calibration_sigma_K: float = Field(
        default=0.0,
        ge=0.0,
        description="Explicit calibration uncertainty [K] (0.0 for uncalibrated Gate 1 equilibrium).",
    )


class QuantityUncertaintySummary(BaseModel):
    """Separated uncertainty ledger for a scalar predicted engineering quantity."""

    unit: str
    nominal_prediction: float
    mean_prediction: float
    parameter_uncertainty_std: float
    calibration_uncertainty_std: float
    model_form_discrepancy_abs: float
    model_form_status: str = "EVALUATED"
    model_form_note: str = ""
    combined_lower_95: float
    combined_upper_95: float


class SensitivityIndexRecord(BaseModel):
    """First-order (S1) and total-effect (ST) Sobol sensitivity indices."""

    parameter_name: str
    first_order_S1: float
    total_order_ST: float


class UQReport(BaseModel):
    """Complete uncertainty and global sensitivity report for a thermochemical state."""

    num_evaluations: int
    random_seed: int
    adiabatic_temperature_K: QuantityUncertaintySummary
    recoverable_useful_energy_Wh_per_kg: QuantityUncertaintySummary
    temperature_sensitivity_ranking: list[SensitivityIndexRecord]


def _quasi_stratified_unit_matrix(rng: np.random.Generator, n: int, d: int) -> np.ndarray:
    """Latin-Hypercube stratified uniform matrix in [0, 1]^(n x d) for low-variance Saltelli GSA."""
    mat = np.zeros((n, d), dtype=float)
    for j in range(d):
        perm = rng.permutation(n)
        u = rng.uniform(0.0, 1.0, size=n)
        mat[:, j] = (perm + u) / float(n)
    return mat


def run_thermochemical_uq(
    request: EquilibriumRequest,
    uq_config: UQConfig | None = None,
    energy_config: EnergyAccountingConfig | None = None,
) -> UQReport:
    """Propagate parameter + model-form uncertainty and compute Jansen-Saltelli Sobol indices."""
    if request.regolith is None:
        raise ValueError("run_thermochemical_uq requires a RegolithComposition in request.regolith.")

    cfg = uq_config or UQConfig()
    e_cfg = energy_config or EnergyAccountingConfig()

    # Gate 2.2 integrity update: non-ideal molten slag claim dropped (no validated CALPHAD slag DB).
    # Use the honest stoichiometric condensed-phase + ideal-gas backend; never silently report
    # model_form_discrepancy_abs=0.0 K as "zero structural uncertainty".
    primary_backend = NistCalphadBackend(
        slag_non_ideality_scale=0.0, alloy_non_ideality_scale=0.0, include_molten_solutions=False
    )

    res_nom = primary_backend.solve_equilibrium(request)
    eng_nom = compute_three_tier_energy(primary_backend, request, res_nom, e_cfg)

    model_form_dT = 0.0
    model_form_dE = 0.0
    mf_status = "NOT_EVALUATED_NO_VALIDATED_SLAG_MODEL"
    mf_note = (
        "Non-ideal molten silicate slag mixing is disabled (Gate 2.2 dropped unreferenced "
        "interaction parameters). A value of 0.0 here means model-form discrepancy was NOT "
        "evaluated — it does NOT mean zero structural uncertainty."
    )

    # 5 Uncertain Inputs for Saltelli-Jansen Global Sensitivity Analysis:
    # 0: feedstock_reducible_shift
    # 1: reducer_concentration_wt_pct
    # 2: initial_temperature_K
    # 3: environmental_pressure_log10_Pa
    # 4: thermodynamic_property_enthalpy_offset
    param_names = [
        "feedstock_composition",
        "reducer_concentration_wt_pct",
        "initial_temperature_K",
        "environmental_pressure_Pa",
        "thermodynamic_properties",
    ]
    D = len(param_names)
    N = cfg.base_samples
    rng = np.random.default_rng(cfg.random_seed)

    A_u = _quasi_stratified_unit_matrix(rng, N, D)
    B_u = _quasi_stratified_unit_matrix(rng, N, D)

    base_reg = request.regolith
    base_log_p = math.log10(max(request.pressure_Pa, 1.0e-6))

    def _eval_unit_vector(u: np.ndarray, tag: str) -> tuple[float, float]:
        # Map u in [0, 1]^5 -> symmetric uniform intervals [-1, +1]^5
        z = 2.0 * u - 1.0

        # 0. Perturb reducible oxides vs refractory ballast smoothly
        ox_shift = z[0] * cfg.feedstock_oxide_rel_halfwidth
        pert_ox: dict[str, float] = {}
        for ox, wt in base_reg.raw_oxides_wt_pct.items():
            if ox in ("FeO", "Fe2O3", "TiO2", "SiO2"):
                pert_ox[ox] = wt * (1.0 + ox_shift)
            else:
                pert_ox[ox] = wt * (1.0 - ox_shift)
        reg_i = base_reg.with_perturbed_oxides(pert_ox, suffix=tag)

        # 1. Reducer wt%
        fuel_i = float(
            np.clip(
                request.fuel_wt_pct + z[1] * cfg.fuel_wt_pct_abs_halfwidth,
                0.5,
                64.0,
            )
        )
        # 2. Initial temperature [K]
        t0_i = float(
            np.clip(
                request.initial_temperature_K + z[2] * cfg.initial_temp_K_abs_halfwidth,
                200.0,
                2500.0,
            )
        )
        # 3. Pressure [Pa]
        p_i = float(
            np.clip(
                10.0 ** (base_log_p + z[3] * cfg.log10_pressure_Pa_halfwidth),
                1.0e-6,
                1.0e6,
            )
        )
        # 4. Thermodynamic enthalpy offset [J/kg]
        dh_i = float(z[4] * cfg.thermo_enthalpy_J_kg_halfwidth)

        req_i = request.model_copy(
            update={
                "regolith": reg_i,
                "fuel_wt_pct": fuel_i,
                "initial_temperature_K": t0_i,
                "pressure_Pa": p_i,
                "enthalpy_perturbation_J_per_kg": dh_i,
            }
        )
        r_i = primary_backend.solve_equilibrium(req_i)
        e_i = compute_three_tier_energy(primary_backend, req_i, r_i, e_cfg)
        return r_i.equilibrium_temperature_K, e_i.recoverable_useful_energy_Wh_per_kg_batch

    yA_T = np.zeros(N, dtype=float)
    yB_T = np.zeros(N, dtype=float)
    yA_E = np.zeros(N, dtype=float)
    yB_E = np.zeros(N, dtype=float)

    for i in range(N):
        yA_T[i], yA_E[i] = _eval_unit_vector(A_u[i], f"A{i}")
        yB_T[i], yB_E[i] = _eval_unit_vector(B_u[i], f"B{i}")

    yAB_T = np.zeros((D, N), dtype=float)
    yAB_E = np.zeros((D, N), dtype=float)
    for k in range(D):
        AB_k = A_u.copy()
        AB_k[:, k] = B_u[:, k]
        for i in range(N):
            yAB_T[k, i], yAB_E[k, i] = _eval_unit_vector(AB_k[i], f"AB{k}_{i}")

    all_T = np.concatenate([yA_T, yB_T])
    all_E = np.concatenate([yA_E, yB_E])
    var_T = max(float(np.var(all_T, ddof=1)), 1.0e-12)

    # Jansen (1999) / Saltelli et al. (2010) Sobol estimators
    sens_records: list[SensitivityIndexRecord] = []
    for k in range(D):
        st = float(np.mean((yA_T - yAB_T[k]) ** 2)) / (2.0 * var_T)
        s1 = 1.0 - float(np.mean((yB_T - yAB_T[k]) ** 2)) / (2.0 * var_T)
        st_c = float(np.clip(st, 0.0, 1.0))
        s1_c = float(np.clip(s1, 0.0, st_c))
        sens_records.append(
            SensitivityIndexRecord(
                parameter_name=param_names[k],
                first_order_S1=s1_c,
                total_order_ST=st_c,
            )
        )
    sens_records.sort(key=lambda r: r.total_order_ST, reverse=True)

    param_std_T = float(np.std(all_T, ddof=1))
    param_std_E = float(np.std(all_E, ddof=1))
    cal_std_T = float(cfg.calibration_sigma_K)
    cal_std_E = 0.0

    # Combine parameter + calibration variance in quadrature, and add symmetric model-form bias envelope
    half_95_T = 1.96 * math.hypot(param_std_T, cal_std_T) + model_form_dT
    half_95_E = 1.96 * math.hypot(param_std_E, cal_std_E) + model_form_dE
    mean_T = float(np.mean(all_T))
    mean_E = float(np.mean(all_E))

    return UQReport(
        num_evaluations=int(N * (D + 2)),
        random_seed=cfg.random_seed,
        adiabatic_temperature_K=QuantityUncertaintySummary(
            unit="K",
            nominal_prediction=res_nom.equilibrium_temperature_K,
            mean_prediction=mean_T,
            parameter_uncertainty_std=param_std_T,
            calibration_uncertainty_std=cal_std_T,
            model_form_discrepancy_abs=model_form_dT,
            model_form_status=mf_status,
            model_form_note=mf_note,
            combined_lower_95=max(200.0, mean_T - half_95_T),
            combined_upper_95=mean_T + half_95_T,
        ),
        recoverable_useful_energy_Wh_per_kg=QuantityUncertaintySummary(
            unit="Wh/kg_batch",
            nominal_prediction=eng_nom.recoverable_useful_energy_Wh_per_kg_batch,
            mean_prediction=mean_E,
            parameter_uncertainty_std=param_std_E,
            calibration_uncertainty_std=cal_std_E,
            model_form_discrepancy_abs=model_form_dE,
            model_form_status=mf_status,
            model_form_note=mf_note,
            combined_lower_95=max(0.0, mean_E - half_95_E),
            combined_upper_95=mean_E + half_95_E,
        ),
        temperature_sensitivity_ranking=sens_records,
    )
