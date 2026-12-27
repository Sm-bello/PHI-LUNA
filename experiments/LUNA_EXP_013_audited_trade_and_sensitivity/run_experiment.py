"""Reproducible LUNA-EXP-013: Audited mission trade, fixed vacuum First-Law identity & sensitivity.

Supersedes immutable historical record `LUNA_EXP_012_mission_trade_and_screening`.
Key corrections:
1. Uses fixed `src/phi_luna/energy.py` (no vapor-enthalpy double subtraction;
   verifies `condensed_above_298 + volatile_loss == q_theo` identically at every pressure).
2. Includes 384 h thermal storage loss, containment/pressure-vessel & cover-gas mass (at 200 Pa),
   and regolith-handling/batch-feed hardware mass.
3. Reports explicit `[low, nominal, high]` Earth-delivered mass ranges (no single '7x lighter' claim).
4. Labels `lander_scrap_al` and `daytime_mre_regenerated` (~7.3% round-trip) as `SPECULATIVE`.
5. Computes one-at-a-time sensitivity across conversion, T_pinch, storage loss, HX effectiveness,
   reactor/containment/handling mass, and upstream metal production energy.
6. No Gate 3 kinetic fitting; hardware/process TRL remains 2.
"""

from __future__ import annotations

import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from phi_luna.constants import J_PER_WH, T_REF_K
from phi_luna.energy import EnergyAccountingConfig, compute_three_tier_energy
from phi_luna.regolith import load_reference_regolith
from phi_luna.screening import run_feedstock_screening
from phi_luna.systems import (
    MissionThermalSpec,
    ThermiteSystemAssumptions,
    evaluate_thermite_option,
    run_mission_trade_study,
)
from phi_luna.thermo.base import EquilibriumRequest
from phi_luna.thermo.nist_calphad_backend import NistCalphadBackend

OUT_DIR = Path(__file__).resolve().parent
FIG_DIR = OUT_DIR / "figures"


def _compute_first_law_partition() -> list[dict[str, float]]:
    b = NistCalphadBackend()
    reg = load_reference_regolith("APOLLO_11_10084_HIGH_TI_MARE")
    rows: list[dict[str, float]] = []
    for p in (1.0e-4, 1.0, 200.0, 101_325.0):
        req = EquilibriumRequest(
            regolith=reg, reducer="Al", fuel_wt_pct=20.0, initial_temperature_K=298.15, pressure_Pa=p
        )
        eq = b.solve_equilibrium(req)
        h_tref = b.solve_equilibrium(
            req.model_copy(update={"mode": "isothermal_TP", "target_temperature_K": T_REF_K})
        ).equilibrium_enthalpy_J_per_kg_batch
        h_cond = b.solve_equilibrium(
            req.model_copy(
                update={
                    "mode": "isothermal_TP",
                    "target_temperature_K": eq.equilibrium_temperature_K,
                    "pressure_Pa": max(p, 5.0e6),
                }
            )
        ).equilibrium_enthalpy_J_per_kg_batch
        q_theo = -eq.standard_reaction_enthalpy_298_J_per_kg_batch
        cond_298 = h_cond - h_tref
        vap_loss = eq.equilibrium_enthalpy_J_per_kg_batch - h_cond
        eng = compute_three_tier_energy(
            b,
            req,
            eq,
            EnergyAccountingConfig(conversion_completeness=0.85, process_pinch_temperature_K=400.0),
        )
        rows.append(
            {
                "pressure_Pa": p,
                "T_eq_K": round(eq.equilibrium_temperature_K, 2),
                "q_theo_kJ_kg": round(q_theo / 1000.0, 2),
                "condensed_above_298_kJ_kg": round(cond_298 / 1000.0, 2),
                "vapor_loss_kJ_kg": round(vap_loss / 1000.0, 2),
                "identity_err_J_kg": float(abs((cond_298 + vap_loss) - q_theo)),
                "tier2_fixed_Wh_kg": round(eng.retained_thermal_energy_Wh_per_kg_batch, 2),
                "tier3_fixed_Wh_kg": round(eng.recoverable_useful_energy_Wh_per_kg_batch, 2),
            }
        )
    return rows


def _compute_oat_sensitivity(mission: MissionThermalSpec) -> list[dict[str, float | str]]:
    """One-at-a-time sensitivity of Earth-imported Al (200 Pa) total mass [kg]."""
    base_rec, _ = evaluate_thermite_option(mission, pressure_Pa=200.0)
    base_m = base_rec.earth_delivered_mass_kg
    cases = [
        ("Conversion completeness (60% -> 92%)", dict(conv=(0.60, 0.92))),
        ("384 h storage loss (45% -> 10%)", dict(sloss=(0.45, 0.10))),
        ("HX effectiveness (0.55 -> 0.80)", dict(hx=(0.55, 0.80))),
        ("Pinch temperature (700 K -> 350 K)", dict(pinch=(700.0, 350.0))),
        ("Regolith handling mass (140 -> 25 kg)", dict(hand=(140.0, 25.0))),
        ("Containment vessel (120 -> 25 kg)", dict(cont=(120.0, 25.0))),
        ("Reactor hardware (35/20 -> 12/8 kg)", dict(reac=((35.0, 20.0), (12.0, 8.0)))),
    ]
    rows: list[dict[str, float | str]] = []
    for label, spec in cases:
        vals: list[float] = []
        for idx in (0, 1):
            conv = spec["conv"][idx] if "conv" in spec else 0.85
            sloss = spec["sloss"][idx] if "sloss" in spec else 0.25
            hx = spec["hx"][idx] if "hx" in spec else 0.70
            pinch = spec["pinch"][idx] if "pinch" in spec else 400.0
            hand = spec["hand"][idx] if "hand" in spec else 65.0
            cont = spec["cont"][idx] if "cont" in spec else 60.0
            rmin, rspec = spec["reac"][idx] if "reac" in spec else (20.0, 12.0)
            m_loc = mission.model_copy(update={"process_pinch_temperature_K": pinch})
            r, _ = evaluate_thermite_option(
                m_loc,
                pressure_Pa=200.0,
                conversion_completeness=conv,
                energy_config=EnergyAccountingConfig(
                    process_pinch_temperature_K=pinch, heat_exchanger_effectiveness=hx
                ),
                assumptions=ThermiteSystemAssumptions(
                    fuel_origin="earth_imported",
                    storage_loss_fraction=sloss,
                    regolith_handling_mass_kg=hand,
                    containment_mass_kg=cont,
                    reactor_min_mass_kg=rmin,
                    reactor_specific_mass_kg_per_kW_th=rspec,
                ),
            )
            vals.append(r.earth_delivered_mass_kg)
        rows.append(
            {
                "parameter": label,
                "baseline_kg": round(base_m, 1),
                "high_mass_kg": round(max(vals), 1),
                "low_mass_kg": round(min(vals), 1),
                "swing_kg": round(abs(vals[0] - vals[1]), 1),
            }
        )
    rows.sort(key=lambda r: float(r["swing_kg"]), reverse=True)
    return rows


def _plot_identity_and_fix(part_rows: list[dict[str, float]], out_path: Path) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.7))
    labels = [f"{r['pressure_Pa']:.0e} Pa" if r["pressure_Pa"] < 10 else f"{int(r['pressure_Pa'])} Pa" for r in part_rows]
    x = np.arange(len(labels))
    cond = np.array([r["condensed_above_298_kJ_kg"] for r in part_rows])
    vap = np.array([r["vapor_loss_kJ_kg"] for r in part_rows])
    q_theo = np.array([r["q_theo_kJ_kg"] for r in part_rows])

    ax1.bar(x, cond, color="#4E79A7", label="Condensed enthalpy above 298 K")
    ax1.bar(x, vap, bottom=cond, color="#E15759", label="Vapor enthalpy loss")
    ax1.plot(x, q_theo, "k--", marker="o", label="q_theo = -Delta_r H_298")
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels)
    ax1.set_ylabel("Specific Energy (kJ / kg_batch)")
    ax1.set_title("A. Exact First-Law Partition: Condensed + Vapor = q_theo", fontweight="bold", fontsize=10)
    ax1.legend(fontsize=8.2, loc="lower right")
    ax1.grid(axis="y", alpha=0.3)

    old_t3 = [0.0, 88.1, 185.1, 188.4]  # immutable LUNA-EXP-012 buggy outputs
    new_t3 = [r["tier3_fixed_Wh_kg"] for r in part_rows]
    w = 0.35
    ax2.bar(x - w / 2, old_t3, width=w, color="#BAB0AC", label="LUNA-EXP-012 (double-subtracted bug)")
    ax2.bar(x + w / 2, new_t3, width=w, color="#59A14F", label="LUNA-EXP-013 (fixed First-Law)")
    for i, (o, n) in enumerate(zip(old_t3, new_t3)):
        ax2.text(i - w / 2, o + 4, f"{o:.0f}", ha="center", fontsize=8)
        ax2.text(i + w / 2, n + 4, f"{n:.0f}", ha="center", fontsize=8, fontweight="bold")
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels)
    ax2.set_ylabel("Tier 3 Recoverable Heat (Wh_th / kg_batch)")
    ax2.set_ylim(0, 240)
    ax2.set_title("B. Tier 3 Before vs. After energy.py Fix (Apollo 11 + 20% Al)", fontweight="bold", fontsize=10)
    ax2.legend(fontsize=8.2, loc="upper left")
    ax2.grid(axis="y", alpha=0.3)

    fig.suptitle(
        "LUNA-EXP-013 Correction: Open Vacuum Retains ~98 Wh_th/kg (Not Zero) | 85% Conv., T_pinch=400 K",
        fontsize=11,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout()
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def _plot_ranges_and_tornado(
    ranges: list[dict[str, object]],
    tornado: list[dict[str, float | str]],
    out_path: Path,
) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.1))
    short_names = {
        "thermite_earth_imported_al_200Pa": "Earth Al (200 Pa)",
        "thermite_earth_imported_al_vac": "Earth Al (1e-4 Pa)",
        "thermite_lander_scrap_al_al_200Pa": "Scrap Al* (200 Pa)",
        "thermite_lander_scrap_al_al_vac": "Scrap Al* (1e-4 Pa)",
        "thermite_daytime_mre_regenerated_al_200Pa": "MRE-Batt* (200 Pa)",
        "thermite_daytime_mre_regenerated_al_vac": "MRE-Batt* (1e-4 Pa)",
        "li_ion_battery_heater": "Li-ion + Heater",
    }
    y = np.arange(len(ranges))
    for i, r in enumerate(ranges):
        lo, nom, hi = float(r["low_mass_kg"]), float(r["nominal_mass_kg"]), float(r["high_mass_kg"])  # type: ignore[arg-type]
        color = "#E15759" if r["scenario_status"] == "SPECULATIVE" else (
            "#4E79A7" if r["architecture_id"] == "li_ion_battery_heater" else "#59A14F"
        )
        ax1.plot([lo, hi], [i, i], color=color, linewidth=4.0, alpha=0.85)
        ax1.scatter([nom], [i], color="black", s=45, zorder=5)
        ax1.text(hi + 30, i, f"{lo:.0f}-{hi:.0f} kg", va="center", fontsize=7.6)
    ax1.set_yticks(y)
    ax1.set_yticklabels([short_names.get(str(r["architecture_id"]), str(r["architecture_id"])) for r in ranges], fontsize=8.5)
    ax1.set_xlabel("Earth-Delivered Mass Range (kg) for 500 W_th x 384 h")
    ax1.set_xlim(0, 2900)
    ax1.set_title("A. Mass Ranges Incl. Storage Loss, Containment & Handling\n(* = SPECULATIVE scenario)", fontweight="bold", fontsize=9.8)
    ax1.grid(axis="x", alpha=0.3)

    # Tornado plot
    yt = np.arange(len(tornado))
    base_m = float(tornado[0]["baseline_kg"])
    for i, t in enumerate(tornado):
        lo, hi = float(t["low_mass_kg"]), float(t["high_mass_kg"])
        ax2.barh(i, hi - base_m, left=base_m, color="#E15759", height=0.55, alpha=0.85)
        ax2.barh(i, lo - base_m, left=base_m, color="#4E79A7", height=0.55, alpha=0.85)
    ax2.axvline(base_m, color="black", linestyle="--", linewidth=1.2)
    ax2.set_yticks(yt)
    ax2.set_yticklabels([str(t["parameter"]) for t in tornado], fontsize=8.2)
    ax2.invert_yaxis()
    ax2.set_xlabel("Earth-Delivered Mass (kg) — Earth-Imported Al (200 Pa)")
    ax2.set_title(f"B. OAT Sensitivity Around Nominal ({base_m:.0f} kg)", fontweight="bold", fontsize=9.8)
    ax2.grid(axis="x", alpha=0.3)

    fig.suptitle(
        "LUNA-EXP-013 Audited ESM Ranges & Sensitivity (Software Screening Model; Hardware TRL 2)",
        fontsize=11,
        fontweight="bold",
        y=1.01,
    )
    fig.tight_layout()
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    mission = MissionThermalSpec(demand_W_th=500.0, duration_h=384.0, process_pinch_temperature_K=400.0)
    partition = _compute_first_law_partition()
    trade_200 = run_mission_trade_study(mission, pressure_Pa=200.0)
    trade_vac = run_mission_trade_study(mission, pressure_Pa=1.0e-4)
    tornado = _compute_oat_sensitivity(mission)
    screen = run_feedstock_screening(pressure_Pa=200.0)

    _plot_identity_and_fix(partition, FIG_DIR / "vacuum_energy_identity_fixed.png")
    _plot_ranges_and_tornado([r.model_dump() for r in trade_200.mass_ranges], tornado, FIG_DIR / "esm_range_and_sensitivity.png")

    payload = {
        "experiment_id": "LUNA_EXP_013_audited_trade_and_sensitivity",
        "supersedes": "LUNA_EXP_012_mission_trade_and_screening",
        "software_maturity": "VERIFIED_SCREENING_MODEL",
        "physical_hardware_trl": 2,
        "gate3_fitting_performed": False,
        "first_law_partition_apollo11_al20": partition,
        "nominal_trade_200Pa": trade_200.model_dump(),
        "nominal_trade_1e4Pa_open_vacuum": trade_vac.model_dump(),
        "oat_sensitivity_earth_al_200Pa": tornado,
        "screening_beneficiation_caveat": screen.beneficiation_caveat,
        "pressure_sweep_fixed": screen.pressure_sweep_summary,
    }
    (OUT_DIR / "results_summary.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print("=== LUNA-EXP-013 FIRST-LAW PARTITION (Apollo 11 + 20% Al) ===")
    for r in partition:
        print(
            f"  P={r['pressure_Pa']:9.4g} Pa | T_eq={r['T_eq_K']:7.2f} K | "
            f"cond={r['condensed_above_298_kJ_kg']:6.1f} + vap={r['vapor_loss_kJ_kg']:5.1f} "
            f"= {r['q_theo_kJ_kg']:6.1f} kJ/kg (err={r['identity_err_J_kg']:.2e}) | "
            f"T3={r['tier3_fixed_Wh_kg']:5.1f} Wh/kg"
        )
    print("\n=== LUNA-EXP-013 MASS RANGES (500 W_th x 384 h = 192 kWh_th) ===")
    for mr in trade_200.mass_ranges:
        rt_s = f" | RT={100*mr.round_trip_efficiency_nominal:.1f}%" if mr.round_trip_efficiency_nominal is not None else ""
        print(f"  {mr.architecture_id:42s} [{mr.scenario_status:18s}]: {mr.low_mass_kg:6.1f} - {mr.nominal_mass_kg:6.1f} - {mr.high_mass_kg:6.1f} kg{rt_s}")
    print("\n=== TOP OAT SENSITIVITY DRIVERS (Earth Al 200 Pa) ===")
    for t in tornado:
        print(f"  {t['parameter']:40s}: {t['low_mass_kg']:6.1f} - {t['high_mass_kg']:6.1f} kg (swing={t['swing_kg']:5.1f} kg)")


if __name__ == "__main__":
    main()
