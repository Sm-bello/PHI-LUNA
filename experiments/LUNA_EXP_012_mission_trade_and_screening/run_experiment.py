"""Reproducible LUNA-EXP-012: Mission trade, regime dominance map & feedstock/pressure screening.

Outputs (non-validated screening analysis; hardware TRL remains 2):
- results_summary.json
- figures/regime_dominance_map.png
- figures/vacuum_penalty_and_pareto.png
"""

from __future__ import annotations

import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np

from phi_luna.screening import run_feedstock_screening
from phi_luna.systems import (
    MissionThermalSpec,
    compute_regime_dominance_map,
    run_mission_trade_study,
)

OUT_DIR = Path(__file__).resolve().parent
FIG_DIR = OUT_DIR / "figures"


def _plot_regime_maps(maps: dict[str, dict[str, object]], out_path: Path) -> None:
    code_map = {"BATTERY": 0, "THERMITE": 1, "FISSION_MRE": 2}
    colors = ["#4E79A7", "#E15759", "#59A14F"]
    cmap = ListedColormap(colors)
    titles = {
        "earth_imported": "A. Earth-Imported Al (20 wt%)\n80% local regolith leverage",
        "lander_scrap_al": "B. Repurposed Lander Al Scrap\nFinite local scrap supply",
        "daytime_mre_regenerated": "C. Daytime MRE Thermal Battery\nClosed-loop, 0 W_e at night",
    }

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.9), sharey=True)
    for ax, (origin, data) in zip(axes, maps.items()):
        p_grid = list(data["powers_W_th"])  # type: ignore[arg-type]
        d_grid = list(data["durations_h"])  # type: ignore[arg-type]
        winners = list(data["winners"])  # type: ignore[arg-type]
        masses = list(data["masses_kg"])  # type: ignore[arg-type]
        mat = np.array([[code_map[w] for w in row] for row in winners], dtype=int)

        ax.imshow(mat, aspect="auto", origin="lower", cmap=cmap, vmin=-0.5, vmax=2.5, alpha=0.88)
        for i in range(len(p_grid)):
            for j in range(len(d_grid)):
                w_key = winners[i][j]
                m_kg = masses[i][j][w_key]
                short = {"BATTERY": "Batt", "THERMITE": "Therm", "FISSION_MRE": "Fiss"}[w_key]
                ax.text(
                    j,
                    i,
                    f"{short}\n{m_kg:.0f} kg",
                    ha="center",
                    va="center",
                    color="white",
                    fontsize=7.5,
                    fontweight="bold",
                )

        ax.set_xticks(range(len(d_grid)))
        ax.set_xticklabels([f"{int(d)} h" for d in d_grid], fontsize=9)
        ax.set_xlabel("Night / Dark Duration", fontsize=10)
        ax.set_title(titles[origin], fontsize=10.5, fontweight="bold", pad=8)

    p_vals = list(maps["earth_imported"]["powers_W_th"])  # type: ignore[arg-type]
    axes[0].set_yticks(range(len(p_vals)))
    axes[0].set_yticklabels([f"{p/1000:.2g} kW" if p >= 1000 else f"{int(p)} W" for p in p_vals], fontsize=9)
    axes[0].set_ylabel("Thermal Demand (W_th / kW_th)", fontsize=10)

    legend_handles = [
        Patch(facecolor=colors[0], label="Li-ion Battery + Heater (short/low-energy)"),
        Patch(facecolor=colors[1], label="PHI-LUNA Thermite (Tier 3 recoverable, 0 night W_e)"),
        Patch(facecolor=colors[2], label="Fission / Continuous MRE-class (high continuous kW)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="lower center",
        ncol=3,
        frameon=True,
        fontsize=9.2,
        bbox_to_anchor=(0.5, -0.02),
    )
    fig.suptitle(
        "PHI-LUNA Screening Regime Map (Non-Nuclear vs Fission; RHU Excluded for Licensing/No-Turnoff)\n"
        "Apollo 11 + 20 wt% Al (200 Pa contained), 85% conversion, T_pinch = 400 K | Screening Model (TRL 2)",
        fontsize=11.5,
        fontweight="bold",
        y=1.01,
    )
    fig.tight_layout(rect=(0.0, 0.06, 1.0, 0.96))
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def _plot_vacuum_and_pareto(screen_data: dict[str, object], out_path: Path) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.0))

    # Left: Pressure sweep volatile gas fraction
    rows = screen_data["pressure_sweep_summary"]  # type: ignore[assignment]
    for label, fid, color, marker in (
        ("Apollo 11 + 20 wt% Al", "APOLLO_11_10084_HIGH_TI_MARE", "#4E79A7", "o"),
        ("JSC-1A (MacRobbie) + 20 wt% Mg", "JSC_1A_MACROBBIE_2025", "#E15759", "s"),
    ):
        sub = [r for r in rows if r["feedstock_id"] == fid]
        ps = [float(r["pressure_Pa"]) for r in sub]
        vgs = [100.0 * float(r["volatile_gas_mass_fraction"]) for r in sub]
        ax1.plot(ps, vgs, marker=marker, linewidth=2.2, markersize=7, color=color, label=label)
        for p, v in zip(ps, vgs):
            ax1.annotate(f"{v:.2f}%", (p, v), textcoords="offset points", xytext=(0, 8), ha="center", fontsize=8)
    ax1.set_xscale("log")
    ax1.set_xlabel("Chamber Pressure P_tot (Pa)", fontsize=10)
    ax1.set_ylabel("Equilibrium Volatile Gas Mass Fraction (wt%)", fontsize=10)
    ax1.set_title("A. Vacuum Volatilization Penalty (Thermodynamic Limit)", fontsize=10.5, fontweight="bold")
    ax1.grid(True, which="both", alpha=0.3)
    ax1.legend(fontsize=8.8)

    # Right: Pareto trade (recoverable Wh_th/kg_Earth_fuel vs theoretical reduced metal)
    pts = screen_data["points"]  # type: ignore[assignment]
    nom = [p for p in pts if (not p["is_simulant"] and p["stability_guardrail"] == "NOMINAL_CANDIDATE")]
    risk = [p for p in pts if p["stability_guardrail"] != "NOMINAL_CANDIDATE"]
    par = [p for p in nom if p["is_pareto_optimal"]]

    ax2.scatter(
        [p["tier3_recoverable_Wh_kg_earth_fuel"] for p in risk],
        [100.0 * p["theoretical_reduced_metal_kg_kg_batch"] for p in risk],
        c="#BAB0AC",
        marker="x",
        s=55,
        label="Risk-flagged (high-Mg explosion / T_ad<1400 K)",
    )
    ax2.scatter(
        [p["tier3_recoverable_Wh_kg_earth_fuel"] for p in nom],
        [100.0 * p["theoretical_reduced_metal_kg_kg_batch"] for p in nom],
        c="#4E79A7",
        marker="o",
        s=65,
        alpha=0.85,
        label="Nominal candidate (unseparated metal)",
    )
    par_sorted = sorted(par, key=lambda x: x["tier3_recoverable_Wh_kg_earth_fuel"])
    ax2.plot(
        [p["tier3_recoverable_Wh_kg_earth_fuel"] for p in par_sorted],
        [100.0 * p["theoretical_reduced_metal_kg_kg_batch"] for p in par_sorted],
        color="#E15759",
        linewidth=2.0,
        marker="D",
        markersize=7,
        label="Pareto frontier (authentic lunar)",
    )
    for p in par_sorted:
        short_f = p["feedstock_id"].replace("_HIGH_TI_MARE", "").replace("_LOW_TI_MARE", "").replace("MARE_ILMENITE_ENRICHED_60", "ILM-60")
        ax2.annotate(
            f"{short_f}\n{int(p['fuel_wt_pct'])}% {p['reducer']}",
            (p["tier3_recoverable_Wh_kg_earth_fuel"], 100.0 * p["theoretical_reduced_metal_kg_kg_batch"]),
            textcoords="offset points",
            xytext=(-18, -22) if p["fuel_wt_pct"] == 18.0 else (4, -18),
            fontsize=7.2,
        )
    ax2.set_xlim(right=1410)
    ax2.set_ylim(top=35.5)
    ax2.set_xlabel("Tier 3 Recoverable Heat per kg Fuel (Wh_th / kg_fuel)", fontsize=10)
    ax2.set_ylabel("Theoretical Reduced Metal (wt% batch; unseparated)", fontsize=10)
    ax2.set_title("B. Feedstock Screening & Pareto Frontier (200 Pa Contained)", fontsize=10.5, fontweight="bold")
    ax2.grid(True, alpha=0.3)
    ax2.legend(fontsize=7.8, loc="upper left")

    fig.suptitle(
        "PHI-LUNA Vacuum & Feedstock Differentiation Analysis (Stoichiometric Condensed Solver, TRL 2 Hardware)",
        fontsize=11.2,
        fontweight="bold",
        y=1.01,
    )
    fig.tight_layout()
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    nominal_mission = MissionThermalSpec(demand_W_th=500.0, duration_h=384.0, process_pinch_temperature_K=400.0)
    trade_rep = run_mission_trade_study(nominal_mission)
    screen_rep = run_feedstock_screening()

    regime_maps = {
        origin: compute_regime_dominance_map(fuel_origin=origin)  # type: ignore[arg-type]
        for origin in ("earth_imported", "lander_scrap_al", "daytime_mre_regenerated")
    }

    _plot_regime_maps(regime_maps, FIG_DIR / "regime_dominance_map.png")
    _plot_vacuum_and_pareto(screen_rep.model_dump(), FIG_DIR / "vacuum_penalty_and_pareto.png")

    payload = {
        "experiment_id": "LUNA_EXP_012_mission_trade_and_screening",
        "software_maturity": "VERIFIED_SCREENING_MODEL",
        "physical_hardware_trl": 2,
        "gate3_fitting_performed": False,
        "nominal_trade_500W_384h": trade_rep.model_dump(),
        "regime_maps": regime_maps,
        "screening": screen_rep.model_dump(),
    }
    (OUT_DIR / "results_summary.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print("=== LUNA-EXP-012: 500 W_th x 384 h Lunar Night (192 kWh_th) ===")
    print(
        f"Tier 1={trade_rep.tier1_theoretical_Wh_per_kg_batch:.1f} | "
        f"Tier 2={trade_rep.tier2_retained_Wh_per_kg_batch:.1f} | "
        f"Tier 3={trade_rep.tier3_recoverable_Wh_per_kg_batch:.1f} Wh_th/kg_batch"
    )
    for r in trade_rep.records:
        print(
            f"  {r.architecture_id:34s} | Earth={r.earth_delivered_mass_kg:6.1f} kg | "
            f"NightElec={r.nighttime_electrical_power_W_e:6.1f} W_e | "
            f"Wh/kg_Earth={r.effective_Wh_th_per_kg_earth:7.1f}"
        )
    print(f"Lowest mass (unconstrained): {trade_rep.lowest_mass_unconstrained_id}")
    print(f"Lowest mass (non-nuclear):   {trade_rep.lowest_mass_non_nuclear_id}")
    print(f"Pareto points ({len(screen_rep.pareto_points)}):")
    for p in screen_rep.pareto_points:
        print(
            f"  {p.feedstock_id:28s} {int(p.fuel_wt_pct):2d}% {p.reducer:2s} | "
            f"T_ad={p.equilibrium_temperature_K:6.1f} K | "
            f"Tier3={p.tier3_recoverable_Wh_kg_earth_fuel:6.1f} Wh/kg_fuel | "
            f"RedMetal={100*p.theoretical_reduced_metal_kg_kg_batch:4.1f} wt%"
        )


if __name__ == "__main__":
    main()
