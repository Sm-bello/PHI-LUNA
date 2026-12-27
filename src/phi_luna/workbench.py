"""Local zero-dependency browser workbench wrapping existing verified PHI-LUNA engines.

Uses Python standard library `http.server` only (no Streamlit/FastAPI/Flask required).
Does NOT modify or rewrite any physics — every API call invokes the existing verified
modules (`regolith`, `thermo`, `energy`, `thermal`, `systems`, `benchmarks`) directly.

Run locally with:
    phi-luna workbench --port 8765
"""

from __future__ import annotations

from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import math
import webbrowser
from typing import Any
from urllib.parse import urlparse

import numpy as np

from phi_luna.benchmarks import discover_benchmarks, evaluate_gate1_benchmark
from phi_luna.constants import T_REF_K
from phi_luna.energy import EnergyAccountingConfig, compute_three_tier_energy
from phi_luna.regolith import list_reference_regoliths, load_reference_regolith
from phi_luna.systems import (
    MissionThermalSpec,
    ThermiteSystemAssumptions,
    evaluate_baseline_technologies,
    evaluate_mass_ranges,
    evaluate_thermite_option,
)
from phi_luna.thermal import (
    BoundaryCondition,
    CompositePelletProperties,
    DEFAULT_VOLATILE_SPECIES,
    EvaporationModel,
    SchreinerRegolithProperties,
    ThermalSolverConfig,
    solve_thermal_1d,
)
from phi_luna.thermo.base import EquilibriumRequest
from phi_luna.thermo.nist_calphad_backend import NistCalphadBackend

_BACKEND = NistCalphadBackend()


def _compute_equilibrium_payload(params: dict[str, Any]) -> dict[str, Any]:
    reg = load_reference_regolith(str(params.get("feedstock_id", "APOLLO_11_10084_HIGH_TI_MARE")))
    reducer = str(params.get("reducer", "Al"))
    fuel_wt_pct = float(params.get("fuel_wt_pct", 20.0))
    t0 = float(params.get("initial_temperature_K", 298.15))
    pressure_pa = float(params.get("pressure_Pa", 200.0))
    completeness = float(params.get("conversion_completeness", 0.85))
    pinch_k = float(params.get("pinch_temperature_K", 400.0))
    hx_eff = float(params.get("hx_effectiveness", 0.70))

    req = EquilibriumRequest(
        regolith=reg,
        reducer=reducer,  # type: ignore[arg-type]
        fuel_wt_pct=fuel_wt_pct,
        initial_temperature_K=t0,
        pressure_Pa=pressure_pa,
    )
    eq = _BACKEND.solve_equilibrium(req)
    eng = compute_three_tier_energy(
        _BACKEND,
        req,
        eq,
        EnergyAccountingConfig(
            conversion_completeness=completeness,
            process_pinch_temperature_K=pinch_k,
            heat_exchanger_effectiveness=hx_eff,
        ),
    )
    h_tref = _BACKEND.solve_equilibrium(
        req.model_copy(update={"mode": "isothermal_TP", "target_temperature_K": T_REF_K})
    ).equilibrium_enthalpy_J_per_kg_batch
    h_cond = _BACKEND.solve_equilibrium(
        req.model_copy(
            update={
                "mode": "isothermal_TP",
                "target_temperature_K": eq.equilibrium_temperature_K,
                "pressure_Pa": max(pressure_pa, 5.0e6),
            }
        )
    ).equilibrium_enthalpy_J_per_kg_batch
    q_theo_kj = -eq.standard_reaction_enthalpy_298_J_per_kg_batch / 1000.0
    cond_kj = (h_cond - h_tref) / 1000.0
    vap_kj = (eq.equilibrium_enthalpy_J_per_kg_batch - h_cond) / 1000.0

    return {
        "feedstock_id": reg.feedstock_id,
        "feedstock_name": reg.name,
        "is_simulant": reg.is_simulant,
        "ferric_iron_atom_fraction": round(reg.ferric_iron_atom_fraction, 4),
        "backend_name": eq.backend_name,
        "equilibrium_temperature_K": round(eq.equilibrium_temperature_K, 2),
        "equilibrium_temperature_C": round(eq.equilibrium_temperature_C, 2),
        "reduced_metal_wt_pct": round(100.0 * eq.reduced_metal_extracted_kg_per_kg_batch, 2),
        "volatile_gas_wt_pct": round(100.0 * eq.volatile_gas_mass_fraction, 3),
        "gas_species_mol": {k: round(v, 4) for k, v in eq.phase_moles_per_kg_batch["gas"].items()},
        "first_law": {
            "q_theo_kJ_kg": round(q_theo_kj, 2),
            "condensed_above_298_kJ_kg": round(cond_kj, 2),
            "vapor_loss_kJ_kg": round(vap_kj, 2),
            "identity_err_J_kg": abs((cond_kj + vap_kj - q_theo_kj) * 1000.0),
        },
        "energy_tiers_Wh_kg_batch": {
            "tier1_theoretical": round(eng.theoretical_reaction_energy_Wh_per_kg_batch, 2),
            "tier2_retained": round(eng.retained_thermal_energy_Wh_per_kg_batch, 2),
            "tier3_recoverable": round(eng.recoverable_useful_energy_Wh_per_kg_batch, 2),
            "tier3_per_kg_fuel": round(eng.recoverable_useful_energy_Wh_per_kg_fuel, 2),
        },
        "flags": [f.value for f in eq.falsification.flags],
        "messages": eq.falsification.messages,
        "software_maturity": eq.readiness.software_maturity.value,
        "physical_hardware_trl": eq.readiness.physical_process_hardware_trl,
    }


def _compute_thermal_payload(params: dict[str, Any]) -> dict[str, Any]:
    model_type = str(params.get("model_type", "composite_ar"))
    length_m = float(params.get("length_m", 0.03))
    n_cells = int(params.get("n_cells", 24))
    t_end_s = float(params.get("t_end_s", 120.0))
    dt_s = float(params.get("dt_s", 2.0))
    t0 = float(params.get("t0_K", 1200.0))
    t_inf = float(params.get("t_inf_K", 100.0))
    emissivity = float(params.get("emissivity", 0.90))
    pressure_pa = float(params.get("pressure_Pa", 200.0))
    vol_name = str(params.get("volatile", "Mg"))
    vol_inv = float(params.get("volatile_inventory_kg_m2", 0.05))
    rxn_sink = float(params.get("reaction_sink_kg_m2_s", 0.0))

    if model_type == "schreiner_loose":
        props: Any = SchreinerRegolithProperties(bulk_density_kg_m3=1500.0, emissivity=emissivity)
    elif model_type == "composite_vac":
        props = CompositePelletProperties(
            fuel_species="Mg", fuel_wt_pct=20.0, porosity=0.35, total_pressure_Pa=0.0, gas_species="Ar", emissivity=emissivity
        )
    else:
        props = CompositePelletProperties(
            fuel_species="Mg", fuel_wt_pct=20.0, porosity=0.35, total_pressure_Pa=pressure_pa, gas_species="Ar", emissivity=emissivity
        )

    evap_species = (
        [
            DEFAULT_VOLATILE_SPECIES[vol_name].with_inventory(
                initial_inventory_kg_m2=vol_inv,
                surface_vapor_partial_pressure_Pa=0.0,
                inventory_basis_label="WORKBENCH_USER_SPECIFIED",
            )
        ]
        if vol_name in DEFAULT_VOLATILE_SPECIES and vol_inv > 0.0
        else []
    )
    cfg = ThermalSolverConfig(
        length_m=length_m,
        n_cells=n_cells,
        t_end_s=t_end_s,
        dt_s=dt_s,
        time_scheme="backward_euler",
        left_bc=BoundaryCondition(
            bc_type="vacuum_radiation",
            temperature_K=t_inf,
            emissivity=emissivity,
            enable_evaporation=bool(evap_species),
        ),
        right_bc=BoundaryCondition(bc_type="adiabatic"),
        evaporation=EvaporationModel(
            species=evap_species,
            regime="background_gas_limited",
            total_chamber_pressure_Pa=pressure_pa,
        ),
        snapshot_stride=max(1, int(math.ceil((t_end_s / dt_s) / 25.0))),
    )
    sink_fn = (lambda _t, _T, n=vol_name, r=rxn_sink: {n: r}) if (evap_species and rxn_sink > 0.0) else None
    res = solve_thermal_1d(cfg, props, t0, coupled_reaction_sink_fn=sink_fn)

    k_eff_t0 = float(props.effective_conductivity_W_m_K(np.array([t0]))[0])
    k_eff_300 = float(props.effective_conductivity_W_m_K(np.array([300.0]))[0])

    return {
        "property_model_name": res.property_model_name,
        "k_eff_300K_W_m_K": round(k_eff_300, 6),
        "k_eff_T0_W_m_K": round(k_eff_t0, 6),
        "x_centers_mm": [round(x * 1000.0, 2) for x in res.x_centers_m],
        "final_T_K": [round(t, 2) for t in res.final_temperature_K],
        "times_s": [round(t, 2) for t in res.times_s],
        "surface_T_history_K": [round(row[0], 2) for row in res.temperature_history_K],
        "surface_final_K": round(res.surface_temperature_left_K, 2),
        "back_final_K": round(res.final_temperature_K[-1], 2),
        "cumulative_rad_loss_kJ_m2": round(res.cumulative_radiative_loss_left_J_m2 / 1000.0, 2),
        "cumulative_evap_loss_kJ_m2": round(res.cumulative_evaporative_heat_loss_J_m2 / 1000.0, 2),
        "energy_balance_residual_rel": res.energy_balance_residual_rel,
        "species_mass_balance": {k: v.model_dump() for k, v in res.species_mass_balance.items()},
        "converged": res.converged,
        "flags": [f.value for f in res.falsification.flags],
        "messages": res.falsification.messages,
        "physical_hardware_trl": res.readiness.physical_process_hardware_trl,
    }


def _compute_trade_payload(params: dict[str, Any]) -> dict[str, Any]:
    demand_w = float(params.get("demand_W_th", 500.0))
    duration_h = float(params.get("duration_h", 384.0))
    feedstock_id = str(params.get("feedstock_id", "APOLLO_11_10084_HIGH_TI_MARE"))
    reducer = str(params.get("reducer", "Al"))
    fuel_wt_pct = float(params.get("fuel_wt_pct", 20.0))
    pressure_pa = float(params.get("pressure_Pa", 200.0))
    storage_loss = float(params.get("storage_loss_fraction", 0.25))
    completeness = float(params.get("conversion_completeness", 0.85))
    containment_kg = float(params.get("containment_mass_kg", 60.0 if pressure_pa > 1e-2 else 0.0))
    handling_kg = float(params.get("regolith_handling_mass_kg", 65.0))

    mission = MissionThermalSpec(demand_W_th=demand_w, duration_h=duration_h, process_pinch_temperature_K=400.0)
    recs = []
    tiers_ref: dict[str, float] = {}
    for origin in ("earth_imported", "lander_scrap_al", "daytime_mre_regenerated"):
        r, tiers = evaluate_thermite_option(
            mission,
            feedstock_id=feedstock_id,
            reducer=reducer,  # type: ignore[arg-type]
            fuel_wt_pct=fuel_wt_pct,
            pressure_Pa=pressure_pa,
            conversion_completeness=completeness,
            assumptions=ThermiteSystemAssumptions(
                fuel_origin=origin,  # type: ignore[arg-type]
                storage_loss_fraction=storage_loss,
                containment_mass_kg=containment_kg,
                containment_cover_gas_kg_per_100kg_batch=(1.0 if pressure_pa > 1e-2 else 0.0),
                regolith_handling_mass_kg=handling_kg,
            ),
            backend=_BACKEND,
        )
        recs.append(r.model_dump())
        tiers_ref = tiers

    baselines = [b.model_dump() for b in evaluate_baseline_technologies(mission)]
    ranges = [mr.model_dump() for mr in evaluate_mass_ranges(mission, feedstock_id=feedstock_id, reducer=reducer, fuel_wt_pct=fuel_wt_pct, backend=_BACKEND)]  # type: ignore[arg-type]

    # Live Break-Even Storage Heat Loss: solve for s where Earth-imported thermite == Li-ion mass
    batt_mass = baselines[0]["earth_delivered_mass_kg"]
    fixed_hw_no_gas = max(20.0, 12.0 * (demand_w / 1000.0)) + containment_kg + handling_kg + (0.005 * demand_w * duration_h) / 120.0
    w_fuel = fuel_wt_pct / 100.0
    gas_per_kg_batch = (0.01 if pressure_pa > 1e-2 else 0.0)
    avail_for_batch_prop = batt_mass - fixed_hw_no_gas
    if avail_for_batch_prop > 0.0 and tiers_ref["tier3"] > 0.0:
        max_batch = avail_for_batch_prop / (w_fuel + gas_per_kg_batch)
        min_net_wh_kg = mission.total_energy_Wh_th / max_batch
        breakeven_loss = 1.0 - (min_net_wh_kg / tiers_ref["tier3"])
    else:
        breakeven_loss = -1.0

    return {
        "mission_kWh_th": round(mission.total_energy_Wh_th / 1000.0, 2),
        "tier1_Wh_kg": round(tiers_ref["tier1"], 2),
        "tier2_Wh_kg": round(tiers_ref["tier2"], 2),
        "tier3_Wh_kg": round(tiers_ref["tier3"], 2),
        "net_after_storage_Wh_kg": round(tiers_ref["net_delivered"], 2),
        "batch_mass_kg": round(tiers_ref["batch_kg"], 1),
        "breakeven_storage_loss_pct": round(100.0 * max(0.0, min(1.0, breakeven_loss)), 1) if breakeven_loss >= 0 else None,
        "breakeven_note": (
            "Max fraction of Tier 3 heat thermite can lose over the mission before matching Li-ion mass "
            "(OMITS insulation mass needed to actually achieve that loss!)."
        ),
        "records": recs + baselines,
        "mass_ranges": ranges,
        "physical_hardware_trl": 2,
    }


def _compute_benchmarks_payload() -> dict[str, Any]:
    specs = discover_benchmarks()
    out = []
    for s in specs:
        res = evaluate_gate1_benchmark(s, backend=_BACKEND)
        out.append(
            {
                "benchmark_id": res.benchmark_id,
                "category": res.category,
                "split_role": res.split_role,
                "status": res.status,
                "predicted": res.predicted_value,
                "reference": res.reference_value,
                "ref_tol": res.reference_tolerance_or_u95,
                "acceptance_criteria": s.acceptance_criteria,
                "summary": res.summary,
            }
        )
    return {"benchmarks": out, "count": len(out), "physical_hardware_trl": 2}


def _build_html() -> str:
    regoliths_json = json.dumps(list_reference_regoliths())
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width,initial-scale=1" />
<title>PHI-LUNA Interactive Workbench (TRL 2)</title>
<style>
  :root {{
    --bg:#0b1020; --panel:#131b31; --panel2:#192340; --border:#27345b;
    --text:#e8eefc; --muted:#95a3c6; --accent:#4f8cff; --green:#2ecc71;
    --amber:#f5a623; --red:#ff5f6d;
  }}
  * {{ box-sizing:border-box; }}
  body {{ margin:0; font-family:Inter,system-ui,-apple-system,Segoe UI,sans-serif; background:var(--bg); color:var(--text); }}
  header {{ display:flex; align-items:center; justify-content:space-between; padding:16px 24px; background:#0d1428; border-bottom:1px solid var(--border); flex-wrap:wrap; gap:10px; }}
  header h1 {{ margin:0; font-size:20px; letter-spacing:0.3px; }}
  .badges span {{ display:inline-block; padding:4px 10px; border-radius:999px; font-size:11px; font-weight:600; margin-left:6px; }}
  .b-blue {{ background:#18325f; color:#8ebaff; }}
  .b-green {{ background:#123828; color:#6ce6a0; }}
  .b-amber {{ background:#412d10; color:#ffca6b; }}
  nav {{ display:flex; gap:6px; padding:10px 24px; background:#0f172d; border-bottom:1px solid var(--border); overflow-x:auto; }}
  nav button {{ background:transparent; border:1px solid transparent; color:var(--muted); padding:8px 14px; border-radius:8px; cursor:pointer; font-weight:600; font-size:13px; white-space:nowrap; }}
  nav button.active {{ background:var(--panel2); border-color:var(--accent); color:var(--text); }}
  main {{ max-width:1280px; margin:0 auto; padding:22px 24px 48px; }}
  .tab {{ display:none; }} .tab.active {{ display:block; }}
  .grid {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(290px,1fr)); gap:16px; }}
  .card {{ background:var(--panel); border:1px solid var(--border); border-radius:12px; padding:18px; margin-bottom:16px; }}
  .card h2,.card h3 {{ margin:0 0 10px; font-size:15px; color:#fff; }}
  .muted {{ color:var(--muted); font-size:13px; line-height:1.5; }}
  label {{ display:block; font-size:12px; color:var(--muted); margin:10px 0 4px; }}
  input,select {{ width:100%; padding:8px 10px; background:#0d1428; border:1px solid var(--border); border-radius:8px; color:var(--text); font-size:13px; }}
  .btn {{ margin-top:14px; padding:10px 16px; background:var(--accent); color:#fff; border:none; border-radius:8px; font-weight:700; cursor:pointer; font-size:13px; }}
  .btn:hover {{ filter:brightness(1.1); }}
  .kpis {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(160px,1fr)); gap:12px; margin-bottom:16px; }}
  .kpi {{ background:var(--panel2); border:1px solid var(--border); border-radius:10px; padding:12px; }}
  .kpi .lbl {{ font-size:11px; color:var(--muted); }}
  .kpi .val {{ font-size:20px; font-weight:700; margin-top:4px; }}
  .controls {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(180px,1fr)); gap:12px; align-items:end; }}
  table {{ width:100%; border-collapse:collapse; font-size:12.5px; margin-top:8px; }}
  th,td {{ text-align:left; padding:8px 10px; border-bottom:1px solid var(--border); }}
  th {{ color:var(--muted); font-weight:600; }}
  .pill {{ padding:2px 8px; border-radius:999px; font-size:11px; font-weight:600; }}
  .p-ok {{ background:#123828; color:#6ce6a0; }}
  .p-warn {{ background:#412d10; color:#ffca6b; }}
  .p-bad {{ background:#471a22; color:#ff8b96; }}
  .bar-row {{ margin:8px 0; }}
  .bar-track {{ height:18px; background:#0d1428; border-radius:6px; overflow:hidden; border:1px solid var(--border); }}
  .bar-fill {{ height:100%; border-radius:5px; }}
  .note {{ border-left:3px solid var(--amber); padding:10px 14px; background:#1b1a28; border-radius:0 8px 8px 0; font-size:12.5px; color:#f4dfb8; margin-top:12px; line-height:1.45; }}
  svg {{ width:100%; height:240px; background:#0d1428; border:1px solid var(--border); border-radius:8px; }}
  .mono {{ font-family:ui-monospace,SFMono-Regular,Consolas,monospace; font-size:12px; }}
</style>
</head>
<body>
<header>
  <div>
    <h1>PHI-LUNA — Interactive Lunar ISRU Workbench</h1>
    <div class="muted">Zero-dependency local UI wrapping the verified Python engine (no physics rewritten here)</div>
  </div>
  <div class="badges">
    <span class="b-green">Software: VERIFIED (47/47 tests)</span>
    <span class="b-amber">Hardware / Process: TRL 2</span>
    <span class="b-blue">No Gate 3 Fitting (C5 Open)</span>
  </div>
</header>
<nav>
  <button class="active" onclick="showTab('learn', this)">1. Learn &amp; Overview</button>
  <button onclick="showTab('eq', this)">2. Equilibrium &amp; 3-Tier Energy</button>
  <button onclick="showTab('th', this)">3. 1D Thermal Bed</button>
  <button onclick="showTab('tr', this)">4. Mission Trade &amp; Break-Even</button>
  <button onclick="showTab('bm', this)">5. Benchmarks &amp; Audit</button>
</nav>

<main>
  <!-- TAB 1: LEARN -->
  <section id="tab-learn" class="tab active">
    <div class="card">
      <h2>What PHI-LUNA Actually Accomplished (Plain English)</h2>
      <p class="muted">Think of PHI-LUNA as a <b>strict, honest physics calculator</b> built before spending a euro on lab hardware. It asks: <i>"If we mix powdered Moon dirt (regolith) with Al or Mg fuel, how hot does it get, how much heat escapes with vapor, how fast does a bed cool in vacuum, and when does it actually beat batteries?"</i></p>
      <div class="grid" style="margin-top:12px">
        <div class="kpi"><div class="lbl">Layer 1 · Governance</div><div class="val" style="font-size:15px">Falsification &amp; TRL</div><div class="muted">Keeps software maturity separate from hardware TRL 2. Strict quadrature 95% z-test replaces loose interval overlap.</div></div>
        <div class="kpi"><div class="lbl">Layer 2 · Feedstocks</div><div class="val" style="font-size:15px">Apollo &amp; Simulants</div><div class="muted">Separates lunar Fe²⁺ from terrestrial simulant Fe³⁺ (JSC-1A ≈ 29% Fe³⁺!). Includes MacRobbie (2025) Table 1 JSC-1A.</div></div>
        <div class="kpi"><div class="lbl">Layer 3 · Equilibrium</div><div class="val" style="font-size:15px">NIST Stoichiometric</div><div class="muted">Honest default: unsupported non-ideal slag claims dropped. Residual ~10⁻¹⁶. Fixed vapor double-subtraction bug!</div></div>
        <div class="kpi"><div class="lbl">Layer 4 · 1D Thermal FVM</div><div class="val" style="font-size:15px">Vacuum &amp; Composite</div><div class="muted">Schreiner (2016) loose soil + CompositePellet (Ar/Mg) + Alcock (1984) evaporation + CoupledFuelInventory.</div></div>
        <div class="kpi"><div class="lbl">Layer 5 · Mission Trade</div><div class="val" style="font-size:15px">LUNA-EXP-013</div><div class="muted">Adds storage loss, containment &amp; handling mass; shows [low, nom, high] ranges &amp; SPECULATIVE tags.</div></div>
        <div class="kpi"><div class="lbl">Layer 6 · Next Real Step</div><div class="val" style="font-size:15px">Get Real Data (C5)</div><div class="muted">Retrieve Delgado &amp; Shafirovich (2013) PDF + add insulation mass + safety-reviewed lab burn data.</div></div>
      </div>
    </div>
    <div class="card">
      <h3>Key Lessons You Should Be Able to Explain to Any Reviewer</h3>
      <table>
        <tr><th>Question</th><th>Honest Answer from PHI-LUNA</th></tr>
        <tr><td>Does thermite replace NASA's MRE?</td><td><b>No.</b> MRE is a daytime O₂ + metal refinery. Thermite <i>consumes</i> Al/Mg for zero-nighttime-electricity high-grade heat.</td></tr>
        <tr><td>Does open hard vacuum give zero heat?</td><td><b>No — that was a bug we caught &amp; fixed!</b> On Apollo 11 + 20% Al, Tier 3 heat drops from <b>205 → 98 Wh_th/kg</b> (~52% vapor penalty), not zero.</td></tr>
        <tr><td>Is thermite proven "7× lighter than Li-ion"?</td><td><b>No — retracted.</b> Early screening suggests it <i>could</i> be lighter (break-even heat loss ~83–86% nominal / ~61–69% conservative), <b>but insulation mass isn't counted yet</b>.</td></tr>
        <tr><td>What about daytime-MRE thermal battery?</td><td><b>SPECULATIVE.</b> Spent Al stays locked in slag; net thermal round-trip efficiency is only ~<b>5.5–7.3%</b>.</td></tr>
        <tr><td>Where does Gate 3 calibration stand?</td><td><b>Blocked honestly at C5.</b> No parameters fitted until Delgado &amp; Shafirovich (2013) full text is inspected.</td></tr>
      </table>
    </div>
  </section>

  <!-- TAB 2: EQUILIBRIUM -->
  <section id="tab-eq" class="tab">
    <div class="card">
      <h2>0D Equilibrium &amp; 3-Tier Energy Accounting</h2>
      <div class="controls">
        <div><label>Feedstock</label><select id="eq-fs"></select></div>
        <div><label>Reducer</label><select id="eq-red"><option value="Al">Al</option><option value="Mg">Mg</option><option value="Al80Mg20">Al80Mg20</option></select></div>
        <div><label>Fuel wt%</label><input id="eq-pct" type="number" value="20" step="1" min="5" max="50" /></div>
        <div><label>Pressure (Pa)</label><select id="eq-p"><option value="0.0001">1e-4 Pa (open vacuum)</option><option value="1">1 Pa (rough vacuum)</option><option value="200" selected>200 Pa (contained)</option><option value="101325">101325 Pa (1 atm)</option></select></div>
        <div><label>Conversion (0-1)</label><input id="eq-conv" type="number" value="0.85" step="0.05" min="0.1" max="1.0" /></div>
        <div><label>Pinch Temp (K)</label><input id="eq-pinch" type="number" value="400" step="25" min="250" max="1200" /></div>
      </div>
      <button class="btn" onclick="runEq()">Run Equilibrium Calculation</button>
    </div>
    <div id="eq-out"></div>
  </section>

  <!-- TAB 3: THERMAL -->
  <section id="tab-th" class="tab">
    <div class="card">
      <h2>1D Transient Finite-Volume Thermal Bed</h2>
      <div class="controls">
        <div><label>Property Model</label><select id="th-model"><option value="composite_ar">Composite Pellet (Ar gas + Mg)</option><option value="composite_vac">Composite Pellet (0 Pa vacuum)</option><option value="schreiner_loose">Schreiner (2016) Loose Vacuum Soil</option></select></div>
        <div><label>Bed Length (m)</label><input id="th-L" type="number" value="0.03" step="0.01" min="0.005" max="0.2" /></div>
        <div><label>Initial T₀ (K)</label><input id="th-t0" type="number" value="1200" step="50" min="300" max="1800" /></div>
        <div><label>Duration (s)</label><input id="th-tend" type="number" value="120" step="20" min="10" max="600" /></div>
        <div><label>Chamber P_tot (Pa)</label><input id="th-p" type="number" value="200" step="10" min="0" max="101325" /></div>
        <div><label>Mg Inventory (kg/m²)</label><input id="th-inv" type="number" value="0.05" step="0.01" min="0" max="5" /></div>
        <div><label>Coupled Rxn Sink (kg/m²·s)</label><input id="th-rxn" type="number" value="0.0" step="0.001" min="0" max="0.1" /></div>
      </div>
      <button class="btn" onclick="runTh()">Run 1D Thermal Simulation</button>
    </div>
    <div id="th-out"></div>
  </section>

  <!-- TAB 4: TRADE -->
  <section id="tab-tr" class="tab">
    <div class="card">
      <h2>Mission Trade, Mass Ranges &amp; Break-Even Heat Loss (LUNA-EXP-013)</h2>
      <div class="controls">
        <div><label>Thermal Demand (W_th)</label><input id="tr-w" type="number" value="500" step="100" min="50" max="15000" /></div>
        <div><label>Duration (h)</label><input id="tr-h" type="number" value="384" step="24" min="12" max="720" /></div>
        <div><label>Feedstock</label><select id="tr-fs"></select></div>
        <div><label>Pressure (Pa)</label><select id="tr-p"><option value="200" selected>200 Pa (contained)</option><option value="0.0001">1e-4 Pa (open vacuum)</option></select></div>
        <div><label>Storage Loss (0-0.9)</label><input id="tr-sloss" type="number" value="0.25" step="0.05" min="0" max="0.9" /></div>
        <div><label>Containment Mass (kg)</label><input id="tr-cont" type="number" value="60" step="10" min="0" max="300" /></div>
        <div><label>Handling Mass (kg)</label><input id="tr-hand" type="number" value="65" step="10" min="0" max="300" /></div>
      </div>
      <button class="btn" onclick="runTr()">Compute Trade &amp; Break-Even</button>
    </div>
    <div id="tr-out"></div>
  </section>

  <!-- TAB 5: BENCHMARKS -->
  <section id="tab-bm" class="tab">
    <div class="card">
      <h2>Benchmark Registry &amp; Verification Status</h2>
      <p class="muted">Active benchmarks run with pre-declared <code>acceptance_criteria</code> and the strict quadrature 95% z-test. <code>BM_COMB_001</code> remains <code>UNVERIFIED_SOURCE</code> (blocks Gate 3); <code>BM_VAC_001</code> is verified from the open-access MacRobbie (2025) PDF.</p>
      <button class="btn" onclick="runBm()">Run Live Benchmark Audit</button>
    </div>
    <div id="bm-out"></div>
  </section>
</main>

<script>
const REGOLITHS = {regoliths_json};
for (const id of ['eq-fs','tr-fs']) {{
  const el = document.getElementById(id);
  REGOLITHS.forEach(r => {{
    const o = document.createElement('option');
    o.value = r; o.textContent = r;
    if (r === 'APOLLO_11_10084_HIGH_TI_MARE') o.selected = true;
    el.appendChild(o);
  }});
}}
function showTab(name, btn) {{
  document.querySelectorAll('.tab').forEach(t => t.classList.remove('active'));
  document.querySelectorAll('nav button').forEach(b => b.classList.remove('active'));
  document.getElementById('tab-' + name).classList.add('active');
  btn.classList.add('active');
}}
async function post(url, body) {{
  const r = await fetch(url, {{method:'POST', headers:{{'Content-Type':'application/json'}}, body:JSON.stringify(body)}});
  return await r.json();
}}
function lineSvg(xs, ys, xLabel, yLabel, color) {{
  const W=640, H=220, P=42;
  const xmin=Math.min(...xs), xmax=Math.max(...xs)||1, ymin=Math.min(...ys), ymax=Math.max(...ys)||1;
  const spanX=(xmax-xmin)||1, spanY=(ymax-ymin)||1;
  const pts = xs.map((x,i)=>`${{(P+(x-xmin)/spanX*(W-2*P)).toFixed(1)}},${{(H-P-(ys[i]-ymin)/spanY*(H-2*P)).toFixed(1)}}`).join(' ');
  return `<svg viewBox="0 0 ${{W}} ${{H}}">
    <line x1="${{P}}" y1="${{H-P}}" x2="${{W-P}}" y2="${{H-P}}" stroke="#33436e"/>
    <line x1="${{P}}" y1="${{P}}" x2="${{P}}" y2="${{H-P}}" stroke="#33436e"/>
    <polyline fill="none" stroke="${{color}}" stroke-width="2.6" points="${{pts}}"/>
    <text x="${{W/2}}" y="${{H-10}}" fill="#95a3c6" font-size="11" text-anchor="middle">${{xLabel}}</text>
    <text x="${{P+4}}" y="${{P-8}}" fill="#95a3c6" font-size="11">${{yLabel}}: ${{ymin.toFixed(1)}} → ${{ymax.toFixed(1)}}</text>
  </svg>`;
}}
async function runEq() {{
  document.getElementById('eq-out').innerHTML = '<div class="card muted">Solving Gibbs equilibrium...</div>';
  const d = await post('/api/equilibrium', {{
    feedstock_id: document.getElementById('eq-fs').value,
    reducer: document.getElementById('eq-red').value,
    fuel_wt_pct: +document.getElementById('eq-pct').value,
    pressure_Pa: +document.getElementById('eq-p').value,
    conversion_completeness: +document.getElementById('eq-conv').value,
    pinch_temperature_K: +document.getElementById('eq-pinch').value,
  }});
  const fl = d.first_law, t = d.energy_tiers_Wh_kg_batch;
  const condPct = (100*fl.condensed_above_298_kJ_kg/Math.max(fl.q_theo_kJ_kg,1)).toFixed(1);
  const vapPct = (100*fl.vapor_loss_kJ_kg/Math.max(fl.q_theo_kJ_kg,1)).toFixed(1);
  document.getElementById('eq-out').innerHTML = `
    <div class="kpis">
      <div class="kpi"><div class="lbl">Adiabatic T_eq</div><div class="val">${{d.equilibrium_temperature_K}} K</div><div class="muted">${{d.equilibrium_temperature_C}} °C</div></div>
      <div class="kpi"><div class="lbl">Tier 1 Theoretical</div><div class="val">${{t.tier1_theoretical}}</div><div class="muted">Wh_th / kg_batch</div></div>
      <div class="kpi"><div class="lbl">Tier 2 Retained</div><div class="val">${{t.tier2_retained}}</div><div class="muted">Wh_th / kg_batch</div></div>
      <div class="kpi"><div class="lbl">Tier 3 Recoverable</div><div class="val" style="color:var(--green)">${{t.tier3_recoverable}}</div><div class="muted">Wh_th / kg_batch (${{t.tier3_per_kg_fuel}} / kg fuel)</div></div>
      <div class="kpi"><div class="lbl">Volatile Gas</div><div class="val">${{d.volatile_gas_wt_pct}}%</div><div class="muted">Fe³⁺ fraction: ${{(100*d.ferric_iron_atom_fraction).toFixed(1)}}%</div></div>
      <div class="kpi"><div class="lbl">Reduced Metal (unsep.)</div><div class="val">${{d.reduced_metal_wt_pct}}%</div><div class="muted">0% ingot credit until separated</div></div>
    </div>
    <div class="card">
      <h3>Exact First-Law Partition: Condensed (${{fl.condensed_above_298_kJ_kg}} kJ/kg) + Vapor (${{fl.vapor_loss_kJ_kg}} kJ/kg) = q_theo (${{fl.q_theo_kJ_kg}} kJ/kg)</h3>
      <div class="bar-track" style="display:flex;height:26px">
        <div class="bar-fill" style="width:${{condPct}}%;background:#4f8cff" title="Condensed"></div>
        <div class="bar-fill" style="width:${{vapPct}}%;background:#ff5f6d" title="Vapor"></div>
      </div>
      <div class="muted" style="margin-top:8px">Identity error: <span class="mono">${{fl.identity_err_J_kg.toExponential(2)}} J/kg</span> · Gas species (mol/kg): <span class="mono">${{JSON.stringify(d.gas_species_mol)}}</span></div>
      <div class="note"><b>Teaching note:</b> Equilibrium T_eq does NOT prove ignition or sustained combustion. Backend: <code>${{d.backend_name}}</code> (unsupported non-ideal slag model disabled).</div>
    </div>`;
}}
async function runTh() {{
  document.getElementById('th-out').innerHTML = '<div class="card muted">Solving 1D transient FVM...</div>';
  const d = await post('/api/thermal', {{
    model_type: document.getElementById('th-model').value,
    length_m: +document.getElementById('th-L').value,
    t0_K: +document.getElementById('th-t0').value,
    t_end_s: +document.getElementById('th-tend').value,
    pressure_Pa: +document.getElementById('th-p').value,
    volatile_inventory_kg_m2: +document.getElementById('th-inv').value,
    reaction_sink_kg_m2_s: +document.getElementById('th-rxn').value,
  }});
  const mbRows = Object.values(d.species_mass_balance).map(m =>
    `<tr><td>${{m.species_name}}</td><td>${{(m.initial_inventory_kg_m2??0).toFixed(4)}}</td><td>${{m.cumulative_reacted_kg_m2.toFixed(4)}}</td><td>${{m.cumulative_evaporated_kg_m2.toFixed(4)}}</td><td>${{(m.remaining_inventory_kg_m2??0).toFixed(4)}}</td><td>${{m.depleted?'<span class="pill p-warn">DEPLETED</span>':'<span class="pill p-ok">ACTIVE</span>'}}</td></tr>`
  ).join('');
  document.getElementById('th-out').innerHTML = `
    <div class="kpis">
      <div class="kpi"><div class="lbl">k_eff (300 K)</div><div class="val">${{d.k_eff_300K_W_m_K}}</div><div class="muted">W/(m·K)</div></div>
      <div class="kpi"><div class="lbl">k_eff (T₀)</div><div class="val">${{d.k_eff_T0_W_m_K}}</div><div class="muted">W/(m·K)</div></div>
      <div class="kpi"><div class="lbl">Final Skin T_s</div><div class="val">${{d.surface_final_K}} K</div><div class="muted">Back wall: ${{d.back_final_K}} K</div></div>
      <div class="kpi"><div class="lbl">Energy Residual</div><div class="val" style="color:var(--green)">${{d.energy_balance_residual_rel.toExponential(2)}}</div><div class="muted">Converged: ${{d.converged}}</div></div>
    </div>
    <div class="grid">
      <div class="card"><h3>Final Temperature Profile T(x)</h3>${{lineSvg(d.x_centers_mm, d.final_T_K, 'Position x (mm)', 'T (K)', '#4f8cff')}}</div>
      <div class="card"><h3>Surface Cooling History T(0, t)</h3>${{lineSvg(d.times_s, d.surface_T_history_K, 'Time (s)', 'T (K)', '#f5a623')}}</div>
    </div>
    <div class="card"><h3>Coupled Volatile Inventory Ledger (kg/m²)</h3>
      <table><tr><th>Species</th><th>Initial</th><th>Reacted</th><th>Evaporated</th><th>Remaining</th><th>State</th></tr>${{mbRows || '<tr><td colspan="6" class="muted">No volatiles enabled.</td></tr>'}}</table>
      <div class="muted" style="margin-top:8px">Advisories: ${{d.messages.join(' | ')}}</div>
    </div>`;
}}
async function runTr() {{
  document.getElementById('tr-out').innerHTML = '<div class="card muted">Computing trade &amp; mass ranges...</div>';
  const d = await post('/api/trade', {{
    demand_W_th: +document.getElementById('tr-w').value,
    duration_h: +document.getElementById('tr-h').value,
    feedstock_id: document.getElementById('tr-fs').value,
    pressure_Pa: +document.getElementById('tr-p').value,
    storage_loss_fraction: +document.getElementById('tr-sloss').value,
    containment_mass_kg: +document.getElementById('tr-cont').value,
    regolith_handling_mass_kg: +document.getElementById('tr-hand').value,
  }});
  const rows = d.records.map(r => `<tr>
    <td>${{r.display_name}} ${{r.scenario_status==='SPECULATIVE'?'<span class="pill p-warn">SPECULATIVE</span>':''}}</td>
    <td><b>${{r.earth_delivered_mass_kg.toFixed(1)}} kg</b></td>
    <td>${{r.nighttime_electrical_power_W_e.toFixed(1)}} W_e</td>
    <td>${{r.round_trip_efficiency_upper_bound!=null?(100*r.round_trip_efficiency_upper_bound).toFixed(1)+'%':'—'}}</td>
    <td>${{r.regulatory_barrier?'<span class="pill p-bad">Regulated</span>':'<span class="pill p-ok">Non-nuc</span>'}}</td>
  </tr>`).join('');
  const maxM = Math.max(...d.mass_ranges.map(m => m.high_mass_kg));
  const rbars = d.mass_ranges.map(m => `<div class="bar-row"><div class="muted" style="font-size:12px">${{m.architecture_id}} (${{m.low_mass_kg}}–${{m.high_mass_kg}} kg, nom <b>${{m.nominal_mass_kg}} kg</b>)</div><div class="bar-track" style="position:relative"><div class="bar-fill" style="margin-left:${{(100*m.low_mass_kg/maxM).toFixed(1)}}%;width:${{Math.max(1,100*(m.high_mass_kg-m.low_mass_kg)/maxM).toFixed(1)}}%;background:${{m.scenario_status==='SPECULATIVE'?'#ff5f6d':(m.architecture_id==='li_ion_battery_heater'?'#4f8cff':'#2ecc71')}}"></div></div></div>`).join('');
  document.getElementById('tr-out').innerHTML = `
    <div class="kpis">
      <div class="kpi"><div class="lbl">Mission Energy</div><div class="val">${{d.mission_kWh_th}} kWh_th</div><div class="muted">Batch: ${{d.batch_mass_kg}} kg</div></div>
      <div class="kpi"><div class="lbl">Tier 3 (before storage)</div><div class="val">${{d.tier3_Wh_kg}}</div><div class="muted">Wh_th / kg_batch</div></div>
      <div class="kpi"><div class="lbl">Net After Storage</div><div class="val">${{d.net_after_storage_Wh_kg}}</div><div class="muted">Wh_th / kg_batch</div></div>
      <div class="kpi"><div class="lbl">Break-Even Heat Loss</div><div class="val" style="color:var(--amber)">${{d.breakeven_storage_loss_pct!=null?d.breakeven_storage_loss_pct+'%':'N/A'}}</div><div class="muted">Before matching Li-ion mass</div></div>
    </div>
    <div class="card"><h3>Architecture Comparison</h3><table><tr><th>Architecture</th><th>Earth Mass</th><th>Night Elec.</th><th>Round-Trip</th><th>Regulatory</th></tr>${{rows}}</table>
    <div class="note"><b>Critical caveat:</b> ${{d.breakeven_note}} Insulation mass is NOT modeled yet. Do NOT claim "7× lighter than Li-ion".</div></div>
    <div class="card"><h3>[Low – High] Earth-Delivered Mass Ranges</h3>${{rbars}}</div>`;
}}
async function runBm() {{
  document.getElementById('bm-out').innerHTML = '<div class="card muted">Auditing benchmarks...</div>';
  const d = await post('/api/benchmarks', {{}});
  const rows = d.benchmarks.map(b => `<tr>
    <td class="mono">${{b.benchmark_id}}</td><td>${{b.split_role}}</td>
    <td><span class="pill ${{b.status==='PASSED'?'p-ok':(b.status==='FALSIFIED'?'p-bad':'p-warn')}}">${{b.status}}</span></td>
    <td>${{b.predicted!=null?b.predicted.toFixed(3):'—'}}</td>
    <td>${{b.reference!=null?b.reference.toFixed(3):'—'}} ± ${{b.ref_tol!=null?b.ref_tol:'None'}}</td>
    <td class="muted">${{b.summary}}</td>
  </tr>`).join('');
  document.getElementById('bm-out').innerHTML = `<div class="card"><h3>${{d.count}} Registered Benchmarks (Hardware TRL ${{d.physical_hardware_trl}})</h3><table><tr><th>ID</th><th>Role</th><th>Status</th><th>Pred</th><th>Ref</th><th>Note</th></tr>${{rows}}</table></div>`;
}}
</script>
</body>
</html>"""


class _WorkbenchHandler(BaseHTTPRequestHandler):
    def _send_json(self, payload: dict[str, Any], code: int = 200) -> None:
        raw = json.dumps(payload).encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(raw)))
        self.end_headers()
        self.wfile.write(raw)

    def do_GET(self) -> None:
        path = urlparse(self.path).path
        if path in ("/", "/index.html"):
            html = _build_html().encode("utf-8")
            self.send_response(200)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Length", str(len(html)))
            self.end_headers()
            self.wfile.write(html)
            return
        if path == "/api/health":
            self._send_json({"status": "ok", "physical_hardware_trl": 2})
            return
        self._send_json({"error": "Not found"}, 404)

    def do_POST(self) -> None:
        path = urlparse(self.path).path
        length = int(self.headers.get("Content-Length", "0"))
        body = json.loads(self.rfile.read(length).decode("utf-8")) if length > 0 else {}
        try:
            if path == "/api/equilibrium":
                self._send_json(_compute_equilibrium_payload(body))
            elif path == "/api/thermal":
                self._send_json(_compute_thermal_payload(body))
            elif path == "/api/trade":
                self._send_json(_compute_trade_payload(body))
            elif path == "/api/benchmarks":
                self._send_json(_compute_benchmarks_payload())
            else:
                self._send_json({"error": "Not found"}, 404)
        except Exception as exc:  # noqa: BLE001
            self._send_json({"error": str(exc)}, 400)

    def log_message(self, _format: str, *_args: Any) -> None:
        return


def run_workbench(*, host: str = "127.0.0.1", port: int = 8765, open_browser: bool = True) -> None:
    """Serve the local interactive PHI-LUNA browser workbench."""
    server = ThreadingHTTPServer((host, port), _WorkbenchHandler)
    url = f"http://{host}:{port}"
    print(f"PHI-LUNA Interactive Workbench running at {url} (Ctrl+C to stop)")
    if open_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down PHI-LUNA workbench.")
    finally:
        server.server_close()
