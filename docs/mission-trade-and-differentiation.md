# PHI-LUNA Mission Trade, Regime Dominance & Differentiation Analysis (`LUNA-EXP-012`)

**Document ID:** `PHI-LUNA-DOC-SYS-010`  
**Reproduce in one command:** `python experiments/LUNA_EXP_012_mission_trade_and_screening/run_experiment.py` (or CLI: `phi-luna trade` / `phi-luna screen`)  
**Software Maturity:** `VERIFIED_SCREENING_MODEL` (`nist_stoichiometric_condensed` + conservation-closed 3-tier energy ledger; **no Gate 3 kinetic fitting**)  
**Physical Process / Hardware TRL:** **`TRL 2`** (unchanged; simulation alone never advances hardware TRL)

---

## 1. Strategic Positioning: Do Not Claim "Thermite Replaces NASA's MRE"

A First-Law reviewer will reject any claim that aluminothermic or magnesiothermic reduction is universally "better" or "more energy-efficient" than NASA's Molten Regolith Electrolysis (MRE). Reducing lunar oxides with `Al` or `Mg` **consumes** metal fuel that must either be imported from Earth or reduced electrochemically during sunlit hours.

The defensible thesis is sharper:

> **NASA's MRE and PHI-LUNA's thermochemical route solve different problems.**  
> MRE is a **high-power, continuous daytime electrochemical refinery** for bulk $\mathrm{O_2}$ and metal.  
> PHI-LUNA quantifies thermochemical reduction as a **zero-nighttime-electricity, dispatchable high-grade heat source (`~1500–1900 K`), consolidated structural sintering/cermet process, and chemical thermal battery** — operating standalone for pioneer/lunar-night/PSR missions, repurposing lander `Al` scrap, or paired downstream of daytime solar-MRE.

![Regime Dominance Map](../experiments/LUNA_EXP_012_mission_trade_and_screening/figures/regime_dominance_map.png)

---

## 2. Headline Engineering Finding: Open Hard Vacuum Destroys Recoverable Heat

Before comparing against batteries or MRE, PHI-LUNA's equilibrium + 3-tier energy solver reveals a critical reactor-design rule that spreadsheet thermite estimates miss completely:

| Feedstock + Fuel (`20 wt%`, `85%` conv., `T_pinch = 400 K`) | `P_tot` (Pa) | `T_eq` (K) | Volatile Gas (`wt%`) | Volatile Loss (`kJ/kg`) | **Tier 3 Recoverable (`Wh_th/kg_batch`)** | Reduced Metal (`wt%`, *unseparated*) |
|---|---:|---:|---:|---:|---:|---:|
| `Apollo 11` + `20% Al` | `1.0e-4` *(open vacuum)* | `1082.5` | **`8.85%`** | **`849.9`** | **`0.0`** | `17.9%` |
| `Apollo 11` + `20% Al` | `1.0` | `1387.0` | `4.19%` | `459.5` | `88.1` | `19.4%` |
| `Apollo 11` + `20% Al` | **`200.0`** *(contained)* | **`1667.5`** | **`1.69%`** | **`126.0`** | **`185.1`** | `21.2%` |
| `Apollo 11` + `20% Al` | `101 325.0` (`1 atm`) | `1676.8` | `0.28%` | `114.7` | `188.4` | `21.6%` |
| `JSC-1A (MacRobbie)` + `20% Mg` | `1.0e-4` *(open vacuum)* | `1003.7` | **`9.80%`** | **`939.0`** | **`0.0`** | `10.9%` |
| `JSC-1A (MacRobbie)` + `20% Mg` | `1.0` | `1181.6` | `7.94%` | `731.6` | `13.9` | `11.9%` |
| `JSC-1A (MacRobbie)` + `20% Mg` | **`200.0`** *(contained)* | **`1484.9`** | **`4.51%`** | **`364.8`** | **`120.6`** | `13.9%` |
| `JSC-1A (MacRobbie)` + `20% Mg` | `101 325.0` (`1 atm`) | `1676.8` | `1.65%` | `124.6` | `190.4` | `15.6%` |

**Implication:** Venting a reacting charge directly to hard lunar vacuum (`10⁻⁴ Pa`) flashes off `Mg(g)`, `SiO(g)`, and `Na(g)`, quenching `T_eq` to `~1000–1080 K` and eliminating all retained/recoverable heat above `400 K`. **A practical lunar thermite reactor must be contained / back-pressurized (`≥ 200 Pa` autogenous or inert cover gas).**

![Vacuum Penalty and Pareto Frontier](../experiments/LUNA_EXP_012_mission_trade_and_screening/figures/vacuum_penalty_and_pareto.png)

---

## 3. Head-to-Head Lunar Night Comparison (`500 W_th × 384 h = 192 kWh_th`)

Anchored strictly to **Tier 3 recoverable useful energy** (`Apollo 11 + 20 wt% Al`, `200 Pa` contained, `85%` conversion, `T_pinch = 400 K`):
- Tier 1 (theoretical): `454.5 Wh_th/kg_batch`
- Tier 2 (retained): `287.6 Wh_th/kg_batch`
- **Tier 3 (recoverable above `400 K`): `185.1 Wh_th/kg_batch`** (`1037.3 kg` batch using **`829.9 kg` lunar regolith**)
- Conservative metal recovery credit: **`0.0 kg` ingot** (until reduced-gravity slag–metal separation is validated, reduced metal is conservatively treated as locked inside sintered cermet/brick).

| Architecture | Fuel Origin | Earth-Delivered Mass (`kg`) | Night Elec. Draw (`W_e`) | `Wh_th / kg_Earth` | Provenance | Key Advantage / Limitation |
|---|---|---:|---:|---:|---|---|
| **LWRHU-class Radioisotope** | `Pu-238` | **`33.3`** | `0.0` | `5760` | `LITERATURE_ESTIMATE` | Lowest raw mass; **cannot turn off**, strict licensing/export controls, low-grade `~420 K` |
| **PHI-LUNA Lander `Al` Scrap** | Local scrap | **`35.0`** | `2.5` | **`5486`** | `ILLUSTRATIVE_SYSTEM_ASSUMPTION` | **Lowest non-nuclear mass**; throttleable, `~1667 K`; finite local scrap supply only |
| **PHI-LUNA Earth-Imported `Al` (20%)** | Earth (`4:1` regolith leverage) | **`227.5`** | `2.5` | **`844`** | `ILLUSTRATIVE_SYSTEM_ASSUMPTION` | **`7.0×` lighter than Li-ion batteries**; `0` heater `W_e`; consumes imported `Al` |
| **PHI-LUNA Daytime-MRE Thermal Battery** | Recycled local `Al` | **`365.8`** | `2.5` | **`525`** | `ILLUSTRATIVE_SYSTEM_ASSUMPTION` | Closed-loop chemical storage; `0` heater `W_e`; requires daytime MRE + solar array |
| **Fission / Continuous MRE-class** | Nuclear core | **`400.0`** | `510.2` | `480` | `ILLUSTRATIVE_SYSTEM_ASSUMPTION` | **Wins above `~1.5–5 kW_th` continuous** & bulk `O2`; heavy minimum mass floor |
| **Li-ion Battery + Resistive Heater** | Stored solar | **`1600.6`** | `510.2` | `120` | `LITERATURE_ESTIMATE` | **Wins only at short / low-energy loads**; extreme `384 h` night mass penalty |

---

## 4. Non-Dominated Feedstock Pareto Frontier (`200 Pa` Contained)

Across authentic lunar feedstocks (`Apollo 11`, `Apollo 12`, `Apollo 16`, `MARE_ILMENITE_ENRICHED_60`) and both `Al`/`Mg` (`18–30 wt%`), with `>=30 wt% Mg` flagged per MacRobbie et al. (2025) Sec. 3.2.2 (`EXPLOSION_SPALLATION_RISK_HIGH_MG`):

| Feedstock | Formulation | `T_ad` (K) | Tier 3 `Wh_th / kg_Al_fuel` | Theoretical Reduced Metal (`wt%`, *unseparated*) |
|---|---|---:|---:|---:|
| `MARE_ILMENITE_ENRICHED_60` | `18 wt% Al` | `1874.7` | **`1298.9`** | `27.5%` |
| `MARE_ILMENITE_ENRICHED_60` | `20 wt% Al` | `1902.8` | **`1117.1`** | `27.6%` |
| `MARE_ILMENITE_ENRICHED_60` | `26 wt% Al` | `1835.4` | **`730.6`** | `32.9%` |

*(Ilmenite beneficiation simultaneously raises reaction enthalpy, pushes `T_ad` into the `1835–1903 K` regime favorable for melt processing, and maximizes Earth-fuel leverage.)*

---

## 5. Honest Scope & Remaining Gates

- **Do NOT claim** that these numbers validate lunar hardware (`TRL 2`) or replace NASA MRE for bulk `O2`.
- **Every baseline parameter** (`reactor_specific_mass`, `mre_specific_power`, `fission` floor, `separation_recovery_factor = 0.0`) is explicitly labeled as a screening assumption or literature estimate in [`src/phi_luna/systems.py`](../src/phi_luna/systems.py).
- **Still pending for Gate 3:** **`C5`** — full-text PDF extraction of Delgado & Shafirovich (2013) (`BM_COMB_001`) before fitting any macro-kinetic parameters.
