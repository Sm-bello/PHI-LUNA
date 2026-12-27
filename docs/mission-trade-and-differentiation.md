# PHI-LUNA Audited Mission Trade & Sensitivity Analysis (`LUNA-EXP-013`)

**Document ID:** `PHI-LUNA-DOC-SYS-011` *(supersedes `LUNA-EXP-012` / `PHI-LUNA-DOC-SYS-010`, preserved immutable)*  
**Reproduce:** `python experiments/LUNA_EXP_013_audited_trade_and_sensitivity/run_experiment.py` (or `phi-luna trade` / `phi-luna screen`)  
**Software Maturity:** `VERIFIED_SCREENING_MODEL` (**no Gate 3 kinetic fitting; `v0.3.0` untouched**)  
**Physical Process / Hardware TRL:** **`TRL 2`** (unchanged)

---

## 1. Corrections Applied vs. Superseded `LUNA-EXP-012`

1. **Fixed `src/phi_luna/energy.py` vapor-enthalpy double subtraction:**  
   `condensed_above_298 + volatile_loss == q_theo` identically at every pressure. The previous code subtracted `volatile_loss` a second time, falsely yielding `0.0 Wh_th/kg` at `10⁻⁴ Pa`. **Retracted claims:** *"open vacuum gives zero heat"* and *"a lunar reactor must be contained"*.
2. **Removed `"7× lighter than Li-ion"` claim (unproven):**  
   `LUNA-EXP-012` omitted `384 h` thermal storage losses, containment/pressure-vessel & cover-gas mass, and regolith-handling/batch-feed hardware. `LUNA-EXP-013` adds all three explicitly and reports **`[low, nominal, high]` mass ranges**, not a single headline ratio.
3. **Labeled `lander_scrap_al` and `daytime_mre_regenerated` as `SPECULATIVE`:**  
   In the daytime-MRE thermal-battery case, spent `Al` stays locked in slag and the net thermal round-trip efficiency is only **`~5.5%`** after `25%` storage loss (`~7.3%` before storage loss) at `200 Pa` (`~2.6%` at `10⁻⁴ Pa`).
4. **Flagged ilmenite beneficiation omission:**  
   `MARE_ILMENITE_ENRICHED_60` omits beneficiation equipment mass, energy, and yield losses and cannot be compared directly to raw regolith without charging preprocessing.

---

## 2. Exact First-Law Energy Partition (`Apollo 11 + 20 wt% Al`, `85%` Conv., `T_pinch = 400 K`)

| `P_tot` (Pa) | `T_eq` (K) | `cond_298` (`kJ/kg`) | `vapor_loss` (`kJ/kg`) | `q_theo` (`kJ/kg`) | Identity Err (`J/kg`) | Old Buggy Tier 3 (`Wh/kg`) | **Fixed Tier 3 (`Wh/kg`)** |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1.0e-4` *(open vacuum)* | `1082.48` | `786.4` | `849.9` | `1636.2` | `0.00e+00` | `0.0` | **`98.1`** |
| `1.0` | `1386.97` | `1176.8` | `459.5` | `1636.2` | `1.86e-09` | `88.1` | **`154.9`** |
| `200.0` | `1667.46` | `1510.2` | `126.0` | `1636.2` | `0.00e+00` | `185.1` | **`203.4`** |
| `101 325.0` | `1676.79` | `1521.5` | `114.7` | `1636.2` | `0.00e+00` | `188.4` | **`205.1`** |

Vacuum still reduces Tier 3 recoverable heat by **~52%** (`205.1 → 98.1 Wh_th/kg_batch`), making containment an **engineering mass trade** (pressure vessel + cover gas vs. additional fuel/handling mass), *not* an absolute feasibility wall.

![First-Law Partition Fix](../experiments/LUNA_EXP_013_audited_trade_and_sensitivity/figures/vacuum_energy_identity_fixed.png)

---

## 3. Audited Earth-Delivered Mass Ranges (`500 W_th × 384 h = 192 kWh_th`)

Every thermite range includes **`384 h` storage loss (`10–45%`, nom `25%`)**, **reactor/HX (`12–35 kg` min, `8–20 kg/kW_th`)**, **containment + cover gas (`0 kg` at `10⁻⁴ Pa`; `25–120 kg` + `0.5–2.5 kg/100 kg_batch` at `200 Pa`)**, **regolith-handling/batch-feed (`25–140 kg`, nom `65 kg`)**, and **conversion completeness (`60–92%`, nom `85%`)**. Conservative metal recovery credit stays **`0.0 kg`**.

| Architecture | Status | Low (`kg`) | Nominal (`kg`) | High (`kg`) | Net Round-Trip (Nom.) |
|---|---|---:|---:|---:|---:|
| `Earth-Imported Al (200 Pa)` | `BASELINE_SCREENING` | `242.8` | `417.3` | `1023.1` | `5.5%` |
| `Earth-Imported Al (1e-4 Pa open vac)` | `BASELINE_SCREENING` | `392.1` | `614.7` | `1560.6` | `2.6%` |
| `Lander Al Scrap (200 Pa)` | **`SPECULATIVE`** | `99.2` | `190.6` | `408.0` | `5.5%` |
| `Lander Al Scrap (1e-4 Pa open vac)` | **`SPECULATIVE`** | `70.0` | `118.0` | `208.0` | `2.6%` |
| `Daytime-MRE Thermal Battery (200 Pa)` | **`SPECULATIVE`** | `355.1` | `585.1` | `1449.9` | `5.5%` |
| `Daytime-MRE Thermal Battery (1e-4 Pa)` | **`SPECULATIVE`** | `623.5` | `962.5` | `2479.0` | `2.6%` |
| `Li-ion Battery + Resistive Heater` | `BASELINE_SCREENING` | `1309.6` | `1600.6` | `2216.3` | `85.0%` |

*(For reference only: `LWRHU-class` raw integrated mass is `~33.3 kg`, non-throttleable & Pu-238 regulated; `Fission/MRE-class` uses an illustrative `400 kg` floor — NOT a universal fission benchmark.)*

**Key honesty check:** Conservative `Earth-Imported Al (1e-4 Pa)` (`1561 kg`) **overlaps** optimistic `Li-ion` (`1310 kg`). Do **not** publish `"7× lighter than Li-ion"` — actual competitiveness depends strongly on conversion completeness, storage loss, handling mass, and HX effectiveness.

![ESM Mass Ranges and OAT Sensitivity](../experiments/LUNA_EXP_013_audited_trade_and_sensitivity/figures/esm_range_and_sensitivity.png)

---

## 4. Top OAT Sensitivity Drivers (`Earth-Imported Al`, `200 Pa`, Nominal `417.3 kg`)

| Parameter Sweep | Low (`kg`) | High (`kg`) | Mass Swing (`kg`) |
|---|---:|---:|---:|
| Conversion completeness (`60% → 92%`) | `395.7` | `540.3` | **`144.6`** |
| `384 h` storage loss (`45% → 10%`) | `373.2` | `513.4` | **`140.1`** |
| Regolith handling mass (`140 → 25 kg`) | `377.3` | `492.3` | **`115.0`** |
| Pinch temperature (`700 K → 350 K`) | `406.9` | `521.8` | **`114.9`** |
| HX effectiveness (`0.55 → 0.80`) | `384.2` | `489.4` | **`105.1`** |
| Containment vessel (`120 → 25 kg`) | `382.3` | `477.3` | **`95.0`** |
| Reactor hardware (`35/20 → 12/8 kg`) | `409.3` | `432.3` | **`23.0`** |

**Conclusion:** Hardware mass (`reactor + containment + handling`) and conversion/storage losses dominate the trade — reinforcing why **closing `C5` (Delgado & Shafirovich 2013 PDF) and obtaining real experimental conversion/heat-loss data** matter far more than refining equilibrium thermodynamics alone.
