# `LUNA-EXP-012` — **SUPERSEDED (Immutable Historical Record)**

**Status:** **`SUPERSEDED`** — Do **NOT** cite `results_summary.json` or figures in this directory.  
**Preserved for audit traceability:** Files in this directory remain frozen at commit `e2de927` without silent rewriting.  
**Superseded by:** [`../LUNA_EXP_013_audited_trade_and_sensitivity/`](../LUNA_EXP_013_audited_trade_and_sensitivity/)

## Why `LUNA-EXP-012` Is Superseded

1. **Double-subtraction bug in `src/phi_luna/energy.py` (fixed post-audit):**  
   `condensed_sensible_latent_above_298` and `volatile_loss_J` already sum identically to `q_theo_J` (`condensed + vapor == q_theo`). The prior code subtracted `volatile_loss_J` a second time, falsely reporting:
   - Open hard vacuum (`10⁻⁴ Pa`, `Apollo 11 + 20% Al`): **`0.0 Wh_th/kg_batch`** (corrected: **`98.1 Wh_th/kg_batch`**)
   - `1 Pa`: **`88.1 Wh_th/kg_batch`** (corrected: **`154.9 Wh_th/kg_batch`**)
   - `200 Pa`: **`185.1 Wh_th/kg_batch`** (corrected: **`203.4 Wh_th/kg_batch`**)
   - `101 325 Pa`: **`188.4 Wh_th/kg_batch`** (corrected: **`205.1 Wh_th/kg_batch`**)
   Therefore, the prior claims **"open vacuum gives zero heat"** and **"a lunar reactor must be contained"** are **retracted**.
2. **Incomplete system mass boundary ("7× lighter than Li-ion" retracted):**  
   `LUNA-EXP-012` packed `~1037 kg` of batch into a `12 kg` reactor over `384 h` with zero storage loss, no containment/pressure-vessel mass, and no regolith-handling/batch-feed hardware.
3. **Speculative fuel-origin scenarios:**  
   `lander_scrap_al` and `daytime_mre_regenerated` (~`7.3%` round-trip thermal efficiency with spent `Al` locked in slag) lacked explicit `SPECULATIVE` labeling.
4. **Ilmenite beneficiation omission:**  
   `MARE_ILMENITE_ENRICHED_60` omitted beneficiation equipment mass, energy, and yield losses.
