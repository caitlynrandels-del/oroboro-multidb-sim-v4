# CALIBRATION.md (v4)

> **v4 rerun (final, Nov 26 2026).** All 16 scenarios were recalibrated from scratch (5:49 PM to 8:14 PM PT, chain log `data/calibration_chain.log`) against targets rebuilt from the raw public files (all 11 target files byte-identical to v3). Every parameter-update path went through the update sequence: initial set, all 136 iterate updates, best-iterate selection, final params/log writes. **Result: all 32 params_*.json and log_*.json files are byte-identical to v3**, so the values, losses and conclusions below (written for v3) hold unchanged for v4. The update sequence made 0 value corrections. A retroactive pass at 8:55 PM PT re-verified all 16 params files (0 corrections, 0 errors). The rest of this file is the v3 text with code paths renamed to v4. The superseded attempt-1 folder mentioned below exists only in v3.

**Code:** `code/calibrate_v4.py` (scenarios), `code/fitscore.py` (composite loss) and `code/run_calib_chain_v4.sh`.
**Checkpoints:** `data/calibration/params_<scenario>.json` and `log_<scenario>.json`. A per-round log is in `data/calibration_chain.log`.
**Tables:** `data/analysis/calibration_fit_table.csv`, `calibration_params_by_scenario.csv` and `identifiability_shed_profile.csv`. **Chart:** `charts/01`, `charts/12`.

## Targets (all from public data; data_reference_table.csv line numbers are in params_provenance.csv)
| Target | Value | Source |
|---|---|---|
| Fraction of shed cells lost in circulation | 0.179 | Luzzi 1998 |
| Ever-dormant fraction | 0.361 | Luzzi 1998, solitary cells |
| ER+ breast P(DTC alive) at 10 y | 0.306 | Braun 2005 |
| P(overt metastasis) per type | Prostate 0.044 @120 mo (verified); Breast 0.15 @120 (derived); Lung 0.165 @60 (derived); Colorectal 0.116 @60 (assumption); Melanoma: none | as listed |
| Organ share per type | MSK-MET involvement normalized over the model's 4 organs | MSK-MET |
| Multi-organ fraction (≥2 of 4 model organs among patients with ≥1) | pooled mean 0.608 (per type 0.528–0.703) | MSK-MET |

**Loss.** The loss is the mean squared z over all terms. Tolerances: circulation loss 0.02, ever-dormant 0.03, DTC 0.03, TVD 0.05, multi-organ 0.05, incidence (hi − lo)/4. The best iterate is re-evaluated at full size: 20,000 runs/type for main and sponge_default, 10,000 for light scenarios, 5,000 for sens/profile.

**Stability fixes** (attempt 1 is archived in `superseded_unstable/`):
- checkpoint step capped at ±0.03;
- frailty step capped at ×0.7–1.4, floor 0.05;
- best-iterate selection.

## Results
| Scenario | Loss | vt | shed | frailty k | circ loss | ever-dorm | DTC | multi-organ |
|---|---|---|---|---|---|---|---|---|
| **multidb_main** (sponge OFF) | **5.02** | 0.648 | 0.0339 | 0.168 | 0.190 | 0.378 | 0.233 | 0.481 |
| sponge_default | 4.64 | 0.647 | 0.0337 | 0.168 | 0.204 | 0.375 | 0.228 | 0.468 |
| sponge_fit (circ_gate → 0.076) | 5.47 | 0.648 (frozen) | 0.0553 | 0.082 | 0.217 | 0.362 | 0.199 | 0.559 |
| sponge_filter (kill 0.05) | 6.88 | 0.650 | 0.0658 | 0.082 | 0.292 | 0.332 | 0.191 | 0.568 |
| multidb_nofrailty | 29.49 | 0.620 | 0.0216 | — | 0.163 | 0.365 | 0.371 | **0.130** |
| multidb_firstsite | 6.35 | 0.646 | 0.0341 | 0.168 | 0.192 | 0.376 | 0.229 | 0.443 |
| metmap_split | **36.44** | 0.610 | 0.0452 | 0.118 | 0.201 | 0.349 | 0.216 | 0.355 |
| sens_dormclr_lo (×0.3) | 4.80 | 0.643 | 0.0270 | 0.168 | 0.185 | 0.384 | 0.238 | 0.475 |
| sens_dormclr_hi (×3) | 5.43 | 0.653 | 0.0629 | 0.168 | 0.191 | 0.368 | 0.249 | 0.494 |
| sens_dtc_m12 | 16.21 | 0.631 | 0.1922 | 0.246 | 0.188 | 0.323 | 0.281 | 0.311 |
| sens_inc_lo | 8.76 | 0.646 | 0.0319 | 0.168 | 0.186 | 0.383 | 0.239 | 0.402 |
| sens_inc_hi | 4.85 | 0.651 | 0.0436 | 0.168 | 0.190 | 0.376 | 0.232 | 0.551 |
| profile_shed0.01 | 11.44 | 0.633 | 0.01 (fixed) | 0.168 (fixed) | 0.172 | 0.363 | 0.092 | 0.371 |
| profile_shed0.1 | 9.41 | — | 0.1 (fixed) | 0.168 (fixed) | 0.189 | 0.346 | 0.365 | 0.512 |
| profile_shed0.5 | 23.99 | — | 0.5 (fixed) | 0.168 (fixed) | 0.169 | 0.265 | 0.574 | 0.247 |
| profile_shed2.0 | 34.11 | — | 2.0 (fixed) | 0.168 (fixed) | — | — | — | — |

**Organ TVD vs MSK-MET (main):** Prostate 0.061, Breast 0.044, Lung 0.036, Melanoma 0.014, Colorectal 0.021.

**Incidence (main):** Prostate 0.053, Breast 0.153, Lung 0.168, Melanoma 0.187, Colorectal 0.133.

## Interpretation
1. **Moved parameters.**
   - frailty_k is new (0.168). It produces heavily over-dispersed shedding across patients.
   - The mean shed rate rose from 0.0212 to 0.0339.
   - circ_clear_p went from 0.0121 to 0.0110.
   - exit_p and organ permissiveness were refit to the incidence anchors and MSK-MET shares.
   - The checkpoint vt stayed at about 0.65.
2. **Ever-dormant under-fit (prior 28.5% vs 36.1%): fixed (37.8%) by heterogeneity, not by the sponge.** The sponge-OFF main fit already hits the target. `sponge_fit` tried to use the circulation gate to raise ever-dormant, but the gate moved down. This is because the ever-dormant response to the gate is non-monotonic (RESULTS_SUMMARY N2).
3. **Identifiability.**
   - **MSK-MET counts help.** The multi-organ term pins frailty: without it the loss is 29.5, versus 5.0 with it.
   - The shed profile has an interior optimum (11.4 / 5.0 / 9.4 / 24.0 / 34.1 at 0.01 / 0.034 / 0.1 / 0.5 / 2.0), and it is sharper with the multi-organ term.
   - **MetMap does not help.** Used as a colonization prior it conflicts with MSK-MET (loss 36.4), so it is kept only for validation.
   - The first-site organ target fits slightly worse than involvement (6.35).
4. **Remaining misfit.** Multi-organ (0.48 vs 0.61) and breast DTC (0.23 vs 0.31) trade off against each other. Raising shedding helps multi-organ but overshoots incidence. sens_inc_hi reaches multi-organ 0.55.
5. **Update routine.** All parameter files were verified through `code/update_sequence.py` (UPDATE_SEQUENCE.md), with 0 corrections.
