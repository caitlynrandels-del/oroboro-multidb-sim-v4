# RESULTS_SUMMARY.md (v4 fresh full rerun, final, 8:57 PM PT, Nov 26 2026)

This is speculative architecture-testbed modeling. It makes no clinical claims, and no numbers or citations were invented.

## Purpose (what v4 tests and what it does not)
v4 does **not** re-test basic efficacy. It builds on the results already established in prior runs (prevention-sim, datagrounded-sim, v3). It asks architecture and precision questions:
1. **Sponge ON/OFF and layer effects at equal precision.** Adaptive seeds give a 95% CI half-width ≤ 0.01 on P(overt), P(reservoir) and P(eliminated) for each key comparison.
2. **Public-data fits.** All 16 calibration scenarios were redone from scratch against targets rebuilt from the raw public files.
3. **Update-sequence integration.** The sequence runs on every parameter-update path, including each calibration iterate. The "redstone torch" triggers the validate/autocorrect pass.
4. **Reproducibility against v3.**

The sponge is now a standard switchable layer: `layers={'sponge': True/False, ...}`.

## Preflight
**PREFLIGHT PASS at 5:48:22 PM PT: 42/42 checks, 0 FAIL** (PREFLIGHT.md, data/preflight_status.txt). It covered:
- datasets and row counts;
- targets;
- determinism (0/200 mismatches);
- sponge disabled equals sponge absent (0/100);
- bookkeeping and observer neutrality (0/100);
- whole-vs-parts reconciliation (0/100);
- each layer × sponge toggle;
- the update sequence inside a calibration iterate, with a self-test that made 2 corrections and rejected a NaN;
- the stop-rule mechanics (the precision path and the cap path).

## Sponge toggle
**SPONGE TOGGLE LIVE at 6:35:08 PM PT** (data/sponge_toggle_status.txt).
- 0/100 mismatches against the old form for each of OFF, ON and ON+layers.
- ON differs from OFF in 38/100 runs.
- Experiments launched after this point used `layers={'sponge':…}`: 08 configs, baseline, sens and the later batches. Their outputs match the old form, so all results are comparable.

## Stop-rule outcome per experiment (target: pooled Wilson half-width ≤ 0.01; batches of 200 seeds/type, minimum 400)
| Experiment | Mode | Conditions | Runs | Stopped on precision / cap | Seeds/type (min–median–max) | Max half-width | v3 seeds/type |
|---|---|---|---|---|---|---|---|
| 00 baseline (OFF/ON/SDEF/FIT/FILTER) | adaptive, cap 6000 | 5 | 41,000 | 5 / 0 | 1400–1600–1800 | 0.0098 | 2000 (fixed) |
| 08 layer ablation | adaptive, cap 2400 | 32 | 272,000 | 32 / 0 | 1600–1700–1800 | 0.0098 | 500 |
| 03 timing | adaptive, cap 2400 | 90 | 686,000 | 90 / 0 | 1000–1600–1800 | 0.0100 | 300 |
| 04 pairs | adaptive, cap 2400 | 236 | 1,753,000 | 236 / 0 | 400–1600–2000 | 0.0100 | 300 |
| 07 saturation | adaptive, cap 2400 | 36 | 350,000 | 36 / 0 | 1600–2000–2000 | 0.0098 | 150 |
| 01 single lever | fixed | 145 | 362,500 | — | 500 | 0.019 | 500 |
| 09 vt profile | fixed | 34 | 68,000 | — | 400 | 0.021 | 400 |
| 05 sensitivity | fixed | 192 | 288,000 | — | 300 | 0.025 | 300 |

- Every adaptive condition (399/399) met precision and none hit its cap.
- Total: 3.82 M sweep runs.
- Integrity checks: 0 whole-vs-parts reconciliation failures and 0 observer mismatches in every experiment. Census, Levy, consensus and sponge checks all pass (data/analysis/key_numbers.json → integrity).

## Key results (95% CIs). Sponge ON = biological buffer at DEFAULT_BIO.
**Baseline.**
| Metric | OFF | ON |
|---|---|---|
| P(overt), pooled | 0.172 (0.164–0.181) | 0.133 (0.127–0.141) |

Paired ON − OFF on 8,000 common runs:
- P(overt) −0.039 (−0.044, −0.034)
- P(dormant) +0.018 (+0.014, +0.023)
- P(reservoir) +0.108 (+0.102, +0.115)
- P(eliminated) −0.071 (−0.076, −0.065)
- Median first overt month: 51 (OFF) → 62 (ON)

Calibrated sponge variants, paired against OFF:
- SDEF: P(overt) −0.010 (−0.015, −0.006)
- FIT: P(overt) −0.034 and P(eliminated) +0.017
- FILTER: P(overt) −0.030 and P(eliminated) +0.036

The cancer-type ranking is Lung > Colorectal > Melanoma > ER+ Breast > Prostate (Spearman 0.6 vs SEER distant and vs TCGA NTE). It is unchanged from v3 except under FILTER, which swaps Melanoma and ER+ Breast.

**Calibration.** All 16 scenarios, rerun from scratch with the update sequence on all 136 iterate updates, gave params/log JSON files that are byte-identical to v3 (32/32 files). Losses:
| Scenario | Loss |
|---|---|
| multidb_main | 5.02 |
| sponge_default | 4.64 |
| sponge_fit | 5.47 |
| sponge_filter | 6.88 |
| multidb_firstsite | 6.35 |
| multidb_nofrailty | 29.5 |
| metmap_split | 36.4 |
| profile_shed 0.01 / 0.1 / 0.5 / 2.0 | 11.4 / 9.4 / 24.0 / 34.1 |

See CALIBRATION.md for how the public data moved the parameters.

**Sponge ceiling and onset.**
- With the sponge ON, the strongest levers top out at P(eliminated) 0.72–0.76, against 0.86–1.00 when OFF.
- Sponge-held-only survivors explain 0.17–0.25 of runs.
- Onset flattening, measured as the OFF − ON difference in P(elim) between start month 1 and start month 108:
  - vt+0.1: 0.081 (0.073–0.090)
  - dorm_clear×20: 0.054 (0.047–0.062)
  - organ_perm 0.4: 0.050 (0.043–0.057)
  - colonization barrier: 0.005 (0.004–0.007)
  - shed×0.25: −0.007 (−0.016, +0.002), n.s.
- These estimates are now tight and consistent with v3.

**Timing.** P(overt) rises with later start for every intervention, and ON stays below OFF at every start month:
- organ_perm 0.4: OFF 0.017 → 0.160, ON 0.012 → 0.122
- vt+0.1: OFF 0.074 → 0.162, ON 0.050 → 0.123

**vt profile.** As vt goes from 0.30 to 0.70:
- P(overt): OFF 0.259 → 0.133, ON 0.210 → 0.097
- P(eliminated): OFF 0.615 → 0.780, ON 0.612 → 0.682 (the sponge caps the gain)

**Pairs.**
- The strongest synergy is ON: circ_gate 0 + vt 0.848 gives P(eliminated) 0.988. That is an additive interaction of +0.197 and Bliss excess of +0.061, the same as v3.
- 22/192 P(eliminated) interactions have |z| > 3, against 8/192 in v3.
- Of the new ones, the 7 negative interactions are all OFF combinations involving vt 0.848 or shed + dorm_clear. They sit at the ceiling (P ≈ 1), so they are saturation artifacts, not antagonism.
- One sign reversal: circ_clear×10 + vt 0.848 is −0.023 (z −3.0) OFF and +0.040 (z +4.1) ON.

## Layers tested and relevant
Sponge is layer 0; the others are materials, physics, heat, immune, niche, ecm and reseed. 1,600 common seeds per type were used (v3: 500).

| Layer | Result |
|---|---|
| Heat | Neutral everywhere (observer only, byte-identical outputs) |
| Materials, physics | Neutral when the sponge is OFF (they act through the sponge) |
| Materials, ON | P(overt) −0.012 and loss 12.3 vs 10.5 |
| Physics, ON | Loss 13.0 vs 10.5; paired loss difference CI (0.95, 4.47) |
| Immune | Cleared fraction +0.079 OFF and +0.068 ON; P(overt) −0.011 |
| ECM | TVD vs MSK-MET 0.047 → 0.117 OFF; loss 7.55, paired difference CI (0.44, 3.20) |
| Reseed | Multi-organ fraction 0.479 → 0.571 OFF |
| Niche | Loss 5.19 OFF (best single layer, n.s.) |

All layers together:
- **Sponge OFF:** loss 7.99 vs 5.75 (baseline CI 3.67–6.83); paired difference +2.24 (0.33–4.28). This is **now significant** (n.s. in v3).
  - Leaving out ECM brings the loss to 6.57, and its CI includes 0, so ECM drives the penalty.
  - Leaving out niche gives the worst OFF loss, 8.99, so niche partly offsets the others.
- **Sponge ON:** loss 15.40 vs 10.46 (7.67–11.96); paired +2.5 to +7.8.
  - Leaving out reseed is worst (16.97).
  - Leaving out materials is best (12.42, n.s.).

The relevant layers for fit are niche (helps), ECM (hurts organ shares), materials/physics (hurt only with the sponge ON) and reseed (multi-organ). These are untuned overlays, so they are descriptive, not recommendations.

## Novel or unexpected findings (v4)
1. **Saturation is not inert at high precision.** This revises v3's "no outcome effect". Paired differences against capacity 40, on the same seeds:
   - capacity 2: +0.007 (+0.004, +0.009) at shed×1 and +0.009 (+0.006, +0.012) at shed×4;
   - capacity 448: +0.012 (+0.009, +0.015) at shed×64 and +0.0045 at shed×16;
   - deform 1 vs 0: +0.005 at shed×64.

   So under high load there is a shallow interior optimum near the default capacity: too small hits the hard cap, and too large stores and later releases a larger pool (mean held 30 vs 6). The effects are ≤ 0.012, small next to the ON/OFF effect of 0.03–0.06. File: data/analysis/saturation_paired_v4.txt.
2. **The all-layers OFF penalty is now significant, and it is ECM-driven.**
3. **More significant pair interactions (22 vs 8).** The new negative ones are ceiling artifacts. The ON sponge-gate × checkpoint synergy is unchanged.
4. **Reproducibility.** The update sequence is a pure validator on this model: 291 log records, 0 value corrections outside the intentional preflight self-test. With that on, all calibrations, single-lever, sensitivity and bookkeeping-isolation outputs reproduce v3 byte-for-byte. Fill-gradient differs only in the last float digit (summation order).
5. **The non-monotonic ever-dormant fraction vs circ_gate reproduces exactly:** +0.012 for 0.1 vs 0, and +0.049 for 0.1 vs 0.9.

## v4 vs v3
- **Same:** sources, targets, calibrations (byte-identical), single lever, sensitivity, bookkeeping isolation, type ranking, the sponge ON/OFF direction and size. Baseline OFF is 0.172 vs 0.171; ON is 0.133 vs 0.135; paired ON − OFF is −0.039 vs −0.037.
- **Changed:**
  - Adaptive precision: 3–13× more seeds for ablation, timing, pairs and saturation; baseline stopped early at about 1,600/type.
  - All-layers OFF loss is now significant.
  - Saturation has small detectable effects.
  - More pair interactions are resolved.
  - The sponge is a unified layer switch.
  - The update sequence runs on calibration iterates.
  - Preflight gate.
- Tables: data/analysis/v4_vs_v3.csv, novelty_*_v4_vs_v3.csv, stop_rule_outcome.csv.

## Update sequence and redstone torch
- 291 log records (data/update_sequence_log.jsonl, 5:46 PM to 8:55 PM PT):
  - 136 calibration iterates;
  - 52 other calibration writes (initial set, best-iterate selection, final params/log);
  - 85 harness registrations and lever-override torches;
  - 16 retroactive verifications;
  - 2 preflight.
- Results: undo restored exactly every time, and "do it again" was byte-identical every time (0 failures). Autocorrect made 0 corrections outside the 2-correction / 1-NaN-rejection preflight self-test.
- "Throwing a redstone torch at it" is the trigger for that validate/autocorrect pass and nothing more (UPDATE_SEQUENCE.md).

## Sources
Integrated: identical to v3 (SOURCES.md). All 23 PMIDs were re-verified.

Skipped after one re-check each at 5:42–5:43 PM PT:
- MetaTropismDB (HTTP 500 / timeout);
- the DepMap MetMap figshare direct download (403, not bypassed). MetMap was used from the Nature supplementary files, as in v3.

## Caveats
- This is a toy agent-based model with hand-chosen structure. Layers are untuned overlays.
- Calibration targets include some derived and assumed values (see CALIBRATION.md).
- Precision ≤ 0.01 applies to the adaptive experiments only. The fixed experiments (01, 05, 09) have half-widths of 0.019–0.025.
- Some identifiability limits remain (shed profile).
- Nothing here is clinical guidance.
