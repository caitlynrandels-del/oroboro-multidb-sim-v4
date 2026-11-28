# RESULTS_SUMMARY.md (v4 fresh full rerun)

> **Status: DRAFT 0 (5:58 PM PT).** Preflight passed at 5:48:22 PM PT and the main runs started at 5:49:48 PM PT. This draft will be replaced as results arrive. Speculative architecture-testbed modeling only; no clinical claims.

## Done so far
- **PREFLIGHT PASS:** 42/42 checks (PREFLIGHT.md).
- **Sources:** identical to v3. MetaTropismDB is still down (HTTP 500 / timeout at 5:42 PM PT). The DepMap figshare download is still 403. Neither was used.
- **Targets:** rebuilt from raw; byte-identical to v3.
- **Reproducibility:** the first 3 iterates of the v4 `multidb_main` calibration are bit-identical to v3's (losses 18.8915, 13.6971, 12.9984). This happens even though every iterate now passes through the update sequence, which shows the routine validates without altering values.

## Interim (DRAFT, 6:35 PM PT)

**Calibration.** `multidb_main` finished: 607 s, loss 5.0214. Every iterate is bit-identical to v3. `sponge_default` finished. The other 14 scenarios are running.

**Layer ablation (08)** finished, with every condition stopping on precision:
- 272,000 runs; 32/32 conditions met the 0.01 half-width rule; paired analyses use a common 1,600 seeds per type.
- Heat layer: neutral in both sponge states (identical outputs).
- Materials and physics: neutral when the sponge is OFF.

| Layer configuration | Effect | Change from v3 |
|---|---|---|
| Immune only | cleared 0.376 → 0.455 (OFF) | — |
| ECM only | TVD vs MSK-MET 0.047 → 0.117 (OFF) | — |
| Reseed only | multi-organ 0.479 → 0.571 (OFF) | — |
| All layers, sponge OFF | loss 7.99, outside the baseline 95% CI of 3.46–6.97 | **v3 had this as not significant at 500 seeds** |
| All layers, sponge OFF, leaving out ECM | loss 6.56 | The penalty with the sponge OFF is mostly ECM |
| All layers, sponge ON | loss 15.40, vs baseline 10.46 (7.57–11.91) | — |
| All layers, sponge ON, leaving out materials | loss 12.42 | Removing materials reduces the penalty most |

### Interim (DRAFT, 7:01 PM PT)
- Calibration reproducibility: multidb_main, sponge_default, sponge_fit, sponge_filter — v4 params_*.json and log_*.json are byte-identical to v3 (update sequence ran on every iterate with 0 value changes).
- 03_timing in progress (batch 3, 360k runs); calibration chain on multidb_nofrailty.

### Interim (DRAFT, 7:40 PM PT) — finished experiments 01, 03, 08, 09
- Stop rule: 03_timing 90/90 conditions stopped on precision (1,000–1,800 seeds/type, max hw 0.00997; v3 used 300); 08_layer_ablation 32/32 on precision (1,600–1,800; v3 500). 01 (500/type) and 09 (400/type) are fixed-n (max hw 0.019 / 0.021).
- Timing (P(overt), start month 1 → 108): every intervention loses effect with later start; ON stays below OFF at every start month (e.g. organ_perm_scale=0.4: OFF 0.017→0.160, ON 0.012→0.122; vt+0.1: OFF 0.074→0.162, ON 0.050→0.123). Same pattern as v3, within v3's wider CIs; v4 late-start values run ~0.01 lower than v3.
- vt profile: P(overt) falls monotonically with vt 0.30→0.70 (OFF 0.259→0.133, ON 0.210→0.097); P(eliminated) rises more in OFF (0.615→0.780) than ON (0.612→0.682), matching the v3 sponge elimination ceiling.
- Calibrations through metmap_split are done; all those finished so far are byte-identical to v3.

### Interim (DRAFT, 8:33 PM PT) — 07 saturation and calibration chain
- Calibration chain done (CHAIN_DONE): all 16 scenarios have params_*.json and log_*.json byte-identical to v3 (32/32 files), with the update sequence running on every iterate.
- 07_saturation: 36/36 conditions stopped on precision (9,000–10,000 runs per condition; v3 had fewer). Sponge ON lowers P(overt) by about 0.03–0.06 at every shedding level (shed×1: 0.172 → 0.133; shed×64: 0.457 → 0.399).
- Revision of v3's "saturation has no outcome effect". At v4 precision, paired differences (same seeds) show small capacity effects, at most 0.012:
  - capacity 2 vs 40: +0.007 (+0.004, +0.009) at shed×1 and +0.009 at shed×4. An undersized buffer that hits its hard cap does slightly worse.
  - capacity 448 vs 40: −0.002 at shed×1, +0.0045 at shed×16, +0.012 (+0.009, +0.015) at shed×64. An oversized buffer holds more (mean held 30 vs 6) and does slightly worse under high load.
  - So there is a shallow interior optimum near the default capacity of 40 under high load. These are speculative model behaviors. File: data/analysis/saturation_paired_v4.txt.
- 04_pairs: in progress (batch 4, 1.13M runs).
