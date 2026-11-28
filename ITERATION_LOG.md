# ITERATION_LOG.md (v4 fresh full rerun, 26 Nov 2026; times PT)

1. **5:42 PM. Setup.** New folder `/workspace/oroboro-multidb-sim-v4/`.
   - Copied from v3: code, raw public files, source notes. v3 stays untouched for comparison.
   - No v3 calibration or simulation output was copied; every fit and every sweep is redone from scratch.
2. **5:42–5:43 PM. Access re-check** (`sources/access_check/access_check_v4_*.txt`).
   - MetaTropismDB: HTTP 500, and the https request timed out. Not used.
   - DepMap figshare MetMap direct download: HTTP 403. Not used, not bypassed.
   - All other endpoints were reachable.
   - Re-verified all 23 PubMed IDs via E-utilities (`sources/pubmed_esummary_v4_20261126.json`).
3. **5:43 PM. Targets rebuilt from raw.** All 11 target files are byte-identical to v3's build.
4. **5:43–5:47 PM. v4 code.**
   - `update_sequence.py` gained `apply_obj`, used for in-memory iterate-level updates, and `torch`, the "redstone torch" trigger for validate/autocorrect.
   - `calibrate_v4.py` routes the initial set, **every iterate update**, best-iterate selection, and the final params/log writes through the sequence.
   - `harness_v4.py`:
     - every parameter set goes through the sequence (`register`), and every lever override is torched;
     - **adaptive stop rule**: seeds are added in batches of 200 per type (minimum 400) until the pooled 95% Wilson CI half-width of P(overt), P(reservoir) and P(eliminated) is ≤ 0.01, or the cap is reached;
     - per-batch checkpoints allow resuming after an interruption.
   - `run_sweep_v4.py` caps, in seeds per type: baseline 6,000; ablation, timing, pairs and saturation 2,400.
   - Measured throughput, uncontended: about 1,200 runs/s with the sponge off.
5. **5:48:22 PM. PREFLIGHT PASS** (PREFLIGHT.md). All 42 checks passed:
   - datasets, sponge determinism, observers, reconciliation;
   - layer toggles, 7 layers × sponge OFF/ON;
   - update sequence, including inside a calibration iterate;
   - stop rule.
6. **5:49:48 PM. Main runs started**, gated on PASS:
   - `run_calib_chain_v4.sh`: 16 scenarios;
   - `run_sweep_chain_v4.sh`: waits for the main fit, then runs sweeps; baseline and sens wait for all fits.
7. **6:01 PM.** `multidb_main` done (607 s). Every iterate is bit-identical to v3. params_calibrated.json was written through the update sequence: verified, 0 corrections.
8. **About 6:24 PM.** Layer ablation done: 272,000 runs; stop rule met by precision in 32/32 conditions.
   - Analysis fix: the adaptive stop rule gives conditions different seed counts. Ablation and baseline paired analyses now use the common (type, seed) set, and the pair-interaction standard errors use each condition's own n.
9. **About 6:32 PM.** System interruption (not the user). Nothing was restarted or killed.
10. **6:35:08 PM. SPONGE TOGGLE LIVE.** The sponge is now a standard layer switch, `layers={"sponge": ...}`. Identity check: 0/100 mismatches for OFF, ON, and sponge+immune.
    - `harness_v4` OFF/ON sets and the ablation configs use the switch for all experiments launched from now on.
    - Running processes keep their loaded code, so their outputs are unaffected.
11. **6:47–8:14 PM.** Both chains kept running (more system interruptions about 7:24 PM and 8:14 PM; nothing was restarted or killed).
    - Finished in this order: 03_timing (686k runs, 90/90 precision), 09_vt_profile, then the calibration scenarios one by one through profile_shed2.0. CHAIN_DONE came at about 8:04 PM.
    - Every calibration is byte-identical to v3 (32/32 files).
12. **About 7:11 PM.** Zip fix: the per-batch checkpoint files in `data/sweep/parts_*/batch_*.csv.gz` had pushed the zip to 27 MB. They are now excluded, with a manifest line. The zip went back to about 10–12 MB.
13. **8:01 PM.** 07_saturation finished: 350k runs, 36/36 precision.
    - Paired capacity analysis (`data/analysis/saturation_paired_v4.txt`) shows small but detectable capacity effects. This revises v3's "no effect".
14. **8:42–8:49 PM.** Remaining sweeps finished:
    - 04_pairs: 1.753M runs, 236/236 precision;
    - 00_baseline: 41k runs, 5/5 precision;
    - 05_sensitivity: output byte-identical to v3;
    - fill_gradient and bk_isolation (bookkeeping isolation byte-identical to v3).

    SWEEPS_DONE came at about 8:49 PM.
15. **8:50–8:55 PM.** Ran the full `analyze_v4.py` (all 15 steps, including stoprule and v3compare), `charts_v4.py` (12 charts), the reference table, provenance, and the retroactive update-sequence pass (16 verified, 0 corrections).
16. **About 8:57 PM.** Final docs were written, the draft markers removed, and the v4 zip rebuilt.
