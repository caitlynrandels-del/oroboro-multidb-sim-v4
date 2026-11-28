# PREFLIGHT.md

**PREFLIGHT PASS 2026-11-26 05:48:22 PM PT**

Component self-test run before any main calibration or sweep (`code/preflight.py`). Test parameter set: the prior calibrated parameters (`code/params_prev_calibrated.json`), because the v4 fit does not exist yet. Test outputs are in `data/preflight/`.

| Component | Check | Result | Detail |
|---|---|---|---|
| dataset | MSK-MET clinical_sample (Zenodo 5801902) | PASS | 25779 data lines (incl. any comment header lines) |
| dataset | MSK-MET clinical_patient | PASS | 25779 data lines (incl. any comment header lines) |
| dataset | MSK-MET timeline_diagnosis | PASS | 125873 data lines (incl. any comment header lines) |
| dataset | metsDB bulk samples | PASS | 1786 data lines (incl. any comment header lines) |
| dataset | metsDB scRNA samples | PASS | 296 data lines (incl. any comment header lines) |
| dataset | metsDB spatial samples | PASS | 45 data lines (incl. any comment header lines) |
| dataset | TCGA (cBioPortal API pulls) | PASS | 25 files |
| dataset | MetMap 500 supplement (PMC8439149) | PASS | 25 xlsx files |
| targets | mskmet_per_type_summary.csv | PASS | 5 rows (rebuilt from raw this run) |
| targets | mskmet_first_site_timeline.csv | PASS | 25 rows (rebuilt from raw this run) |
| targets | mskmet_site_cooccurrence.csv | PASS | 30 rows (rebuilt from raw this run) |
| targets | metmap500_lineage_organ_summary.csv | PASS | 48 rows (rebuilt from raw this run) |
| targets | metsdb_metastatic_sample_sites.csv | PASS | 52 rows (rebuilt from raw this run) |
| targets | tcga_mstage_nte.csv | PASS | 6 rows (rebuilt from raw this run) |
| targets | seer_stage_distribution.csv | PASS | 5 rows (rebuilt from raw this run) |
| targets | targets.json prior verified targets | PASS | T_DTC=0.306, T_CIRC_LOSS=0.179, T_EVER_DORM=0.361 |
| sponge | same-seed determinism (OFF and ON each run twice) | PASS | 0 mismatches / 200 |
| sponge | biological sponge disabled == absent (OFF identity) | PASS | 0 mismatches / 100 |
| sponge | biological sponge ON is active (changes some runs) | PASS | 65 / 100 runs differ from OFF |
| sponge | bookkeeping sponge: conservation + Levy match | PASS | 0 failures / 100 |
| observers | background processors + bookkeeping sponge attached: identical per-cell signature | PASS | 0 mismatches / 100 |
| reconciliation | whole vs 4-part delta reconciliation, sponge OFF | PASS | 0 inconsistent / 100 |
| reconciliation | whole vs 4-part delta reconciliation, sponge ON | PASS | 0 inconsistent / 100 |
| sponge | fill-gradient trace + capacity/HardCap fields present | PASS | peak fill 0.8486|0.0000|0.0996|0.0996|0.2572, cap stretch 1.737911713182149 |
| layer | materials toggle (sponge OFF): disabled==absent; enabled neutral (expected); whole-vs-parts OK | PASS | changed 0/50 (16x shed), disabled-vs-absent mismatches 0, reconciliation failures 0 |
| layer | materials toggle (sponge ON): disabled==absent; enabled changes runs; whole-vs-parts OK | PASS | changed 50/50 (16x shed), disabled-vs-absent mismatches 0, reconciliation failures 0 |
| layer | physics toggle (sponge OFF): disabled==absent; enabled neutral (expected); whole-vs-parts OK | PASS | changed 0/50 (16x shed), disabled-vs-absent mismatches 0, reconciliation failures 0 |
| layer | physics toggle (sponge ON): disabled==absent; enabled changes runs; whole-vs-parts OK | PASS | changed 50/50 (16x shed), disabled-vs-absent mismatches 0, reconciliation failures 0 |
| layer | heat toggle (sponge OFF): disabled==absent; enabled neutral (expected); whole-vs-parts OK | PASS | changed 0/50 (16x shed), disabled-vs-absent mismatches 0, reconciliation failures 0 |
| layer | heat toggle (sponge ON): disabled==absent; enabled neutral (expected); whole-vs-parts OK | PASS | changed 0/50 (16x shed), disabled-vs-absent mismatches 0, reconciliation failures 0 |
| layer | immune toggle (sponge OFF): disabled==absent; enabled changes runs; whole-vs-parts OK | PASS | changed 47/50 (16x shed), disabled-vs-absent mismatches 0, reconciliation failures 0 |
| layer | immune toggle (sponge ON): disabled==absent; enabled changes runs; whole-vs-parts OK | PASS | changed 44/50 (16x shed), disabled-vs-absent mismatches 0, reconciliation failures 0 |
| layer | niche toggle (sponge OFF): disabled==absent; enabled changes runs; whole-vs-parts OK | PASS | changed 50/50 (16x shed), disabled-vs-absent mismatches 0, reconciliation failures 0 |
| layer | niche toggle (sponge ON): disabled==absent; enabled changes runs; whole-vs-parts OK | PASS | changed 50/50 (16x shed), disabled-vs-absent mismatches 0, reconciliation failures 0 |
| layer | ecm toggle (sponge OFF): disabled==absent; enabled changes runs; whole-vs-parts OK | PASS | changed 45/50 (16x shed), disabled-vs-absent mismatches 0, reconciliation failures 0 |
| layer | ecm toggle (sponge ON): disabled==absent; enabled changes runs; whole-vs-parts OK | PASS | changed 47/50 (16x shed), disabled-vs-absent mismatches 0, reconciliation failures 0 |
| layer | reseed toggle (sponge OFF): disabled==absent; enabled changes runs; whole-vs-parts OK | PASS | changed 47/50 (16x shed), disabled-vs-absent mismatches 0, reconciliation failures 0 |
| layer | reseed toggle (sponge ON): disabled==absent; enabled changes runs; whole-vs-parts OK | PASS | changed 40/50 (16x shed), disabled-vs-absent mismatches 0, reconciliation failures 0 |
| update sequence | active inside calibration iterates (preflight_tiny: initial set, iterate update, best-iterate selection, final write) | PASS | exit 0; iterate records 1 (verified 1), initial 1, best-select 1, final-write 1; test log entry: 2026-11-26T17:48:19-08:00 'calibrate preflight_tiny iterate 0 -> 1' |
| update sequence | six steps: staged quick fix, UPDATE ALL, hash-verified undo, PT timestamp, identical re-apply, torch->autocorrect | PASS | clamp/type-fix corrections=2; NaN update rejected (committed=False) |
| update sequence | sweep parameter sets pass through the sequence (harness.register); lever overrides torched | PASS | 2 register records, all verified |
| stop rule | adaptive batches stop on CI half-width (test target 0.06) or cap | PASS | precision test: seeds/type [60, 60], max hw [0.0554, 0.0552]; cap test (cap 40): reason cap, seeds 40 |
| stop rule | configured for main runs: target half-width 0.01 on pooled P(overt), P(reservoir), P(eliminated) | PASS | batch 200/type, min 400/type, caps (seeds/type) {'00_baseline': 6000, '08_layer_ablation': 2400, '03_timing': 2400, '04_pairs': 2400, '07_saturation': 2400} |
