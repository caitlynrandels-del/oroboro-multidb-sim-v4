# UPDATE_SEQUENCE.md (v4): update-handling routine, active from the start

**Code:** `code/update_sequence.py`. **Log:** `data/update_sequence_log.jsonl`, one JSON record per update, with a PT timestamp. **Proof it is active:** PREFLIGHT.md, the "update sequence" rows.

## The sequence (user's step name → operation)
| # | Step | Operation | Recorded check |
|---|---|---|---|
| 1 | **quick fix** | Apply the proposed change to a **staged copy**. The live parameters and files are not touched. | Staged SHA-256 and the changed keys |
| 2 | **UPDATE ALL** | Propagate the change to every dependent: the iterate checkpoint `iterate_<scenario>.json`, or a mirror file such as `params_calibrated.json`. The dependents are written only after verification passes. | Dependent paths and hashes |
| 3 | **undo** | Discard the staged copy and verify the live state still equals the pre-update snapshot byte for byte. | `restore_exact` (SHA-256) |
| 4 | **Timestamp** | Log the change with a PT timestamp and before/after hashes. | `timestamp_pt` |
| 5 | **do it again** | Re-apply the same change from the restored snapshot and require a byte-identical result. This is the determinism/idempotence check. | `identical` |
| 6 | **"syntax" → "autocorrect"** | Validate schema, types and ranges. Auto-correct only clearly invalid formatting: numeric string → number, probability outside [0,1] → clamped. Every correction is logged. Non-finite or negative positive-only values are **rejected**, not "fixed", and the update is then not applied. | `corrections`, `errors` |

### The "redstone torch"
At the user's request, the quick-fix/syntax trigger is treated as **"throwing a redstone torch at it"**. In Minecraft, a redstone torch is a signal source that powers, or re-powers, a circuit.

In code this is `update_sequence.torch(params)`, the trigger that fires the validate/autocorrect pass (step 6). It is called:
- inside every `apply_update` and `apply_obj`, where the record shows `"trigger": "redstone torch"`;
- directly on every sweep lever override, with no logging and a hard error if anything needs correcting.

The metaphor adds **no semantics** beyond firing that pass and logging it.

## Where it runs (every parameter-update path, from the start)
| Path | Function |
|---|---|
| Calibration: initial parameter set | `apply_obj` |
| Calibration: **every iterate update** (the v3 gap) | `apply_obj` with mirror `iterate_<scenario>.json` |
| Calibration: best-iterate selection before the final evaluation | `apply_obj` |
| Calibration: final `params_<scenario>.json` and `log_<scenario>.json` writes | `apply_update` |
| `params_calibrated.json` write | `apply_update` |
| Every sweep parameter set (OFF/ON/FIT/FILTER/SDEF, ablation layer sets, alternative fits) | `harness_v4.register` → `apply_obj` |
| Every sweep lever override | `torch` (validation; any correction or error stops the experiment) |

If verification fails, the update is not applied and calibration stops with an error. So a corrupted or non-deterministic update cannot silently enter a run.

## Result
Final result (from `data/update_sequence_log.jsonl`, 291 records, 5:46:47 PM to 8:55:02 PM PT):

| Path | Records |
|---|---|
| Calibration iterate updates (`apply_obj`, mirrored to `iterate_<scen>.json`) | 136 |
| Other calibration writes (initial set, best-iterate selection, final params/log via `apply_update`) | 52 |
| Harness parameter-set registrations, lever overrides torched | 85 |
| Retroactive verification of all 16 params files (8:55 PM PT) | 16 |
| Preflight tests | 2 |

- Undo restored exactly: 291/291. "Do it again" was byte-identical: 291/291.
- Autocorrect made 0 corrections in production. The only corrections were the deliberate preflight self-test: 2 clamp/type fixes and 1 NaN update rejected.
- Effect on results: none. All 16 calibrations are byte-identical to v3, which ran without the per-iterate sequence. So the routine validates without altering values.
- Torch: fired on every path above. No production torch raised an error.
