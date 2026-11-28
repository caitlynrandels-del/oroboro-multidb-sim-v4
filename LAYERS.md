# LAYERS.md: optional layers (modular, switchable), v4

**v4 unified switch interface (live since 6:35:08 PM PT; `data/sponge_toggle_status.txt`).** The sponge is now a standard layer. Every layer, sponge included, is switched the same way:

`P["layers"] = {"sponge": True/False, "materials": True/False, "physics": ..., "heat": ..., "immune": ..., "niche": ..., "ecm": ..., "reseed": ...}`

- A dict instead of `True` sets that layer's parameters.
- Each layer is independently toggleable in any configuration (`layers.normalize`, applied in `mdb.views` and `oro_cascade.run`).
- Backward compatible, checked on 100 same-seed runs for each case, with 0 mismatches:
  - `{"sponge": False}` = old sponge-OFF;
  - `{"sponge": True}` = old sponge-ON;
  - `{"sponge": True, "immune": True}` = old-style equivalent.
- All experiments launched after 6:35 PM PT use this interface. The sweep parameter sets are OFF = `{"sponge": False}` and ON = `{"sponge": True}`.

| # | Layer | Acts on | Mechanism | Parameters (assumptions) |
|---|---|---|---|---|
| 0 | `sponge`: biological buffer | circulating cells and dormancy-exit attempts | Capacity-limited reservoirs (circulation + 4 organs), membrane gating, permeability, deformable capacity up to HardCap, Levy-measured content, fill-gradient trace. See SPONGE_MODULE.md. The bookkeeping sponge is a separate read-only observer, not a layer. | `sponge.DEFAULT_BIO` |


Each layer lives in `code/layers.py`. A layer is switched on with `P["layers"][name]["enabled"] = True`. With no `layers` key, the model is bit-identical to the core v3 model; this was checked on 300 runs with the sponge on and off. Every layer passes whole-vs-4-part delta reconciliation, census, mesh-consensus and sponge-conservation checks; test runs are in the ITERATION_LOG.

**Every numeric layer parameter is an assumption.** I did not find published values I could verify for these abstract model quantities. The structure of each layer follows standard concepts (named below), but no number is taken from a paper. ECM stiffness is used only as an assumed ordinal ranking. No citation is attached.

| # | Layer | Acts on | Mechanism | Parameters (assumptions) |
|---|---|---|---|---|
| 1 | `materials`: sponge body | sponge only | **Porosity** scales effective capacity (× porosity/porosity_ref). Saturation curve: availability = 1 − (fill/cap)^n instead of the linear rule. **Hysteresis**: release is ×(1−h) while filling and ×(1+h) while draining. **Elasticity** sets how fast capacity stretches or relaxes (0.4 × elasticity per month; the core uses 0.2). | porosity 0.7 (ref 0.5), n = 2, h = 0.5, elasticity 0.5 |
| 2 | `physics`: absorption/release | sponge only | **Pressure-driven entry**: gate × (1 + k_p × circulating load / rest_load), capped at ×3. **Diffusion**: release × max(0, 1 + D × (own fill fraction − mean fill fraction)). **Mechanical compression**: an over-full compartment is squeezed, release × (1 + k_m × excess fill fraction). | k_p 1, D 1, k_m 2 |
| 3 | `heat`: heat-transfer analogy | observation only | The fill fraction is a "temperature". It diffuses toward the compartment mean and dissipates each month. The resulting field (heat-trace gradient) is logged and never fed back. | diffusion 0.2, dissipation 0.1/month |
| 4a | `immune`: surveillance with exhaustion | circulating + dormant clearance | Clearance × (1 + boost / (1 + active cells / K)): strong at low disseminated load, exhausted at high load. Uses last month's reconciled load. | boost 1, K 5 cells |
| 4b | `niche`: stromal/niche support | dormant cells in the preferred organ | A capacity-limited niche. While preferred-organ dormant occupancy (last month) is below the slot number, dormant clearance there is × (1 − protection) and dormancy depth gets an extra restore. | protection 0.5, slots 5, restore bonus 0.02/month |
| 4c | `ecm`: ECM stiffness | arrest routing + colonization threshold | Organ stiffness ranking (assumed): bone 1.0 > skin 0.5 > liver 0.4 > lung 0.3 > lymph = peritoneum 0.2 > brain 0.1. Arrival weight × (1 + 0.5 × (s − mean)); colonization threshold − 0.05 × standardized stiffness. | as listed |
| 5 | `reseed`: metastasis-from-metastasis | new circulating cells | Each overt lesion sheds Poisson(rate) new circulating cells per month (Levy +7 each). They inherit the parent's epigenetic state and fitness. Capped at 200 per part. Motivation: MSK-MET shows multi-organ involvement and positive site co-occurrence, which secondary seeding could produce. | rate 0.02/lesion/month |

Layers 1–2 act only on the biological sponge, so they are expected to be neutral when the sponge is off. Layer 3 is neutral by construction (observer). Both expectations are tested in the ablation, not assumed.

## Ablation design (`run_sweep_v3.py ablation` → `data/sweep/summary_08_layer_ablation.csv`; flags in `data/analysis/layer_ablation_flags.csv`)
- 16 configurations: none, each layer alone (7), all on, and leave-one-out (7).
- Each configuration is run with the sponge OFF and with the sponge ON (default biological sponge).
- 500 seeds × 5 tumor types per condition, with the same seeds in every condition.
- A layer configuration is **flagged** for an outcome when its point estimate falls outside the 95% CI of the matching baseline ("none" with the same sponge setting). Outcomes:
  - P(any overt);
  - P(any dormant);
  - fraction of shed cells cleared;
  - preferred-organ share of lesions;
  - mean organ TVD vs MSK-MET involvement;
  - multi-organ fraction;
  - composite calibration loss.
- CIs: Wilson for proportions; bootstrap over runs (1,000 resamples) for cleared fraction, preferred share, TVD and composite loss.

## v4 results (layer ablation, 32 configs, 1,600 common seeds/type, all at precision)
- **sponge (layer 0):** ON vs OFF changes P(overt) by −0.039 (−0.044, −0.034).
- **heat:** neutral in both sponge states.
- **materials, physics:** neutral with the sponge OFF. With it ON:
  - materials only: P(overt) −0.012, loss 12.3;
  - physics only: loss 13.0, vs 10.5.
- **immune:** cleared fraction +0.07 to +0.08 and P(overt) −0.011.
- **ecm:** organ-share TVD 0.047 → 0.117 (OFF).
- **reseed:** multi-organ fraction 0.479 → 0.571 (OFF).
- **niche:** best single-layer loss (5.19 OFF, n.s.).
- **All layers:**
  - sponge OFF: loss 7.99 vs 5.75, paired difference +2.24 (0.33–4.28), which is significant (v3: n.s.); leaving out ECM gives 6.57.
  - sponge ON: loss 15.40 vs 10.46.

Table: `data/analysis/layer_ablation_flags.csv`. Chart: `charts/10_layer_ablation.png`.
