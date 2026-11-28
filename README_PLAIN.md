# README_PLAIN.md: v4 in plain language

**What this is.** A computer toy model of how cancer cells that spread might travel, sleep, get cleared or grow, run thousands of times per setting. It is a speculative test bed for model architecture. It is **not** medical advice, and it makes no clinical claims.

**What v4 was for.** v4 does not re-ask whether the interventions work; earlier runs already covered that. It asks:
- Does the "sponge" (a holding buffer that soaks up wandering cells) change results when every comparison is measured equally precisely?
- What do the optional extra layers do?
- Do fits to public data still hold?
- Does the new update safety routine change anything?
- Does everything reproduce?

**How it was run.**
- A 42-point preflight check passed first, at 5:48 PM PT.
- Then every fit and every simulation was redone from scratch.
- For the key comparisons, the model kept adding batches of simulated patients until each answer was pinned down to within ±1 percentage point (95% confidence). Every one of those 399 settings got there before its cap. In total about 3.8 million simulated runs.

**Main findings.**
1. **Sponge on vs off.**
   - With the sponge on, fewer runs grow a visible tumour: 13.3% vs 17.2%, a difference of about 3.9 points (3.4–4.4).
   - More runs keep sleeping cells "on hold": +10.8 points.
   - Fewer runs end fully clean: −7.1 points.
   - The first visible tumour comes later (month 62 vs 51).
   - Same as v3, now more precise.
2. **The sponge sets a ceiling.** Even the strongest settings clear only about 72–76% of runs when the sponge is on, because some cells stay parked in it. The same settings reach about 86–100% when it is off.
3. **Layers.**
   - "Heat" does nothing (it only watches).
   - "Materials" and "physics" matter only when the sponge is on.
   - The immune layer clears more cells.
   - The ECM layer makes the organ pattern fit the public data worse.
   - The reseed layer creates more multi-organ spread.
   - Turning on all layers makes the fit to public data worse, now clearly so even with the sponge off. This is mostly because of ECM.
4. **New this time:** the sponge's size matters a little. Too small and it overflows; too big under heavy load and it stores (and later releases) more cells. The best size is close to the default. The effect is about 1 point or less, much smaller than having the sponge at all.
5. **Reproducibility.** All 16 fits to public data came out byte-for-byte the same as v3, even though every update step now passes through the safety routine. The routine checked everything and changed nothing.
6. **Safety routine ("redstone torch").** "Throwing a redstone torch at it" is just the trigger name for the check-and-autocorrect pass. It fired on 291 updates and made 0 real corrections. The only corrections were the ones deliberately planted in the preflight test.

**Sources.** The public datasets are the same as in v3 (MSK-MET, metsDB, TCGA, MetMap supplement, SEER and literature anchors). Two sources were still unavailable and were skipped, not bypassed:
- MetaTropismDB (server error);
- a DepMap direct download (access denied).

**Where to look.** RESULTS_SUMMARY.md (full numbers), charts/ (12 charts), data/analysis/ (tables), PREFLIGHT.md, LAYERS.md, SPONGE_MODULE.md, UPDATE_SEQUENCE.md.
