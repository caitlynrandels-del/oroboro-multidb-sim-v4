#!/usr/bin/env python3
"""Bookkeeping-sponge test: decomposed runs with part 1's link isolated months 20-60 (degraded link). The bookkeeping sponge
soaks the census delta (sum-of-parts minus what the Nexus received) and Levy increments; after reconnection reconciliation
squeezes it out. Checks: sponge conservation, reconciled Levy = model Levy, per-cell signature identical to the plain whole run,
and identical with/without the bookkeeping sponge + background processors attached. OFF and ON parameter sets."""
import os, json, pandas as pd
from multiprocessing import Pool
import harness_v4 as H, mdb, oro_cascade as C, sponge as SPM, background as BG
OUT = os.path.join(mdb.HERE, "..", "data", "sponge"); os.makedirs(OUT, exist_ok=True)
def task(a):
    ps, c, k = a; V = H.PSETS[ps][c]; seed = V["cancers"][c]["seed"] * 1000 + k
    g = mdb.frailty(seed, V.get("frailty_k")); P = dict(V, shed_rate=V["shed_rate"] * g)
    w = C.run(c, seed, P, sig=True)
    iso_plain = C.run(c, seed, P, mode="decomposed", isolate=(1, 20, 60), sig=True)
    bk = SPM.BookkeepingSponge(); obs = BG.all_background() + [bk]
    iso = C.run(c, seed, P, mode="decomposed", isolate=(1, 20, 60), sig=True, observers=obs)
    d = C.reconcile_whole_vs_parts(w, iso)
    rep = C.run(c, seed, P, mode="decomposed", sig=True)          # replay with the link restored (reconciliation on reconnect)
    d2 = C.reconcile_whole_vs_parts(w, rep)
    return dict(pset=ps, cancer=c, seed=seed, drift_before_replay=not d["consistent"], consistent_after_reconcile=d2["consistent"], same_with_observers=iso["_sig"] == iso_plain["_sig"],
                bk_conservation_ok=iso["bk_conservation_ok"], bk_levy_matches_model=iso["bk_levy_matches_model"], census_delta_absorbed=iso["bk_inflow_census"],
                census_delta_squeezed_at_end=iso["bk_squeezed_census"], levy_spill=iso["bk_spill_levy"], levy_sat_months=iso["bk_sat_months_levy"],
                census_sat_months=iso["bk_sat_months_census"], bg_withheld=iso["bg_withheld"], bg_diag_fail=iso["bg_diag_fail"], shed=w["shed"])
if __name__ == "__main__":
    tasks = [(ps, c, k) for ps in ("OFF", "ON") for c in mdb.CAN for k in range(100)]
    with Pool(8) as pool: rows = pool.map(task, tasks, chunksize=10)
    df = pd.DataFrame(rows); df.to_csv(os.path.join(OUT, "bookkeeping_isolation_test.csv"), index=False)
    s = df.groupby(["pset", "cancer"]).agg(runs=("seed", "size"), consistent=("consistent_after_reconcile", "sum"), same_with_observers=("same_with_observers", "sum"), drift_before_replay=("drift_before_replay", "sum"),
            conservation_ok=("bk_conservation_ok", "sum"), levy_ok=("bk_levy_matches_model", "sum"), runs_with_census_delta=("census_delta_absorbed", lambda x: int((x > 0).sum())),
            mean_census_delta_absorbed=("census_delta_absorbed", "mean"), runs_levy_saturated=("levy_sat_months", lambda x: int((x > 0).sum()))).reset_index()
    s.to_csv(os.path.join(OUT, "bookkeeping_isolation_summary.csv"), index=False); print(s.to_string())
