#!/usr/bin/env python3
"""Sponge fill-level ('heat-trace / moisture') gradient per compartment over time, ON set, calibrated load and a high-load
stress (shed_mult=16). Also the release-later check: month of first overt lesion for cells that passed through a sponge.
Writes data/sponge/fill_gradient_<cond>.csv (month x compartment mean fill fraction, 95% band across runs) and summary json."""
import os, json, numpy as np, pandas as pd
from multiprocessing import Pool
import harness_v4 as H, mdb
OUT = os.path.join(mdb.HERE, "..", "data", "sponge"); os.makedirs(OUT, exist_ok=True)
NS = int(os.environ.get("ORO_NSEED_FILL", 300))
def task(a):
    cond, lev, c, k = a
    V = H.PSETS["ON"][c]; seed = V["cancers"][c]["seed"] * 1000 + k
    r = mdb.run_one(c, seed, V, lev)
    return cond, c, r["_sp_trace"], r["sp_hardcap_months"], r["sp_cap_max_ratio"]
if __name__ == "__main__":
    conds = {"calibrated": {}, "shed_x16": {"shed_mult": 16}, "shed_x16_cap14": {"shed_mult": 16, "sp_capacity": 14}}
    tasks = [(cn, lv, c, k) for cn, lv in conds.items() for c in mdb.CAN for k in range(NS)]
    res = {}
    with Pool(8) as pool:
        for cn, c, tr, hc, cm in pool.imap_unordered(task, tasks, chunksize=20): res.setdefault((cn, c), []).append((tr, hc, cm))
    summ = {}
    for (cn, c), L in res.items():
        T = np.stack([x[0] for x in L])   # runs x months x comp
        orgs = ["circulation"] + mdb.ORGANS[c]
        rows = []
        for m in range(T.shape[1]):
            r = dict(month=m + 1)
            for j, o in enumerate(orgs):
                r[f"mean[{o}]"] = T[:, m, j].mean(); r[f"p97.5[{o}]"] = np.percentile(T[:, m, j], 97.5)
            rows.append(r)
        pd.DataFrame(rows).to_csv(os.path.join(OUT, f"fill_gradient_{cn}_{c.replace('+','plus').replace(' ','_')}.csv"), index=False)
        hcm = np.array([[int(v) for v in x[1].split("|")] for x in L])
        summ[f"{cn}|{c}"] = dict(runs=len(L), peak_mean_fill={o: float(T[:, :, j].mean(axis=0).max()) for j, o in enumerate(orgs)},
                               frac_runs_hitting_hardcap={o: float((hcm[:, j] > 0).mean()) for j, o in enumerate(orgs)},
                               mean_cap_stretch=float(np.mean([x[2] for x in L])))
    json.dump(summ, open(os.path.join(OUT, "fill_gradient_summary.json"), "w"), indent=1)
    print("done", len(summ))
