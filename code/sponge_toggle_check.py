#!/usr/bin/env python3
"""Identity check: layers={'sponge': False} == old sponge-OFF params; layers={'sponge': True} == old sponge-ON params (P['sponge']=DEFAULT_BIO).
100 same-seed runs each (20 per type), per-cell signature comparison; plus a combined example layers={'sponge': True, 'immune': True}."""
import json, copy, datetime, os
from zoneinfo import ZoneInfo
import mdb, sponge as SPM, layers as LY
HERE = os.path.dirname(os.path.abspath(__file__))
G = json.load(open(os.path.join(HERE, "..", "params_calibrated.json"))); G.pop("_calibration", None); G.pop("sponge", None)
old_off = mdb.views(G); g = copy.deepcopy(G); g["sponge"] = dict(SPM.DEFAULT_BIO); old_on = mdb.views(g)
new_off = mdb.views(dict(G, layers={"sponge": False})); new_on = mdb.views(dict(G, layers={"sponge": True}))
g2 = copy.deepcopy(g); g2["layers"] = {"immune": copy.deepcopy(LY.DEFAULTS["immune"])}; old_combo = mdb.views(g2); new_combo = mdb.views(dict(G, layers={"sponge": True, "immune": True}))
res = dict(off=0, on=0, combo=0, on_differs_from_off=0); n = 0
for c in mdb.CAN:
    for k in range(20):
        seed = G["cancers"][c]["seed"] * 1000 + 7000 + k; n += 1
        a = mdb.run_one(c, seed, old_off[c], sig=True)["_sig"]; b = mdb.run_one(c, seed, new_off[c], sig=True)["_sig"]
        x = mdb.run_one(c, seed, old_on[c], sig=True)["_sig"]; y = mdb.run_one(c, seed, new_on[c], sig=True)["_sig"]
        u = mdb.run_one(c, seed, old_combo[c], sig=True)["_sig"]; v = mdb.run_one(c, seed, new_combo[c], sig=True)["_sig"]
        res["off"] += a != b; res["on"] += x != y; res["combo"] += u != v; res["on_differs_from_off"] += x != a
ts = datetime.datetime.now(ZoneInfo("America/Los_Angeles")).strftime("%Y-%m-%d %I:%M:%S %p PT")
ok = res["off"] == 0 and res["on"] == 0 and res["combo"] == 0
lines = [f"SPONGE TOGGLE {'LIVE' if ok else 'FAILED'} {ts}",
         f"Identity: layers={{'sponge': False}} vs old sponge-OFF: {res['off']} mismatches / {n} same-seed runs (per-cell signature)",
         f"Identity: layers={{'sponge': True}} vs old sponge-ON (P['sponge']=DEFAULT_BIO): {res['on']} mismatches / {n}",
         f"Identity: layers={{'sponge': True, 'immune': True}} vs old-style equivalent: {res['combo']} mismatches / {n}",
         f"Sanity: sponge ON differs from OFF in {res['on_differs_from_off']} / {n} runs (the switch is active)",
         "Interface: P['layers'] = {'sponge': bool|dict, 'materials': bool|dict, 'physics':..., 'heat':..., 'immune':..., 'niche':..., 'ecm':..., 'reseed':...} (layers.normalize; applied in mdb.views and oro_cascade.run)",
         "Scope: used by all experiments launched from now on (harness_v4 OFF/ON parameter sets are built with layers={'sponge': False/True}); processes already running keep their loaded code, and their outputs are unaffected (identity above)."]
open(os.path.join(HERE, "..", "data", "sponge_toggle_status.txt"), "w").write("\n".join(lines) + "\n"); print("\n".join(lines))
