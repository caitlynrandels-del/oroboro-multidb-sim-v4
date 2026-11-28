#!/usr/bin/env python3
"""Check that the revised oro_cascade.py reproduces the previous version exactly when 'organ_arrival' is absent."""
import importlib.util, sys, os, json, copy
HERE = os.path.dirname(os.path.abspath(__file__))
def load(path, name):
    sp = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
OLD = load("/workspace/oroboro-datagrounded-sim/oro_cascade.py", "old"); NEW = load(os.path.join(HERE, "oro_cascade.py"), "new")
sys.path.insert(0, HERE); import pcfg
out = {}
for label, path, nseed in (("prev_calibrated", os.path.join(HERE, "params_prev_calibrated.json"), 150), ("handset", os.path.join(HERE, "params_handset.json"), 6)):
    P = pcfg.load(path); V = pcfg.views(P); n = bad = 0
    for c in P["cancers"]:
        for k in range(nseed):
            sd = P["cancers"][c]["seed"] * 1000 + k
            for mode in ("whole", "decomposed"):
                a = OLD.run(c, sd, V[c], None, mode=mode, sig=True, record=(k < 3)); b = NEW.run(c, sd, V[c], None, mode=mode, sig=True, record=(k < 3))
                same = all((a[x] == b[x]) for x in a if x not in ("_events", "_chronicle")) and a.get("_events") == b.get("_events")
                n += 1; bad += (not same)
    out[label] = dict(runs_compared=n, mismatches=bad)
print(json.dumps(out)); json.dump(out, open(os.path.join(HERE, "..", "data", "verify_compat.json"), "w"), indent=1)
