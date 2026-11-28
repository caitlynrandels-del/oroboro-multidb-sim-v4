"""Shared helpers for the multidb study: per-run patient-level heterogeneity (frailty) on shedding, metrics vs targets."""
import numpy as np, math, copy, json, os
from scipy.stats import gamma as _gamma
import oro_cascade as C
HERE = os.path.dirname(os.path.abspath(__file__))
CAN = ["Prostate", "ER+ Breast", "Lung", "Melanoma", "Colorectal"]
SEEDS = {"Prostate": 17, "ER+ Breast": 42, "Lung": 99, "Melanoma": 123, "Colorectal": 77}
TG = json.load(open(os.path.join(HERE, "..", "data", "targets", "targets.json")))
ORGANS = TG["organs"]

def frailty(seed, k):
    """Patient-level multiplier on the shedding rate, Gamma(shape=k, mean 1), drawn from the counter-based RNG
    (stream 77, month 0, id 0xFACADE) so it is reproducible and independent of all in-model draws. k=None -> 1."""
    if not k: return 1.0
    u = float(C.U(seed, np.array([0xFACADE]), 0, 77)[0]); u = min(max(u, 1e-12), 1 - 1e-12)
    return float(_gamma.ppf(u, a=k, scale=1.0 / k))

def views(G):
    import layers as _L
    G = _L.normalize(G)   # unified layer switches (sponge is a layer)
    out = {}
    for n in CAN:
        q = copy.deepcopy(G); c = G["cancers"][n]
        for k, v in c.get("overrides", {}).items(): q[k] = v
        out[n] = q
    return out

def run_one(name, seed, V, lever=None, record=False, mode="whole", sig=False, observers=None):
    """Run with the per-run frailty applied to shed_rate (shallow copy of the type view)."""
    k = V.get("frailty_k"); g = frailty(seed, k)
    P = V if g == 1.0 else dict(V, shed_rate=V["shed_rate"] * g)
    r = C.run(name, seed, P, lever, mode=mode, record=record, sig=sig, observers=observers); r["frailty"] = g
    return r

def wilson(x, n, z=1.96):
    if n == 0: return (float("nan"), float("nan"))
    p = x / n; d = 1 + z*z/n; c = p + z*z/(2*n); h = z*math.sqrt(p*(1-p)/n + z*z/(4*n*n)); return ((c-h)/d, (c+h)/d)

def org_counts(r): return [int(x) for x in r["overt_org"].split("|")]

def odds_ratio(inv, i, j):
    a = sum(1 for v in inv if v[i] and v[j]); b = sum(1 for v in inv if v[i] and not v[j]); c = sum(1 for v in inv if v[j] and not v[i]); d = len(inv) - a - b - c
    return ((a + .5) * (d + .5)) / ((b + .5) * (c + .5))

def tvd(a, b): return 0.5 * sum(abs(a[o] - b[o]) for o in b)
