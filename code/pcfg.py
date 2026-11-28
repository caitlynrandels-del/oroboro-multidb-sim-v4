"""Per-tumor-type parameter views. The model (oro_cascade.py) is unchanged: it reads global keys from P.
Here each tumor type gets its own copy of P with P['cancers'][name]['overrides'] merged on top (parameters only)."""
import copy, json, os
HERE = os.path.dirname(os.path.abspath(__file__))
def _merge(a, b):
    for k, v in b.items():
        if isinstance(v, dict) and isinstance(a.get(k), dict): _merge(a[k], v)
        else: a[k] = copy.deepcopy(v)
    return a
def load(path=None):
    path = path or os.environ.get("ORO_PARAMS", os.path.join(HERE, "params_calibrated.json"))
    with open(path) as f: return json.load(f)
def views(P):
    out = {}
    for name, c in P["cancers"].items():
        q = copy.deepcopy(P); _merge(q, c.get("overrides", {})); out[name] = q
    return out
