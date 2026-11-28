#!/usr/bin/env python3
"""params_provenance.csv for v4. source_row = line number in data_reference_table.csv (header = line 1)."""
import os, json, csv, pandas as pd
import sponge as SPM, layers as LY
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); CD = os.path.join(B, "data", "calibration")
ref = pd.read_csv(os.path.join(B, "data_reference_table.csv"))
def line(tt, q):
    m = ref[(ref.tumor_type == tt) & (ref.quantity == q)]
    return ";".join(str(i + 2) for i in m.index)
prev = json.load(open(os.path.join(B, "code", "params_prev_calibrated.json")))
main = json.load(open(os.path.join(CD, "params_multidb_main.json")))
def ld(s):
    f = os.path.join(CD, f"params_{s}.json"); return json.load(open(f)) if os.path.exists(f) else None
alt = {s: ld(s) for s in ("sponge_default", "sponge_fit", "sponge_filter", "multidb_nofrailty", "multidb_firstsite", "metmap_split")}
prior_prov = pd.read_csv("/workspace/oroboro-datagrounded-sim/params_provenance.csv")
MSKU = "https://zenodo.org/records/5801902"; LUZ = "https://pmc.ncbi.nlm.nih.gov/articles/PMC1853000/"
rows = []
def add(p, t, old, new, row, url, how, status, **kw):
    d = dict(parameter=p, tumor_type=t, prior_calibrated_value=old, v4_value_sponge_off=new, source_row=row, source_url=url, transformation=how, status=status)
    for s, P in alt.items():
        v = kw.get(s)
        d[f"v4_{s}"] = v if v is not None else ""
    rows.append(d)
def g(P, path):
    if P is None: return None
    x = P
    for k in path:
        if x is None or k not in x: return None
        x = x[k]
    return round(x, 6) if isinstance(x, float) else x
def altv(path): return {s: g(P, path) for s, P in alt.items()}
ppr = prior_prov.set_index(["parameter", "tumor_type"])
def prow(p, t):
    try: r = ppr.loc[(p, t)]; return r.source_row, r.source_url
    except KeyError: return "", ""
r, u = prow("shed_rate", "all")
add("shed_rate", "all", round(prev["shed_rate"], 6), round(main["shed_rate"], 6), r, u, "fit so ER+ Breast P(>=1 dormant/disseminated cell alive at month 120)=0.306 (Braun 2005); now jointly with frailty (per-patient Gamma multiplier, mean 1) so the population mean rate rose", "derived", **altv(["shed_rate"]))
r, u = prow("circ_clear_p", "all")
add("circ_clear_p", "all", round(prev["circ_clear_p"], 6), round(main["circ_clear_p"], 6), r, u, "fit so fraction of shed cells cleared in circulation = 0.179 (Luzzi 1998); with sponge ON, cells killed while held in the circulation reservoir count toward this loss", "derived", **altv(["circ_clear_p"]))
r, u = prow("arrest_p", "all")
add("arrest_p", "all", prev["arrest_p"], main["arrest_p"], r, u, "unchanged: CTC half-life hours << 1-month step (Meng 2004)", "derived")
r, u = prow("seed_threshold", "all")
add("seed_threshold", "all", prev["seed_threshold"], main["seed_threshold"], r, LUZ, "prior run: hit bound 0 while fitting ever-dormant 0.361. v4 main: held at 0 (ever-dormant now fitted via the valuation threshold + frailty); sponge_fit scenario re-fitted it (vt frozen)", "derived (bound)", **altv(["seed_threshold"]))
add("salience.valuation_threshold (establishment checkpoint)", "all", prev["salience"]["valuation_threshold"], round(main["salience"]["valuation_threshold"], 6), line("all types (experimental model)", "") or "136", LUZ,
    "fitted (step-capped 0.03/round, best-iterate) toward pooled ever-dormant fraction 0.361 (Luzzi 1998 solitary cells day 3); prior run had it hand-set at 0.65", "derived", **altv(["salience", "valuation_threshold"]))
add("frailty_k (Gamma shape of per-patient shedding multiplier, mean 1)", "all", "not in prior model", round(main.get("frailty_k", float("nan")), 6),
    ";".join(line(t, "frac_ge2_among_any_model_organ (calibration target)") for t in ["Prostate", "ER+ Breast", "Lung", "Melanoma", "Colorectal"]), MSKU,
    "NEW: fitted so pooled model fraction of metastatic patients with >=2 of the 4 model organs matches MSK-MET mean 0.608 (5-type mean of per-type values); floor 0.05, step x0.7-1.4. The Gamma form is an assumption", "derived (form = assumption)", **altv(["frailty_k"]))
r, u = prow("dorm_clear_p", "all")
add("dorm_clear_p", "all", prev["dorm_clear_p"], main["dorm_clear_p"], "", "", "no verified source; hand-set 0.01; sensitivity 0.003/0.03 (sens_dormclr_lo/hi)", "assumption")
for c in main["cancers"]:
    r, u = prow("exit_p", c)
    st = ppr.loc[("exit_p", c)].status if ("exit_p", c) in ppr.index else "assumption"
    add("exit_p", c, round(prev["cancers"][c]["overrides"]["exit_p"], 6), round(main["cancers"][c]["overrides"]["exit_p"], 6), r, u,
        (ppr.loc[("exit_p", c)].transformation if ("exit_p", c) in ppr.index else "") + " [refit in v4]", st, **altv(["cancers", c, "overrides", "exit_p"]))
    for o, v in main["cancers"][c]["organ_permissiveness"].items():
        p = f"organ_permissiveness.{o}"; r, u = prow(p, c)
        pref = v >= 0.95 - 1e-9
        how = ("preferred organ fixed at 0.95 (assumption, for identifiability)" if pref else
               "fit by damped ratio updates so the model's overt-lesion share in this organ matches MSK-MET involvement share normalized over the model's 4 organs (recomputed from downloaded MSK-MET file); metmap_split scenario instead sets colonization from MetMap 500 penetrance")
        add(p, c, round(prev["cancers"][c]["organ_permissiveness"].get(o, float("nan")), 6), round(v, 6), line(c, f"involvement_{o if o != 'lymph' else 'lymph'}") or r, MSKU,
            how, "assumption" if pref else "derived", **altv(["cancers", c, "organ_permissiveness", o]))
for k, v in SPM.DEFAULT_BIO.items():
    how = {"circ_gate": "probability/month a circulating cell is absorbed into the circulation reservoir (x free capacity fraction). sponge_fit scenario fitted it to ever-dormant (0.076)",
           "dorm_gate": "probability/month a committed dormancy-exit attempt is soaked by the organ reservoir instead of colonizing (x free capacity)",
           "capacity": "Levy units per compartment (5 compartments: circulation + 4 organs)", "hardcap_mult": "maximum stretch of capacity (HardCap = capacity x mult)",
           "deform": "fraction of load-driven stretch toward HardCap", "permeability": "release probability/month for held cells (release rate)",
           "kill": "probability/month a held cell is killed (0 = pure buffer; 0.05 in sponge_filter)", "enabled": "switch"}.get(k, "")
    add(f"sponge.{k}", "all", "not in prior model", v, "", "", how + "; no published value exists for this abstract mechanic", "assumption (swept in 01_single_lever/07_saturation)")
for L, P in LY.DEFAULTS.items():
    for k, v in (P.items() if isinstance(P, dict) else []):
        add(f"layer.{L}.{k}", "all", "not in prior model", json.dumps(v) if isinstance(v, (dict, list)) else v, "", "", "layer default; see LAYERS.md (layers are OFF in calibrated runs and enabled only in 08_layer_ablation)", "assumption")
for k, v in main.get("levy_weights", {}).items():
    add(f"levy_weights.{k}", "all", prev["levy_weights"][k], v, "", "", "framework weights from the user's Oroboro definition; unchanged", "framework definition")
cols = list(rows[0].keys())
with open(os.path.join(B, "params_provenance.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(rows)
print(len(rows), "rows")
