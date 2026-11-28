#!/usr/bin/env python3
"""Analysis of v4 outputs -> data/analysis/*.csv + key_numbers.json. Every number reported in the docs comes from here."""
import os, glob, json, glob, math, itertools
import numpy as np, pandas as pd
import mdb, fitscore as FS
from mdb import CAN, ORGANS, TG
B = os.path.join(mdb.HERE, ".."); SW = os.path.join(B, "data", "sweep"); CALD = os.path.join(B, "data", "calibration")
OUT = os.path.join(B, "data", "analysis"); os.makedirs(OUT, exist_ok=True)
KEY = {}; RNG = np.random.default_rng(20261126)
def W(x, n): lo, hi = mdb.wilson(int(x), int(n)); return lo, hi
def rawf(name): f = os.path.join(SW, f"raw_{name}.csv.gz"); return pd.read_csv(f, low_memory=False) if os.path.exists(f) else None
def summ(name): f = os.path.join(SW, f"summary_{name}.csv"); return pd.read_csv(f) if os.path.exists(f) else None
def oc(df): return np.array([[int(v) for v in s.split("|")] for s in df.overt_org]) if len(df) else np.zeros((0, 4), int)

# ---------------- metrics from raw runs (sweep) incl. calibration-style fit
def eval_like(df):
    """Build the per-type dict fitscore expects from sweep raw rows (whole condition, all types)."""
    A = {}; shed = df.shed.sum()
    for c in CAN:
        d = df[df.cancer == c]; M = oc(d); les = M.sum(axis=0); tot = les.sum(); inv = M[d.overt.values > 0] > 0; nk = inv.sum(axis=1)
        A[c] = dict(p_dtc=float((d.dorm_alive > 0).mean()), p_ov60=float(((d.first_overt_month > 0) & (d.first_overt_month <= 60)).mean()),
                    p_ov120=float((d.overt > 0).mean()), share={o: (les[i] / tot if tot else float("nan")) for i, o in enumerate(ORGANS[c])},
                    first_share={o: float("nan") for o in ORGANS[c]}, frac_ge2=float((nk >= 2).mean()) if len(nk) else float("nan"))
    pooled = dict(circ_loss=(df.clr_circ.sum() + df.get("clr_sponge_circ", pd.Series([0])).sum()) / max(1, shed), ever_dorm=df.ever_dorm_cells.sum() / max(1, shed))
    return A, pooled
def cond_metrics(d):
    A, pooled = eval_like(d); L, Z = FS.loss(A, pooled)
    tv = [Z[f"tvd[{c}]"] * FS.TOL["tvd"] for c in CAN if f"tvd[{c}]" in Z]; ge = [A[c]["frac_ge2"] for c in CAN if not math.isnan(A[c]["frac_ge2"])]
    return dict(p_overt=(d.overt > 0).mean(), p_dorm=(d.dorm_alive > 0).mean(), cleared=d.cleared.sum() / max(1, d.shed.sum()),
                pref_share=d.overt_preferred.sum() / max(1, d.overt.sum()), tvd_mean=float(np.mean(tv)) if tv else float("nan"),
                ge2_mean=float(np.mean(ge)) if ge else float("nan"), loss=L, ever_dorm=pooled["ever_dorm"], circ_loss=pooled["circ_loss"])
def boot_ci(d, key, nb=1000):
    """bootstrap over runs within type (stratified)"""
    groups = [d[d.cancer == c] for c in CAN]; vals = []
    for _ in range(nb):
        s = pd.concat([g.iloc[RNG.integers(0, len(g), len(g))] for g in groups if len(g)])
        vals.append(cond_metrics(s)[key])
    return float(np.nanpercentile(vals, 2.5)), float(np.nanpercentile(vals, 97.5))

# ---------------- A. calibration fits
def calibration():
    rows = []; prm = []
    prev = json.load(open(os.path.join(mdb.HERE, "params_prev_calibrated.json")))
    for f in sorted(glob.glob(os.path.join(CALD, "params_*.json"))):
        sc = os.path.basename(f)[7:-5]; G = json.load(open(f)); cal = G.get("_calibration", {}); A = cal.get("fit"); pooled = cal.get("pooled", {})
        if not A: continue
        r = dict(scenario=sc, loss=cal.get("loss"), best_iter=cal.get("best_iter"), circ_loss=pooled.get("circ_loss"), ever_dorm=pooled.get("ever_dorm"),
                 p_dtc_breast=A["ER+ Breast"]["p_dtc"], multi_model=pooled.get("multi_model"), multi_target=pooled.get("multi_target"))
        for c in CAN:
            inc = TG["prior"]["incidence"][c]; r[f"inc[{c}]"] = (A[c]["p_ov60"] if inc and inc[0] == 60 else A[c]["p_ov120"])
            r[f"inc_target[{c}]"] = inc[1] if inc else None
            ts = TG["organ_share_first_site" if "firstsite" in sc else "organ_share_involvement"][c]
            sh = A[c]["first_share" if "firstsite" in sc else "share"]
            r[f"tvd[{c}]"] = 0.5 * sum(abs(sh[o] - ts[o]) for o in ts) if not any(v != v for v in sh.values()) else None
            r[f"ge2[{c}]"] = A[c]["frac_ge2"]; r[f"ge2_target[{c}]"] = TG["multi_organ"][c]["frac_ge2_among_any_model_organ"]
            r[f"lesions_per_met_run[{c}]"] = A[c].get("lesions_per_met_run"); r[f"organs_per_met_run[{c}]"] = A[c].get("mean_organs")
            r[f"p_dtc[{c}]"] = A[c]["p_dtc"]; r[f"p_dorm120[{c}]"] = A[c]["p_dorm120"]
            for o in ORGANS[c]: r[f"share_{o}[{c}]"] = sh[o]
            for k, v in A[c].get("OR", {}).items(): r[f"OR_{k}[{c}]"] = v
        rows.append(r)
        p = dict(scenario=sc, circ_clear_p=G["circ_clear_p"], valuation_threshold=G["salience"]["valuation_threshold"], seed_threshold=G["seed_threshold"],
                 shed_rate=G["shed_rate"], frailty_k=G.get("frailty_k"), sponge_circ_gate=(G.get("sponge") or {}).get("circ_gate"), sponge_kill=(G.get("sponge") or {}).get("kill"))
        for c in CAN:
            p[f"exit_p[{c}]"] = G["cancers"][c]["overrides"]["exit_p"]
            for o in ORGANS[c]: p[f"perm_{o}[{c}]"] = G["cancers"][c]["organ_permissiveness"][o]
            if "organ_arrival" in G["cancers"][c]:
                for o in ORGANS[c]: p[f"arrival_{o}[{c}]"] = G["cancers"][c]["organ_arrival"][o]
        prm.append(p)
    p = dict(scenario="PRIOR_datagrounded_main_MSK", circ_clear_p=prev["circ_clear_p"], valuation_threshold=prev["salience"]["valuation_threshold"],
             seed_threshold=prev["seed_threshold"], shed_rate=prev["shed_rate"], frailty_k=prev.get("frailty_k"))
    for c in CAN:
        p[f"exit_p[{c}]"] = prev["cancers"][c]["overrides"]["exit_p"]
        for o, v in prev["cancers"][c]["organ_permissiveness"].items(): p[f"perm_{o}[{c}]"] = v
    prm.append(p)
    df = pd.DataFrame(rows); df.to_csv(os.path.join(OUT, "calibration_fit_table.csv"), index=False)
    pd.DataFrame(prm).to_csv(os.path.join(OUT, "calibration_params_by_scenario.csv"), index=False)
    # identifiability: shed-rate profile, loss with vs without multi-organ terms
    prof = []
    for f in sorted(glob.glob(os.path.join(CALD, "params_profile_shed*.json"))) + [os.path.join(CALD, "params_multidb_main.json")]:
        if not os.path.exists(f): continue
        G = json.load(open(f)); Z = G["_calibration"].get("loss_terms", {})
        if not Z: continue
        allz = np.mean([v * v for v in Z.values()]); nog = np.mean([v * v for k, v in Z.items() if not k.startswith("ge2")])
        noorg = np.mean([v * v for k, v in Z.items() if not k.startswith(("ge2", "tvd"))])
        prof.append(dict(scenario=os.path.basename(f)[7:-5], shed_rate=G["shed_rate"], frailty_k=G.get("frailty_k"), loss_all=allz, loss_without_multiorgan=nog,
                         loss_incidence_dtc_attrition_only=noorg, ge2_sq=np.mean([v * v for k, v in Z.items() if k.startswith("ge2")]),
                         p_dtc_z=Z.get("p_dtc[ER+ Breast]"), circ_z=Z.get("circ_loss"), ever_z=Z.get("ever_dorm")))
    pd.DataFrame(prof).sort_values("shed_rate").to_csv(os.path.join(OUT, "identifiability_shed_profile.csv"), index=False)
    # MetMap agreement: Spearman between fitted (MSK-driven) permissiveness and MetMap 500 penetrance, per type
    from scipy.stats import spearmanr
    ag = []
    if os.path.exists(os.path.join(CALD, "params_multidb_main.json")):
        G = json.load(open(os.path.join(CALD, "params_multidb_main.json")))
        for c in CAN:
            mp = TG["metmap"][c]["mean_penetrance"]; os_ = [o for o in ORGANS[c] if mp.get(o) is not None]
            a = [G["cancers"][c]["organ_permissiveness"][o] for o in os_]; b = [mp[o] for o in os_]
            ms = [TG["organ_share_involvement"][c][o] for o in os_]
            rho, pv = spearmanr(a, b) if len(os_) >= 3 else (float("nan"), float("nan")); rho2, _ = spearmanr(ms, b) if len(os_) >= 3 else (float("nan"), 0)
            ag.append(dict(cancer=c, organs=";".join(os_), fitted_perm=";".join(f"{x:.3f}" for x in a), metmap_penetrance=";".join(f"{x:.3f}" for x in b),
                           msk_involvement=";".join(f"{x:.3f}" for x in ms), spearman_fittedperm_vs_metmap=rho, spearman_msk_vs_metmap=rho2,
                           metmap_top=os_[int(np.argmax(b))], msk_top=os_[int(np.argmax(ms))]))
    pd.DataFrame(ag).to_csv(os.path.join(OUT, "metmap_vs_msk_agreement.csv"), index=False)
    KEY["calibration"] = df.set_index("scenario")[["loss", "circ_loss", "ever_dorm", "p_dtc_breast", "multi_model", "multi_target"]].to_dict("index") if len(df) else {}

# ---------------- B. baseline OFF vs ON
def baseline():
    raw = rawf("00_baseline")
    if raw is None: return
    rows = []
    for ps in raw.pset.unique():
        for c in CAN + ["ALL"]:
            d = raw[(raw.pset == ps) & ((raw.cancer == c) | (c == "ALL"))]; n = len(d)
            res = (d.dorm_alive + d.sponge_alive) > 0; el = (d.overt == 0) & res.eq(False)
            r = dict(pset=ps, cancer=c, runs=n)
            for k, s in (("p_overt", d.overt > 0), ("p_dorm", d.dorm_alive > 0), ("p_reservoir", res), ("p_eliminated", el)):
                r[k] = s.mean(); r[k + "_lo"], r[k + "_hi"] = W(s.sum(), n)
            r.update(shed_mean=d.shed.mean(), cleared_frac=d.cleared.sum() / max(1, d.shed.sum()), ever_dorm=d.ever_dorm_cells.sum() / max(1, d.shed.sum()),
                     overt_mean=d.overt.mean(), pref_share=d.overt_preferred.sum() / max(1, d.overt.sum()), lesions=int(d.overt.sum()),
                     colonize_per_exit=d.ev_colonize.sum() / max(1, d.ev_exit.sum()), sponge_held_mean=d.sponge_alive.mean(),
                     absorbed_per_run=(d.sp_n_abs_circ + d.sp_n_abs_dorm).mean(), released_then_overt=int(d.sp_rel_dorm_to_overt.sum()),
                     first_overt_median=float(d.first_overt_month[d.first_overt_month > 0].median()) if (d.first_overt_month > 0).any() else float("nan"),
                     first_overt_mean=float(d.first_overt_month[d.first_overt_month > 0].mean()) if (d.first_overt_month > 0).any() else float("nan"),
                     levy_mean=d.levy.mean())
            if r["lesions"]:
                r["pref_share_lo"], r["pref_share_hi"] = W(d.overt_preferred.sum(), d.overt.sum())
            if c != "ALL":
                M = oc(d).sum(axis=0); tot = M.sum()
                for i, o in enumerate(ORGANS[c]): r[f"share_{o}"] = M[i] / tot if tot else float("nan")
                ts = TG["organ_share_involvement"][c]; r["tvd_msk"] = 0.5 * sum(abs(M[i] / tot - ts[o]) for i, o in enumerate(ORGANS[c])) if tot else float("nan")
            rows.append(r)
    df = pd.DataFrame(rows); df.to_csv(os.path.join(OUT, "baseline_by_pset.csv"), index=False)
    # paired ON-OFF differences (same seeds), bootstrap over seeds
    pr = []
    for ps in [p for p in raw.pset.unique() if p != "OFF"]:
        for c in CAN + ["ALL"]:
            a = raw[(raw.pset == "OFF") & ((raw.cancer == c) | (c == "ALL"))].set_index(["cancer", "seed"]).sort_index()
            b = raw[(raw.pset == ps) & ((raw.cancer == c) | (c == "ALL"))].set_index(["cancer", "seed"]).sort_index()
            ix = a.index.intersection(b.index); a = a.loc[ix]; b = b.loc[ix]   # adaptive stop rule: pair on the common seeds only
            for k, f in (("p_overt", lambda d: (d.overt > 0).values), ("p_dorm", lambda d: (d.dorm_alive > 0).values),
                         ("p_reservoir", lambda d: ((d.dorm_alive + d.sponge_alive) > 0).values),
                         ("p_eliminated", lambda d: ((d.overt == 0) & ((d.dorm_alive + d.sponge_alive) == 0)).values)):
                x = f(b).astype(float) - f(a).astype(float); bs = [x[RNG.integers(0, len(x), len(x))].mean() for _ in range(2000)]
                pr.append(dict(pset=ps, cancer=c, metric=k, diff=x.mean(), lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5),
                               runs_changed=int((x != 0).sum()), runs=len(x)))
    pd.DataFrame(pr).to_csv(os.path.join(OUT, "baseline_paired_differences.csv"), index=False)
    KEY["baseline"] = {f"{r['pset']}|{r['cancer']}": {k: r[k] for k in ("p_overt", "p_overt_lo", "p_overt_hi", "p_dorm", "p_dorm_lo", "p_dorm_hi", "p_reservoir",
                       "p_eliminated", "p_eliminated_lo", "p_eliminated_hi", "ever_dorm", "cleared_frac", "pref_share", "first_overt_median", "absorbed_per_run")} for r in rows}

# ---------------- C/D. single lever (+ sponge levers): dose-response table + non-monotonicity flags
LEVS = ["shed_mult", "circ_clear_mult", "dorm_clear_mult", "dorm_maintenance", "organ_perm_scale", "pref_perm_scale", "valuation_threshold", "colonization_barrier",
        "sp_capacity", "sp_permeability", "sp_circ_gate", "sp_dorm_gate", "sp_kill", "sp_deform"]
def lever_of(lab):
    for lv in LEVS:
        if lab.startswith(lv + "="): return lv, float(lab.split("=")[1].split("[")[0].split("+")[0])
    return None, None
def single():
    s = summ("01_single_lever")
    if s is None: return
    rows = []
    for _, r in s.iterrows():
        lv, v = lever_of(r.condition)
        if lv is None: continue
        for c in CAN + ["ALL"]:
            if c == "ALL":
                rows.append(dict(lever=lv, value=v, pset=r.pset, cancer=c, p_overt=r.p_overt_any, lo=r.p_overt_any_lo, hi=r.p_overt_any_hi, p_res=r.p_reservoir_any,
                                 res_lo=r.p_reservoir_any_lo, res_hi=r.p_reservoir_any_hi, p_elim=r.p_eliminated, el_lo=r.p_eliminated_lo, el_hi=r.p_eliminated_hi,
                                 ever_dorm=r.ever_dorm_frac, pref_share=r.overt_pref_share, first_overt_median=r.first_overt_month_median, cleared=r.cleared_frac))
            else:
                rows.append(dict(lever=lv, value=v, pset=r.pset, cancer=c, p_overt=r[f"p_overt[{c}]"], lo=r[f"p_overt_lo[{c}]"], hi=r[f"p_overt_hi[{c}]"],
                                 p_res=r[f"p_res[{c}]"], res_lo=r[f"p_res_lo[{c}]"], res_hi=r[f"p_res_hi[{c}]"], p_elim=r[f"p_elim[{c}]"], el_lo=r[f"p_elim_lo[{c}]"],
                                 el_hi=r[f"p_elim_hi[{c}]"], ever_dorm=r[f"ever_dorm[{c}]"], pref_share=r[f"pref_share[{c}]"]))
    for ps in s.pset.unique():
        b = s[s.condition == f"baseline[{ps}]"]
        if len(b):
            b = b.iloc[0]
            for c in CAN + ["ALL"]:
                if c == "ALL":
                    rows.append(dict(lever="baseline", value=np.nan, pset=ps, cancer=c, p_overt=b.p_overt_any, lo=b.p_overt_any_lo, hi=b.p_overt_any_hi, p_res=b.p_reservoir_any,
                                     res_lo=b.p_reservoir_any_lo, res_hi=b.p_reservoir_any_hi, p_elim=b.p_eliminated, el_lo=b.p_eliminated_lo, el_hi=b.p_eliminated_hi,
                                     ever_dorm=b.ever_dorm_frac, pref_share=b.overt_pref_share, first_overt_median=b.first_overt_month_median, cleared=b.cleared_frac))
                else:
                    rows.append(dict(lever="baseline", value=np.nan, pset=ps, cancer=c, p_overt=b[f"p_overt[{c}]"], lo=b[f"p_overt_lo[{c}]"], hi=b[f"p_overt_hi[{c}]"],
                                     p_res=b[f"p_res[{c}]"], res_lo=b[f"p_res_lo[{c}]"], res_hi=b[f"p_res_hi[{c}]"], p_elim=b[f"p_elim[{c}]"], el_lo=b[f"p_elim_lo[{c}]"],
                                     el_hi=b[f"p_elim_hi[{c}]"], ever_dorm=b[f"ever_dorm[{c}]"], pref_share=b[f"pref_share[{c}]"]))
    df = pd.DataFrame(rows); df.to_csv(os.path.join(OUT, "dose_response_single_levers.csv"), index=False)
    # non-monotonic flags: within a lever series (ordered by strength), a significant reversal (CIs non-overlapping) between two points
    fl = []
    for (lv, ps, c), g in df[df.lever != "baseline"].groupby(["lever", "pset", "cancer"]):
        g = g.sort_values("value")
        for met, lo, hi in (("p_overt", "lo", "hi"), ("p_res", "res_lo", "res_hi"), ("p_elim", "el_lo", "el_hi")):
            v = g[met].values; L = g[lo].values; H = g[hi].values; n = len(v)
            up = any(L[j] > H[i] for i in range(n) for j in range(i + 1, n)); dn = any(H[j] < L[i] for i in range(n) for j in range(i + 1, n))
            if up and dn:
                fl.append(dict(lever=lv, pset=ps, cancer=c, metric=met, values=";".join(f"{x:g}" for x in g.value), series=";".join(f"{x:.4f}" for x in v),
                               lo=";".join(f"{x:.4f}" for x in L), hi=";".join(f"{x:.4f}" for x in H)))
    pd.DataFrame(fl, columns=["lever", "pset", "cancer", "metric", "values", "series", "lo", "hi"]).to_csv(os.path.join(OUT, "nonmonotonic_flags.csv"), index=False)
    # elimination thresholds (smallest strength reaching P(elim)>=0.9 and P(overt)=0 lower bound...) per lever, OFF vs ON
    th = []
    order_desc = {"shed_mult", "organ_perm_scale", "pref_perm_scale", "sp_capacity", "sp_permeability"}
    for (lv, ps, c), g in df[df.lever != "baseline"].groupby(["lever", "pset", "cancer"]):
        g = g.sort_values("value", ascending=lv in order_desc)
        hit = g[g.p_elim >= 0.9]
        th.append(dict(lever=lv, pset=ps, cancer=c, first_value_p_elim_ge_0_9=(hit.value.iloc[0] if len(hit) else None), max_p_elim=g.p_elim.max(),
                       min_p_overt=g.p_overt.min()))
    pd.DataFrame(th).to_csv(os.path.join(OUT, "single_lever_thresholds.csv"), index=False)

# ---------------- E. saturation
def saturation():
    raw = rawf("07_saturation")
    if raw is None: return
    rows = []
    for lab, d in raw.groupby("condition"):
        n = len(d); sm = float(lab.split("shed_mult=")[1].split("+")[0].split("[")[0])
        cap = float(lab.split("sp_capacity=")[1].split("+")[0].split("[")[0]) if "sp_capacity" in lab else np.nan
        df_ = 0.0 if "sp_deform=0[" in lab else (1.0 if "sp_deform=1[" in lab else (0.5 if "ON" in lab else np.nan))
        hc = np.array([[int(v) for v in s.split("|")] for s in d.sp_hardcap_months.fillna("0|0|0|0|0").astype(str).replace("", "0|0|0|0|0")]) if "ON" in lab else np.zeros((n, 5))
        peak = np.array([[float(v) for v in s.split("|")] for s in d.sp_fill_peak.fillna("0|0|0|0|0").astype(str).replace("", "0|0|0|0|0")]) if "ON" in lab else np.zeros((n, 5))
        r = dict(condition=lab, shed_mult=sm, capacity=cap, deform=df_, sponge="ON" if "[ON]" in lab else "OFF", runs=n, p_overt=(d.overt > 0).mean(),
                 p_res=((d.dorm_alive + d.sponge_alive) > 0).mean(), p_elim=((d.overt == 0) & ((d.dorm_alive + d.sponge_alive) == 0)).mean(),
                 overt_mean=d.overt.mean(), ever_dorm=d.ever_dorm_cells.sum() / max(1, d.shed.sum()), pref_share=d.overt_preferred.sum() / max(1, d.overt.sum()),
                 frac_runs_hardcap_circ=(hc[:, 0] > 0).mean(), frac_runs_hardcap_anyorgan=(hc[:, 1:].max(axis=1) > 0).mean(),
                 mean_peak_fill_circ=peak[:, 0].mean(), sponge_held_mean=d.sponge_alive.mean(), released_then_overt=int(d.sp_rel_dorm_to_overt.sum()))
        r["p_overt_lo"], r["p_overt_hi"] = W((d.overt > 0).sum(), n); r["p_res_lo"], r["p_res_hi"] = W(((d.dorm_alive + d.sponge_alive) > 0).sum(), n)
        rows.append(r)
    df = pd.DataFrame(rows).sort_values(["shed_mult", "sponge", "capacity"]); df.to_csv(os.path.join(OUT, "saturation_table.csv"), index=False)

# ---------------- F. timing
def timing():
    s = summ("03_timing")
    if s is None: return
    rows = []
    for _, r in s.iterrows():
        if "@start" not in r.condition: continue
        nm = r.condition.split("@start")[0]; st = int(r.condition.split("@start")[1].split("[")[0])
        rows.append(dict(intervention=nm, start=st, pset=r.pset, p_elim=r.p_eliminated, el_lo=r.p_eliminated_lo, el_hi=r.p_eliminated_hi, p_overt=r.p_overt_any,
                         lo=r.p_overt_any_lo, hi=r.p_overt_any_hi, p_res=r.p_reservoir_any))
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "timing_table.csv"), index=False)

# ---------------- G. pairs: interactions, sign reversal OFF vs ON
def pairs():
    s = summ("04_pairs")
    if s is None: return
    S = {(r.condition.rsplit("[", 1)[0], r.pset): r for _, r in s.iterrows()}
    rows = []
    for (lab, ps), r in S.items():
        if lab.count("=") != 2: continue
        a, b = lab.split("+"); A = S.get((a, ps)); Bq = S.get((b, ps)); Z = S.get(("baseline", ps)) if ("baseline", ps) in S else S.get(("baseline", "ON"))
        if A is None or Bq is None or Z is None: continue
        for met, base in (("p_overt_any", "overt_any"), ("p_eliminated", "eliminated"), ("p_reservoir_any", "reservoir_any")):
            p0, pa, pb, pab = Z[met], A[met], Bq[met], r[met]
            inter = pab - pa - pb + p0; se = math.sqrt(sum(p * (1 - p) / q.runs for p, q in ((p0, Z), (pa, A), (pb, Bq), (pab, r))))   # each condition's own n (adaptive)
            if met == "p_eliminated": bliss = pab - (1 - (1 - pa) * (1 - pb))
            else: bliss = pab - pa * pb / p0 if p0 > 0 else float("nan")
            rows.append(dict(pair=lab, a=a, b=b, pset=ps, metric=met, p0=p0, pa=pa, pb=pb, pab=pab, additive_interaction=inter, se=se, z=inter / se if se else float("nan"),
                             bliss_excess=bliss))
    df = pd.DataFrame(rows); df.to_csv(os.path.join(OUT, "pair_interactions.csv"), index=False)
    rev = []
    for (pair, met), g in df.groupby(["pair", "metric"]):
        if set(g.pset) >= {"OFF", "ON"}:
            o = g[g.pset == "OFF"].iloc[0]; n_ = g[g.pset == "ON"].iloc[0]
            if abs(o.z) > 1.96 and abs(n_.z) > 1.96 and np.sign(o.additive_interaction) != np.sign(n_.additive_interaction):
                rev.append(dict(pair=pair, metric=met, off_interaction=o.additive_interaction, off_z=o.z, on_interaction=n_.additive_interaction, on_z=n_.z))
    pd.DataFrame(rev, columns=["pair", "metric", "off_interaction", "off_z", "on_interaction", "on_z"]).to_csv(os.path.join(OUT, "interaction_sign_reversals.csv"), index=False)

# ---------------- J. ablation flags (paired bootstrap over seeds; same seeds in every configuration)
def _arrays(d):
    d = d.sort_values(["cancer", "seed"]); M = oc(d)
    return dict(cancer=d.cancer.values, seed=d.seed.values, overt=d.overt.values, dorm=d.dorm_alive.values, cleared=d.cleared.values, shed=d.shed.values,
                pref=d.overt_preferred.values, M=M, fom=d.first_overt_month.values, everd=d.ever_dorm_cells.values,
                clrc=d.clr_circ.values + (d.clr_sponge_circ.values if "clr_sponge_circ" in d else 0))
def _metrics(X, idx):
    A = {}
    for c in CAN:
        ii = idx[X["cancer"][idx] == c]; M = X["M"][ii]; les = M.sum(axis=0); tot = les.sum(); met = X["overt"][ii] > 0; nk = (M[met] > 0).sum(axis=1)
        A[c] = dict(p_dtc=float((X["dorm"][ii] > 0).mean()), p_ov60=float(((X["fom"][ii] > 0) & (X["fom"][ii] <= 60)).mean()), p_ov120=float(met.mean()),
                    share={o: (les[i] / tot if tot else float("nan")) for i, o in enumerate(ORGANS[c])}, first_share={o: float("nan") for o in ORGANS[c]},
                    frac_ge2=float((nk >= 2).mean()) if len(nk) else float("nan"))
    sh = X["shed"][idx].sum(); pooled = dict(circ_loss=X["clrc"][idx].sum() / max(1, sh), ever_dorm=X["everd"][idx].sum() / max(1, sh))
    L, Z = FS.loss(A, pooled)
    tv = [Z[f"tvd[{c}]"] * FS.TOL["tvd"] for c in CAN if f"tvd[{c}]" in Z]; ge = [A[c]["frac_ge2"] for c in CAN if not math.isnan(A[c]["frac_ge2"])]
    return dict(p_overt=float((X["overt"][idx] > 0).mean()), p_dorm=float((X["dorm"][idx] > 0).mean()), cleared=X["cleared"][idx].sum() / max(1, sh),
                pref_share=X["pref"][idx].sum() / max(1, X["overt"][idx].sum()), tvd_mean=float(np.mean(tv)) if tv else float("nan"),
                ge2_mean=float(np.mean(ge)) if ge else float("nan"), loss=L, ever_dorm=pooled["ever_dorm"])
ABL_KEYS = ("p_overt", "p_dorm", "cleared", "pref_share", "tvd_mean", "ge2_mean", "loss")
def ablation():
    raw = rawf("08_layer_ablation")
    if raw is None: return
    # adaptive stop rule -> conditions can have different seed counts; restrict to the common (cancer, seed) set so every comparison is paired
    keys = None
    for lab, d in raw.groupby("condition"):
        k = set(zip(d.cancer, d.seed)); keys = k if keys is None else keys & k
    raw = raw[[ (c, s) in keys for c, s in zip(raw.cancer, raw.seed)]]
    KEY.setdefault("ablation", {})["common_seeds_per_type"] = len(keys) / len(CAN)
    nb = int(os.environ.get("ORO_NBOOT", 500)); X = {lab: _arrays(d) for lab, d in raw.groupby("condition")}
    any_ = next(iter(X.values())); n = len(any_["seed"]); full = np.arange(n)
    groups = [np.nonzero(any_["cancer"] == c)[0] for c in CAN]
    boots = [np.concatenate([g[RNG.integers(0, len(g), len(g))] for g in groups]) for _ in range(nb)]
    rows = []
    for sp in ("OFF", "ON"):
        b0 = X[f"none[{sp}]"]; m0 = _metrics(b0, full); bm0 = [_metrics(b0, ix) for ix in boots]
        # basic (bias-corrected) bootstrap interval: TVD and the composite loss are biased upward under resampling, so the plain
        # percentile interval can exclude the point estimate itself; basic interval = [2*theta - q97.5, 2*theta - q2.5]
        ci0 = {k: (float(2 * m0[k] - np.nanpercentile([b[k] for b in bm0], 97.5)), float(2 * m0[k] - np.nanpercentile([b[k] for b in bm0], 2.5))) for k in ABL_KEYS}
        nn = len(full); ci0["p_overt"] = W((b0["overt"] > 0).sum(), nn); ci0["p_dorm"] = W((b0["dorm"] > 0).sum(), nn)
        for lab in [l for l in X if l.endswith(f"[{sp}]")]:
            Xc = X[lab]; assert (Xc["seed"] == b0["seed"]).all()
            m = _metrics(Xc, full); bm = [_metrics(Xc, ix) for ix in boots]
            r = dict(config=lab.split("[")[0], sponge=sp, runs=nn, ever_dorm=m["ever_dorm"]); f1 = []; f2 = []
            for k in ABL_KEYS:
                diff = np.array([a[k] - b[k] for a, b in zip(bm, bm0)]); dlo, dhi = np.nanpercentile(diff, [2.5, 97.5])
                r.update({k: m[k], k + "_base": m0[k], k + "_base_lo": ci0[k][0], k + "_base_hi": ci0[k][1], k + "_diff": m[k] - m0[k], k + "_diff_lo": dlo, k + "_diff_hi": dhi})
                if k == "tvd_mean":   # TVD's resampling distribution is too skewed for a baseline interval (it excludes its own point); use the paired difference
                    if dlo > 0 or dhi < 0: f1.append(k)
                elif not (ci0[k][0] <= m[k] <= ci0[k][1]): f1.append(k)
                if dlo > 0 or dhi < 0: f2.append(k)
            r["flags"] = ";".join(f1); r["n_flags"] = len(f1); r["flags_paired_diff_CI"] = ";".join(f2)
            r["shed_secondary_mean"] = float(raw[raw.condition == lab].shed_secondary.mean())
            rows.append(r)
    pd.DataFrame(rows).sort_values(["sponge", "config"]).to_csv(os.path.join(OUT, "layer_ablation_flags.csv"), index=False)

# ---------------- K. vt profile
def vtprofile():
    raw = rawf("09_vt_profile")
    if raw is None: return
    rows = []
    for lab, d in raw.groupby("condition"):
        v = float(lab.split("=")[1].split("[")[0]); ps = lab.split("[")[1][:-1]; n = len(d)
        r = dict(vt=v, pset=ps, runs=n, ever_dorm=d.ever_dorm_cells.sum() / max(1, d.shed.sum()), p_overt=(d.overt > 0).mean(), p_dorm=(d.dorm_alive > 0).mean(),
                 p_elim=((d.overt == 0) & ((d.dorm_alive + d.sponge_alive) == 0)).mean(), pref_share=d.overt_preferred.sum() / max(1, d.overt.sum()))
        r["p_overt_lo"], r["p_overt_hi"] = W((d.overt > 0).sum(), n); r["p_dorm_lo"], r["p_dorm_hi"] = W((d.dorm_alive > 0).sum(), n)
        bs = []
        for _ in range(300):
            s = d.iloc[RNG.integers(0, n, n)]; bs.append(s.ever_dorm_cells.sum() / max(1, s.shed.sum()))
        r["ever_dorm_lo"], r["ever_dorm_hi"] = np.percentile(bs, [2.5, 97.5]); rows.append(r)
    pd.DataFrame(rows).sort_values(["pset", "vt"]).to_csv(os.path.join(OUT, "vt_profile.csv"), index=False)

# ---------------- L/M/N. old vs new, testbed pattern, type ranking
V3 = "/workspace/oroboro-multidb-sim-v3"
def oldnew():
    rows = []
    hs = pd.read_csv("/workspace/oroboro-prevention-sim/data/summary_00_baseline.csv").iloc[0]
    dg = pd.read_csv("/workspace/oroboro-datagrounded-sim/data/summary_00_baseline.csv").iloc[0]
    for nm, r in (("hand-set (prevention-sim)", hs), ("prior calibrated (datagrounded)", dg)):
        rows.append(dict(model=nm, p_overt=r.p_overt_any, p_dorm=r.p_dorm_any, p_elim=r.p_eliminated, cleared=r.cleared_frac, pref_share=r.overt_pref_share,
                         shed_mean=r.shed_mean, **{f"p_overt[{c}]": r[f"p_overt[{c}]"] for c in CAN}))
    b3 = os.path.join(V3, "data", "analysis", "baseline_by_pset.csv")
    if os.path.exists(b3):
        bb = pd.read_csv(b3)
        for ps in ("OFF", "ON"):
            a = bb[(bb.pset == ps) & (bb.cancer == "ALL")].iloc[0]
            rows.append(dict(model=f"v3 multidb [{ps}]", p_overt=a.p_overt, p_dorm=a.p_dorm, p_elim=a.p_eliminated, cleared=a.cleared_frac, pref_share=a.pref_share,
                             shed_mean=a.shed_mean, p_reservoir=a.p_reservoir, **{f"p_overt[{c}]": bb[(bb.pset == ps) & (bb.cancer == c)].p_overt.iloc[0] for c in CAN}))
    b = os.path.join(OUT, "baseline_by_pset.csv")
    if os.path.exists(b):
        bb = pd.read_csv(b)
        for ps in bb.pset.unique():
            a = bb[(bb.pset == ps) & (bb.cancer == "ALL")].iloc[0]
            rows.append(dict(model=f"v4 multidb [{ps}]", p_overt=a.p_overt, p_dorm=a.p_dorm, p_elim=a.p_eliminated, cleared=a.cleared_frac, pref_share=a.pref_share,
                             shed_mean=a.shed_mean, p_reservoir=a.p_reservoir, **{f"p_overt[{c}]": bb[(bb.pset == ps) & (bb.cancer == c)].p_overt.iloc[0] for c in CAN}))
    df = pd.DataFrame(rows); df.to_csv(os.path.join(OUT, "old_vs_new_baseline.csv"), index=False)
    # type ranking vs SEER distant-stage % and TCGA M1 (context only: at-diagnosis, not the model's post-primary window)
    from scipy.stats import spearmanr
    seer = pd.read_csv(os.path.join(B, "data", "targets", "seer_stage_distribution.csv")); seer_map = dict(zip(CAN, seer.pct_distant.values))
    tc = pd.read_csv(os.path.join(B, "data", "targets", "tcga_mstage_nte.csv")); tc = tc[tc.subset == "all"].set_index("type")
    rk = []
    for _, r in df.iterrows():
        v = [r[f"p_overt[{c}]"] for c in CAN]
        rk.append(dict(model=r.model, ranking=" > ".join(c for _, c in sorted(zip(v, CAN), reverse=True)),
                       spearman_vs_seer_distant=spearmanr(v, [seer_map[c] for c in CAN])[0],
                       spearman_vs_tcga_nte=spearmanr(v, [tc.loc[c, "frac_new_tumor_event"] for c in CAN])[0]))
    pd.DataFrame(rk).to_csv(os.path.join(OUT, "type_ranking.csv"), index=False)
    # testbed qualitative pattern from the new model's own outputs (per type): high clearance, residual dormancy, rare colonization, preferred organ
    if os.path.exists(b):
        bb = pd.read_csv(b); tp = []
        orig = {"Prostate": (1, 1, 0), "ER+ Breast": (1, 1, 2), "Lung": (0, 0, 2), "Melanoma": (0, 0, 2), "Colorectal": (1, 1, 2)}
        for ps in ("OFF", "ON"):
            for c in CAN:
                a = bb[(bb.pset == ps) & (bb.cancer == c)]
                if not len(a): continue
                a = a.iloc[0]
                tp.append(dict(pset=ps, cancer=c, cleared_frac=a.cleared_frac, high_clearance=a.cleared_frac >= 0.5, p_dorm=a.p_dorm, p_reservoir=a.p_reservoir,
                               residual_dormancy=a.p_reservoir >= 0.1, p_overt=a.p_overt, rare_colonization=a.p_overt <= 0.25, pref_share=a.pref_share,
                               preferred_is_modal=bool(a.pref_share == max([a[f"share_{o}"] for o in ORGANS[c]])) if a.lesions else None,
                               original_overt_pref_dorm=str(orig[c])))
        pd.DataFrame(tp).to_csv(os.path.join(OUT, "testbed_pattern_check.csv"), index=False)

def sensitivity():
    s = summ("05_sensitivity")
    if s is None: return
    rows = []
    for _, r in s.iterrows():
        rows.append(dict(pset=r.pset, condition=r.condition.rsplit("[", 1)[0], p_overt=r.p_overt_any, lo=r.p_overt_any_lo, hi=r.p_overt_any_hi, p_elim=r.p_eliminated,
                         el_lo=r.p_eliminated_lo, el_hi=r.p_eliminated_hi, p_res=r.p_reservoir_any, ever_dorm=r.ever_dorm_frac, pref_share=r.overt_pref_share))
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "sensitivity_table.csv"), index=False)

def integrity():
    out = {}
    for f in sorted(glob.glob(os.path.join(SW, "summary_*.csv"))):
        s = pd.read_csv(f)
        out[os.path.basename(f)] = dict(conditions=len(s), runs=int(s.runs.sum()), recon_checked=int(s.recon_checked.sum()), recon_inconsistent=int(s.recon_inconsistent.sum()),
                                        observer_checked=int(s.observer_checked.sum()), observer_mismatch=int(s.observer_mismatch.sum()),
                                        census_ok=bool(s.census_ok.all()), levy_ok=bool(s.levy_ok.all()), consensus_ok=bool(s.consensus_ok.all()), sponge_ok=bool(s.sponge_ok.all()))
    KEY["integrity"] = out

# ---------------- N. novelty checks (each with CI and source file)
def novelty():
    rows = []
    raw = rawf("01_single_lever")
    if raw is not None:
        # (a) ever-dormant vs circulation-gate: paired bootstrap of differences between gate values (same seeds)
        sub = raw[raw.condition.str.startswith("sp_circ_gate=")].copy(); sub["v"] = sub.condition.str.extract(r"=([\d.]+)\[")[0].astype(float)
        piv = {v: g.sort_values(["cancer", "seed"]) for v, g in sub.groupby("v")}; vs = sorted(piv); base = piv[vs[0]]
        groups = [np.nonzero(base.cancer.values == c)[0] for c in CAN]; nb = 1000
        boots = [np.concatenate([g[RNG.integers(0, len(g), len(g))] for g in groups]) for _ in range(nb)]
        ed = {v: (piv[v].ever_dorm_cells.values, piv[v].shed.values) for v in vs}
        def edv(v, ix): e, s = ed[v]; return e[ix].sum() / max(1, s[ix].sum())
        full = np.arange(len(base)); pk = max(vs, key=lambda v: edv(v, full))
        for a, b in ((pk, vs[0]), (pk, vs[-1])):
            d = [edv(a, ix) - edv(b, ix) for ix in boots]
            rows.append(dict(finding="ever-dormant fraction vs sponge circulation gate (non-monotonic?)", comparison=f"gate {a} minus gate {b}",
                             estimate=edv(a, full) - edv(b, full), lo=np.percentile(d, 2.5), hi=np.percentile(d, 97.5), file="data/sweep/raw_01_single_lever.csv.gz"))
        rows.append(dict(finding="ever-dormant by circulation gate", comparison=";".join(f"{v}:{edv(v, full):.4f}" for v in vs), estimate=np.nan, lo=np.nan, hi=np.nan,
                         file="data/sweep/raw_01_single_lever.csv.gz"))
    d = rd_("dose_response_single_levers.csv")
    if d is not None:
        a = d[d.cancer == "ALL"]
        for lv, v in (("dorm_clear_mult", 100.0), ("dorm_clear_mult", 20.0), ("dorm_maintenance", 1.0), ("valuation_threshold", None), ("organ_perm_scale", 0.1), ("shed_mult", 0.02)):
            for ps in ("OFF", "ON"):
                g = a[(a.lever == lv) & (a.pset == ps)]
                if v is None: g = g[g.value == g.value.max()]
                else: g = g[np.isclose(g.value, v)]
                if len(g):
                    r = g.iloc[0]; rows.append(dict(finding="lever efficacy on P(eliminated), sponge OFF vs ON", comparison=f"{lv}={r.value:g} [{ps}]", estimate=r.p_elim, lo=r.el_lo, hi=r.el_hi,
                                                     file="data/analysis/dose_response_single_levers.csv"))
    t = rd_("timing_table.csv")
    if t is not None:
        for (it, ps), g in t.groupby(["intervention", "pset"]):
            g = g.sort_values("start"); e, l = g.iloc[0], g.iloc[-1]
            rows.append(dict(finding="onset dependence: P(elim) start month 1 minus month 108", comparison=f"{it} [{ps}]", estimate=e.p_elim - l.p_elim,
                             lo=np.nan, hi=np.nan, file="data/analysis/timing_table.csv", note=f"m1 {e.p_elim:.3f} ({e.el_lo:.3f}-{e.el_hi:.3f}); m108 {l.p_elim:.3f} ({l.el_lo:.3f}-{l.el_hi:.3f})"))
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "novelty_checks.csv"), index=False)
def rd_(f): p = os.path.join(OUT, f); return pd.read_csv(p) if os.path.exists(p) else None

# ---------------- O. paired (common-seed) bootstrap for onset dependence and ceiling decomposition
def _el(d): return ((d.overt == 0) & (d.dorm_alive == 0) & (d.sponge_alive == 0)).astype(float)
def novelty_paired(nb=1000):
    rng = np.random.default_rng(7); rows = []
    t = rawf("03_timing")
    if t is not None:
        t = t.assign(el=_el(t))
        ivs = sorted({c.split("@start")[0] for c in t.condition if "@start" in c})
        diffs = {}
        for iv in ivs:
            for ps in ("OFF", "ON"):
                a = t[t.condition == f"{iv}@start1[{ps}]"]; b = t[t.condition == f"{iv}@start108[{ps}]"]
                if not len(a) or not len(b): continue
                m = a[["cancer", "seed", "el"]].merge(b[["cancer", "seed", "el"]], on=["cancer", "seed"], suffixes=("_a", "_b"))
                dv = (m.el_a - m.el_b).values; est = dv.mean()
                bs = np.array([dv[rng.integers(0, len(dv), len(dv))].mean() for _ in range(nb)])
                diffs[(iv, ps)] = (m, dv)
                rows.append(dict(finding="onset dependence (paired): P(elim) start1 - start108", comparison=f"{iv} [{ps}]", estimate=est,
                                 lo=2 * est - np.quantile(bs, .975), hi=2 * est - np.quantile(bs, .025), n=len(dv), file="data/sweep/raw_03_timing.csv.gz"))
            if (iv, "OFF") in diffs and (iv, "ON") in diffs:
                mo, do = diffs[(iv, "OFF")]; mn, dn = diffs[(iv, "ON")]
                j = mo[["cancer", "seed"]].assign(do=do).merge(mn[["cancer", "seed"]].assign(dn=dn), on=["cancer", "seed"])
                dd = (j["do"] - j["dn"]).values; est = dd.mean()
                bs = np.array([dd[rng.integers(0, len(dd), len(dd))].mean() for _ in range(nb)])
                rows.append(dict(finding="onset dependence OFF minus ON (sponge flattens timing if >0)", comparison=iv, estimate=est,
                                 lo=2 * est - np.quantile(bs, .975), hi=2 * est - np.quantile(bs, .025), n=len(dd), file="data/sweep/raw_03_timing.csv.gz"))
    s = rawf("01_single_lever")
    if s is not None:
        for lab in ("dorm_clear_mult=100", "valuation_threshold=0.948", "dorm_clear_mult=20"):
            for ps in ("ON",):
                g = s[s.condition == f"{lab}[{ps}]"]
                if not len(g): continue
                n = len(g); only_sp = ((g.overt == 0) & (g.dorm_alive == 0) & (g.sponge_alive > 0)).sum()
                ov = (g.overt > 0).sum(); lo, hi = W(only_sp, n)
                rows.append(dict(finding="efficacy ceiling decomposition: runs whose only survivors are sponge-held", comparison=f"{lab} [{ps}]",
                                 estimate=only_sp / n, lo=lo, hi=hi, n=n, file="data/sweep/raw_01_single_lever.csv.gz",
                                 note=f"P(overt)={ov/n:.3f}; sponge-held circ cells mean={g.sponge_circ_held.mean():.2f}, dorm-held mean={g.sponge_dorm_held.mean():.2f}"))
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "novelty_paired.csv"), index=False)


# ---------------- P. v4: adaptive stop-rule outcome per experiment and comparison with v3 (read-only)
V3 = "/workspace/oroboro-multidb-sim-v3"
def stoprule():
    rows = []
    for f in sorted(glob.glob(os.path.join(SW, "summary_*.csv"))):
        s = pd.read_csv(f); nm = os.path.basename(f)[8:-4]
        if "stop_reason" not in s: continue
        ad = bool(s.adaptive.iloc[0]) if "adaptive" in s else False
        rows.append(dict(experiment=nm, adaptive=ad, conditions=len(s), runs=int(s.runs.sum()), cap_seeds_per_type=int(s.cap_seeds_per_type.max()),
                         met_precision=int((s.stop_reason == "precision").sum()) if ad else None, hit_cap=int((s.stop_reason == "cap").sum()) if ad else None,
                         seeds_per_type_min=int(s.seeds_per_type.min()), seeds_per_type_median=float(s.seeds_per_type.median()), seeds_per_type_max=int(s.seeds_per_type.max()),
                         max_hw_overall=float(s.max_hw.max()), median_max_hw=float(s.max_hw.median()),
                         v3_seeds_per_type=_v3seeds(nm)))
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "stop_rule_outcome.csv"), index=False)
def _v3seeds(nm):
    f = os.path.join(V3, "data", "sweep", f"summary_{nm}.csv")
    if not os.path.exists(f): return None
    s = pd.read_csv(f); return float((s.runs / 5).median())
def v3compare():
    rows = []
    for exp in ("00_baseline",):
        a = os.path.join(SW, f"summary_{exp}.csv"); b = os.path.join(V3, "data", "sweep", f"summary_{exp}.csv")
        if not (os.path.exists(a) and os.path.exists(b)): continue
        A = pd.read_csv(a).set_index("condition"); Bv = pd.read_csv(b).set_index("condition")
        for cond in A.index.intersection(Bv.index):
            for m in ("p_overt_any", "p_dorm_any", "p_reservoir_any", "p_eliminated", "ever_dorm_frac", "overt_pref_share", "cleared_frac", "first_overt_month_median"):
                r = dict(experiment=exp, condition=cond, metric=m, v4=A.loc[cond, m], v3=Bv.loc[cond, m], v4_runs=A.loc[cond, "runs"], v3_runs=Bv.loc[cond, "runs"])
                if f"{m}_lo" in A: r.update(v4_lo=A.loc[cond, f"{m}_lo"], v4_hi=A.loc[cond, f"{m}_hi"], v3_lo=Bv.loc[cond, f"{m}_lo"], v3_hi=Bv.loc[cond, f"{m}_hi"])
                rows.append(r)
    for f in sorted(glob.glob(os.path.join(CALD, "log_*.json"))):
        sc = os.path.basename(f)[4:-5]; g = os.path.join(V3, "data", "calibration", f"log_{sc}.json")
        if not os.path.exists(g): continue
        a = json.load(open(f))[-1]; b = json.load(open(g))[-1]
        for m in ("loss", "vt", "shed_rate", "frailty_k", "circ_clear_p", "circ_loss", "ever_dorm", "p_dtc_breast", "multi_model"):
            rows.append(dict(experiment="calibration", condition=sc, metric=m, v4=a.get(m), v3=b.get(m), identical=(a.get(m) == b.get(m))))
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "v4_vs_v3.csv"), index=False)
    # paired v3/v4 key-number comparison for the novelty checks
    for fn in ("novelty_checks.csv", "novelty_paired.csv"):
        a = os.path.join(OUT, fn); b = os.path.join(V3, "data", "analysis", fn)
        if os.path.exists(a) and os.path.exists(b):
            A = pd.read_csv(a); Bv = pd.read_csv(b)
            m = A.merge(Bv[["finding", "comparison", "estimate", "lo", "hi"]], on=["finding", "comparison"], how="left", suffixes=("_v4", "_v3"))
            m.to_csv(os.path.join(OUT, fn.replace(".csv", "_v4_vs_v3.csv")), index=False)


if __name__ == "__main__":
    import sys
    steps = sys.argv[1:] or ["calibration", "baseline", "single", "saturation", "timing", "pairs", "ablation", "vtprofile", "oldnew", "sensitivity", "novelty", "novelty_paired", "integrity", "stoprule", "v3compare"]
    kf = os.path.join(OUT, "key_numbers.json")
    if os.path.exists(kf): KEY.update(json.load(open(kf)))
    for st in steps: print("step", st, flush=True); globals()[st]()
    json.dump(KEY, open(kf, "w"), indent=1, default=float)

