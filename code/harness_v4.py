#!/usr/bin/env python3
"""v4 sweep harness (adaptive stop rule added): conditions carry a parameter-set key (OFF = calibrated sponge-off; ON = same parameters + assumed
default sponge; FIT = sponge_fit calibrated set; FILTER = sponge_filter set; or any params file). Same seeds across
parameter sets (cancer_seed*1000+k) so ON vs OFF is a paired, common-random-number comparison. Per condition the first
NVERIFY seeds per type are re-run (a) decomposed into 4 parts (delta reconciliation) and (b) with all background processors
+ bookkeeping sponge attached (must give an identical per-cell signature). Wilson 95% CIs."""
import os, json, time, copy
import numpy as np, pandas as pd
import oro_cascade as C, mdb, sponge as SPM, background as BG
HERE = mdb.HERE; CAL = os.path.join(HERE, "..", "data", "calibration")
OUTD = os.environ.get("ORO_SWEEP_OUT") or os.path.join(HERE, "..", "data", "sweep"); os.makedirs(OUTD, exist_ok=True)
CANCERS = mdb.CAN; NVERIFY = int(os.environ.get("ORO_NVERIFY", 3))
def _load(p):
    G = json.load(open(p)); G.pop("_calibration", None); return G
PSETS = {}
import update_sequence as US
def register(name, G):
    """Every parameter set used by a sweep passes through the update sequence (staged, verified, re-applied, torch/autocorrect)."""
    G = US.apply_obj({}, lambda _g, G=G: copy.deepcopy(G), context=f"harness register parameter set {name}")
    PSETS[name] = mdb.views(G); return PSETS[name]
def init_psets():
    pc = os.path.join(HERE, "..", "params_calibrated.json"); pc = pc if os.path.exists(pc) else os.path.join(HERE, "params_prev_calibrated.json")   # preflight only (before the v4 fit exists)
    main = _load(pc); main.pop("sponge", None)
    register("OFF", dict(copy.deepcopy(main), layers={"sponge": False}))   # v4: sponge is a standard layer switch (identical to old OFF/ON; data/sponge_toggle_status.txt)
    register("ON", dict(copy.deepcopy(main), layers={"sponge": True}))
    for nm, f in (("FIT", "params_sponge_fit.json"), ("FILTER", "params_sponge_filter.json"), ("SDEF", "params_sponge_default.json")):
        p = os.path.join(CAL, f)
        if os.path.exists(p): register(nm, _load(p))
    for s in ("sens_dormclr_lo", "sens_dormclr_hi", "sens_dtc_m12", "sens_inc_lo", "sens_inc_hi", "metmap_split", "multidb_firstsite", "multidb_nofrailty"):
        p = os.path.join(CAL, f"params_{s}.json")
        if os.path.exists(p): register(s, _load(p))
    return main
MAIN = init_psets()
LEVERS = list(C.NEUTRAL) + ["sp_circ_gate", "sp_dorm_gate", "sp_permeability", "sp_capacity", "sp_kill", "sp_deform"]
KEEP = ["cancer", "seed", "shed", "cleared", "lost_failed_seeding", "circ_alive", "dorm_alive", "overt", "overt_preferred", "levy", "ev_exit", "ev_colonize",
        "clr_circ", "clr_dorm", "clr_recycle", "clr_sponge", "clr_sponge_circ", "shed_secondary", "census_ok", "levy_ok", "consensus_ok", "sponge_ok", "overt_org", "first_overt_month",
        "first_overt_organ", "frailty", "sponge_alive", "sponge_circ_held", "sponge_dorm_held", "ever_dorm_cells", "sp_abs_levy", "sp_n_abs_circ",
        "sp_n_abs_dorm", "sp_n_rel", "sp_rel_dorm_to_overt", "sp_fill_peak", "sp_fill_m120", "sp_hardcap_months", "sp_cap_max_ratio"]
def _task(args):
    ci, lever, pset, cancer, k0, k1 = args
    V = PSETS[pset][cancer]; rows = []; ver = dict(n=0, bad=0, obs_n=0, obs_bad=0); cs = V["cancers"][cancer]["seed"]
    for k in range(k0, k1):
        seed = cs * 1000 + k; chk = k < NVERIFY
        a = mdb.run_one(cancer, seed, V, lever, sig=chk)
        if chk:
            b = mdb.run_one(cancer, seed, V, lever, mode="decomposed", sig=True)
            ver["n"] += 1; ver["bad"] += (not C.reconcile_whole_vs_parts(a, b)["consistent"])
            o = mdb.run_one(cancer, seed, V, lever, sig=True, observers=BG.all_background() + [SPM.BookkeepingSponge()])
            ver["obs_n"] += 1; ver["obs_bad"] += (o["_sig"] != a["_sig"]) or (not o["bk_conservation_ok"]) or (not o["bk_levy_matches_model"])
        r = {x: a.get(x, "") for x in KEEP}; r["cond_idx"] = ci; r["k"] = k; rows.append(r)
    return ci, rows, ver
def summarize(df):
    n = len(df); el = (df.overt == 0) & (df.dorm_alive == 0) & (df.sponge_alive == 0); res = (df.dorm_alive + df.sponge_alive) > 0
    s = dict(runs=n, shed_mean=df.shed.mean(), cleared_frac=df.cleared.sum() / max(1, df.shed.sum()), ever_dorm_frac=df.ever_dorm_cells.sum() / max(1, df.shed.sum()),
             dorm_alive_mean=df.dorm_alive.mean(), sponge_alive_mean=df.sponge_alive.mean(), p_dorm_any=(df.dorm_alive > 0).mean(), p_reservoir_any=res.mean(),
             overt_mean=df.overt.mean(), p_overt_any=(df.overt > 0).mean(), colonize_per_exit=df.ev_colonize.sum() / max(1, df.ev_exit.sum()),
             overt_pref_share=(df.overt_preferred.sum() / df.overt.sum()) if df.overt.sum() else float("nan"), p_eliminated=el.mean(),
             first_overt_month_median=float(df.first_overt_month[df.first_overt_month > 0].median()) if (df.first_overt_month > 0).any() else float("nan"),
             levy_mean=df.levy.mean(), sp_absorbed_mean=(df.sp_n_abs_circ + df.sp_n_abs_dorm).mean(), sp_released_to_overt=int(df.sp_rel_dorm_to_overt.sum()),
             census_ok=bool(df.census_ok.all()), levy_ok=bool(df.levy_ok.all()), consensus_ok=bool(df.consensus_ok.all()), sponge_ok=bool(df.sponge_ok.all()))
    for key, ser in (("overt_any", df.overt > 0), ("dorm_any", df.dorm_alive > 0), ("reservoir_any", res), ("eliminated", el)):
        lo, hi = mdb.wilson(int(ser.sum()), n); s[f"p_{key}_lo"] = lo; s[f"p_{key}_hi"] = hi
    return s
STOP = dict(target_hw=float(os.environ.get("ORO_TARGET_HW", 0.01)), batch=int(os.environ.get("ORO_BATCH", 200)), min_seeds=int(os.environ.get("ORO_MIN_SEEDS", 400)))
KEY_OUTCOMES = ("overt_any", "reservoir_any", "eliminated")   # adaptive stop rule: pooled (all 5 types) Wilson 95% CI half-width of each <= target
def _hw(df):
    el = (df.overt == 0) & (df.dorm_alive == 0) & (df.sponge_alive == 0); res = (df.dorm_alive + df.sponge_alive) > 0; n = len(df); out = {}
    for key, ser in (("overt_any", df.overt > 0), ("reservoir_any", res), ("eliminated", el)):
        lo, hi = mdb.wilson(int(ser.sum()), n); out[key] = (hi - lo) / 2
    return out
def run_experiment(name, conds, pool, nseed=500, chunk=25, adaptive=False, cap=None):
    """conds: list of (label, lever_dict, pset). adaptive=True: seeds are added in batches of STOP['batch'] per type (same seed indices k for every
    condition, so comparisons stay paired) until every key outcome's pooled 95% CI half-width <= STOP['target_hw'] or the condition reaches
    `cap` seeds per type. Each batch is checkpointed (data/sweep/parts_<name>/) so an interrupted experiment resumes where it stopped."""
    f = os.path.join(OUTD, f"summary_{name}.csv")
    for lab, lev, ps in conds:   # lever overrides are parameter corrections too: torch (validate/autocorrect) each one
        fixed, corr, errs = US.torch(dict(lev), context=f"{name} lever override {lab}", log_path=False)
        if corr or errs: raise RuntimeError(f"invalid lever override {lab}: {corr} {errs}")
    if os.path.exists(f): print(f"[{name}] checkpoint exists, skip", flush=True); return pd.read_csv(f)
    t0 = time.time(); PD = os.path.join(OUTD, f"parts_{name}"); os.makedirs(PD, exist_ok=True)
    stf = os.path.join(PD, "state.json"); st = json.load(open(stf)) if os.path.exists(stf) else dict(done={}, batches=0)
    done = {int(k): v for k, v in st["done"].items()}           # cond index -> seeds per type completed
    parts = [pd.read_csv(os.path.join(PD, p)) for p in sorted(os.listdir(PD)) if p.endswith(".csv.gz")]
    raw = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(); ver = st.get("ver", {})
    ver = {int(k): v for k, v in ver.items()}
    cap = cap or nseed; stopped = {int(k): v for k, v in st.get("stopped", {}).items()}
    while True:
        if adaptive:
            active = [ci for ci in range(len(conds)) if ci not in stopped]
            if not active: break
            tgt = {ci: min(cap, max(STOP["min_seeds"], done.get(ci, 0) + STOP["batch"]) if done.get(ci, 0) else STOP["min_seeds"]) for ci in active}
        else:
            active = [ci for ci in range(len(conds)) if done.get(ci, 0) < nseed]
            if not active: break
            tgt = {ci: nseed for ci in active}
        tasks = [(ci, conds[ci][1], conds[ci][2], c, k0, min(tgt[ci], k0 + chunk)) for ci in active for c in CANCERS for k0 in range(done.get(ci, 0), tgt[ci], chunk)]
        rows = []
        for ci, r, v in pool.imap_unordered(_task, tasks, chunksize=1):
            rows += r; d = ver.setdefault(ci, dict(n=0, bad=0, obs_n=0, obs_bad=0))
            for kk in d: d[kk] += v[kk]
        b = pd.DataFrame(rows); b.to_csv(os.path.join(PD, f"batch_{st['batches']:03d}.csv.gz"), index=False, compression="gzip")
        raw = pd.concat([raw, b], ignore_index=True); st["batches"] += 1
        for ci in active: done[ci] = tgt[ci]
        if adaptive:
            for ci in active:
                hw = _hw(raw[raw.cond_idx == ci])
                if max(hw.values()) <= STOP["target_hw"]: stopped[ci] = dict(reason="precision", seeds=done[ci], **{f"hw_{k}": v for k, v in hw.items()})
                elif done[ci] >= cap: stopped[ci] = dict(reason="cap", seeds=done[ci], **{f"hw_{k}": v for k, v in hw.items()})
        st.update(done=done, ver=ver, stopped=stopped); json.dump(st, open(stf, "w"), default=float)
        print(f"[{name}] batch {st['batches']}: active {len(active)}, stopped {len(stopped)}/{len(conds)}, runs {len(raw)}, {time.time()-t0:.0f}s", flush=True)
        if not adaptive: break
    raw["experiment"] = name; raw["condition"] = raw.cond_idx.map(lambda i: conds[i][0]); raw["pset"] = raw.cond_idx.map(lambda i: conds[i][2])
    for lv in LEVERS:
        raw[lv] = raw.cond_idx.map(lambda i, lv=lv: conds[i][1].get(lv, C.NEUTRAL.get(lv)))
    srows = []
    for ci, (lab, lev, ps) in enumerate(conds):
        sub = raw[raw.cond_idx == ci]
        s = dict(experiment=name, condition=lab, pset=ps, **{lv: lev.get(lv, C.NEUTRAL.get(lv)) for lv in LEVERS}); s.update(summarize(sub))
        s.update(recon_checked=ver[ci]["n"], recon_inconsistent=ver[ci]["bad"], observer_checked=ver[ci]["obs_n"], observer_mismatch=ver[ci]["obs_bad"])
        hw = _hw(sub); s.update(seeds_per_type=done.get(ci), stop_reason=(stopped.get(ci, {}).get("reason") if adaptive else "fixed"), adaptive=adaptive, cap_seeds_per_type=cap if adaptive else nseed,
                                **{f"hw_{k}": v for k, v in hw.items()}, max_hw=max(hw.values()))
        for cn in CANCERS:
            c = sub[sub.cancer == cn]; nn = len(c)
            el = (c.overt == 0) & (c.dorm_alive == 0) & (c.sponge_alive == 0)
            for key, ser in (("overt", c.overt > 0), ("elim", el), ("dorm", c.dorm_alive > 0), ("res", (c.dorm_alive + c.sponge_alive) > 0)):
                x = int(ser.sum()); lo, hi = mdb.wilson(x, nn); s[f"p_{key}[{cn}]"] = x / nn; s[f"p_{key}_lo[{cn}]"] = lo; s[f"p_{key}_hi[{cn}]"] = hi
            s[f"pref_share[{cn}]"] = c.overt_preferred.sum() / c.overt.sum() if c.overt.sum() else float("nan")
            s[f"ever_dorm[{cn}]"] = c.ever_dorm_cells.sum() / max(1, c.shed.sum())
            oc = np.array([[int(x) for x in v.split("|")] for v in c.overt_org]).sum(axis=0) if nn else np.zeros(4)
            for j, o in enumerate(mdb.ORGANS[cn]): s[f"lesions_{o}[{cn}]"] = int(oc[j])
        srows.append(s)
    summ = pd.DataFrame(srows); raw = raw.drop(columns=["cond_idx"])
    raw.to_csv(os.path.join(OUTD, f"raw_{name}.csv.gz"), index=False, compression="gzip"); summ.to_csv(f, index=False)
    bad = sum(v["bad"] for v in ver.values()); obad = sum(v["obs_bad"] for v in ver.values())
    extra = ""
    if adaptive:
        nprec = sum(1 for v in stopped.values() if v["reason"] == "precision"); extra = f", stop rule: {nprec} precision / {len(stopped)-nprec} cap (target hw {STOP['target_hw']}, cap {cap}/type)"
    print(f"[{name}] {len(conds)} conditions, {len(raw)} runs, {time.time()-t0:.0f}s, recon_bad={bad}/{sum(v['n'] for v in ver.values())}, observer_mismatch={obad}/{sum(v['obs_n'] for v in ver.values())}{extra}", flush=True)
    import shutil; shutil.rmtree(PD, ignore_errors=True)
    return summ
