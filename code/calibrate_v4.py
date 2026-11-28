#!/usr/bin/env python3
"""v3 calibration (multidb + sponge). Derived from calibrate_multidb.py: prior targets (incidence, Braun DTC, Luzzi attrition / ever-dormant, MSK organ shares) plus new
MSK-MET multi-organ involvement; optional MetMap colonization prior (split routing). Parameters only + optional new keys.
Usage: python3 calibrate_multidb.py <scenario> [...]   (see SCEN). Checkpoints: data/calibration/params_<scen>.json"""
import sys, json, copy, math, time, os
import numpy as np
from multiprocessing import Pool
import oro_cascade as C, mdb
from mdb import CAN, SEEDS, ORGANS, TG
OUT = os.environ.get("ORO_CAL_OUT") or os.path.join(mdb.HERE, "..", "data", "calibration"); os.makedirs(OUT, exist_ok=True)
PRI = TG["prior"]; INC = PRI["incidence"]; PREF_LEVEL = 0.95
PREV = json.load(open(os.path.join(mdb.HERE, "params_prev_calibrated.json")))

# scenario: dict of options
import sponge as SPM, fitscore as FS, update_sequence as US
BASE = dict(organ="involvement", fit_vt=True, fit_k=True, fit_shed=True, split=False, fixed={}, rounds=12, n_iter=6000, n_final=20000,
            dtc_month=120, inc_bound=None, start=None, sponge=None, fit_sponge=False, vt_gain=1.0, vt_step_max=0.03, k_floor=0.05)
SCEN = {
 "sponge_default": dict(sponge="default"),                                                   # sponge ON (assumed defaults), everything else refit
 "sponge_fit": dict(sponge="default", fit_sponge=True, fit_vt=False, start="main_k"),        # sponge ON from the sponge-OFF fit; vt frozen; circ gate fitted to ever-dormant
 "sponge_filter": dict(sponge="filter"),                                                     # sponge ON as a filter (kill 0.05/month)
 "multidb_main": dict(),                                                                    # gate + frailty + prior targets
 "multidb_nofrailty": dict(fit_k=False),                                                    # gate refit only (isolates frailty effect)
 "multidb_firstsite": dict(organ="first_site"),                                             # MSK timeline first-site shares as organ target
 "metmap_split": dict(split=True),                                                          # colonization perm from MetMap, arrival fitted to MSK
 "sens_dormclr_lo": dict(fixed={"dorm_clear_p": 0.003}, rounds=7, n_iter=3000, n_final=8000),
 "sens_dormclr_hi": dict(fixed={"dorm_clear_p": 0.03}, rounds=7, n_iter=3000, n_final=8000),
 "sens_dtc_m12": dict(dtc_month=12, rounds=7, n_iter=3000, n_final=8000),
 "sens_inc_lo": dict(inc_bound="lo", rounds=7, n_iter=3000, n_final=8000),
 "sens_inc_hi": dict(inc_bound="hi", rounds=7, n_iter=3000, n_final=8000),
}
SCEN["preflight_tiny"] = dict(rounds=1, n_iter=60, n_final=60)   # preflight: proves the update sequence runs inside calibration iterates
LIGHT = dict(rounds=8, n_iter=4000, n_final=10000)
for k in ("sponge_fit", "sponge_filter", "multidb_nofrailty", "multidb_firstsite", "metmap_split"): SCEN[k] = dict(SCEN[k], **LIGHT)
for k in ("sens_dormclr_lo", "sens_dormclr_hi", "sens_dtc_m12", "sens_inc_lo", "sens_inc_hi"): SCEN[k] = dict(SCEN[k], rounds=6, n_iter=2500, n_final=5000)
for sr in (0.01, 0.1, 0.5, 2.0):    # identifiability profile over shedding (k fixed at multidb_main value, no Braun fit)
    SCEN[f"profile_shed{sr}"] = dict(fixed={"shed_rate": sr}, fit_shed=False, fit_k=False, start="main_k", rounds=6, n_iter=2500, n_final=5000)

def one(args):
    name, V, seed, dtc_month = args
    r = mdb.run_one(name, seed, V, record=True)
    ev = r["_events"]
    ov60 = any(k == "colonize" and m <= 60 for m, k, i, o in ev)
    out = dict(shed=r["shed"], clr_circ=r["clr_circ"] + r["clr_sponge_circ"], lost=r["lost_failed_seeding"], circ=r["circ_alive"], everd=r["ever_dorm_cells"],
               sp_alive=r["sponge_alive"], sp_abs=r["sp_n_abs_circ"] + r["sp_n_abs_dorm"],
               dorm=r["dorm_alive"], overt=r["overt"], ov60=ov60, ov120=r["overt"] > 0, oc=mdb.org_counts(r), first=r["first_overt_organ"])
    if dtc_month != 120:
        Q = dict(V); Q["months"] = dtc_month
        out["dorm_dtc"] = mdb.run_one(name, seed, Q)["dorm_alive"]
    else: out["dorm_dtc"] = r["dorm_alive"]
    return name, out

def evaluate(G, n, pool, dtc_month=120, seed_off=100000):
    V = mdb.views(G); tasks = [(c, V[c], SEEDS[c] * 1000 + seed_off + k, dtc_month) for c in CAN for k in range(n)]
    res = {c: [] for c in CAN}
    for c, o in pool.imap_unordered(one, tasks, chunksize=100): res[c].append(o)
    A = {}
    for c in CAN:
        R = res[c]; shed = sum(x["shed"] for x in R); orgs = ORGANS[c]
        les = np.sum([x["oc"] for x in R], axis=0); tot = int(les.sum())
        inv = [[v > 0 for v in x["oc"]] for x in R if x["overt"] > 0]; nmet = len(inv)
        nk = [sum(v) for v in inv]
        firsts = [x["first"] for x in R if x["first"]]
        A[c] = dict(runs=len(R), shed_mean=shed / len(R), circ_loss=sum(x["clr_circ"] for x in R) / max(1, shed),
                    ever_dorm=sum(x["everd"] for x in R) / max(1, shed), sp_absorbed_per_run=sum(x["sp_abs"] for x in R) / len(R),
                    p_sp_alive120=float(np.mean([x["sp_alive"] > 0 for x in R])),
                    p_dtc=float(np.mean([x["dorm_dtc"] > 0 for x in R])), p_dorm120=float(np.mean([x["dorm"] > 0 for x in R])),
                    p_ov60=float(np.mean([x["ov60"] for x in R])), p_ov120=float(np.mean([x["ov120"] for x in R])),
                    lesions=tot, share={o: (float(les[i]) / tot if tot else float("nan")) for i, o in enumerate(orgs)},
                    first_share={o: (firsts.count(o) / len(firsts) if firsts else float("nan")) for o in orgs},
                    overt_per_shed=sum(x["overt"] for x in R) / max(1, shed), n_met_runs=nmet,
                    frac_ge2=(sum(1 for v in nk if v >= 2) / nmet if nmet else float("nan")), mean_organs=(float(np.mean(nk)) if nmet else float("nan")),
                    n_organs_dist={j: (sum(1 for v in nk if v == j) / nmet if nmet else float("nan")) for j in range(1, 5)},
                    lesions_per_met_run=(tot / nmet if nmet else float("nan")),
                    OR={f"{orgs[i]}|{orgs[j]}": (mdb.odds_ratio(inv, i, j) if nmet else float("nan")) for i in range(4) for j in range(i + 1, 4)})
    return A

def target_share(opt, c):
    return TG["organ_share_first_site" if opt["organ"] == "first_site" else "organ_share_involvement"][c]

def metmap_perm(c):
    """Colonization permissiveness from MetMap 500 mean penetrance (lineage-matched lines), scaled so the best organ = 0.95.
    Organs MetMap does not assay (lymph, skin, peritoneum) get the mean of the assayed organs (assumption). +0.05 smoothing."""
    mp = TG["metmap"][c]["mean_penetrance"]; have = [v for v in mp.values() if v is not None]; fill = float(np.mean(have))
    v = {o: (mp[o] if mp[o] is not None else fill) + 0.05 for o in ORGANS[c]}; mx = max(v.values())
    return {o: max(0.05, PREF_LEVEL * v[o] / mx) for o in ORGANS[c]}

def build_initial(opt):
    if opt["start"] == "prev":
        G = copy.deepcopy(PREV); G.pop("_calibration", None); return G
    if opt["start"] == "main_k":
        G = copy.deepcopy(json.load(open(os.path.join(OUT, "params_multidb_main.json")))); G.pop("_calibration", None)
    else:
        G = copy.deepcopy(PREV); G.pop("_calibration", None)
        G["frailty_k"] = 1.0 if opt["fit_k"] else None
    if opt["sponge"]:
        G["sponge"] = dict(SPM.DEFAULT_BIO)
        if opt["sponge"] == "filter": G["sponge"]["kill"] = 0.05
    else: G.pop("sponge", None)
    G["_note"] = "multidb calibrated parameters (see CALIBRATION.md, params_provenance.csv)."
    for k, v in opt["fixed"].items(): G[k] = v
    for c in CAN:
        ts = target_share(opt, c); pref = max(ts, key=ts.get); cc = G["cancers"][c]
        if opt["split"]:
            cc["organ_permissiveness"] = metmap_perm(c); cc["preferred"] = pref
            cc["organ_arrival"] = {o: ts[o] for o in ORGANS[c]}
        elif opt["organ"] == "first_site" or pref != max(cc["organ_permissiveness"], key=cc["organ_permissiveness"].get):
            cc["organ_permissiveness"] = {o: (PREF_LEVEL if o == pref else min(PREF_LEVEL / 1.02, 0.6 + 0.3 * ts[o] / ts[pref])) for o in ORGANS[c]}
    return G

def calibrate(scen):
    opt = dict(BASE); opt.update(SCEN[scen]); G = US.apply_obj({}, lambda _g: build_initial(opt), context=f"calibrate {scen} initial parameter set"); log = []; pexp = {c: 0.35 for c in CAN}; prev_tvd = {}
    best = None   # (loss, iteration, params): the final evaluation uses the best iterate, not the last update (stability guard)
    bound = opt["inc_bound"]; dtc_month = opt["dtc_month"]
    with Pool(8) as pool:
        for it in range(opt["rounds"] + 1):
            final = it == opt["rounds"]
            if final and best is not None: G = US.apply_obj(G, lambda _g: copy.deepcopy(best[2]), context=f"calibrate {scen} select best iterate {best[1]} for final evaluation")
            A = evaluate(G, opt["n_final"] if final else opt["n_iter"], pool, dtc_month)
            ps = sum(A[c]["shed_mean"] for c in CAN)
            circ_loss = sum(A[c]["circ_loss"] * A[c]["shed_mean"] for c in CAN) / ps
            ever = sum(A[c]["ever_dorm"] * A[c]["shed_mean"] for c in CAN) / ps
            mo_model = np.mean([A[c]["frac_ge2"] for c in CAN if not math.isnan(A[c]["frac_ge2"])])
            mo_tgt = np.mean([TG["multi_organ"][c]["frac_ge2_among_any_model_organ"] for c in CAN])
            line = dict(iter=it, circ_clear_p=G["circ_clear_p"], vt=G["salience"]["valuation_threshold"], seed_threshold=G["seed_threshold"],
                        shed_rate=G["shed_rate"], frailty_k=G.get("frailty_k"), circ_loss=round(circ_loss, 4), ever_dorm=round(ever, 4),
                        p_dtc_breast=round(A["ER+ Breast"]["p_dtc"], 4), multi_model=round(float(mo_model), 4), multi_target=round(float(mo_tgt), 4),
                        sp_circ_gate=(G.get("sponge") or {}).get("circ_gate"), sp_abs_per_run=round(float(np.mean([A[c]["sp_absorbed_per_run"] for c in CAN])), 4))
            for c in CAN:
                ts = target_share(opt, c); line[f"exit_p[{c}]"] = G["cancers"][c]["overrides"]["exit_p"]
                line[f"inc[{c}]"] = round(A[c]["p_ov60"] if (INC[c] and INC[c][0] == 60) else A[c]["p_ov120"], 4)
                sh = A[c]["first_share" if opt["organ"] == "first_site" else "share"]
                line[f"tvd[{c}]"] = round(mdb.tvd(sh, ts), 4) if not any(math.isnan(v) for v in sh.values()) else None
                line[f"ge2[{c}]"] = round(A[c]["frac_ge2"], 4)
            if opt["split"]: line["arrival"] = {c: {o: round(v, 4) for o, v in G["cancers"][c]["organ_arrival"].items()} for c in CAN}
            else: line["perms"] = {c: {o: round(v, 4) for o, v in G["cancers"][c]["organ_permissiveness"].items()} for c in CAN}
            for c in CAN:   # oscillation guard (as alt_RII v2)
                if line[f"tvd[{c}]"] is not None:
                    if c in prev_tvd and line[f"tvd[{c}]"] > prev_tvd[c] + 0.003: pexp[c] = max(0.05, pexp[c] / 2)
                    prev_tvd[c] = line[f"tvd[{c}]"]
            Lz, Z = FS.loss(A, dict(circ_loss=circ_loss, ever_dorm=ever), "organ_share_first_site" if opt["organ"] == "first_site" else "organ_share_involvement")
            line["loss"] = round(Lz, 4); line["best_iter"] = (best[1] if best else None) if final else None
            log.append(line); print(json.dumps(line), flush=True)
            if final: break
            if best is None or Lz < best[0]: best = (Lz, it, copy.deepcopy(G))
            def _upd(G):
                G["circ_clear_p"] = float(np.clip(G["circ_clear_p"] * (PRI["T_CIRC_LOSS"] / max(1e-4, circ_loss)) ** 0.8, 0.001, 0.99))
                if opt["fit_vt"]:
                    stp = float(np.clip(0.6 * opt["vt_gain"] * (ever - PRI["T_EVER_DORM"]), -opt["vt_step_max"], opt["vt_step_max"]))
                    G["salience"]["valuation_threshold"] = float(np.clip(G["salience"]["valuation_threshold"] + stp, 0.2, 0.9))
                if opt["fit_sponge"]:
                    G["sponge"]["circ_gate"] = float(np.clip(G["sponge"]["circ_gate"] * math.exp(4.0 * (PRI["T_EVER_DORM"] - ever)), 1e-3, 0.95))
                G["seed_threshold"] = float(np.clip(G["seed_threshold"] + 0.5 * (ever - PRI["T_EVER_DORM"]), 0.0, 0.9)) if not opt["fit_vt"] else G["seed_threshold"]
                if opt["fit_k"] and G.get("frailty_k"):
                    G["frailty_k"] = float(np.clip(G["frailty_k"] * float(np.clip(math.exp(-4.0 * (mo_tgt - mo_model)), 0.7, 1.4)), opt["k_floor"], 100))
                if opt["fit_shed"]:
                    pd_ = min(0.999, max(1e-3, A["ER+ Breast"]["p_dtc"]))
                    G["shed_rate"] = float(np.clip(G["shed_rate"] * (math.log(1 - PRI["T_DTC"]) / math.log(1 - pd_)) ** 0.8, 1e-3, 20))
                for c in CAN:
                    ts = target_share(opt, c); pref = max(ts, key=ts.get); cc = G["cancers"][c]
                    sh = A[c]["first_share" if opt["organ"] == "first_site" else "share"]
                    tot = A[c]["n_met_runs"] if opt["organ"] == "first_site" else A[c]["lesions"]
                    if opt["split"]:
                        arr = cc["organ_arrival"]
                        for o in ORGANS[c]:
                            m = (sh[o] * tot + 0.5) / (tot + 2); arr[o] = float(np.clip(arr[o] * (ts[o] / m) ** pexp[c], 1e-3, 10))
                        z = sum(arr.values()); cc["organ_arrival"] = {o: v / z for o, v in arr.items()}
                    else:
                        perm = cc["organ_permissiveness"]
                        for o in ORGANS[c]:
                            if o == pref: continue
                            m = (sh[o] * tot + 0.5) / (tot + 2); perm[o] = float(np.clip(perm[o] * (ts[o] / m) ** pexp[c], 0.05, PREF_LEVEL / 1.02))
                    if INC[c]:
                        h, t, lo, hi, _ = INC[c]; t = {"lo": lo, "hi": hi}.get(bound, t)
                        m = min(0.999, max(1e-3, A[c]["p_ov60"] if h == 60 else A[c]["p_ov120"]))
                        cc["overrides"]["exit_p"] = float(np.clip(cc["overrides"]["exit_p"] * (math.log(1 - t) / math.log(1 - m)) ** 0.9, 1e-4, 50.0))
                others = [G["cancers"][c]["overrides"]["exit_p"] for c in CAN if INC[c]]
                G["cancers"]["Melanoma"]["overrides"]["exit_p"] = float(np.exp(np.mean(np.log(others))))
                return G
            G = US.apply_obj(G, _upd, context=f"calibrate {scen} iterate {it} -> {it+1}", mirror_path=os.path.join(OUT, f"iterate_{scen}.json"))
    G["_calibration"] = dict(best_iter=(best[1] if best else None), loss=Lz, loss_terms=Z, scenario=scen, options={k: v for k, v in opt.items()}, final_eval_runs_per_type=opt["n_final"], fit=A,
                             pooled=dict(circ_loss=circ_loss, ever_dorm=ever, multi_model=float(mo_model), multi_target=float(mo_tgt)))
    US.apply_update(os.path.join(OUT, f"params_{scen}.json"), json.loads(json.dumps(G, default=float)), context=f"calibrate_v4 final params write: {scen}")
    US.apply_update(os.path.join(OUT, f"log_{scen}.json"), json.loads(json.dumps(log, default=float)), context=f"calibrate_v4 iteration log write: {scen}")
    return G

if __name__ == "__main__":
    for s in sys.argv[1:]:
        if os.path.exists(os.path.join(OUT, f"params_{s}.json")) and os.environ.get("ORO_FORCE") != "1":
            print("=== skip (checkpoint exists)", s, flush=True); continue
        t = time.time(); print("=== scenario", s, time.strftime("%H:%M:%S"), flush=True); calibrate(s); print(f"=== done {s} {time.time()-t:.0f}s", flush=True)
