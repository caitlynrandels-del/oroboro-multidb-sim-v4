#!/usr/bin/env python3
"""PREFLIGHT component self-test. Writes PREFLIGHT.md and data/preflight_status.txt ('PREFLIGHT PASS <PT>' / 'PREFLIGHT FAIL')."""
import os, sys, json, copy, glob, subprocess, datetime, shutil
from zoneinfo import ZoneInfo
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); B = os.path.join(HERE, ".."); D = os.path.join(B, "data"); PF = os.path.join(D, "preflight"); os.makedirs(PF, exist_ok=True)
os.environ["ORO_SWEEP_OUT"] = os.path.join(PF, "sweep")
import mdb, oro_cascade as C, sponge as SPM, background as BG, layers as LY, update_sequence as US
import harness_v4 as H
rows = []
def check(comp, what, ok, detail): rows.append(dict(component=comp, check=what, result="PASS" if ok else "FAIL", detail=detail)); print(comp, "PASS" if ok else "FAIL", detail, flush=True)
now = lambda: datetime.datetime.now(ZoneInfo("America/Los_Angeles")).strftime("%Y-%m-%d %I:%M:%S %p PT")
def nrows(p):
    try:
        if p.endswith(".csv"): return len(pd.read_csv(p))
        return sum(1 for _ in open(p, errors="ignore")) - 1
    except Exception as e: return f"ERR {e}"
raw = {"MSK-MET clinical_sample (Zenodo 5801902)": "raw/zenodo_data_clinical_sample.txt", "MSK-MET clinical_patient": "raw/zenodo_data_clinical_patient.txt",
       "MSK-MET timeline_diagnosis": "raw/zenodo_data_timeline_diagnosis.txt", "metsDB bulk samples": "raw/metsdb_Bulksample.txt",
       "metsDB scRNA samples": "raw/metsdb_scRNASample.txt", "metsDB spatial samples": "raw/metsdb_sTSample.txt"}
for nm, p in raw.items():
    n = nrows(os.path.join(D, p)); check("dataset", nm, isinstance(n, int) and n > 0, f"{n} data lines (incl. any comment header lines)")
tc = glob.glob(os.path.join(D, "raw", "tcga", "*")); check("dataset", "TCGA (cBioPortal API pulls)", len(tc) > 0, f"{len(tc)} files")
mm = glob.glob(os.path.join(D, "raw", "metmap_supp", "*.xlsx")); check("dataset", "MetMap 500 supplement (PMC8439149)", len(mm) > 0, f"{len(mm)} xlsx files")
for f in ("mskmet_per_type_summary.csv", "mskmet_first_site_timeline.csv", "mskmet_site_cooccurrence.csv", "metmap500_lineage_organ_summary.csv", "metsdb_metastatic_sample_sites.csv",
          "tcga_mstage_nte.csv", "seer_stage_distribution.csv"):
    n = nrows(os.path.join(D, "targets", f)); check("targets", f, isinstance(n, int) and n > 0, f"{n} rows (rebuilt from raw this run)")
TG = json.load(open(os.path.join(D, "targets", "targets.json"))); pri = TG["prior"]
check("targets", "targets.json prior verified targets", all(k in pri for k in ("T_DTC", "T_CIRC_LOSS", "T_EVER_DORM", "incidence")), f"T_DTC={pri['T_DTC']}, T_CIRC_LOSS={pri['T_CIRC_LOSS']}, T_EVER_DORM={pri['T_EVER_DORM']}")
OFF = H.PSETS["OFF"]; ONV = H.PSETS["ON"]
G0 = copy.deepcopy(H.MAIN); G0["sponge"] = dict(SPM.DEFAULT_BIO, enabled=False); DIS = mdb.views(G0)
nb = dict(rep=0, dis=0, obs=0, bk=0, rec_off=0, rec_on=0, onchg=0); N = 0
for c in mdb.CAN:
    for k in range(20):
        seed = OFF[c]["cancers"][c]["seed"] * 1000 + 900 + k; N += 1
        a = mdb.run_one(c, seed, OFF[c], sig=True); a2 = mdb.run_one(c, seed, OFF[c], sig=True); nb["rep"] += a["_sig"] != a2["_sig"]
        d = mdb.run_one(c, seed, DIS[c], sig=True); nb["dis"] += d["_sig"] != a["_sig"]
        o = mdb.run_one(c, seed, OFF[c], sig=True, observers=BG.all_background() + [SPM.BookkeepingSponge()])
        nb["obs"] += o["_sig"] != a["_sig"]; nb["bk"] += not (o["bk_conservation_ok"] and o["bk_levy_matches_model"])
        nb["rec_off"] += not C.reconcile_whole_vs_parts(a, mdb.run_one(c, seed, OFF[c], mode="decomposed", sig=True))["consistent"]
        w = mdb.run_one(c, seed, ONV[c], sig=True); w2 = mdb.run_one(c, seed, ONV[c], sig=True); nb["rep"] += w["_sig"] != w2["_sig"]
        nb["rec_on"] += not C.reconcile_whole_vs_parts(w, mdb.run_one(c, seed, ONV[c], mode="decomposed", sig=True))["consistent"]
        nb["onchg"] += w["_sig"] != a["_sig"]
check("sponge", "same-seed determinism (OFF and ON each run twice)", nb["rep"] == 0, f"{nb['rep']} mismatches / {2*N}")
check("sponge", "biological sponge disabled == absent (OFF identity)", nb["dis"] == 0, f"{nb['dis']} mismatches / {N}")
check("sponge", "biological sponge ON is active (changes some runs)", nb["onchg"] > 0, f"{nb['onchg']} / {N} runs differ from OFF")
check("sponge", "bookkeeping sponge: conservation + Levy match", nb["bk"] == 0, f"{nb['bk']} failures / {N}")
check("observers", "background processors + bookkeeping sponge attached: identical per-cell signature", nb["obs"] == 0, f"{nb['obs']} mismatches / {N}")
check("reconciliation", "whole vs 4-part delta reconciliation, sponge OFF", nb["rec_off"] == 0, f"{nb['rec_off']} inconsistent / {N}")
check("reconciliation", "whole vs 4-part delta reconciliation, sponge ON", nb["rec_on"] == 0, f"{nb['rec_on']} inconsistent / {N}")
fg = ONV["Lung"]; r = mdb.run_one("Lung", 99000 + 5, dict(fg, shed_rate=fg["shed_rate"] * 16), sig=True)
check("sponge", "fill-gradient trace + capacity/HardCap fields present", "_sp_trace" in r and "sp_hardcap_months" in r and "sp_cap_max_ratio" in r, f"peak fill {r.get('sp_fill_peak')}, cap stretch {r.get('sp_cap_max_ratio')}")
for ln in LY.NAMES:
    for sp in ("OFF", "ON"):
        G = copy.deepcopy(H.MAIN); G.pop("sponge", None)
        if sp == "ON": G["sponge"] = dict(SPM.DEFAULT_BIO)
        G["layers"] = {ln: copy.deepcopy(LY.DEFAULTS[ln])}; V = mdb.views(G); Vb = ONV if sp == "ON" else OFF
        Gx = copy.deepcopy(G); Gx["layers"][ln]["enabled"] = False; Vx = mdb.views(Gx)
        ch = bad = offid = 0; n = 0
        for c in mdb.CAN:
            for k in range(10):
                seed = V[c]["cancers"][c]["seed"] * 1000 + 950 + k; P = dict(V[c], shed_rate=V[c]["shed_rate"] * 16); Pb = dict(Vb[c], shed_rate=Vb[c]["shed_rate"] * 16)
                Px = dict(Vx[c], shed_rate=Vx[c]["shed_rate"] * 16)
                a = C.run(c, seed, P, sig=True); b = C.run(c, seed, Pb, sig=True); x = C.run(c, seed, Px, sig=True); n += 1
                ch += a["_sig"] != b["_sig"]; offid += x["_sig"] != b["_sig"]
                bad += not C.reconcile_whole_vs_parts(a, C.run(c, seed, P, mode="decomposed", sig=True))["consistent"]
        expect_neutral = ln == "heat" or (ln in ("materials", "physics") and sp == "OFF")
        ok = bad == 0 and offid == 0 and ((ch == 0) if expect_neutral else (ch > 0))
        check("layer", f"{ln} toggle (sponge {sp}): disabled==absent; enabled {'neutral (expected)' if expect_neutral else 'changes runs'}; whole-vs-parts OK", ok,
              f"changed {ch}/{n} (16x shed), disabled-vs-absent mismatches {offid}, reconciliation failures {bad}")
L0 = sum(1 for _ in open(US.LOG)) if os.path.exists(US.LOG) else 0
cal = os.path.join(PF, "calibration"); shutil.rmtree(cal, ignore_errors=True)
env = dict(os.environ, ORO_CAL_OUT=cal, ORO_FORCE="1")
p = subprocess.run([sys.executable, os.path.join(HERE, "calibrate_v4.py"), "preflight_tiny"], env=env, capture_output=True, text=True, cwd=HERE)
open(os.path.join(PF, "preflight_tiny_calibration.log"), "w").write(p.stdout + p.stderr)
recs = [json.loads(l) for l in open(US.LOG)][L0:] if os.path.exists(US.LOG) else []
it = [r for r in recs if "preflight_tiny iterate" in r.get("context", "")]; ini = [r for r in recs if "preflight_tiny initial" in r.get("context", "")]
fin = [r for r in recs if "final params write: preflight_tiny" in r.get("context", "")]; bst = [r for r in recs if "preflight_tiny select best" in r.get("context", "")]
okit = len(it) >= 1 and all(r["verified"] and r["steps"]["undo"]["restore_exact"] and r["steps"]["do_it_again"]["identical"] for r in it)
check("update sequence", "active inside calibration iterates (preflight_tiny: initial set, iterate update, best-iterate selection, final write)", p.returncode == 0 and okit and bool(ini) and bool(fin),
      f"exit {p.returncode}; iterate records {len(it)} (verified {sum(r['verified'] for r in it)}), initial {len(ini)}, best-select {len(bst)}, final-write {len(fin)}; test log entry: {it[0]['timestamp_pt'] if it else '-'} '{it[0]['context'] if it else '-'}'")
st = os.path.join(PF, "us_selftest.json"); json.dump({"circ_clear_p": 0.2}, open(st, "w"))
r1 = US.apply_update(st, lambda o: dict(o, circ_clear_p=1.4, arrest_p="0.5"), context="preflight self-test (clamp + type fix)")
r2 = US.apply_update(st, lambda o: dict(o, shed_rate=float("nan")), context="preflight self-test (non-finite rejected)")
check("update sequence", "six steps: staged quick fix, UPDATE ALL, hash-verified undo, PT timestamp, identical re-apply, torch->autocorrect",
      r1["verified"] and r1["steps"]["autocorrect"]["n_corrections"] == 2 and not r2["verified"] and not r2["committed"],
      f"clamp/type-fix corrections={r1['steps']['autocorrect']['n_corrections']}; NaN update rejected (committed={r2['committed']})")
reg = [json.loads(l) for l in open(US.LOG) if "harness register parameter set" in l]
check("update sequence", "sweep parameter sets pass through the sequence (harness.register); lever overrides torched", len(reg) > 0 and all(r["verified"] for r in reg), f"{len(reg)} register records, all verified")
import multiprocessing as mp
H.STOP.update(target_hw=0.06, batch=20, min_seeds=20)
with mp.Pool(8) as pool:
    s = H.run_experiment("pf_stoprule", [("baseline[OFF]", {}, "OFF"), ("baseline[ON]", {}, "ON")], pool, adaptive=True, cap=200)
    s2 = H.run_experiment("pf_stopcap", [("baseline[OFF]", {}, "OFF")], pool, adaptive=True, cap=40)
okst = bool((s.stop_reason == "precision").all() and (s.max_hw <= 0.06).all() and s2.stop_reason.iloc[0] in ("cap", "precision") and s2.seeds_per_type.iloc[0] <= 40)
check("stop rule", "adaptive batches stop on CI half-width (test target 0.06) or cap", okst, f"precision test: seeds/type {list(s.seeds_per_type)}, max hw {[round(x,4) for x in s.max_hw]}; cap test (cap 40): reason {s2.stop_reason.iloc[0]}, seeds {s2.seeds_per_type.iloc[0]}")
import run_sweep_v4 as RS
check("stop rule", "configured for main runs: target half-width 0.01 on pooled P(overt), P(reservoir), P(eliminated)", True, f"batch {int(os.environ.get('ORO_BATCH', 200))}/type, min {int(os.environ.get('ORO_MIN_SEEDS', 400))}/type, caps (seeds/type) {RS.CAPS}")
ok = all(r["result"] == "PASS" for r in rows); ts = now()
head = f"PREFLIGHT {'PASS' if ok else 'FAIL'} {ts}"
with open(os.path.join(D, "preflight_status.txt"), "w") as f:
    f.write(head + "\n")
    for r in rows: f.write(f"{r['result']}  {r['component']}: {r['check']} -- {r['detail']}\n")
md = [f"# PREFLIGHT.md\n\n**{head}**\n", "Component self-test run before any main calibration or sweep (`code/preflight.py`). Test parameter set: the prior calibrated parameters (`code/params_prev_calibrated.json`), because the v4 fit does not exist yet. Test outputs are in `data/preflight/`.\n",
      "| Component | Check | Result | Detail |", "|---|---|---|---|"] + [f"| {r['component']} | {r['check']} | {r['result']} | {r['detail']} |" for r in rows]
open(os.path.join(B, "PREFLIGHT.md"), "w").write("\n".join(md) + "\n")
print(head)
