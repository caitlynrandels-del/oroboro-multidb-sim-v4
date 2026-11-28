#!/usr/bin/env python3
"""v4 refined sweep (adaptive stop rule on key comparisons; caps in CAPS) (sponge OFF vs ON, same seeds). Usage: python3 run_sweep_v3.py exp1 exp2 ...  Checkpoint per experiment."""
import sys, os, itertools
from multiprocessing import Pool
import harness_v4 as H
P = H.MAIN; VT0 = P["salience"]["valuation_threshold"]
GRIDS = {"shed_mult": [0.75, 0.5, 0.25, 0.1, 0.02, 0.0], "circ_clear_mult": [1.5, 3, 5, 10, 20, 40],
         "dorm_clear_mult": [2, 5, 10, 20, 50, 100], "dorm_maintenance": [0.2, 0.4, 0.6, 0.8, 0.95, 1.0],
         "organ_perm_scale": [0.9, 0.8, 0.6, 0.4, 0.2, 0.1], "pref_perm_scale": [0.9, 0.7, 0.5, 0.3, 0.2],
         "valuation_threshold": sorted(set(round(VT0 + d, 3) for d in (-0.1, -0.05, 0.025, 0.05, 0.1, 0.15, 0.2, 0.3))),
         "colonization_barrier": [0.05, 0.1, 0.2, 0.3, 0.5, 0.7]}
SP_GRIDS = {"sp_capacity": [1, 2, 4, 7, 14, 28, 56, 112, 448], "sp_permeability": [0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0],
            "sp_circ_gate": [0.0, 0.01, 0.03, 0.1, 0.3, 0.6, 0.9], "sp_dorm_gate": [0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0],
            "sp_kill": [0.0, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5], "sp_deform": [0.0, 0.25, 0.5, 0.75, 1.0]}
LV_MS = {"shed_mult": (0.5, 0.25), "circ_clear_mult": (3, 10), "dorm_clear_mult": (5, 20), "dorm_maintenance": (0.5, 0.9),
         "organ_perm_scale": (0.6, 0.4), "colonization_barrier": (0.2, 0.5), "valuation_threshold": (round(VT0 + 0.1, 3), round(VT0 + 0.2, 3)), "pref_perm_scale": (0.5, 0.3)}
CAPS = {"00_baseline": int(os.environ.get("ORO_CAP_BASE", 6000)), "08_layer_ablation": int(os.environ.get("ORO_CAP_ABL", 2400)),
        "03_timing": int(os.environ.get("ORO_CAP_TIMING", 2400)), "04_pairs": int(os.environ.get("ORO_CAP_PAIRS", 2400)), "07_saturation": int(os.environ.get("ORO_CAP_SAT", 2400))}
def lab(d): return "+".join(f"{k}={v}" for k, v in d.items()) or "baseline"
if __name__ == "__main__":
    which = sys.argv[1:]; NS = int(os.environ.get("ORO_NSEED", 500))
    ABL = []
    if "ablation" in which:   # layer ablation: none, each alone, all, leave-one-out; sponge OFF and ON; same seeds
        import copy, layers as LY, sponge as SPM
        cfgs = [("none", [])] + [(f"only_{n}", [n]) for n in LY.NAMES] + [("all", list(LY.NAMES))] + [(f"loo_{n}", [x for x in LY.NAMES if x != n]) for n in LY.NAMES]
        for sp in ("OFF", "ON"):
            for nm, ls in cfgs:
                G = copy.deepcopy(H.MAIN); G.pop("sponge", None)
                G["layers"] = {"sponge": sp == "ON", **{n: True for n in ls}}   # v4 unified switches (identical to the old explicit form)
                key = f"abl_{sp}_{nm}"; H.register(key, G); ABL.append((f"{nm}[{sp}]", {}, key))
    with Pool(8) as pool:
        if ABL:
            H.run_experiment("08_layer_ablation", ABL, pool, adaptive=True, cap=CAPS["08_layer_ablation"])
        if "baseline" in which:
            ps = [p for p in ("OFF", "ON", "SDEF", "FIT", "FILTER") if p in H.PSETS]
            H.run_experiment("00_baseline", [(f"baseline[{p}]", {}, p) for p in ps], pool, adaptive=True, cap=CAPS["00_baseline"])
        if "single" in which:
            conds = []
            for p in ("OFF", "ON"):
                conds += [(f"baseline[{p}]", {}, p)] + [(f"{lv}={v}[{p}]", {lv: v}, p) for lv, vs in GRIDS.items() for v in vs]
            conds += [(f"{lv}={v}[ON]", {lv: v}, "ON") for lv, vs in SP_GRIDS.items() for v in vs]
            H.run_experiment("01_single_lever", conds, pool, nseed=NS)
        if "saturation" in which:   # stress test: raise load (shed_mult) to find sponge saturation thresholds / tipping points
            conds = []
            for sm in (1, 4, 16, 64):
                conds.append((f"shed_mult={sm}[OFF]", {"shed_mult": sm}, "OFF"))
                for cap in (2, 7, 14, 40, 112, 448):
                    conds.append((f"shed_mult={sm}+sp_capacity={cap}[ON]", {"shed_mult": sm, "sp_capacity": cap}, "ON"))
                conds.append((f"shed_mult={sm}+sp_capacity=40+sp_deform=0[ON]", {"shed_mult": sm, "sp_capacity": 40, "sp_deform": 0.0}, "ON"))
                conds.append((f"shed_mult={sm}+sp_capacity=40+sp_deform=1[ON]", {"shed_mult": sm, "sp_capacity": 40, "sp_deform": 1.0}, "ON"))
            H.run_experiment("07_saturation", conds, pool, chunk=10, adaptive=True, cap=CAPS["07_saturation"])
        if "timing" in which:
            sets = {"valuation_threshold+0.1": {"valuation_threshold": round(VT0 + 0.1, 3)}, "organ_perm_scale=0.4": {"organ_perm_scale": 0.4},
                    "dorm_clear_mult=20": {"dorm_clear_mult": 20}, "shed_mult=0.25": {"shed_mult": 0.25}, "colonization_barrier=0.3": {"colonization_barrier": 0.3},
                    "sp_kill=0.05": {"sp_kill": 0.05}}
            conds = []
            for p in ("OFF", "ON"):
                conds.append((f"baseline[{p}]", {}, p))
                for nm, lv in sets.items():
                    if nm.startswith("sp_") and p == "OFF": continue
                    for st in (1, 6, 12, 24, 36, 60, 84, 108):
                        d = dict(lv); d["start_month"] = st; conds.append((f"{nm}@start{st}[{p}]", d, p))
            H.run_experiment("03_timing", conds, pool, adaptive=True, cap=CAPS["03_timing"])
        if "pairs" in which:
            conds = []
            for p in ("OFF", "ON"):
                conds.append((f"baseline[{p}]", {}, p))
                for a, b in itertools.combinations(LV_MS, 2):
                    for ia in (0, 1):
                        d = {a: LV_MS[a][ia], b: LV_MS[b][ia]}; conds.append((lab(d) + f"[{p}]", d, p))
                conds += [(f"{lv}={v}[{p}]", {lv: v}, p) for lv, vv in LV_MS.items() for v in vv]
            # sponge x establishment checkpoint / colonization barrier / dormant clearance (all on the ON set)
            SPX = {"sp_circ_gate": (0.0, 0.6), "sp_dorm_gate": (0.0, 1.0), "sp_permeability": (0.005, 0.5), "sp_kill": (0.0, 0.1), "sp_capacity": (4, 448)}
            for sk, sv in SPX.items():
                for v in sv:
                    conds.append((f"{sk}={v}[ON]", {sk: v}, "ON"))
                    for lk in ("valuation_threshold", "colonization_barrier", "dorm_clear_mult", "dorm_maintenance"):
                        for lvv in LV_MS[lk]:
                            d = {sk: v, lk: lvv}; conds.append((lab(d) + "[ON]", d, "ON"))
            H.run_experiment("04_pairs", conds, pool, adaptive=True, cap=CAPS["04_pairs"])
        if "vtprofile" in which:   # fine profile of the establishment checkpoint (calibration showed a possible cliff)
            conds = []
            for p in ("OFF", "ON"):
                conds += [(f"valuation_threshold={v}[{p}]", {"valuation_threshold": v}, p) for v in [round(0.30 + 0.025 * i, 3) for i in range(17)]]
            H.run_experiment("09_vt_profile", conds, pool, nseed=int(os.environ.get("ORO_NSEED_VT", 400)))
        if "sens" in which:   # previously skipped sensitivity sweeps: reduced single-lever sweep on each alternative calibrated set
            conds = []
            for p in [x for x in H.PSETS if x.startswith(("sens_", "metmap", "multidb_"))]:
                conds.append((f"baseline[{p}]", {}, p))
                conds += [(f"{lv}={vs[i]}[{p}]", {lv: vs[i]}, p) for lv, vs in GRIDS.items() for i in (1, 3, 5) if i < len(vs)]
            H.run_experiment("05_sensitivity", conds, pool, nseed=int(os.environ.get("ORO_NSEED_SENS", 300)))
