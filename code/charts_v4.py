#!/usr/bin/env python3
"""Charts from data/analysis/*.csv (and calibration/fill-gradient outputs). Each chart skips cleanly if its inputs are missing."""
import os, json, glob, math
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import mdb
from mdb import CAN, ORGANS, TG
B = os.path.join(mdb.HERE, ".."); AN = os.path.join(B, "data", "analysis"); CH = os.path.join(B, "charts"); CALD = os.path.join(B, "data", "calibration")
os.makedirs(CH, exist_ok=True)
def rd(f): p = os.path.join(AN, f); return pd.read_csv(p) if os.path.exists(p) else None
def save(fig, name): fig.tight_layout(); fig.savefig(os.path.join(CH, name), dpi=110); plt.close(fig); print("chart", name)
PSC = {"OFF": "#555555", "ON": "#1f77b4", "SDEF": "#17becf", "FIT": "#2ca02c", "FILTER": "#d62728"}

def calib():
    t = rd("calibration_fit_table.csv")
    if t is None or not len(t): return
    t = t[~t.scenario.str.startswith("profile")]
    fig, ax = plt.subplots(2, 2, figsize=(14, 9))
    a = ax[0, 0]; a.barh(t.scenario, t.loss, color="#888"); a.set_xlabel("composite loss (mean z^2; lower = better)"); a.set_title("Calibration loss by scenario")
    a = ax[0, 1]; x = np.arange(len(CAN)); w = 0.8 / 4
    for i, sc in enumerate([s for s in ("multidb_main", "sponge_default", "sponge_fit", "sponge_filter") if s in set(t.scenario)]):
        r = t[t.scenario == sc].iloc[0]; a.bar(x + i * w, [r[f"inc[{c}]"] for c in CAN], w, label=sc)
    tg = [TG["prior"]["incidence"][c][1] if TG["prior"]["incidence"][c] else np.nan for c in CAN]
    a.scatter(x + 1.5 * w, tg, color="k", marker="_", s=600, zorder=5, label="target")
    a.set_xticks(x + 1.5 * w); a.set_xticklabels(CAN, fontsize=8); a.set_title("Metastasis incidence (60/120 mo) vs target"); a.legend(fontsize=7)
    a = ax[1, 0]
    for i, sc in enumerate([s for s in ("multidb_main", "sponge_default", "sponge_fit", "sponge_filter") if s in set(t.scenario)]):
        r = t[t.scenario == sc].iloc[0]; a.bar(x + i * w, [r[f"ge2[{c}]"] for c in CAN], w, label=sc)
    a.scatter(x + 1.5 * w, [TG["multi_organ"][c]["frac_ge2_among_any_model_organ"] for c in CAN], color="k", marker="_", s=600, zorder=5, label="MSK-MET")
    a.set_xticks(x + 1.5 * w); a.set_xticklabels(CAN, fontsize=8); a.set_title("Share of metastatic runs with >=2 organs vs MSK-MET"); a.legend(fontsize=7)
    a = ax[1, 1]; keys = ["circ_loss", "ever_dorm", "p_dtc_breast"]; tv = [TG["prior"]["T_CIRC_LOSS"], TG["prior"]["T_EVER_DORM"], TG["prior"]["T_DTC"]]
    for i, sc in enumerate([s for s in ("multidb_main", "sponge_default", "sponge_fit", "sponge_filter") if s in set(t.scenario)]):
        r = t[t.scenario == sc].iloc[0]; a.bar(np.arange(3) + i * w, [r[k] for k in keys], w, label=sc)
    a.scatter(np.arange(3) + 1.5 * w, tv, color="k", marker="_", s=600, zorder=5, label="target")
    a.set_xticks(np.arange(3) + 1.5 * w); a.set_xticklabels(["circulation loss", "ever dormant", "DTC+ (breast)"]); a.set_title("Pooled attrition / dormancy targets"); a.legend(fontsize=7)
    save(fig, "01_calibration_fit.png")

def organo():
    t = rd("calibration_fit_table.csv")
    if t is None: return
    md = pd.read_csv(os.path.join(B, "data", "targets", "metsdb_metastatic_sample_sites.csv")); md = md[md.layer == "bulk"]
    mp_ = {"lymph node": "lymph", "skin/subcutaneous": "skin", "peritoneum/omentum": "peritoneum"}
    fig, axs = plt.subplots(1, 5, figsize=(22, 4.8))
    for a, c in zip(axs, CAN):
        orgs = ORGANS[c]; series = {}
        series["MSK-MET involvement"] = [TG["organ_share_involvement"][c][o] for o in orgs]
        series["MSK-MET first site"] = [TG["organ_share_first_site"][c][o] for o in orgs]
        for sc, lab in (("multidb_main", "model sponge OFF"), ("sponge_fit", "model sponge ON (fit)"), ("metmap_split", "model MetMap-split")):
            r = t[t.scenario == sc]
            if len(r): series[lab] = [r.iloc[0][f"share_{o}[{c}]"] for o in orgs]
        mpn = TG["metmap"][c]["mean_penetrance"]; vals = [mpn.get(o) for o in orgs]
        if any(v is not None for v in vals):
            s_ = sum(v for v in vals if v is not None) or 1; series["MetMap 500 penetrance (norm.)"] = [(v / s_ if v is not None else np.nan) for v in vals]
        key = c.split(" (")[0]; sub = md[md.type.str.startswith(key)]; cnt = {o: 0 for o in orgs}
        for _, r in sub.iterrows():
            o = mp_.get(r.organ, r.organ)
            if o in cnt: cnt[o] += r.n_metastatic_samples
        tot = sum(cnt.values())
        if tot: series[f"metsDB bulk (n={tot})"] = [cnt[o] / tot for o in orgs]
        x = np.arange(len(orgs)); w = 0.85 / len(series)
        for i, (k, v) in enumerate(series.items()): a.bar(x + i * w, v, w, label=k)
        a.set_xticks(x + 0.42); a.set_xticklabels(orgs); a.set_title(c); a.set_ylim(0, 1)
    axs[0].set_ylabel("share"); axs[-1].legend(fontsize=7, loc="upper right")
    fig.suptitle("Organotropism: model vs MSK-MET vs MetMap 500 vs metsDB (MetMap = xenograft cell-line penetrance, not patient frequency)")
    save(fig, "02_organotropism_model_vs_mskmet_vs_metmap.png")

def dose(levers, name, title):
    d = rd("dose_response_single_levers.csv")
    if d is None: return
    d = d[d.cancer == "ALL"]; levers = [l for l in levers if l in set(d.lever)]
    if not levers: return
    n = len(levers); fig, axs = plt.subplots(2, math.ceil(n / 2), figsize=(4.2 * math.ceil(n / 2), 7.5)); axs = np.array(axs).ravel()
    for a, lv in zip(axs, levers):
        for ps in ("OFF", "ON"):
            g = d[(d.lever == lv) & (d.pset == ps)].sort_values("value")
            if not len(g): continue
            b = d[(d.lever == "baseline") & (d.pset == ps)]
            a.plot(g.value, g.p_elim, "-o", color=PSC[ps], ms=3, label=f"P(eliminated) {ps}"); a.fill_between(g.value, g.el_lo, g.el_hi, color=PSC[ps], alpha=.15)
            a.plot(g.value, g.p_overt, "--s", color=PSC[ps], ms=3, label=f"P(overt) {ps}"); a.fill_between(g.value, g.lo, g.hi, color=PSC[ps], alpha=.1)
            a.plot(g.value, g.p_res, ":^", color=PSC[ps], ms=3, label=f"P(reservoir) {ps}")
        if lv in ("circ_clear_mult", "dorm_clear_mult", "sp_capacity", "sp_permeability"): a.set_xscale("log")
        a.set_title(lv, fontsize=9); a.set_ylim(-0.02, 1.02)
    axs[0].legend(fontsize=6)
    for a in axs[n:]: a.axis("off")
    fig.suptitle(title); save(fig, name)

def baseline():
    b = rd("baseline_by_pset.csv")
    if b is None: return
    mets = [("p_overt", "P(any overt)"), ("p_dorm", "P(any dormant)"), ("p_reservoir", "P(dormant or sponge-held)"), ("p_eliminated", "P(eliminated)")]
    fig, axs = plt.subplots(1, 4, figsize=(20, 4.5)); ps = [p for p in ("OFF", "ON", "SDEF", "FIT", "FILTER") if p in set(b.pset)]
    x = np.arange(len(CAN) + 1); w = 0.8 / len(ps)
    for a, (k, t) in zip(axs, mets):
        for i, p in enumerate(ps):
            g = b[b.pset == p].set_index("cancer").loc[CAN + ["ALL"]]
            a.bar(x + i * w, g[k], w, yerr=[g[k] - g[k + "_lo"], g[k + "_hi"] - g[k]], color=PSC[p], label=p, capsize=2)
        a.set_xticks(x + 0.4 - w / 2); a.set_xticklabels([c.replace("ER+ ", "ER+\n") for c in CAN] + ["ALL"], fontsize=8); a.set_title(t)
    axs[0].legend(fontsize=7); fig.suptitle("Baseline, sponge OFF vs ON (same seeds; 95% Wilson CIs)"); save(fig, "05_sponge_on_off_baseline.png")

def fill():
    fs = sorted(glob.glob(os.path.join(B, "data", "sponge", "fill_gradient_*_*.csv")))
    if not fs: return
    conds = ["calibrated", "shed_x16", "shed_x16_cap14"]
    fig, axs = plt.subplots(len(conds), 5, figsize=(22, 3.4 * len(conds)), squeeze=False)
    for i, cn in enumerate(conds):
        for j, c in enumerate(CAN):
            f = os.path.join(B, "data", "sponge", f"fill_gradient_{cn}_{c.replace('+','plus').replace(' ','_')}.csv")
            if not os.path.exists(f): continue
            d = pd.read_csv(f); a = axs[i, j]
            for o in ["circulation"] + ORGANS[c]: a.plot(d.month, d[f"mean[{o}]"], label=o)
            a.set_title(f"{c} | {cn}", fontsize=9); a.set_ylabel("mean fill / capacity" if j == 0 else "")
            if i == 0: a.legend(fontsize=6)
    fig.suptitle("Sponge fill-level ('heat-trace / moisture') gradient by compartment over 120 months"); save(fig, "06_sponge_fill_gradient.png")

def saturation():
    d = rd("saturation_table.csv")
    if d is None: return
    fig, axs = plt.subplots(1, 3, figsize=(17, 4.5))
    for sm, g in d[d.sponge == "ON"].groupby("shed_mult"):
        g = g[g.deform == 0.5].sort_values("capacity"); off = d[(d.sponge == "OFF") & (d.shed_mult == sm)]
        l, = axs[0].plot(g.capacity, g.p_overt, "-o", label=f"shed x{sm:g} ON"); axs[0].axhline(off.p_overt.iloc[0], color=l.get_color(), ls=":", lw=1)
        axs[1].plot(g.capacity, g.p_res, "-o", color=l.get_color()); axs[1].axhline(off.p_res.iloc[0], color=l.get_color(), ls=":", lw=1)
        axs[2].plot(g.capacity, g.frac_runs_hardcap_circ, "-o", color=l.get_color())
    for a, t in zip(axs, ("P(any overt) (dotted = sponge OFF)", "P(reservoir) (dotted = OFF)", "share of runs hitting HardCap (circulation reservoir)")):
        a.set_xscale("log"); a.set_xlabel("sponge capacity (Levy units)"); a.set_title(t, fontsize=9)
    axs[0].legend(fontsize=7); fig.suptitle("Sponge saturation stress test (200 seeds x 5 types per point)"); save(fig, "07_sponge_saturation.png")

def timing():
    d = rd("timing_table.csv")
    if d is None: return
    ints = list(dict.fromkeys(d.intervention)); fig, axs = plt.subplots(1, len(ints), figsize=(3.6 * len(ints), 4), squeeze=False)
    for a, it in zip(axs[0], ints):
        for ps in ("OFF", "ON"):
            g = d[(d.intervention == it) & (d.pset == ps)].sort_values("start")
            if len(g): a.plot(g.start, g.p_elim, "-o", color=PSC[ps], label=ps); a.fill_between(g.start, g.el_lo, g.el_hi, color=PSC[ps], alpha=.15)
        a.set_title(it, fontsize=8); a.set_xlabel("onset month"); a.set_ylim(0, 1)
    axs[0][0].set_ylabel("P(eliminated)"); axs[0][0].legend(); save(fig, "08_onset_timing.png")

def oldnew():
    d = rd("old_vs_new_baseline.csv")
    if d is None: return
    k = ["p_overt", "p_dorm", "p_elim", "cleared", "pref_share"]; fig, a = plt.subplots(figsize=(12, 4.5)); x = np.arange(len(k)); w = 0.8 / len(d)
    for i, (_, r) in enumerate(d.iterrows()): a.bar(x + i * w, [r[q] for q in k], w, label=r.model)
    a.set_xticks(x + 0.4 - w / 2); a.set_xticklabels(["P(any overt)", "P(any dormant)", "P(eliminated)", "share of shed cells cleared", "preferred-organ share"])
    a.legend(fontsize=7); a.set_title("Old vs new baselines (hand-set, prior calibrated, v3 and v4 sponge OFF/ON)"); save(fig, "09_old_vs_new.png")

def ablation():
    d = rd("layer_ablation_flags.csv")
    if d is None: return
    ks = ["p_overt", "p_dorm", "cleared", "pref_share", "tvd_mean", "ge2_mean", "loss"]
    fig, axs = plt.subplots(1, 2, figsize=(16, 7))
    for a, sp in zip(axs, ("OFF", "ON")):
        g = d[d.sponge == sp].set_index("config"); M = np.array([[(g.loc[c, k] - g.loc[c, k + "_base"]) / (abs(g.loc[c, k + "_base"]) + 1e-9) for k in ks] for c in g.index])
        im = a.imshow(np.clip(M, -1, 1), cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
        for i, c in enumerate(g.index):
            for j, k in enumerate(ks):
                if k in str(g.loc[c, "flags"]).split(";"): a.text(j, i, "*", ha="center", va="center", fontsize=12)
        a.set_xticks(range(len(ks))); a.set_xticklabels(ks, rotation=30, fontsize=8); a.set_yticks(range(len(g))); a.set_yticklabels(g.index, fontsize=8); a.set_title(f"sponge {sp}")
    fig.colorbar(im, ax=axs, shrink=0.6, label="relative change vs 'none' (clipped +-1); * = outside baseline 95% CI")
    fig.suptitle("Layer ablation"); plt.savefig(os.path.join(CH, "10_layer_ablation.png"), dpi=110); plt.close(fig); print("chart 10")

def vt():
    d = rd("vt_profile.csv")
    if d is None: return
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.3))
    for ps in ("OFF", "ON"):
        g = d[d.pset == ps]
        axs[0].plot(g.vt, g.ever_dorm, "-o", color=PSC[ps], label=ps); axs[0].fill_between(g.vt, g.ever_dorm_lo, g.ever_dorm_hi, color=PSC[ps], alpha=.15)
        axs[1].plot(g.vt, g.p_overt, "-o", color=PSC[ps], label=f"P(overt) {ps}"); axs[1].plot(g.vt, g.p_dorm, ":^", color=PSC[ps], label=f"P(dormant) {ps}")
    axs[0].axhline(TG["prior"]["T_EVER_DORM"], color="k", ls="--", lw=1, label="Luzzi ever-dormant target")
    axs[0].set_title("Share of shed cells ever dormant vs establishment checkpoint"); axs[1].set_title("Outcomes vs establishment checkpoint")
    for a in axs: a.set_xlabel("valuation threshold (establishment checkpoint)"); a.legend(fontsize=7)
    save(fig, "11_checkpoint_profile.png")

def ident():
    d = rd("identifiability_shed_profile.csv")
    if d is None or not len(d): return
    fig, a = plt.subplots(figsize=(7, 4.3))
    for k, lab in (("loss_all", "all targets"), ("loss_without_multiorgan", "without MSK-MET multi-organ"), ("loss_incidence_dtc_attrition_only", "incidence + DTC + attrition only")):
        a.plot(d.shed_rate, d[k], "-o", label=lab)
    a.set_xscale("log"); a.set_xlabel("shedding rate (fixed)"); a.set_ylabel("composite loss"); a.legend(fontsize=8); a.set_title("Identifiability profile over shedding rate")
    save(fig, "12_identifiability_profile.png")

if __name__ == "__main__":
    calib(); organo(); baseline(); fill(); saturation(); timing(); oldnew(); ablation(); vt(); ident()
    dose(["shed_mult", "circ_clear_mult", "dorm_clear_mult", "dorm_maintenance", "organ_perm_scale", "pref_perm_scale", "valuation_threshold", "colonization_barrier"],
         "03_dose_response_single_levers.png", "Single-lever dose-response, sponge OFF (grey) vs ON (blue), 500 seeds x 5 types")
    dose(["sp_capacity", "sp_permeability", "sp_circ_gate", "sp_dorm_gate", "sp_kill", "sp_deform"], "04_sponge_parameter_sweeps.png", "Sponge parameter sweeps (ON set)")
