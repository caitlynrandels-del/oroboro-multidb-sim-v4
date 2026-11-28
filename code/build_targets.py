#!/usr/bin/env python3
"""Assemble calibration / validation targets from the aggregate tables (MSK-MET Zenodo, MetMap 500) + prior targets."""
import pandas as pd, json, os
T = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "targets")
ORGANS = {"Prostate": ["bone", "lung", "liver", "lymph"], "ER+ Breast": ["bone", "lung", "liver", "brain"],
          "Lung": ["lung", "bone", "liver", "brain"], "Melanoma": ["lung", "skin", "liver", "brain"],
          "Colorectal": ["liver", "lung", "bone", "peritoneum"]}
MM_GROUP = {"Prostate": "Prostate", "ER+ Breast": "ER+ Breast (ERpos_HER2neg lines)", "Lung": "Lung (NSCLC adenocarcinoma lines)",
            "Melanoma": "Melanoma", "Colorectal": "Colorectal (non-MSI adenocarcinoma lines)"}
S = pd.read_csv(os.path.join(T, "mskmet_per_type_summary.csv")).set_index("type")
F = pd.read_csv(os.path.join(T, "mskmet_first_site_timeline.csv")); C = pd.read_csv(os.path.join(T, "mskmet_site_cooccurrence.csv"))
D = pd.read_csv(os.path.join(T, "mskmet_met_count_distributions.csv")); M = pd.read_csv(os.path.join(T, "metmap500_lineage_organ_summary.csv"))
out = dict(prior=dict(
    T_DTC=0.306, T_CIRC_LOSS=round(1 - 0.821, 6), T_EVER_DORM=0.361, LUZZI_OVERT_PER_CELL=1.8e-4,
    incidence={"Prostate": [120, 0.044, 0.035, 0.055, "verified: Stensland 2024 10-y cum. incidence of metastases after RP"],
               "ER+ Breast": [120, 0.15, 0.087, 0.27, "derived assumption: Pan 2017 steady 5-20y rates extrapolated to 10y"],
               "Lung": [60, 0.1646, 0.135, 0.196, "derived: Potter 2023 5-y recurrence 20.1% x 81.9% distant-involving"],
               "Melanoma": None,
               "Colorectal": [60, 0.116, 0.068, 0.288, "assumption anchored to Nors 2024 5-y recurrence CIF"]}),
    organ_share_involvement={}, organ_share_first_site={}, multi_organ={}, n_organs_dist={}, cooccurrence_or={}, metmap={}, organs=ORGANS)
for t, orgs in ORGANS.items():
    inv = {o: float(S.loc[t, f"inv[{o}]"]) for o in orgs}; z = sum(inv.values())
    out["organ_share_involvement"][t] = {o: inv[o] / z for o in orgs}
    f = F[(F.type == t) & F.organ.isin(orgs)].set_index("organ").share_first_site; out["organ_share_first_site"][t] = {o: float(f[o]) for o in orgs}
    out["multi_organ"][t] = dict(frac_ge2_among_any_model_organ=float(D[(D.type == t) & (D.n_model_organs >= 2)].frac_among_ge1.sum()),
                                 frac_ge2_among_mapped=float(S.loc[t, "frac_ge2_model_organs"]), mean_model_organs_among_ge1=None)
    d = D[(D.type == t) & D.n_model_organs.notna()]; out["n_organs_dist"][t] = {int(r.n_model_organs): float(r.frac_among_ge1) for r in d.itertuples()}
    out["multi_organ"][t]["mean_model_organs_among_ge1"] = sum(k * v for k, v in out["n_organs_dist"][t].items())
    out["cooccurrence_or"][t] = {f"{r.a}|{r.b}": [float(r.odds_ratio), float(r.or_lo), float(r.or_hi)] for r in C[C.type == t].itertuples()}
    mm = M[M.group == MM_GROUP[t]].set_index("organ")
    out["metmap"][t] = dict(group=MM_GROUP[t], n_lines=int(mm.n_lines.iloc[0]),
                            mean_penetrance={o: (float(mm.loc[o, "mean_penetrance"]) if o in mm.index else None) for o in orgs},
                            median_log10_potential={o: (float(mm.loc[o, "median_log10_potential"]) if o in mm.index else None) for o in orgs})
json.dump(out, open(os.path.join(T, "targets.json"), "w"), indent=1)
print(json.dumps({k: out[k] for k in ("organ_share_involvement", "organ_share_first_site", "multi_organ")}, indent=0)[:3000])
