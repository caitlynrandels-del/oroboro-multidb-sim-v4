#!/usr/bin/env python3
"""MetMap 500 (Jin et al., Nature 2020; PMC8439149, CC BY; Supplementary Tables 4/5 = MOESM6/MOESM7) aggregated by lineage.
Context: barcoded human cancer cell-line pools injected intracardially (and other routes) into immunodeficient mice; values are
per-organ metastatic potential (log10, relative to pre-injection) and penetrance (fraction of animals with detection)."""
import pandas as pd, numpy as np, os
D = os.path.join(os.path.dirname(__file__), "..", "data", "raw", "metmap_supp"); O = os.path.join(os.path.dirname(__file__), "..", "data", "targets")
a = pd.read_excel(os.path.join(D, "41586_2020_2969_MOESM6_ESM.xlsx"), sheet_name=0)
ORG = ["brain", "lung", "liver", "bone", "kidney"]
m = {}
for o in ORG + ["all5"]:
    x = pd.read_excel(os.path.join(D, "41586_2020_2969_MOESM7_ESM.xlsx"), sheet_name=f"metp500.{o}").rename(columns={"Unnamed: 0": "CCLE_name"})
    m[o] = x.set_index("CCLE_name")
GROUPS = {
  "Prostate": a.cancer_type == "prostate cancer",
  "ER+ Breast (ERpos_HER2neg lines)": (a.cancer_type == "breast cancer") & a.cancer_subtype.astype(str).str.contains("ERpos_HER2neg"),
  "Breast (all lines)": a.cancer_type == "breast cancer",
  "Lung (NSCLC adenocarcinoma lines)": (a.cancer_type == "lung cancer") & a.cancer_subtype.astype(str).str.contains("adenocarcinoma"),
  "Melanoma": a.cancer_type == "melanoma",
  "Colorectal (non-MSI adenocarcinoma lines)": (a.cancer_type == "colorectal cancer") & (a.cancer_subtype == "adenocarcinoma"),
  "Colorectal (all lines)": a.cancer_type == "colorectal cancer",
  "All MetMap 500 lines": a.in_metmap500 == True}
rows = []; lines = []
for g, mask in GROUPS.items():
    names = [n for n in a[mask & (a.in_metmap500 == True)].CCLE_name if n in m["all5"].index]
    for o in ORG + ["all5"]:
        x = m[o].loc[[n for n in names if n in m[o].index]]
        rows.append(dict(group=g, organ=o, n_lines=len(x), mean_penetrance=x.penetrance.mean(), median_penetrance=x.penetrance.median(),
                         frac_lines_penetrance_gt0=(x.penetrance > 0).mean(), frac_lines_penetrance_ge05=(x.penetrance >= 0.5).mean(),
                         median_log10_potential=x["mean"].median(), mean_log10_potential=x["mean"].mean(),
                         sem_penetrance=x.penetrance.std(ddof=1) / np.sqrt(len(x)) if len(x) > 1 else float("nan")))
    for n in names:
        lines.append(dict(group=g, CCLE_name=n, **{f"pen[{o}]": m[o].penetrance.get(n, np.nan) for o in ORG + ["all5"]},
                          **{f"metp[{o}]": m[o]["mean"].get(n, np.nan) for o in ORG + ["all5"]}))
S = pd.DataFrame(rows); S.to_csv(os.path.join(O, "metmap500_lineage_organ_summary.csv"), index=False)
pd.DataFrame(lines).to_csv(os.path.join(O, "metmap500_lines_used.csv"), index=False)
pd.set_option("display.width", 220)
print(S.pivot(index="group", columns="organ", values="mean_penetrance").round(3)); print(S.pivot(index="group", columns="organ", values="median_log10_potential").round(2))
print(S.groupby("group").n_lines.first())
