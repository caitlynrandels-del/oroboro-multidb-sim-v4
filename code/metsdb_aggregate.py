#!/usr/bin/env python3
"""metsDB (Wu et al., NAR 2025; https://relab.xidian.edu.cn/metsDB/) sample catalogue -> counts of profiled metastatic samples by site.
This is a catalogue of sequenced samples (selection by study design), NOT an incidence measure; used as a qualitative cross-check only."""
import pandas as pd, os, re
R = os.path.join(os.path.dirname(__file__), "..", "data", "raw"); O = os.path.join(os.path.dirname(__file__), "..", "data", "targets")
TYPES = {"BRCA": "ER+ Breast (all breast in metsDB)", "PRCA": "Prostate", "LUCA": "Lung (all lung in metsDB)", "MEL": "Melanoma", "CRCA": "Colorectal"}
def organ(t):
    t = str(t).lower()
    for k, pats in (("bone", ["bone", "rib", "skull", "spin", "spine"]), ("brain", ["brain", "temporal", "pituitary"]), ("liver", ["liver"]),
                    ("lung", ["lung", "pleura"]), ("lymph node", ["lymph", "ln", "node", "aden"]), ("peritoneum/omentum", ["periton", "omentum", "serosa", "mesenter", "cul de sac", "diaphragm", "abdominal"]),
                    ("skin/subcutaneous", ["skin", "subcutaneous"]), ("adrenal", ["adrenal"])):
        if any(re.search(r"\b" + p if len(p) <= 3 else p, t) for p in pats): return k
    return "other"
rows = []
for f, layer, col in (("metsdb_Bulksample.txt", "bulk", "Tissue"), ("metsdb_scRNASample.txt", "scRNA", "GroupID"), ("metsdb_sTSample.txt", "spatial", "GroupID")):
    d = pd.read_csv(os.path.join(R, f), sep="\t")
    if layer == "bulk": d = d[d["Primary Or Metastasis"] == "Metastasis"]
    else: d = d[d[col] != "Primary"]
    d = d[d.Cancer.isin(TYPES)]; d["organ"] = d[col].map(organ)
    for (c, o), n in d.groupby(["Cancer", "organ"]).size().items(): rows.append(dict(layer=layer, metsdb_cancer=c, type=TYPES[c], organ=o, n_metastatic_samples=int(n)))
T = pd.DataFrame(rows); T.to_csv(os.path.join(O, "metsdb_metastatic_sample_sites.csv"), index=False)
print(T[T.layer == "bulk"].pivot_table(index="type", columns="organ", values="n_metastatic_samples", fill_value=0).to_string())
print(T[T.layer != "bulk"].groupby(["layer", "type", "organ"]).n_metastatic_samples.sum().to_string())
