#!/usr/bin/env python3
"""TCGA PanCancer Atlas (cBioPortal public API) M-stage / new-tumor-event fractions and SEER Stat Facts stage distribution (context only)."""
import json, os, re, html, glob, math
import pandas as pd
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); R = os.path.join(B, "data", "raw", "tcga"); O = os.path.join(B, "data", "targets")
def wilson(x, n, z=1.96):
    p = x / n; d = 1 + z*z/n; c = p + z*z/(2*n); h = z*math.sqrt(p*(1-p)/n + z*z/(4*n*n)); return ((c-h)/d, (c+h)/d)
TY = {"prad": "Prostate", "brca": "ER+ Breast", "luad": "Lung", "skcm": "Melanoma", "coadread": "Colorectal"}
rows = []
for s, t in TY.items():
    st = f"{s}_tcga_pan_can_atlas_2018"
    def load(a):
        f = os.path.join(R, f"{st}_{a}.json"); d = json.load(open(f)) if os.path.getsize(f) > 3 else []
        return {x["patientId"]: x["value"] for x in d}
    M = load("PATH_M_STAGE"); N = load("NEW_TUMOR_EVENT_AFTER_INITIAL_TREATMENT"); S = load("SUBTYPE")
    for subset in (["all"] + (["LumA+LumB (HR+ proxy)"] if s == "brca" else [])):
        keep = (lambda p: True) if subset == "all" else (lambda p: S.get(p) in ("BRCA_LumA", "BRCA_LumB"))
        m = [v for p, v in M.items() if keep(p) and v not in ("MX", "[Not Available]", "[Discrepancy]")]
        m1 = sum(1 for v in m if v.upper().startswith("M1")); n = [v for p, v in N.items() if keep(p) and v in ("Yes", "No")]; ny = sum(1 for v in n if v == "Yes")
        r = dict(type=t, tcga_study=st, subset=subset, n_m_assessed=len(m), n_m1=m1, frac_m1=(m1 / len(m) if m else None),
                 n_nte_assessed=len(n), n_nte_yes=ny, frac_new_tumor_event=(ny / len(n) if n else None))
        if m: r["frac_m1_lo"], r["frac_m1_hi"] = wilson(m1, len(m))
        rows.append(r)
pd.DataFrame(rows).to_csv(os.path.join(O, "tcga_mstage_nte.csv"), index=False); print(pd.DataFrame(rows).round(3).to_string())
srows = []
SE = {"prost": "Prostate", "breast": "Female breast (all subtypes)", "lungb": "Lung and bronchus (all histologies)", "melan": "Melanoma of the skin", "colorect": "Colorectal"}
for k, t in SE.items():
    s = open(os.path.join(B, "sources", "seer", f"statfacts_{k}.html")).read(); s = re.sub(r"<script.*?</script>|<style.*?</style>", "", s, flags=re.S)
    s = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", s)))
    g = re.search(r"Localized Confined to Primary Site (\d+)% ([\d.]+)% Regional Spread to Regional Lymph Nodes (\d+)% ([\d.]+)% Distant Cancer Has Metastasized (\d+)% ([\d.]+)% Unknown Unstaged (\d+)% ([\d.]+)%", s)
    per = re.search(r"5-Year Relative Survival SEER 21 \(Excluding IL\) (\d{4}–\d{4})", s)
    srows.append(dict(seer_site=t, url=f"https://seer.cancer.gov/statfacts/html/{k}.html", pct_localized=int(g[1]), rs5_localized=float(g[2]), pct_regional=int(g[3]), rs5_regional=float(g[4]),
                      pct_distant=int(g[5]), rs5_distant=float(g[6]), pct_unknown=int(g[7]), rs5_unknown=float(g[8]), period=(per[1] if per else "")))
pd.DataFrame(srows).to_csv(os.path.join(O, "seer_stage_distribution.csv"), index=False); print(pd.DataFrame(srows).to_string())
