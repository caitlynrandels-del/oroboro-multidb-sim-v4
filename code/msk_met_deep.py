#!/usr/bin/env python3
"""MSK-MET (Nguyen et al. Cell 2022; Zenodo 10.5281/zenodo.5801902) deeper per-subtype summaries.
Outputs aggregate tables only (raw files stay in data/raw and are not redistributed)."""
import pandas as pd, numpy as np, json, os, itertools, math
R = os.path.join(os.path.dirname(__file__), "..", "data", "raw"); O = os.path.join(os.path.dirname(__file__), "..", "data", "targets")
SUB = {"Prostate": "Prostate Adenocarcinoma", "ER+ Breast": "Breast Ductal HR+HER2-", "Lung": "Lung Adenocarcinoma",
       "Melanoma": "Melanoma Cutaneous", "Colorectal": "Colorectal MSS"}
# model organ -> MSK-MET DMETS column (same mapping as the previous calibrated study)
MAP = {"Prostate": {"bone": "BONE", "lung": "LUNG", "liver": "LIVER", "lymph": "DIST_LN"},
       "ER+ Breast": {"bone": "BONE", "lung": "LUNG", "liver": "LIVER", "brain": "CNS_BRAIN"},
       "Lung": {"lung": "LUNG", "bone": "BONE", "liver": "LIVER", "brain": "CNS_BRAIN"},
       "Melanoma": {"lung": "LUNG", "skin": "SKIN", "liver": "LIVER", "brain": "CNS_BRAIN"},
       "Colorectal": {"liver": "LIVER", "lung": "LUNG", "bone": "BONE", "peritoneum": "INTRA_ABDOMINAL"}}
# timeline organ label -> model organ
TL = {"Bone": "bone", "Lung": "lung", "Liver": "liver", "Dist Lymph": "lymph", "CNS Brain": "brain", "Skin": "skin", "Peritoneum": "peritoneum"}
def wilson(x, n, z=1.96):
    if n == 0: return (float("nan"),) * 2
    p = x / n; d = 1 + z*z/n; c = p + z*z/(2*n); h = z*math.sqrt(p*(1-p)/n + z*z/(4*n*n)); return ((c-h)/d, (c+h)/d)
def km_median(t, e):
    o = np.argsort(t); t = np.asarray(t)[o]; e = np.asarray(e)[o]; n = len(t); S = 1.0
    for i, (ti, ei) in enumerate(zip(t, e)):
        if ei: S *= (1 - 1 / (n - i))
        if S <= 0.5: return float(ti)
    return float("nan")
s = pd.read_csv(os.path.join(R, "zenodo_data_clinical_sample.txt"), sep="\t", comment="#")
p = pd.read_csv(os.path.join(R, "zenodo_data_clinical_patient.txt"), sep="\t", comment="#")
tl = pd.read_csv(os.path.join(R, "zenodo_data_timeline_diagnosis.txt"), sep="\t")
dm = [c for c in s.columns if c.startswith("DMETS_DX_")]
s["any_mapped"] = (s[dm] == "Yes").any(axis=1)
rows, cnt_rows, pair_rows, first_rows, os_rows = [], [], [], [], []
for t, sub in SUB.items():
    c = s[s.SUBTYPE == sub].copy(); n = len(c); met = c[c.any_mapped]; nm = len(met)
    orgs = list(MAP[t]); X = (met[[f"DMETS_DX_{MAP[t][o]}" for o in orgs]] == "Yes").astype(int); X.columns = orgs
    r = dict(type=t, msk_subtype=sub, n_patients=n, n_primary_samples=int((c.SAMPLE_TYPE == "Primary").sum()),
             n_metastasis_samples=int((c.SAMPLE_TYPE == "Metastasis").sum()), n_with_mapped_distant_site=nm,
             frac_with_mapped_site=nm / n, met_site_count_mean=met.MET_SITE_COUNT.mean(), met_site_count_median=met.MET_SITE_COUNT.median(),
             met_count_mean=met.MET_COUNT.mean(), n_model_organs_mean=X.sum(axis=1).mean(),
             frac_ge2_model_organs=(X.sum(axis=1) >= 2).mean(), frac_0_model_organs=(X.sum(axis=1) == 0).mean())
    lo, hi = wilson(int((X.sum(axis=1) >= 2).sum()), nm); r["frac_ge2_model_organs_lo"] = lo; r["frac_ge2_model_organs_hi"] = hi
    for o in orgs:
        k = int(X[o].sum()); r[f"inv[{o}]"] = k / nm; lo, hi = wilson(k, nm); r[f"inv_lo[{o}]"] = lo; r[f"inv_hi[{o}]"] = hi
    rows.append(r)
    # distribution of number of model organs involved, among patients with >=1 model organ
    k = X.sum(axis=1); k1 = k[k >= 1]
    for j in range(1, 5): cnt_rows.append(dict(type=t, n_model_organs=j, n=int((k1 == j).sum()), frac_among_ge1=(k1 == j).mean()))
    for j in range(0, 12): cnt_rows.append(dict(type=t, met_site_count=j, n=int((met.MET_SITE_COUNT == j).sum()), frac_among_met=(met.MET_SITE_COUNT == j).mean())) if j < 11 else None
    for a, b in itertools.combinations(orgs, 2):
        n11 = int(((X[a] == 1) & (X[b] == 1)).sum()); n10 = int(((X[a] == 1) & (X[b] == 0)).sum()); n01 = int(((X[a] == 0) & (X[b] == 1)).sum()); n00 = nm - n11 - n10 - n01
        orr = ((n11 + .5) * (n00 + .5)) / ((n10 + .5) * (n01 + .5)); se = math.sqrt(1/(n11+.5) + 1/(n00+.5) + 1/(n10+.5) + 1/(n01+.5))
        pair_rows.append(dict(type=t, a=a, b=b, n_met=nm, p_both=n11 / nm, p_a=X[a].mean(), p_b=X[b].mean(), p_both_if_indep=X[a].mean() * X[b].mean(),
                              odds_ratio=orr, or_lo=math.exp(math.log(orr) - 1.96 * se), or_hi=math.exp(math.log(orr) + 1.96 * se)))
    # first model-organ site from timeline (earliest START_DATE among the model organs; ties counted fractionally)
    tt = tl[tl.PATIENT_ID.isin(c.PATIENT_ID)].copy(); tt["org"] = tt.SUBTYPE.map(TL); tt = tt[tt.org.isin(orgs)]
    first = {o: 0.0 for o in orgs}; npat = 0; gaps = []
    for pid, g in tt.groupby("PATIENT_ID"):
        g = g.dropna(subset=["START_DATE"]); 
        if g.empty: continue
        fm = g.groupby("org").START_DATE.min(); m0 = fm.min(); w = fm[fm == m0].index; npat += 1
        for o in w: first[o] += 1 / len(w)
        if len(fm) >= 2: gaps.append(float(sorted(fm.values)[1] - m0))
    for o in orgs: first_rows.append(dict(type=t, organ=o, n_patients_with_timeline_site=npat, share_first_site=first[o] / max(1, npat)))
    first_rows.append(dict(type=t, organ="_gap_days_first_to_second_site_median", n_patients_with_timeline_site=len(gaps), share_first_site=float(np.median(gaps)) if gaps else float("nan")))
    pp = p[p.PATIENT_ID.isin(c.PATIENT_ID)].dropna(subset=["OS_MONTHS"]); ev = pp.OS_STATUS.astype(str).str.startswith("1")
    pm = pp.PATIENT_ID.isin(met.PATIENT_ID)
    os_rows.append(dict(type=t, n_os=len(pp), km_median_os_months_all=km_median(pp.OS_MONTHS, ev),
                        km_median_os_months_mapped_met=km_median(pp.OS_MONTHS[pm], ev[pm]), km_median_os_months_no_mapped_met=km_median(pp.OS_MONTHS[~pm], ev[~pm]),
                        n_no_mapped=int((~pm).sum()), age_first_mets_median=pp.AGE_AT_EVIDENCE_OF_METS.median()))
pd.DataFrame(rows).to_csv(os.path.join(O, "mskmet_per_type_summary.csv"), index=False)
pd.DataFrame([r for r in cnt_rows if r]).to_csv(os.path.join(O, "mskmet_met_count_distributions.csv"), index=False)
pd.DataFrame(pair_rows).to_csv(os.path.join(O, "mskmet_site_cooccurrence.csv"), index=False)
pd.DataFrame(first_rows).to_csv(os.path.join(O, "mskmet_first_site_timeline.csv"), index=False)
pd.DataFrame(os_rows).to_csv(os.path.join(O, "mskmet_survival.csv"), index=False)
print(pd.DataFrame(rows).T.to_string()); print(pd.DataFrame(pair_rows).round(3).to_string()); print(pd.DataFrame(first_rows).round(3).to_string()); print(pd.DataFrame(os_rows).round(2).to_string())
