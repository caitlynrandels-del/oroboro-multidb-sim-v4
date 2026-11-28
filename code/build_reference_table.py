#!/usr/bin/env python3
"""data_reference_table.csv = prior verified table (oroboro-datagrounded-sim) + new public-data rows derived here from downloaded files."""
import os, pandas as pd, json
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); T = os.path.join(B, "data", "targets")
prior = pd.read_csv("/workspace/oroboro-datagrounded-sim/data_reference_table.csv"); prior["origin"] = "prior study (re-used, verified 2026-11-24)"
MSK = ("https://zenodo.org/records/5801902", "MSK-MET (Nguyen et al. 2022 Cell, PMID 35120664) cBioPortal study msk_met_2021, Zenodo record 5801902", 2022, "CC BY 4.0 (Zenodo record metadata); data files ODbL 1.0 per included LICENSE (attribution, share-alike)")
MM = ("https://pmc.ncbi.nlm.nih.gov/articles/PMC8439149/", "MetMap 500 (Jin et al. 2020 Nature, PMID 33299191), Supplementary Tables 4-5 (MOESM6/MOESM7)", 2020, "Europe PMC lists PMC8439149 as open access, CC BY; DepMap figshare direct download returned HTTP 403 and was not retried")
MD = ("https://relab.xidian.edu.cn/metsDB/", "metsDB (Wu et al. 2025 Nucleic Acids Res, PMID 39436035) sample tables", 2025, "open web download without login; no explicit data licence found on the site; used only aggregate sample counts")
TC = ("https://www.cbioportal.org/", "TCGA PanCancer Atlas clinical data via cBioPortal public API (Liu et al. 2018 Cell, PMID 29625055)", 2018, "TCGA open-access tier via cBioPortal public API; cite cBioPortal (PMIDs 22588877, 23550210)")
rows = []
def add(t, q, v, unit, src, status, notes):
    rows.append(dict(tumor_type=t, quantity=q, value=v, unit=unit, source_url=src[0], source_title=src[1], year=src[2], license_or_terms=src[3],
                     verification_status=status, notes=notes, origin="v4: recomputed 2026-11-26 from downloaded file"))
S = pd.read_csv(os.path.join(T, "mskmet_per_type_summary.csv")).set_index("type")
for t, r in S.iterrows():
    add(t, "msk_subtype_used", r.msk_subtype, "label", MSK, "computed", f"n_patients={int(r.n_patients)}")
    add(t, "frac_patients_ge2_model_organs", round(r.frac_ge2_model_organs, 4), "fraction", MSK, "computed", f"95% CI {r.frac_ge2_model_organs_lo:.3f}-{r.frac_ge2_model_organs_hi:.3f}; among patients with any mapped distant site")
    _n1 = int(round(r.n_with_mapped_distant_site * (1 - r.frac_0_model_organs))); _x = int(round(r.frac_ge2_model_organs * r.n_with_mapped_distant_site))
    import mdb as _m; _lo, _hi = _m.wilson(_x, _n1)
    add(t, "frac_ge2_among_any_model_organ (calibration target)", round(_x / _n1, 4), "fraction", MSK, "computed", f"Wilson 95% CI {_lo:.3f}-{_hi:.3f}; {_x}/{_n1} patients with >=2 of the model's 4 organs among those with >=1; pooled mean over 5 types is the frailty_k target")
    add(t, "met_site_count_mean", round(r.met_site_count_mean, 3), "sites per patient", MSK, "computed", "MSK-MET MET_SITE_COUNT (all distant site categories)")
    for c in S.columns:
        if c.startswith("inv[") and pd.notna(r[c]):
            o = c[4:-1]; add(t, f"involvement_{o}", round(r[c], 4), "fraction of patients with a mapped site", MSK, "computed", f"95% CI {r[f'inv_lo[{o}]']:.3f}-{r[f'inv_hi[{o}]']:.3f}")
F = pd.read_csv(os.path.join(T, "mskmet_first_site_timeline.csv"))
for _, r in F.iterrows():
    if not str(r.organ).startswith("_"): add(r.type, f"first_site_share_{r.organ}", round(r.share_first_site, 4), "fraction", MSK, "computed", f"timeline-based first distant site; n={r.n_patients_with_timeline_site}")
C = pd.read_csv(os.path.join(T, "mskmet_site_cooccurrence.csv"))
for _, r in C.iterrows(): add(r.type, f"cooccurrence_OR_{r.a}|{r.b}", round(r.odds_ratio, 3), "odds ratio", MSK, "computed", f"95% CI {r.or_lo:.2f}-{r.or_hi:.2f}; n_met={r.n_met}")
M = pd.read_csv(os.path.join(T, "metmap500_lineage_organ_summary.csv"))
for _, r in M.iterrows(): add(r.iloc[0], "metmap_" + "_".join(str(x) for x in r.iloc[1:2]), ";".join(f"{k}={v}" for k, v in r.iloc[2:].items()), "see notes", MM, "computed", "lineage-matched cell lines; xenograft context (not patient frequency)")
D = pd.read_csv(os.path.join(T, "metsdb_metastatic_sample_sites.csv"))
for _, r in D.iterrows(): add(r.type, f"metsdb_{r.layer}_samples_{r.organ}", int(r.n_metastatic_samples), "samples", MD, "computed", f"metsDB cancer code {r.metsdb_cancer}; validation only")
TT = pd.read_csv(os.path.join(T, "tcga_mstage_nte.csv"))
for _, r in TT.iterrows():
    if r.n_m_assessed: add(r.type, f"tcga_frac_M1[{r.subset}]", round(r.frac_m1, 4), "fraction", TC, "computed", f"{int(r.n_m1)}/{int(r.n_m_assessed)}; 95% CI {r.frac_m1_lo:.3f}-{r.frac_m1_hi:.3f}; {r.tcga_study}")
    add(r.type, f"tcga_frac_new_tumor_event[{r.subset}]", round(r.frac_new_tumor_event, 4), "fraction", TC, "computed", f"{int(r.n_nte_yes)}/{int(r.n_nte_assessed)}; {r.tcga_study}; any new tumor event (not only distant)")
df = pd.concat([prior, pd.DataFrame(rows)], ignore_index=True); df.to_csv(os.path.join(B, "data_reference_table.csv"), index=False); print(len(prior), len(rows))
