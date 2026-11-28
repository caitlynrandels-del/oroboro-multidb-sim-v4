# SOURCES.md (v4 fresh rerun; sources and access identical to v3 except where noted)

- Access dates: raw files were downloaded on 26 Nov 2026 at about 3:03–3:06 PM PT (first attempt, `/workspace/oroboro-multidb-sim/data/raw`). They were copied unchanged into `data/raw/`.
- Endpoints were re-checked on 26 Nov 2026 at 3:34 PM PT (v3) and **again for v4 at 5:42–5:43 PM PT**: `sources/access_check/access_check_v4_*.txt`.
  - MetaTropismDB was checked once: http returned 500 and https timed out. **Still unavailable, not used.**
  - The DepMap figshare MetMap direct download was checked once: **HTTP 403**. Not bypassed; the open-access supplement is used as in v3.
- All aggregate targets were **rebuilt from the raw files in the v4 run** (logs in `data/targets/log_*.txt`). All 11 target files are byte-identical to v3's build.
- Only openly downloadable or queryable material was used, with no login. Anything blocked was skipped, not worked around.
- References were re-verified through NCBI PubMed E-utilities (esummary) on 26 Nov 2026: `sources/pubmed_esummary_v3_20261126.json`.

## Integrated

| Source | URL(s) | Licence / terms | What was used | How |
|---|---|---|---|---|
| **MSK-MET** (Nguyen B et al., *Cell* 2022; PMID 35120664; doi 10.1016/j.cell.2022.01.003) | https://www.cbioportal.org/study/summary?id=msk_met_2021 ; https://zenodo.org/records/5801902 | Zenodo record: CC BY 4.0. Bundled `LICENSE`: ODbL 1.0 (attribution and share-alike for derived databases). Our derived aggregate tables are shared under the same terms. | `data_clinical_patient`, `data_clinical_sample`, `data_timeline_diagnosis`, `data_timeline_status` for 5 matched subtypes: prostate adenocarcinoma; breast ductal HR+/HER2−; lung adenocarcinoma; cutaneous melanoma; colorectal MSS. | **Calibration targets:** per-organ involvement shares; fraction with ≥2 model organs. **Validation:** first-site shares, site co-occurrence odds ratios, met-site counts, organs per patient. |
| **MetMap 500** (Jin X et al., *Nature* 2020; PMID 33299191; doi 10.1038/s41586-020-2969-2) | https://depmap.org/metmap/data/ (page reachable) ; supplementary tables via https://pmc.ncbi.nlm.nih.gov/articles/PMC8439149/ | Europe PMC lists PMC8439149 as open access, CC BY. The DepMap figshare direct-download endpoint returned **HTTP 403**; it was not retried or bypassed. | Supplementary Tables (MOESM6 cell-line annotation; MOESM7 MetMap 500 potential and penetrance per organ). Lineage-matched lines: prostate 4; ER+/HER2− breast 7; lung adenocarcinoma 48; melanoma 40; colorectal non-MSI 15. | **Colonization prior** in scenario `metmap_split` (organ colonization permissiveness from MetMap penetrance; arrival fitted to MSK-MET). **Validation:** organ ranking agreement with MSK-MET (`data/analysis/metmap_vs_msk_agreement.csv`). Xenograft context, not patient frequency. |
| **metsDB** (Wu S et al., *Nucleic Acids Res* 2025; PMID 39436035; doi 10.1093/nar/gkae916) | https://relab.xidian.edu.cn/metsDB/ | Open web download, no login. No explicit data licence was found on the site. Only aggregate sample counts are used and redistributed. | Bulk / scRNA / spatial sample tables, as counts of metastatic samples by site for the 5 cancer codes. | **Validation only:** organ distribution of metastatic samples (chart 02). Not a frequency estimate, because sampling reflects study designs. |
| **TCGA** via cBioPortal (PanCancer Atlas; Liu J et al., *Cell* 2018, PMID 29625055; cBioPortal: Cerami 2012 PMID 22588877, Gao 2013 PMID 23550210) | https://www.cbioportal.org/api | TCGA open-access tier through the public cBioPortal API. Attribution requested. | PATH_M_STAGE, AJCC stage, NEW_TUMOR_EVENT_AFTER_INITIAL_TREATMENT, subtype for brca/coadread/luad/prad/skcm PanCancer Atlas. PRAD has no M-stage attribute in this API (empty). | **Context validation** (type ranking): M1 fraction at diagnosis and new-tumor-event fraction. Not fitted, because the model window is post-primary. |
| **SEER** Cancer Stat Facts (NCI) | https://seer.cancer.gov/statfacts/html/{prost,breast,lungb,melan,colorect}.html | U.S. government work; public statistical summaries. | Stage distribution and 5-year relative survival by stage, 2016–2022 (SEER 21). | **Context validation:** distant-stage % ranking vs model type ranking. Breast is all subtypes and lung is all histologies (mismatch noted). |
| Prior verified targets (re-used) | see `docs/PREV_SOURCES.md` (= `/workspace/oroboro-datagrounded-sim/SOURCES.md`) | as listed there | Braun 2005 DTC prevalence (PMID 16120859); Luzzi 1998 attrition / ever-dormant (PMID 9736035); incidence anchors (Stensland 2024 PMID 37951360; Pan 2017 PMID 29117498; Potter 2023 PMID 37356517; Nors 2024 PMID 37971197) | Calibration targets, unchanged definitions. |

## Skipped or limited, and why

| Source | Status | Reason |
|---|---|---|
| **MetaTropismDB** (Giulietti M et al., *Database* 2020; PMID 33238004; PMC7687678, CC BY) | **Data not used** | The portal http://www.introni.it/Metastasis/metastasis.html returned HTTP 500, and https timed out (status 000), at 3:30 PM and 3:34 PM PT, and again at 5:42 PM PT (v4 check), on 26 Nov 2026. The open-access paper text was read for context only; no numbers were taken from it. |
| DepMap figshare direct download of MetMap | 403 (re-checked once for v4 at 5:42 PM PT: still 403) | Not bypassed. The same MetMap 500 tables were taken from the open-access paper's supplementary files (CC BY). |
| GEO (primary vs metastatic) | Not used | E-utilities is reachable (einfo 200). Series metadata alone gives sample labels, not per-patient organ frequencies or rates the model can be calibrated to. Using expression data would need a separate analysis pipeline outside this model's scope. |
| GDC API (direct) | Reachable (status 200); not needed | The same TCGA open-tier clinical fields were taken from cBioPortal's PanCancer Atlas (harmonised). |
| SEER*Stat case-level data | Not used | Requires a signed data-use agreement and login. |
| cBioPortal mutation/CNA data | Not used | Not needed for organ-level targets. |

## Additional reference (verified, context only)
- Berkel C, Cacan E. *J Cell Commun Signal* 2021, PMID 33861422 ("Metastases from metastases"). This is the motivation for the optional `reseed` layer. No number from it is used.

All other numeric layer parameters (LAYERS.md) and all sponge parameters (SPONGE_MODULE.md) are **assumptions** with no source.
