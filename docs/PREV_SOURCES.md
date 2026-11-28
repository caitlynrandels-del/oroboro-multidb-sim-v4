# Data reference sources (Phase 1: collection and citation only)

Compiled 24 November 2026. This document accompanies `data_reference_table.csv`. It records what was collected, how each number was verified, licenses and terms, and gaps. No simulation results and no recommendations are included.

Every numeric value in the reference table was checked against a primary page, official API, downloaded open file, PubMed abstract (via NCBI E-utilities), or Europe PMC / PMC full text. Values that could not be verified are listed as unverified and left blank rather than invented.

## 1. Scope

Five tumor types: prostate, ER+ breast, lung, melanoma, and colorectal.

Quantities sought:

1. Distribution of distant-site involvement by organ (bone, lung, liver, brain, other), per tumor type.
2. Share of cases diagnosed at distant stage, and 5- or 10-year distant recurrence proportions where published.
3. Circulating tumor cell (CTC) counts and circulation half-life (published ranges).
4. Reported efficiency of colonization in experimental studies (fraction of disseminated cells forming lesions).
5. Disseminated tumor cell (DTC) prevalence (for example in bone marrow) and reported latency or recurrence timing.

## 2. How earlier local files were treated

An earlier attempt left files under `sources/`, plus `params_data.json`, `build_params.py`, and `calibrate.py`. Those files were reviewed. Valid items were reused only after re-verification:

- `sources/msk_met_2021_sample_clinical_wide.csv.gz` and `sources/msk_met_2021_study.json` are the MSK-MET clinical file and cBioPortal study record. Site frequencies were recomputed from the raw file and match `sources/msk_met_cohort_site_frequencies.csv` exactly for the five subtype cohorts. The live study endpoint `https://www.cbioportal.org/api/studies/msk_met_2021` was re-fetched on 24 November 2026 (importDate 2026-01-08 17:17:00; 25,775 samples; license statement CC BY-NC-ND 4.0; PMID 35120664).
- Several earlier PubMed text files and the PMID list in `sources/pmids.json` are **not reliable**. Examples of incorrect or unusable leftovers: `pubmed_25913299.txt` is a dairy-cow metabolomics paper, not a cancer citation; `pmids.json` listed incorrect PMIDs under keys such as `meng2004` and `disibio2008`; `crc_meta_25503801.html` is a bot-challenge page, not the van Gestel paper. Those files were not used as evidence.
- Calibration targets in `params_data.json` (`target_overt10` of 0.044, 0.15, 0.20, 0.12, 0.21) were treated as hypotheses, not as published facts. Only the prostate 10-year value 4.4% could be verified in a primary paper (Stensland et al., 2024). The other four point estimates remain unverified and are not entered in the reference table.

## 3. Sources used (with URLs, years, and terms)

### 3.1 U.S. population registries (stage at diagnosis)

These are official public statistical summaries. They are U.S. government works. They describe stage at diagnosis in the general U.S. population and should not be confused with organ-site distributions among already metastatic patients.

| Source | URL | Coverage | Terms | Retrieved |
|---|---|---|---|---|
| SEER Cancer Stat Facts: Prostate Cancer | https://seer.cancer.gov/statfacts/html/prost.html | SEER 21 (excluding IL), 2016–2022, males | U.S. government work; suggested citation on the page | 2026-11-24 |
| SEER Cancer Stat Facts: Female Breast Cancer | https://seer.cancer.gov/statfacts/html/breast.html | SEER 21 (excluding IL), 2016–2022, females | Same | 2026-11-24 |
| SEER Cancer Stat Facts: Female Breast Cancer Subtypes | https://seer.cancer.gov/statfacts/html/breast-subtypes.html | Incidence 2019–2023; survival 2016–2022 | Same | 2026-11-24 |
| SEER Cancer Stat Facts: Lung and Bronchus Cancer | https://seer.cancer.gov/statfacts/html/lungb.html | SEER 21 (excluding IL), 2016–2022, both sexes | Same | 2026-11-24 |
| SEER Cancer Stat Facts: Melanoma of the Skin | https://seer.cancer.gov/statfacts/html/melan.html | Same | Same | 2026-11-24 |
| SEER Cancer Stat Facts: Colorectal Cancer | https://seer.cancer.gov/statfacts/html/colorect.html | Same | Same | 2026-11-24 |
| CDC USCS Prostate Cancer Stat Bite | https://www.cdc.gov/united-states-cancer-statistics/publications/prostate-cancer-stat-bite.html | USCS 2019–2023, 100% U.S. population | U.S. government work; page dated 1 June 2026 | 2026-11-24 |
| CDC USCS Female Breast Cancer Stat Bite | https://www.cdc.gov/united-states-cancer-statistics/publications/breast-cancer-stat-bite.html | Same | Same | 2026-11-24 |
| CDC USCS Lung Cancer Stat Bite | https://www.cdc.gov/united-states-cancer-statistics/publications/lung-cancer-stat-bite.html | Same | Same (qualitative wording only for stage shares) | 2026-11-24 |
| CDC USCS Colorectal Cancer Stat Bite | https://www.cdc.gov/united-states-cancer-statistics/publications/colorectal-cancer-stat-bite.html | Same | Same (qualitative wording only for stage shares) | 2026-11-24 |

Page snapshots of the SEER Stat Facts documents are stored under `sources/registry_excerpts/`.

A CDC USCS melanoma stat-bite with a numeric distant-stage percentage was not located. The NCI Cancer Trends Progress Report (https://progressreport.cancer.gov/diagnosis/stage) has year-specific 2022 stage distributions that differ slightly from the SEER 2016–2022 period tables (for example, lung distant 45.1% in 2022 vs 51% in the Stat Facts period table). Those 2022-only figures were not copied into the CSV because the Progress Report table for female breast combines regional and distant, and the year window differs. They are noted here so the difference is not treated as a discrepancy in the same statistic.

**Verified distant-stage shares (SEER Stat Facts tables, 2016–2022):** prostate 9%; female breast (all subtypes) 6%; lung and bronchus 51%; melanoma of the skin 5%; colorectal 23%. CDC USCS 2019–2023 gives the same integers for prostate (9%) and female breast (6%), and qualitative wording consistent in magnitude for lung (“nearly half”) and colorectal (“about 2 in 10”).

SEER subtype pages do **not** publish a stage-at-diagnosis distribution for HR+/HER2- breast cancer. They do report that HR+/HER2- accounts for 70.1% of female breast cases (2019–2023) and that 5-year relative survival for distant-stage HR+/HER2- disease is 38.1% (2016–2022).

### 3.2 MSK-MET / cBioPortal (organ-site involvement in a sequenced cohort)

- Study: MSK MetTropism (MSK, Cell 2021), cBioPortal study ID `msk_met_2021`.
- Paper: Nguyen B, Fong C, Luthra A, et al. Genomic characterization of metastatic patterns from prospective clinical sequencing of 25,000 patients. *Cell*. 2022;185(3):563-575.e11. PMID 35120664. DOI https://doi.org/10.1016/j.cell.2022.01.003. PMC9147702 (author manuscript).
- API: https://www.cbioportal.org/api/studies/msk_met_2021
- Study page: https://www.cbioportal.org/study/summary?id=msk_met_2021
- Datahub: https://github.com/cBioPortal/datahub/tree/master/public/msk_met_2021
- Local file: `sources/msk_met_2021_sample_clinical_wide.csv.gz` (SHA-256 `cb836c373e856f14d1a8511908911d077e13114a256829b99aeae2b360500e77`; 25,775 sample rows).
- License: the study description states Creative Commons BY-NC-ND 4.0 (https://creativecommons.org/licenses/by-nc-nd/4.0/). Commercial use is restricted under that license.
- cBioPortal general FAQ states that data are typically under the ODC Open Database License unless a study description says otherwise; this study’s description does say otherwise (CC BY-NC-ND 4.0).

**Method.** A sample was counted as having mapped distant-site involvement if any `DMETS_DX_*` column equals Yes. Site proportions are among those metastatic samples and are not mutually exclusive (mean `MET_SITE_COUNT` about 3.0–3.8). `DMETS_DX_UNSPECIFIED` is common and is a mapping flag, not an anatomic “other organ.” Full site-by-cohort counts are in `sources/msk_met_site_frequencies_verified.csv`. Methods are in `sources/msk_met_recompute_methods.txt`.

**Cohort labels used in prior work are subtype-restricted,** and that restriction was preserved and documented:

| Label | MSK-MET `SUBTYPE` filter | n total | n with any mapped distant site | bone | lung | liver | brain (CNS) |
|---|---|---:|---:|---:|---:|---:|---:|
| Prostate | Prostate Adenocarcinoma | 2172 | 1762 | 0.6464 | 0.1402 | 0.1544 | 0.0687 |
| ER+ Breast | Breast Ductal HR+HER2- | 1524 | 1151 | 0.6672 | 0.3041 | 0.5169 | 0.1972 |
| Lung | Lung Adenocarcinoma only | 4064 | 3349 | 0.4751 | 0.4969 | 0.2231 | 0.3410 |
| Melanoma | Melanoma Cutaneous | 864 | 716 | 0.2849 | 0.5126 | 0.3142 | 0.3198 |
| Colorectal | Colorectal MSS | 3197 | 2938 | 0.1654 | 0.4704 | 0.6695 | 0.0541 |

Other frequent specified sites in the same denominator (selected): prostate distant lymph nodes 0.4268; ER+ breast (HR+HER2- ductal) distant lymph nodes 0.4353; lung adenocarcinoma pleura 0.4303; cutaneous melanoma skin 0.3170; colorectal MSS intra-abdominal / peritoneum 0.4071.

Broader `CANCER_TYPE` totals (all breast, all NSCLC, all melanoma, all colorectal) are included in the verified CSV as a sensitivity comparison. They were not used to overwrite the subtype-restricted rows.

**This cohort cannot supply a population distant-stage share.** The fraction of sequenced samples with mapped distant sites is 0.75–0.92 in these subtypes, reflecting referral and sequencing practice at a tertiary center, not SEER stage mix.

### 3.3 Population-based metastatic site patterns (Swedish registers)

- Riihimäki M, Thomsen H, Sundquist K, Sundquist J, Hemminki K. Clinical landscape of cancer metastases. *Cancer Med*. 2018;7(11):5534. doi:10.1002/cam4.1697. PMID 30328287. PMC6246954. https://pmc.ncbi.nlm.nih.gov/articles/PMC6246954/ — **CC BY 4.0**. Full-text XML saved as `sources/clinical_landscape_PMC6246954.xml`; tables as `sources/clinical_landscape_tables.txt`.
- Riihimäki M, Hemminki A, Sundquist J, Hemminki K. Patterns of metastasis in colon and rectal cancer. *Sci Rep*. 2016;6:29765. doi:10.1038/srep29765. PMID 27416752. PMC4945942. https://pmc.ncbi.nlm.nih.gov/articles/PMC4945942/ — **CC BY 4.0**.
- Riihimäki M, et al. Metastatic sites and survival in lung cancer. *Lung Cancer*. 2014. PMID 25130083. https://pubmed.ncbi.nlm.nih.gov/25130083/ — not open access; histology-specific figures taken from the PubMed abstract only.

These analyses identify extranodal metastases from the Swedish Cancer Registry linked to the National Patient Register and Cause of Death Register (1987–2012 in the 2018 paper). The denominator is patients with recorded extranodal metastasis, not all incident cases, and not a unique-site distribution (patients may have several sites). Breast figures are not ER+-restricted.

Published table percentages (rounded) among patients with recorded extranodal metastasis:

- Prostate (n = 28,936 men): bone 89%, liver 10%, lung 7%, nervous system 4%.
- Breast (n = 25,594 women): bone 55%, liver 36%, lung 30%, nervous system 18%, pleura 13%.
- Lung, men (n = 13,951): nervous system 39%, bone 34%, liver 24%, lung 11%.
- Lung, women (n = 11,276): nervous system 44%, bone 34%, liver 22%, lung 12%.
- Melanoma, men (n = 3,015): nervous system 49%, lung 41%, liver 29%, bone 18%.
- Melanoma, women (n = 1,908): nervous system 44%, lung 39%, liver 27%, bone 16%.
- Colorectum, men (n = 16,962): liver 72%, lung 32%, peritoneum 13%, bone 9%, nervous system 6%.
- Colorectum, women (n = 14,429): liver 66%, lung 30%, peritoneum 16%, bone 8%, nervous system 7%.

Combined-sex percentages computed from those published counts (not published table cells) are in `sources/riihimaki2018_site_percentages_derived.csv` and in the reference table, flagged as derived. Examples: lung nervous system 41.3%, bone 33.9%, liver 23.2%; melanoma nervous system 47.1%, lung 40.4%; colorectal liver 69.1%, lung 31.0%.

The 2016 colorectal paper, among patients with recorded metastasis, reports liver 70% in both colon and rectal cancer; thorax 32% colon vs 47% rectum; peritoneum 21% in colon; bone 12% in rectal cancer; nervous system 5% colon vs 8% rectum. Recorded metastasis occurred in 30% of colon and 31% of rectal patients in that cohort (9,364 / 31,285 and 5,601 / 17,811).

MSK-MET and the Swedish register papers should be kept side by side, not averaged. They differ in population (sequenced tertiary-care samples vs nationwide hospital and death records), era, site coding (including a large “unspecified” flag in MSK-MET), and denominator.

### 3.4 AACR Project GENIE

The official 20.0-public data guide was downloaded from https://aacrprojectgenie.org/data/ (file saved as `sources/aacr_genie_20.0_data_guide.pdf`; also https://aacrprojectgenie.org/wp-content/uploads/2026/08/20.0-data_guide.pdf).

Terms of use in that guide: users must not attempt to identify participants; users will not redistribute the data without written permission from the AACR Project GENIE Coordinating Center (`genieinfo@aacr.org`); access is via Synapse (https://genie.synapse.org/) after accepting terms. Because redistribution is restricted, the GENIE dataset itself was **not** downloaded in this pass.

The data guide’s clinical dictionary includes `SAMPLE_TYPE` (Primary, Metastasis, …) and `SAMPLE_TYPE_DETAILED` (including “Distant organ metastasis” and “Metastasis site unspecified”). It does **not** include a complete organ-by-organ involvement map comparable to MSK-MET `DMETS_DX_*`. No GENIE organ-site percentages were computed. Requested citation if the dataset is used later: The AACR Project GENIE Consortium. AACR Project GENIE: Powering Precision Medicine Through An International Consortium. *Cancer Discov*. 2017;7(8):818-831, plus the dataset version.

### 3.5 Recurrence and latency papers

- Stensland KD, et al. National long-term survival estimates after radical prostatectomy for prostate cancer. *Urology*. 2024;184:135-141. PMID 37951360. DOI https://doi.org/10.1016/j.urology.2023.10.018. PMC11229680 (author manuscript; available in PMC 1 February 2025). https://pmc.ncbi.nlm.nih.gov/articles/PMC11229680/ — journal copyright Elsevier. Local copy of the PMC HTML: `sources/prostate_VA_PMC11229680.html`. **Verified from Results:** among 21,992 men undergoing radical prostatectomy for localized disease in the Veterans Health Administration (surgery 2005–2015, follow-up through 2019), the estimated cumulative incidence of metastases was 1.8% at 5 years and 4.4% at 10 years. Metastasis-free survival was 94.4% and 82.2% at those times (MFS treats death as an event and is not 100 minus metastasis incidence). Ten-year cumulative incidence of biochemical recurrence was 28.4% in the Results text (the abstract rounds to 28%). This is a post-prostatectomy localized cohort, not a population-from-diagnosis risk.
- Pan H, et al. (Early Breast Cancer Trialists’ Collaborative Group). 20-Year Risks of Breast-Cancer Recurrence after Stopping Endocrine Therapy at 5 Years. *N Engl J Med*. 2017;377:1836-1846. PMID 29117498. https://pubmed.ncbi.nlm.nih.gov/29117498/ — not open access on the publisher site; an author manuscript is listed as PMC5734609 (the PMC HTML fetch was blocked by a challenge page in this pass). **Verified from the PubMed / NEJM abstract:** 88 trials, 62,923 women with ER-positive T1–T2 disease, fewer than 10 involved nodes, no distant metastases, disease-free after 5 years of scheduled endocrine therapy. Distant-recurrence risk from **years 5 to 20** was 13% (T1N0), 20% (T1N1–3), 34% (T1N4–9), 19% (T2N0), 26% (T2N1–3), and 41% (T2N4–9). Recurrences continued at a steady rate through years 5–20. These are not 5- or 10-year risks counted from diagnosis.
- Potter AL, et al. Recurrence After Complete Resection for Non-Small Cell Lung Cancer in the National Lung Screening Trial. *Ann Thorac Surg*. 2023;116(4):684-692. PMID 37356517. DOI https://doi.org/10.1016/j.athoracsur.2023.06.004. https://pubmed.ncbi.nlm.nih.gov/37356517/ — **verified from the PubMed abstract:** completely resected stage I–II NSCLC in NLST; 5-year cumulative incidence of recurrence 20.1% (95% CI 16.5–23.9%); 94 recurrences, rate 4.9 per 100 person-years; 50.0% of recurrences were distant only and 31.9% were both locoregional and distant (nearly 82% involved a distant site); median time from resection to recurrence 18.8 months (IQR 10.6–30.7). The abstract does not separately state a 5-year distant-only cumulative incidence.
- Nors J, et al. Incidence of Recurrence and Time to Recurrence in Stage I to III Colorectal Cancer: A Nationwide Danish Cohort Study. *JAMA Oncol*. 2024;10(1):54-62. PMID 37971197. DOI https://doi.org/10.1001/jamaoncol.2023.5098. PMC10654928. https://pmc.ncbi.nlm.nih.gov/articles/PMC10654928/ — available in PMC; journal copyright American Medical Association. **Verified from the PMC full text:** 34,166 patients with UICC stage I–III CRC, curative-intent surgery 2004–2019; 7,027 recurrences within 5 years. Five-year cumulative incidence of recurrence in 2014–2019: colon stage I / II / III = 6.8% / 11.6% / 24.6%; rectal stage I / II / III = 9.5% / 18.4% / 28.8% (lower than in 2004–2008). The endpoint is algorithm-defined recurrence, not stated as distant-only.
- van Gestel YR, et al. Metachronous metastases from colorectal cancer: a population-based study in North-East Netherlands. *Int J Colorectal Dis*. 2015. PMID 25503801. https://pubmed.ncbi.nlm.nih.gov/25503801/ — not OA; abstract only: 333 of 1,743 (19%) developed metachronous metastases over 5 years; 83% of those were diagnosed within 3 years; liver was the most frequent site. The exact handling of synchronous M1 in the denominator is not fully specified in the abstract.
- Sargent DJ, et al. Disease-free survival versus overall survival as a primary end point for adjuvant colon cancer studies. *J Clin Oncol*. 2005. PMID 16260700. https://pubmed.ncbi.nlm.nih.gov/16260700/ — abstract only: in 20,898 patients from 18 adjuvant colon trials, annual recurrence rates in years 1–5 were 12%, 14%, 8%, 5%, and 3%; 80% of recurrences occurred in the first 3 years. Not stated as distant-only; these are annual rates, not a 5-year cumulative incidence.

No primary paper with a verified 5- or 10-year **distant** recurrence proportion for cutaneous melanoma was confirmed against source text in this pass.

### 3.6 Circulating tumor cells

- Meng S, et al. Circulating tumor cells in patients with breast cancer dormancy. *Clin Cancer Res*. 2004;10(24):8152-8162. PMID 15623589. https://pubmed.ncbi.nlm.nih.gov/15623589/ — not OA. **Abstract (verified):** CTC half-life after removal of a primary breast tumor “measured in 1 to 2.4 hours”; 13 of 36 dormancy candidates 7–22 years after mastectomy, without clinical disease, had CTCs, versus 1 of 26 controls. Publisher text of the same article (indexed on the AACR page) states that the 1-hour and 2.4-hour figures come from two- and one-compartment models in five patients, and that by 24 hours counts had reached background. This is a small breast-cancer study, not a multi-cancer half-life.
- Allard WJ, et al. Tumor cells circulate in the peripheral blood of all major carcinomas but not in healthy subjects or patients with nonmalignant diseases. *Clin Cancer Res*. 2004;10(20):6897-6904. PMID 15501967. https://pubmed.ncbi.nlm.nih.gov/15501967/ — not OA. **Abstract (verified):** CellSearch, 2,183 samples from 964 patients with metastatic carcinomas; CTC counts 0 to 23,618 per 7.5 mL (mean 60 ± 693); 36% (781 / 2,183) had ≥2 CTCs. Detection of ≥2 CTCs: prostate 57% (107 / 188), breast 37% (489 / 1,316), colorectal 30% (99 / 333), lung 20% (34 / 168). Only 1 of 344 (0.3%) healthy or nonmalignant-disease subjects had ≥2 CTCs. Cancer-type-specific **mean** counts sometimes quoted from this paper were not in the abstract and were not independently verified (the AACR full text returned HTTP 403 in this pass). Melanoma is not broken out in the abstract.
- Cristofanilli M, et al. Circulating tumor cells, disease progression, and survival in metastatic breast cancer. *N Engl J Med*. 2004;351:781-791. PMID 15317891. https://pubmed.ncbi.nlm.nih.gov/15317891/ — not OA. **Abstract (verified):** in 177 patients with measurable metastatic breast cancer, a cutoff of ≥5 versus <5 CTCs per 7.5 mL was associated with shorter median PFS (2.7 vs 7.0 months) and OS (10.1 vs >18 months). This is a prognostic threshold, not a population count distribution, and is not ER+-specific.

PubMed XML for these and other abstracts is saved as `sources/pubmed_abstracts_efetch.xml` (NCBI E-utilities, 24 November 2026).

### 3.7 Experimental colonization efficiency

- Luzzi KJ, MacDonald IC, Schmidt EE, et al. Multistep nature of metastatic inefficiency: dormancy of solitary cells after successful extravasation and limited survival of early micrometastases. *Am J Pathol*. 1998;153(3):865-873. PMID 9736035. PMC1853000. https://pmc.ncbi.nlm.nih.gov/articles/PMC1853000/ — available in PMC; journal copyright American Society for Investigative Pathology / Elsevier as applicable.

**Verified from the PMC full text (B16F1 melanoma cells injected intraportally into mouse liver):**

- 82.1% of injected cells successfully extravasated (the abstract rounds this to 80% or “>80%”).
- 2.04% of injected cells had formed micrometastases (4–16 cells) by day 3 (abstract: 1 in 40 extravasated cells).
- 0.018% ± 0.017% (SD) of injected cells had formed macroscopic surface tumors by day 13 (n = 8 mice); the narrative also states 0.02%, or 1 in 100 micrometastases.
- 36.1% of injected cells remained as solitary cells at day 13, of which 95% were neither proliferating (2%) nor apoptotic (3%).
- The introduction cites earlier experimental work that only about 0.01% of cells injected into the circulation form metastatic foci (their reference 5).

These figures describe an experimental model. They are not human clinical colonization fractions and are not tumor-type-specific clinical parameters.

### 3.8 Disseminated tumor cells and latency

- Braun S, et al. A pooled analysis of bone marrow micrometastasis in breast cancer. *N Engl J Med*. 2005;353(8):793-802. PMID 16120859. https://pubmed.ncbi.nlm.nih.gov/16120859/ — not OA. **Abstract (verified):** 4,703 patients with stage I–III breast cancer from nine studies; bone-marrow micrometastasis in 30.6%; median follow-up 5.2 years, with 10-year observation. Not ER+-specific; patients with micrometastasis more often had hormone-receptor-negative tumors.

Primary-study DTC prevalence figures for prostate, lung, melanoma, and colorectal cancer were **not** independently verified against source text in this pass (review ranges were not entered as if they were primary measurements). Pantel et al., *Lancet* 1996, is a frequently cited NSCLC bone-marrow study but was not retrieved and checked here.

Latency evidence that was verified is clinical rather than DTC-assay-based: Meng et al. 2004 (CTCs 7–22 years after mastectomy in a selected series) and Pan et al. 2017 (continued distant recurrence from years 5–20 in ER-positive disease after five years of endocrine therapy).

## 4. Gaps and cautions

1. **No subtype-specific distant-stage share for ER+/HR+HER2- breast cancer** was found in SEER Stat Facts or CDC USCS. The 6% distant-stage figure is for all female breast cancer.
2. **No single published 5- or 10-year distant-recurrence risk from diagnosis** was verified for ER+ breast cancer. Pan et al. 2017 reports years 5–20 after being disease-free at 5 years, stratified by tumor size and nodal status, not a single 10-year-from-diagnosis point estimate. The earlier local target of 15% remains unverified.
3. **No verified 5- or 10-year distant-recurrence proportion for melanoma** was confirmed in this pass.
4. **Lung and colorectal 5-year figures that were verified are overall recurrence** (with a reported distant share among recurrences in the NLST lung paper), not always a distant-only cumulative incidence. Nors et al. 2024 is algorithm-defined recurrence in stage I–III CRC and declined substantially by calendar period, so a single historical number would be misleading.
5. **CTC half-life** is documented only in a five-patient breast-cancer primary-resection study (Meng 2004). It should not be treated as a multi-cancer physiologic constant without further sources.
6. **Cancer-type-specific mean CTC counts** from Allard et al. 2004 were not verified beyond the abstract (which reports detection rates at the ≥2 / 7.5 mL threshold and an overall mean).
7. **Colonization efficiency** is experimental (Luzzi 1998, B16F1 melanoma in mouse liver). No verified human clinical “fraction of disseminated cells that form lesions” was found.
8. **DTC prevalence** is verified for unselected stage I–III breast cancer (Braun 2005, 30.6%) only. Prostate, lung, melanoma, and colorectal primary figures were not confirmed.
9. **AACR Project GENIE** public clinical fields, as documented in the 20.0 data guide, do not provide MSK-MET-style organ-site maps; the dataset was not downloaded because the terms restrict redistribution.
10. **MSK-MET site frequencies and Swedish register frequencies should not be pooled** without a stated mapping. They differ in cohort, coding, and denominator. MSK-MET “fraction metastatic” is not a population stage-at-diagnosis statistic.
11. **Disibio and French, 2008** (autopsy metastatic patterns, PMID 18517275) remains abstract-only here; the abstract does not give site-specific percentages for these five cancers.
12. Earlier hand-set 10-year “overt metastasis” targets for ER+ breast (15%), lung (20%), melanoma (12%), and colorectal (21%) are **not** entered as published values.

## 5. File inventory

| Path | Contents |
|---|---|
| `/workspace/oroboro-datagrounded-sim/SOURCES.md` | This document |
| `/workspace/oroboro-datagrounded-sim/data_reference_table.csv` | Cited reference table (one row per quantity) |
| `/workspace/oroboro-datagrounded-sim/sources/msk_met_site_frequencies_verified.csv` | Recomputed MSK-MET site proportions, subtype and broader cohorts |
| `/workspace/oroboro-datagrounded-sim/sources/msk_met_recompute_methods.txt` | File hash, API metadata, denominator rules |
| `/workspace/oroboro-datagrounded-sim/sources/msk_met_2021_sample_clinical_wide.csv.gz` | Source clinical file (25,775 rows) |
| `/workspace/oroboro-datagrounded-sim/sources/msk_met_2021_study.json` | cBioPortal study record |
| `/workspace/oroboro-datagrounded-sim/sources/riihimaki2018_site_percentages_derived.csv` | Published and combined-sex percentages from Riihimäki 2018 tables |
| `/workspace/oroboro-datagrounded-sim/sources/clinical_landscape_PMC6246954.xml` | Europe PMC full-text XML, Riihimäki 2018 |
| `/workspace/oroboro-datagrounded-sim/sources/clinical_landscape_tables.txt` | Extracted tables from that paper |
| `/workspace/oroboro-datagrounded-sim/sources/registry_excerpts/` | Retrieved SEER Stat Facts page text |
| `/workspace/oroboro-datagrounded-sim/sources/pubmed_abstracts_efetch.xml` | NCBI E-utilities abstracts used for closed-access papers |
| `/workspace/oroboro-datagrounded-sim/sources/aacr_genie_20.0_data_guide.pdf` | Official GENIE 20.0-public data guide (not the restricted dataset) |
| `/workspace/oroboro-datagrounded-sim/sources/prostate_VA_PMC11229680.html` | PMC author manuscript, Stensland et al. |

This phase stops at data collection and citation.
