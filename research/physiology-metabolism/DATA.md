# Research data: physiology and metabolism

Area id: `physiology-metabolism`. Challenge framing:
[`challenges/physiology-metabolism.json`](../../challenges/physiology-metabolism.json). Earlier problem-oriented
catalogue: [`dossiers/_data/physiology-metabolism.md`](../../dossiers/_data/physiology-metabolism.md) (written for the
glucose–insulin delay-model proof; it concludes that no dataset bears on it). This file reorients those resources,
plus genetics, expression and trial registries, for the **research track** (see [`DESIGN-NOTES.md`](DESIGN-NOTES.md)).
Every URL, size, version and licence below was opened on 2026-12-11 unless marked "(unverified)". Commands marked
"tested 2026-12-11" were run from this sandbox. Counts drift; record the release id at run time.

## Ground rules

- Agents use **OPEN** sources only; **REG** needs a human to accept terms once; **CTRL** (credentialing, DUA,
  application, fee) is listed so nobody tries to fetch it. Never commit data; never store credentials.
- Physiological waveforms, CGM traces and survey microdata are human-subject data even when open: aggregate outputs
  only, no linkage across datasets, no re-identification attempts (see `DESIGN-NOTES.md`).

| Code | Meaning |
| --- | --- |
| OPEN | Anonymous download or API. |
| REG | Free account, web form or e-mail request plus terms. |
| CTRL | Credentialing, training, DUA, application or fee. Note only. |

Role: **D** discovery; **R** independent replication (different people, country, device or study design).

## Summary

| # | Dataset | Content | Size / version seen | Access | Licence / terms | Role |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | PhysioNet (open projects) | Physiological databases (ECG, EEG, CGM, ICU…) | 784 published project versions: 405 Open, 274 Credentialed, 81 Restricted, 24 Contributor Review | OPEN subset | per project (ODC-BY, CC BY 4.0, CC BY-NC-SA…) | D/R |
| 1a | — BIG IDEAs glycemic + wearables v1.1.3 | Dexcom G6 CGM + Empatica E4, 16 people (prediabetes range) | 36.6 GB storage | OPEN | ODC-BY 1.0 | D/R |
| 1b | — CGMacros v1.0.0 | Two CGMs, meal macronutrients, photos, activity, labs, microbiome; 45 people (15 healthy, 16 prediabetes, 14 T2D), 10 days | 658 MB | OPEN | CC BY-NC-SA 4.0 | D/R |
| 1c | — BUT CGM v1.0.0 (2026-11-02) | CGM + single-lead ECG + accelerometry + food logs + CPET; 60 healthy active people, ~10 days | 65 GB | OPEN | CC BY 4.0 | R (healthy) |
| 2 | ShanghaiT1DM / ShanghaiT2DM | CGM 3–14 days, diet, labs, medication; 12 T1D + 100 T2D patients | figshare 21600933 v5, 3.7 MB zip, md5 `4bfb61cf…` | OPEN | licence not reported by figshare API (unverified) | D/R |
| 3 | OhioT1DM | CGM, insulin, meals; 12 T1D | — | REG (institutional e-mail) | citation required | note |
| 4 | MIMIC-IV v3.1 | ICU EHR incl. glucose, insulin | 10.7 GB | CTRL (credentialed) | PhysioNet Credentialed Health Data License 1.5.0 | note only |
| 5 | NHANES 2021–2023 (`_L` files) | US survey: fasting glucose, insulin, HbA1c, demographics; OGTT in some cycles | GLU_L 129 kB, INS_L 161 kB, GHB_L 174 kB, DEMO_L 2.6 MB | OPEN public-use | US government work (wording unverified) | D/R |
| 6 | UK Biobank | Cohort biochemistry, imaging, genotypes | — | CTRL | application + fee (site 403 today: unverified) | note only |
| 7 | GWAS Catalog sumstats (MAGIC, GIANT, open T2D) | Full GWAS summary statistics | e.g. MAGIC fasting insulin EUR GCST90002238 | OPEN | CC0 since Mar 2021, older EBI terms | D/R |
| 8 | DIAGRAM / DIAMANTE (Mahajan 2022, Suzuki 2024) | Largest T2D GWAS | not in GWAS Catalog with sumstats | site behind bot check (unverified) | unverified | D (if a human fetches) |
| 9 | GIANT consortium files | BMI, height, WHR sumstats; PGS weights | 2018 GIANT+UKB, 2022 height, 2025 BMI PGS | OPEN | no licence stated; cite; no allele frequencies released | D |
| 10 | FinnGen public results | ~2,755 endpoints, R13, 500,186 people | R12 `T2D` 820,722,373 B | REG (form), public bucket | "freely used"; not for health claims | R |
| 11 | BiGG Models | Genome-scale metabolic models | legacy v1.6.0 (2019-10-31); bigg.bio 4,881 models | OPEN | legacy: non-commercial free | D |
| 12 | Recon3D / VMH | Human metabolic reconstruction; whole-body models | Recon3D 10,600 reactions, 5,835 metabolites, 2,248 genes (BiGG) | OPEN | BiGG terms; VMH "research purposes only" (dossier) | D |
| 13 | BioModels | Curated kinetic models (SBML) | 42 hits "glucose insulin" (19 curated) | OPEN | CC0 (dossier) | reference |
| 14 | HMDB 5.0 | Metabolite concentrations, spectra | — | 403 to scripts today | non-commercial (unverified) | reference |
| 15 | MetaboLights | Metabolomics studies | 3,805 public study ids | OPEN | per study (unverified) | D/R |
| 16 | Metabolomics Workbench | Metabolomics studies + REST | 4,783 studies (7,914 analyses); 41 titles match "diabetes" | OPEN | per study (e.g. CC BY-NC-ND 4.0) | D/R |
| 17 | GTEx | Bulk RNA-seq in 54 tissues (pancreas, liver, adipose, muscle) | v8 (948 donors), v10, v11 | OPEN summaries / CTRL genotypes | portal terms (unverified) | R |
| 18 | ClinicalTrials.gov API v2 | Trial registry | 12,154 studies match "type 2 diabetes"; API 2.0.5, data 2026-12-11 | OPEN | US government (unverified wording) | D (meta-research) |
| 19 | Common Metabolic Diseases Knowledge Portal (t2d.hugeamp.org) | Aggregated T2D/metabolic genetics | site reachable | OPEN browse; downloads unverified | unverified | reference |

## Per-dataset entries (facts checked today)

### 1. PhysioNet
- **Tested 2026-12-11:** `curl https://physionet.org/api/v1/project/published/` → JSON list of 784 project versions
  with `slug`, `version`, `access_policy`, `license`, `main_storage_size`. Filter `access_policy == "Open"`.
- **CGM-relevant OPEN projects (latest versions):** `big-ideas-glycemic-wearable` 1.1.3 (ODC-BY 1.0, 36,645,551,880 B,
  published 2026-04-13), `cgmacros` 1.0.0 (CC BY-NC-SA 4.0, 658,421,868 B, 2025-01-28; 45 participants),
  `but-cgm` 1.0.0 (CC BY 4.0, 64,991,783,596 B, 2026-11-02; 60 participants), `cerebral-perfusion-diabetes` 1.0.1
  (CC BY 4.0). Credentialed and therefore out of scope: `glucose-management-mimic`, `insulin4rl`,
  `mimic-iv-ext-ecg-glucose`; `bidmc-metabolomic-masld` is Contributor Review.
- **Fetch one file, not the archive:** file index `https://physionet.org/files/<slug>/<version>/`.
- **Questions:** postprandial response heterogeneity; CGM-derived phenotypes vs HbA1c; meal composition effects.
- **Role:** CGMacros (mixed glycaemic status) as D, BIG IDEAs or Shanghai as R; BUT CGM only for healthy-range claims.
- **Licence caution:** CGMacros is NonCommercial-ShareAlike: derived tables must carry the same licence.

### 2. ShanghaiT1DM / ShanghaiT2DM
- Paper: Zhao Q et al., *Sci Data* 2023, https://doi.org/10.1038/s41597-023-01940-7, PMID 36653358: 12 T1D and 100 T2D
  patients, CGM 3–14 days, diet, labs, medications, collected in real life.
- **Tested 2026-12-11:** `curl https://api.figshare.com/v2/articles/21600933` → `diabetes_datasets.zip`, DOI
  10.6084/m9.figshare.21600933.v5, 3,738,354 B, md5 `4bfb61cfa506b48155fd9e841ee48e21`; `license` field empty.
- **Owner decision:** licence unclear; confirm before use in a published investigation.

### 3–4, 6. Registration / controlled (notes only)
- **OhioT1DM:** request by institutional e-mail; encrypted archive (dossier). A human must request it.
- **MIMIC-IV:** credentialing, CITI training, DUA (PhysioNet API today: v3.1, Credentialed, 10,656,227,926 B).
- **UK Biobank:** CTRL; site returned 403 today (unverified details).

### 5. NHANES
- **Tested 2026-12-11:** `curl -I https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/GLU_L.xpt` → 129,200 B;
  `INS_L.xpt` 161,280 B; `GHB_L.xpt` 174,000 B; `DEMO_L.xpt` 2,582,160 B. Read with
  `pandas.read_sas(path, format="xport")`; join on `SEQN` within one cycle only.
- **Questions:** HOMA-IR / glucose–insulin distributions by age, sex, BMI; secular trends across cycles.
- **Role:** D; earlier cycles (different people) as R. Survey weights are mandatory for population estimates.

### 7. GWAS Catalog summary statistics (metabolic)
- Licence: FAQ (read today) — CC0 for summary statistics unless the study page says otherwise.
- **Tested 2026-12-11:**
  `curl 'https://www.ebi.ac.uk/gwas/rest/api/v2/studies?pubmed_id=34059833&size=100'` → 24 MAGIC (Chen 2021) studies,
  all with full sumstats; single-ancestry European: fasting glucose GCST90002232 (200,622), fasting insulin
  GCST90002238 (151,013), 2-h glucose GCST90002227 (63,396), HbA1c GCST90002244 (146,806). Files under
  `https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90002001-GCST90003000/GCST90002238/`
  (`…_buildGRCh37.tsv.gz`, `md5sum.txt`, `harmonised/`).
- BMI: GCST006900 (Yengo 2018, GIANT+UKB, sumstats true).
- **Open T2D sumstats found today** (`efo_id=MONDO_0005148&full_pvalue_set=true` → 158 studies):
  GCST90018926 (Sakaue 2021, BBJ+UKB+FinnGen, 38,841 EUR + 45,383 EAS cases), GCST006867 (Xue 2018, 61,714 EUR
  cases; full text: DIAGRAM + GERA + UK Biobank), GCST90479885 (Verma 2024,
  *Science*, https://doi.org/10.1126/science.adj1182: Million Veteran Program, 635,969 participants, 2,068 traits). **Not available as sumstats in the
  Catalog:** Mahajan 2022 (GCST90132183–88) and Suzuki 2024 (GCST90492734), which are the largest T2D GWAS.

### 8. DIAGRAM / DIAMANTE
- `https://diagram-consortium.org/downloads.html` returned a bot-verification page; MAGIC's downloads page returned
  403. File lists and terms unverified. A human can check whether Suzuki 2024 cluster-level sumstats are downloadable.

### 9. GIANT
- Data-files page (read today): 2025 BMI PGS weights (Smit et al.), 2022 height sumstats and weights (Yengo et al.,
  also excluding UK Biobank), 2018 GIANT+UKB BMI/height/WHR, 2018 exome-array; no licence stated; cite the paper;
  "we are not releasing allele frequency data from our samples".

### 10. FinnGen
- Page (read today): R13 public 2026-06-02, 2,755 endpoints, 500,186 individuals; summary statistics via an online
  form; results "may be freely used by the scientific community", not "a basis for … health-related claims".
- **Tested 2026-12-11:** `curl -I https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_T2D.gz`
  → 200, 820,722,373 B (also `T2D_WIDE`). R13 bucket `finngen-public-data-r13`, path `summary_stats/finngen_R13_<ENDPOINT>.gz`.
- **Role:** R for European T2D/glycaemic findings; **overlap:** FinnGen is inside Sakaue 2021 (GCST90018926).

### 11–12. BiGG, Recon3D, VMH
- **Tested 2026-12-11:** `curl -L http://bigg.ucsd.edu/api/v2/database_version` → v1.6.0, last updated 2019-10-31;
  `curl -L http://bigg.ucsd.edu/api/v2/models/Recon3D` → Homo sapiens, 10,600 reactions, 5,835 metabolites, 2,248
  genes, json 7.5 MB; `curl https://bigg.bio/api/v3/models` → `recordsTotal: 4881` (Recon3D is not served by the
  bigg.bio v3 API today: 404). VMH home page 200; its REST path was not found today (unverified).
- **Questions:** essentiality / flux predictions for metabolic drug targets; tissue-specific models from GTEx.

### 13–16. Models and metabolomics
- **BioModels tested 2026-12-11:** `curl -L 'https://www.ebi.ac.uk/biomodels/search?query=glucose%20insulin&numResults=1&format=json'`
  → 42 models (19 manually curated). Reference implementations, not data.
- **HMDB:** 403 today; nothing verified.
- **MetaboLights tested 2026-12-11:** `curl https://www.ebi.ac.uk/metabolights/ws/studies` → 3,805 ids.
- **Metabolomics Workbench tested 2026-12-11:**
  `curl https://www.metabolomicsworkbench.org/rest/study/study_id/ST000001/summary` → JSON with `license`
  (CC BY-NC-ND) and `license_url`; `…/rest/study/study_title/diabetes/summary` → 41 studies.
- **Role:** D/R for metabolite–T2D associations, but cohorts are small and platforms differ (see pitfalls).

### 17. GTEx
- **Tested 2026-12-11:** `curl https://gtexportal.org/api/v2/metadata/dataset` (v8: 948 subjects, 17,382 samples,
  54 tissues; v10 and v11: 946 subjects, 19,788 samples); `…/expression/medianGeneExpression?gencodeId=ENSG00000254647.6&datasetId=gtex_v8`
  → INS 2,325 TPM in pancreas. Genotypes are dbGaP (CTRL).

### 18. ClinicalTrials.gov
- **Tested 2026-12-11:** `curl 'https://clinicaltrials.gov/api/v2/studies?query.cond=type%202%20diabetes&countTotal=true&pageSize=1&fields=NCTId,BriefTitle'`
  → `totalCount: 12154`; `curl https://clinicaltrials.gov/api/v2/version` → apiVersion 2.0.5, dataTimestamp
  2026-12-11T10:00:07. Registry snapshots change daily: store the `dataTimestamp`.

## Discovery vs replication pairs (OPEN only)

| Question type | Discovery | Independent replication | Caveat |
| --- | --- | --- | --- |
| T2D genetic clusters / process-specific PGS | GCST006867 (Xue 2018, EUR) | FinnGen R12 `T2D`, or MVP GCST90479885 | Xue 2018 = DIAGRAM + GERA + UK Biobank (full text); DIAGRAM contains Finnish cohorts that may also be in FinnGen (unverified), so MVP is the cleaner replication; never use Sakaue 2021 against FinnGen (FinnGen is inside it) |
| Glycaemic-trait loci | MAGIC EUR (GCST90002232/38) | MAGIC non-EUR ancestries in the same paper (different people) or FinnGen glycaemic endpoints (unverified) | trans-ancestry LD differs |
| CGM phenotypes | CGMacros | BIG IDEAs; ShanghaiT2DM | devices (Libre vs Dexcom), populations |
| Population glucose/insulin patterns | NHANES 2021–23 | NHANES 2017–March 2020 pre-pandemic `P_GLU`, `P_INS`, `P_GHB`, `P_DEMO` (HTTP 200 on 2026-12-11; different people) | assay changes between cycles |
| Tissue specificity of loci | GTEx v8 | GTEx is single-source; use a CELLxGENE islet/adipose collection (unverified) | post-mortem tissue |

## Verification (second agent, 2026-12-12)

Re-ran (metadata only): PhysioNet project list (784; 405/274/81/24) and the CGM projects' versions, licences and
sizes (match), MIMIC-IV 3.1 (Credentialed, 10,656,227,926 B); figshare 21600933 (md5 and size match, licence empty);
NHANES `_L` HEAD sizes (match) and the 2017–2020 `P_` files (exist); GWAS Catalog MAGIC (24 studies; the four EUR
accessions and Ns match), GCST006900, GCST90018926, GCST006867, GCST90479885 (multi-ancestry MVP, 154,194 EUR cases),
GCST90132183 and GCST90492734 (sumstats false, confirmed); FinnGen R12 `T2D` (820,722,373 B); BiGG v1.6.0 and
Recon3D counts; bigg.bio 4,881 models; BioModels 42 (19 curated); MetaboLights 3,805; Metabolomics Workbench ST000001
licence and 41 "diabetes" studies; ClinicalTrials.gov 12,154 and API 2.0.5; GTEx datasets. Corrections: Xue 2018
cohorts confirmed from full text (DIAGRAM + GERA + UK Biobank); NHANES replication file names filled in.
