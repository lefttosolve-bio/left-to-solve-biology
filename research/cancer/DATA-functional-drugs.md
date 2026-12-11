# Part B — Cell models, functional screens, drugs, knowledge bases

Compiled 2026-12-11. Every version, count, URL and licence below was opened on that date unless marked
**(unverified)**. "tested 2026-12-11" means the exact command was run and answered as shown. No data files were
downloaded into the repository; the few small files read (model lists, a 0.3 MB availability table, a 0.6 MB
model sheet) stayed in scratch space. Part A (tumour genomics: GDC/TCGA, ICGC/PCAWG, cBioPortal, GENIE, TRACERx,
EGA, Xena) is in the sibling section and in `dossiers/_data/cancer-evolution.md`.

Access codes as in Part A: **OPEN** (anonymous), **REG** (free account / click-through), **LIC** (non-commercial
or academic-only; commercial needs a paid licence), **CTRL** (data access committee; agents must not apply).

## How these resources fit an investigation

A typical cell-model investigation has the shape "genotype/expression feature X predicts dependency on gene G (or
sensitivity to drug D)". The discovery set and the replication set must differ in **lab, protocol and ideally
cell lines**; otherwise the "replication" re-measures the same artefacts. Three facts drive the choice:

1. Broad DepMap and Sanger Project Score are the only two genome-wide CRISPR-KO pan-cancer screens of comparable
   size; they were shown to agree well, with batch effects mainly from sgRNA library and assay length (Dempster et
   al. 2019, below). The *Sanger-hosted* "integrated" CRISPR matrices already contain Broad data — do not use them
   as replication of DepMap.
2. Drug-response sets (GDSC1, GDSC2, CTRPv2, CCLE-pharmacology, gCSI, PRISM, NCI-60) disagree more than genomic
   profiles do (Haibe-Kains et al. 2013 and the follow-up debate, below). Replicate drug findings on a set with a
   different viability assay and dose design, and report the overlap of cell lines explicitly.
3. Knowledge bases (Open Targets, OncoKB, CIViC, COSMIC CGC, DGIdb) are useful priors and annotation, but several
   already *contain* DepMap/Project Score evidence — using them to "validate" a dependency finding is circular.

## Summary table

| # | Resource | Content | Current version (checked) | Access | Licence (checked unless noted) | Role |
| --- | --- | --- | --- | --- | --- | --- |
| B1 | DepMap (Broad) | CRISPR Chronos, RNAi DEMETER2, PRISM, omics, Model metadata | 26Q3 (notes posted 2026-10-05) | OPEN, portal bot-gated | DepMap-generated data CC BY 4.0 (per file) | Discovery (largest) |
| B2 | DepMap PRISM Repurposing | 1,514 cpds × 906 lines at 2.5 µM (24Q2); 2020 primary/secondary | Repurposing Public 24Q2 (figshare) | OPEN | figshare record has no licence field; DepMap terms | Discovery / replication for drugs |
| B3 | DEMETER2 RNAi | Achilles + DRIVE + Marcotte shRNA, 712 lines | figshare v6 (2020) | OPEN | no licence field on figshare (unverified terms) | Orthogonal technology check |
| B4 | Sanger Cell Model Passports (CMP) | 2,292 models (2,010 lines, 282 organoids), omics, API | model_list_20261013 | OPEN (API non-commercial) | CC BY-NC-ND 4.0 (DepMap at Sanger policy) | Annotation; IDs |
| B5 | GDSC1 / GDSC2 | dose–response, 970 lines×403 cpds / 969×297 | files dated 27Oct23 (release 8.5 compound list) | OPEN | CC BY-NC-ND 4.0 | Discovery or replication for drugs |
| B6 | Project Score (Sanger CRISPR) | KO fitness, Sanger cell lines + organoids | Project_Score2 (20250624); organoids 20260723 | OPEN | CC BY-NC-ND 4.0 | **Replication of DepMap CRISPR** |
| B7 | CTRP v2 | 481 compounds × 860 lines (portal text) | 2015 data | OPEN | (unverified) | Drug replication |
| B8 | gCSI (Genentech) | 44 cpds, 569 tested lines (PharmacoDB) | gCSI_2019 PSet | OPEN via ORCESTRA/PharmacoDB | (unverified) | Independent drug replication |
| B9 | PharmacoDB / PharmacoGx / ORCESTRA | harmonised 10 drug datasets + PSets | PharmacoGx 3.18.0 (Bioc 3.24) | OPEN | PharmacoGx GPL≥3; data per source | Harmonisation layer |
| B10 | NCI-60 / DTP | GI50/TGI/LC50/IC50 per experiment, NCI-ALMANAC combos | "October 2026 Release" | OPEN | US gov. (terms not stated on page) | Old, orthogonal drug panel |
| B11 | LINCS L1000 / CMap | ~1.3 M (phase I) + 354k (phase II) profiles; LINCS2020 | GEO GSE92742 / GSE70138; LINCS2020 on S3 | OPEN (GEO); clue.io API needs key | GEO: public (unverified licence) | Mechanism / connectivity |
| B12 | ChEMBL | bioactivities, targets, drugs | ChEMBL_37 (2026-05-01) | OPEN | CC BY-SA 3.0 | Drug–target priors |
| B13 | Open Targets Platform | target–disease evidence, drugs, tractability, DepMap essentiality | API data 26.09; FTP 26.12 | OPEN | CC0 1.0 | Prior / annotation (circularity!) |
| B14 | Human Protein Atlas | tissue/cell/cancer expression, proteomics | v26.0 | OPEN | CC BY 4.0 | Expression context |
| B15 | DrugBank | drug targets, labels | 5.1.22 (2026-06-27) | REG + LIC; academic downloads **paused** | CC BY-NC 4.0 (Open Data subset CC0) | Annotation |
| B16 | DGIdb | drug–gene interactions aggregated | (version unverified) | OPEN (GraphQL) | code MIT; data per source (unverified) | Druggability lookup |
| B17 | CIViC | clinical variant evidence | 11,841 evidence items | OPEN | CC0 1.0 | Clinical prior |
| B18 | OncoKB | levelled actionability | data v7.8 (2026-11-25) | partly OPEN; token for annotation | free academic licence; commercial fee (via search) | Clinical prior |
| B19 | COSMIC + Cancer Gene Census | somatic mutations, CGC, hallmarks | v105 (news 2026-11-18) | REG + LIC | academic free, commercial licence | Driver annotation |
| B20 | MSigDB (incl. Hallmarks) | gene sets | v2026.2.Hs (Oct 2026) | REG | "Creative Commons style" + extra terms for some sets | Pathway scoring |
| B21 | Reactome | pathways | release 98 | OPEN | data CC0 | Pathway scoring |
| B22 | STRING | protein networks | 12.5 (since 2026-09-29) | OPEN | CC BY 4.0 | Network priors |
| B23 | BioGRID ORCS | curated CRISPR screens (2,217 screens, 418 papers) | 2.0.18 | OPEN download; REST needs key | BioGRID terms page: MIT-style | Extra screen replication |
| B24 | CancerModels.org (ex-PDXFinder/PDCM Finder) | PDX/organoid/cell model metadata | API discontinued 2025-09-01; BioStudies collection 10,348 studies | OPEN | EMBL-EBI terms (unverified detail) | In vivo context |
| B25 | ClinicalTrials.gov API v2 + AACT | trial registry and results | API 2.0.5 (data 2026-12-11); AACT daily | OPEN / REG (AACT cloud DB) | public (unverified licence wording) | Clinical outcome check |
| B26 | openFDA drug labels | SPL labels, indications | last_updated 2026-12-11 | OPEN | CC0 1.0 | Approved indications |
| B27 | SynLethDB 2.0 | synthetic-lethal pairs knowledge graph | 2.0 (paper 2022) | OPEN website (JS app) | (unverified) | SL priors |

## Per-resource entries

### B1. DepMap (Broad Institute Cancer Dependency Map)

- **Contains:** genome-wide CRISPR-KO screens (Chronos gene effect `CRISPRGeneEffect.csv`, dependency probability
  `CRISPRGeneDependency.csv`, per-screen `ScreenGeneEffect.csv`, inferred common essentials), omics (WES/WGS
  mutations, CN, RNA-seq, fusions, proteomics, signatures), `Model.csv` metadata, plus hosted third-party sets
  (PRISM, RNAi, CCLE legacy).
- **Current release:** **26Q3**, announced on the DepMap forum on 2026-10-05 (forum JSON, checked). 26Q3 notes:
  150 "next-generation" models from Neiswiender, Maffa, Brenan et al. fully integrated; chrY genes mean-centred
  before copy-number correction; a library-effect regularisation bug "through the 26Q1 release" fixed (changes
  `CRISPRGeneEffect.csv`); 96 TKOv3/Brunello-only genes removed; new molecular subtype annotations. Earlier:
  26Q1 (2026-04-01), 25Q3 (2025-09-30), 25Q2 (2025-06-05), 24Q4 (2024-09-10 announcement). **Consequence:** results
  must state the release; gene-effect values for the same gene change between releases.
- **Size:** portal says "over 2000 cancer models" (checked). 24Q4 `Model.csv` (figshare) has 2,105 rows, 1,218 with
  a `SangerModelID` (1,217 distinct — SIDM00117 appears twice; recounted 2026-12-11). 24Q4 `CRISPRGeneEffect.csv` is 428,678,699 bytes (figshare metadata).
- **Access:** the portal and its download API (`/portal/api/download/files`) return a Cloudflare Turnstile
  "DepMap — Verification" page to scripts (HTTP 200 with HTML, tested 2026-12-11), and the portal asks users not to
  scrape. **Since 25Q2 releases are no longer put on figshare**; staff reply 2025-08-18: "the plan moving forward
  is to release DepMap data directly on the DepMap portal without hosting it on figshare" (forum topic 4424,
  checked). So the latest scriptable full release is **24Q4 on figshare** (DOI 10.25452/figshare.plus.27993248,
  73 files, licence CC BY 4.0, checked). For 25Q2+ a human must download from https://depmap.org/portal/data_page/
  and record file checksums. Bioconductor `depmap` 1.28.0 (Bioc 3.24, checked) wraps older releases.
- **Licence:** "Generally, data generated by DepMap are made available under the permissive CC BY 4.0 license. Data
  from other projects hosted on the DepMap portal may have different licenses" (forum topic 130, 2020, checked);
  per-file licence shown in the download panel. CCLE legacy files have separate 2018 terms
  (https://depmap.org/portal/ccle/terms_and_conditions, found via search, unverified text).
- **Tested examples:**
  ```bash
  # release history (tested 2026-12-11)
  curl -s 'https://forum.depmap.org/c/announcements/15.json' | jq -r '.topic_list.topics[:5][] | .created_at[:10]+" "+.title'
  # 24Q4 file list with sizes and licence (tested 2026-12-11)
  curl -s https://api.figshare.com/v2/articles/27993248 | jq '.license.name, [.files[]|{name,size}][:3]'
  # first bytes of the Chronos matrix (header = "GENE (EntrezID)") (tested 2026-12-11)
  curl -sL -r 0-300 "https://ndownloader.figshare.com/files/$(curl -s https://api.figshare.com/v2/articles/27993248 | jq '.files[]|select(.name=="CRISPRGeneEffect.csv").id')"
  ```
- **Questions:** which genes are selectively essential in a lineage/genotype; biomarkers of dependency
  (mutation/expression → gene effect); paralog and synthetic-lethal candidates; drug–gene effect correlation
  with PRISM.
- **Role:** DISCOVERY. Replicate CRISPR findings in Project Score (B6, Sanger-only screens), DEMETER2 (B3, different
  technology) and BioGRID ORCS screens (B23).

### B2. PRISM Repurposing (Broad, hosted by DepMap)

- **Contains:** pooled barcoded-cell viability screens. Repurposing Public 24Q2: "1514 = 1280 REP1M + 234 REP300"
  compounds at 2.5 µM, 5-day treatment, 906 cell lines (859 passing QC) (figshare description, checked). Files:
  LFC matrices (`Repurposing_Public_24Q2_LFC.csv`, 479 MB), treatment/cell-line metadata, QC table. Original 2020
  resource: 4,518 drugs × 578 lines, primary single-dose + secondary dose–response (Corsello et al. 2020 abstract).
- **Access/licence:** OPEN figshare 10.6084/m9.figshare.25917643; the figshare licence field is empty (checked);
  DepMap terms apply (CC BY 4.0 for DepMap-generated data, per B1). Newer PRISM releases only on portal
  (unverified).
- **Tested:** `curl -s https://api.figshare.com/v2/articles/25917643 | jq '[.files[]|{name,size}]'` (tested 2026-12-11).
- **Role:** discovery for drug repurposing; replication partner for GDSC/CTRP drug–biomarker links (different
  assay: pooled barcodes, single dose). PharmacoDB lists 480 tested PRISM lines (secondary screen harmonised).

### B3. DEMETER2 RNAi

- **Contains:** shRNA dependency scores from Broad Achilles, Novartis DRIVE and Marcotte breast lines, combined
  over "712 unique cancer cell lines" (figshare 6025238 v6, 2020-04-09; reformatted combined set 9170975, both
  checked; `gene_effect.csv` 169 MB). No updates since 2020.
- **Licence:** figshare licence field empty (checked) — treat as DepMap terms (unverified).
- **Role:** orthogonal technology (RNAi vs CRISPR, different off-target modes) — a CRISPR hit that also appears in
  RNAi is more credible; absence in RNAi is weak evidence (knock-down vs knock-out).

### B4. Sanger Cell Model Passports (CMP) and "Cancer Dependency Map at Sanger"

- **Contains:** curated model annotation (`model_list`), WES/WGS mutations, CNV, RNA-seq, methylation, proteomics,
  fusions, growth rates, plus downloads of GDSC and Project Score. Model list `model_list_20261013.csv`: **2,292
  models (2,010 cell lines, 282 organoids)**, 1,770 with a `BROAD_ID` (counted 2026-12-11; 954 KB file).
- **API:** JSON:API at https://api.cellmodelpassports.sanger.ac.uk (`/models`, `/genes`, `/datasets/...`).
  Policy: "individual users are free to use the API for non-commercial use without login or registration";
  third-party websites need permission (https://depmap.sanger.ac.uk/documentation/data-usage-policy/, checked).
- **Licence:** "This database is licensed under the Creative Commons Attribution-NonCommercial NoDerivatives 4.0
  International Licence (CC BY-NC-ND 4.0)"; "Commercial use ... is not permitted without prior consent" (same page,
  checked). **This conflicts with Broad's CC BY 4.0 — see licence traps.**
- **Tested:**
  ```bash
  curl -sg 'https://api.cellmodelpassports.sanger.ac.uk/models?page[size]=1' | head -c 400   # tested 2026-12-11
  curl -s  'https://api.cellmodelpassports.sanger.ac.uk/models/SIDM00003' | jq '.data.attributes.names'  # M14; tested
  curl -s https://cog.sanger.ac.uk/cmp/download/model_list_20261013.csv | head -2   # tested; NB: "model_list_latest.csv.gz" is STALE (last-modified 2021-04-27, 1,984 models) — do not use
  ```
- **Role:** model identity and cross-mapping (SIDM ↔ ACH ↔ COSMIC ID ↔ RRID). Always map cell lines through
  RRID/CMP IDs, not names (name collisions are a known source of false "replication").
- `model_dataset_availability_20260727.csv` (checked): CRISPR Broad cell lines 757, CRISPR Sanger cell lines 350,
  **both 177**, Sanger-only 173; CRISPR Sanger organoids 162; GDSC2 964 models. (The "Broad" column reflects the
  Broad 21Q2 data used in Sanger's integration, not the current DepMap.)

### B5. GDSC1 / GDSC2 (Genomics of Drug Sensitivity in Cancer)

- **Where it moved:** https://www.cancerrxgene.org/ now answers **HTTP 410** with a page saying GDSC "datasets and
  features have now been integrated into the Sanger DepMap"; download GDSC1 & GDSC2 from Cell Model Passports
  (https://cellmodelpassports.sanger.ac.uk/downloads), explore in DepMap Miner (https://dataminer.depmap.sanger.ac.uk/)
  (tested 2026-12-11).
- **Contents (Sanger documentation, checked):** GDSC1 — 970 cell lines, 403 compounds, Resazurin or Syto60, 72 h,
  Sanger + MGH 2009–2015; GDSC2 — 969 cell lines, 297 compounds, CellTiter-Glo, 72 h, since 2015, 1536-well. Files:
  `GDSC1_fitted_dose_response_27Oct23.xlsx` (30,348,857 B), `GDSC2_fitted_dose_response_27Oct23.xlsx`
  (22,112,537 B), raw-data zips, `screened_compounds_rel_8.5_inchi.csv` (621 compound rows with CHEMBL IDs and
  InChIKeys) (HEAD requests, tested 2026-12-11). Also GDSC² combination screens (Jaaks et al. 2022) as ORCESTRA
  PSets `GDSC²_Anchor`/`GDSC²_Matrix`.
- **Licence:** CC BY-NC-ND 4.0 (Sanger policy, B4).
- **Tested:**
  ```bash
  curl -sI https://cmp.cog.sanger.ac.uk/download/GDSC2_fitted_dose_response_27Oct23.xlsx | grep -i content-length  # tested
  curl -s https://cog.sanger.ac.uk/cmp/download/screened_compounds_rel_8.5_inchi.csv | head -3                       # tested
  ```
- **Note:** the same drug can appear twice (e.g. Erlotinib as DRUG_ID 1 at MGH and 1168 at SANGER) — treat
  screening site/version as separate experiments.
- **Role:** discovery or replication for drug–biomarker associations. GDSC1 vs GDSC2 share 808 tested lines
  (PharmacoDB) but differ in assay and dose design — a within-institute replication, weaker than GDSC ↔ gCSI/CTRP.

### B6. Project Score (Sanger CRISPR-KO)

- **Contains:** genome-wide CRISPR-Cas9 KO fitness screens (Behan et al. 2019: 324 lines, 30 cancer types), extended
  (Pacini et al. 2024), now plus organoids. Processing: CRISPRcleanR correction, BAGEL2 Bayes factors; "16 additional
  screens generated at Sanger were added", day-18 screens batch-corrected to day-14 (documentation page, checked).
- **Files (CMP downloads, checked):** `Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip`
  (198,873,260 B), `Project_Score2_piority_scores_...20240111.csv.zip`, `CRISPR_supplemental_information_20260723.csv`,
  `Organoids_fitness_scores_20260723.zip`, raw counts `Project_score_raw_counts.zip`. The old site
  https://score.depmap.sanger.ac.uk/downloads now returns **404** (tested 2026-12-11).
- **Replication caveat (important):** the "Sanger v2 + Broad 21Q2" combined matrices are ComBat-integrated with
  Broad Avana data and, "where overlapping cell lines were present, the data from Sanger were preferentially
  selected" (documentation, checked). For an independent replication of a DepMap result, use **Sanger-screened
  lines only** (CMP availability column "CRISPR Sanger Cell Lines", 350 models) or the raw counts, and report how
  many lines are also in the DepMap discovery set (177 overlap with Broad 21Q2).
- **Licence:** CC BY-NC-ND 4.0.
- **Role:** REPLICATION of DepMap CRISPR (different library: KY vs Avana; different assay length; different lab).

### B7. CTRP v2 (Cancer Therapeutics Response Portal, Broad)

- **Contains:** portal text: "Informer Set of 481 small-molecule probes and drugs" × "860 deeply characterized
  cancer-cell lines" (https://portals.broadinstitute.org/ctrp/, checked). PharmacoDB: 887 lines, 544 compounds,
  395,263 experiments.
- **Access:** portal OPEN. The historical NCI CTD² bulk path
  `https://ctd2-data.nci.nih.gov/Public/Broad/CTRPv2.0_2015_ctd2_ExpandedDataset/` now **301-redirects to
  studycatalog.cancer.gov** (tested 2026-12-11); the new raw-file location is unverified. Practical route: ORCESTRA
  PSets `CTRPv2_2015` (10.5281/zenodo.7826870) or `CTRPv2.1_2016` (10.5281/zenodo.21794049), or PharmacoDB.
- **Licence:** (unverified).
- **Role:** replication partner for GDSC (CellTiter-Glo, 16-point dose, 72 h per original paper — protocol
  details unverified today). Same institute as CCLE/PRISM → not independent of CCLE drug data.

### B8. gCSI (Genentech Cell Screening Initiative)

- **Contains:** 44 compounds, 569 tested cell lines (PharmacoDB, checked). Haverty et al. 2016 used it as an
  independent third screen.
- **Access:** ORCESTRA `gCSI_2019` (10.5281/zenodo.7829857) and PharmacoDB (checked). Original Genentech download
  page (unverified).
- **Role:** the cleanest **independent replication** for GDSC/CTRP drug–biomarker hits (different company, assay
  and curve fitting), limited to 44 drugs.

### B9. PharmacoDB, PharmacoGx, ORCESTRA

- **PharmacoDB** (https://pharmacodb.ca, GraphQL at `/graphql`): 10 datasets — CCLE, CTRPv2, FIMM, GDSC1, GDSC2,
  GRAY, NCI60, PRISM, UHNBreast, gCSI (tested). Harmonised cell-line and compound identifiers and re-fitted
  curves (AAC, IC50).
- **PharmacoGx** 3.18.0 (Bioconductor 3.24, GPL ≥ 3, checked) loads PharmacoSets (PSets).
- **ORCESTRA** (https://orcestra.ca/api/pset/canonical, tested) lists 24 canonical PSets with Zenodo DOIs, e.g.
  GDSC_2020(v2-8.2) 10.5281/zenodo.5787145, CTRPv2_2015, gCSI_2019, PRISM_2020, CCLE_2019 (10.5281/zenodo.18759113),
  NCI60_2026 (10.5281/zenodo.21043047), NCI_ALMANAC, GDSC²_Anchor/Matrix, BeatAML_2018, PDTX_2019.
- **Tested:**
  ```bash
  curl -s https://pharmacodb.ca/graphql -H 'Content-Type: application/json' \
    -d '{"query":"{ dataset_stats { dataset { name } cell_line_count compound_count experiment_count } }"}'   # tested
  curl -s https://pharmacodb.ca/graphql -H 'Content-Type: application/json' \
    -d '{"query":"{ type_tested_on_dataset(type:CELL, datasetId:10){ dataset{name} count list{ id name } } }"}' # gCSI; tested
  curl -s https://orcestra.ca/api/pset/canonical | jq -r '.[]|.name+" "+.doi'                                   # tested
  ```
- **Tested-cell-line overlaps computed from PharmacoDB today** (harmonised IDs; "tested" = has drug response):

  | Pair | Shared lines | | Pair | Shared lines |
  | --- | --- | --- | --- | --- |
  | GDSC1 ∩ GDSC2 | 808 | | GDSC2 ∩ gCSI | 415 |
  | CTRPv2 ∩ GDSC1 | 587 | | GDSC2 ∩ PRISM | 311 |
  | CTRPv2 ∩ GDSC2 | 511 | | CCLE ∩ CTRPv2 | 447 |
  | CTRPv2 ∩ gCSI | 484 | | CCLE ∩ GDSC2 | 346 |
  | CTRPv2 ∩ PRISM | 442 | | PRISM ∩ gCSI | 292 |
  | GDSC1 ∩ gCSI | 474 | | GDSC2 ∩ CTRPv2 ∩ gCSI | 343 |

  Tested counts: CCLE 503, CTRPv2 887, GDSC1 987, GDSC2 809, PRISM 480, gCSI 569. (`dataset_stats` reports larger
  "cell_line_count" values, which include molecularly profiled but untested lines.)
- **Role:** the harmonisation layer to run the *same* model on discovery and replication drug sets, and to report
  overlap. Replication should be shown both on shared lines (measurement agreement) and on lines *not* in the
  discovery set (generalisation).

### B10. NCI-60 / DTP (and NCI-ALMANAC)

- **Contains:** GI50, TGI, LC50, IC50, one-concentration prescreen, full concentration/response; now reported per
  experiment (`EXPID`), 60 current + 11 past lines, plus others "assayed at least once using the same protocols"
  (wiki page, checked). **"October 2026 Release"**: DOSERESP.zip 333 MB (2.37 GB unzipped), GI50.zip 37 MB, etc.
  NCI-ALMANAC (drug combinations) and HTS384 NCI60 are not on this page's HTML (perhaps the wiki-space
  sidebar; **unverified**); NCI-ALMANAC is available as an ORCESTRA PSet (B9). CellMiner at https://discover.nci.nih.gov/cellminer/
  answered 200.
- **URL:** https://wiki.nci.nih.gov/spaces/NCIDTPdata/pages/147193864/NCI-60+Growth+Inhibition+Data (checked;
  note the older `display/...` link redirects here; page 155845004 is the *molecular target* data despite its title).
- **Licence:** none stated on page (US-government data; unverified).
- **Caveat:** the page itself warns: "Additional quality control or consistency checks have not been performed."
- **Role:** orthogonal historical panel (SRB assay, 48 h — protocol per Shoemaker 2006, not re-checked); 60 lines
  only, so mainly for compound-pattern (COMPARE-style) analyses, weak for genotype stratification.

### B11. LINCS L1000 / Connectivity Map

- **Contains:** reduced-representation (978 landmark genes) expression responses to compounds, shRNA/CRISPR and
  overexpression. GEO **GSE92742** "LINCS Pilot PHASE I (n=1,319,138; updated March 03, 2017)" and **GSE70138**
  "PHASE II (n=354,123; updated March 30, 2017)" (GEO esummary, tested). GSE92742 supplementary files include
  Level 1–5 GCTX matrices, `*_sig_info.txt.gz`, `*_pert_info.txt.gz`, `*_cell_info.txt.gz` and
  `GSE92742_SHA512SUMS.txt.gz` (checksums available). LINCS2020 ("beta") files are on S3, e.g.
  `https://s3.amazonaws.com/macchiato.clue.io/builds/LINCS2020/siginfo_beta.txt` (465,242,319 B, HEAD tested).
- **Access:** GEO OPEN. clue.io web app answers 200; the clue.io REST API answered **401** without a key (tested) —
  needs free registration (user key; do not store in repo).
- **Tested:**
  ```bash
  curl -s 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&retmode=json&id=200092742,200070138' | jq '.result[]|.title?'
  curl -s https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92742/suppl/ | grep -o 'GSE92742_[^"<]*' | sort -u
  ```
- **Questions:** mechanism of action, reversal of a disease signature, matching drug signatures to CRISPR
  signatures. Cell lines are few (core ~9 in phase I, per paper; unverified count) → weak for lineage claims.
- **Role:** mechanism support, not replication of viability findings.

### B12. ChEMBL

- **Version:** `ChEMBL_37`, release date 2026-05-01; 24,527,044 activities, 2,921,148 distinct compounds, 18,552
  targets (status endpoint, tested).
- **Licence:** "Creative Commons Attribution-ShareAlike 3.0 Unported" (ChEMBL home page, checked) — share-alike.
- **Tested:**
  ```bash
  curl -s https://www.ebi.ac.uk/chembl/api/data/status.json                                     # tested 2026-12-11
  curl -s https://www.ebi.ac.uk/chembl/api/data/molecule/CHEMBL553.json | jq '.pref_name,.max_phase'   # erlotinib; tested
  ```
- **Questions:** which targets a screened compound hits (polypharmacology explains many drug–dependency mismatches);
  potency against the gene implicated by CRISPR. GDSC compound list already carries CHEMBL IDs.

### B13. Open Targets Platform

- **Version:** GraphQL `meta` returns `apiVersion 26.9.0`, `dataVersion 26.09` (tested); the FTP already has
  **26.12** (directory listing, tested) and the docs' download examples point to 26.12. Pin the release you use.
- **Access:** GraphQL `https://api.platform.opentargets.org/api/v4/graphql`; FTP
  `https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/<release>/output/` (parquet; folders include
  `evidence_crispr`, `evidence_crispr_screen`, `evidence_cancer_gene_census`, `evidence_intogen`, `drug_molecule`,
  `clinical_target`); GCS `gs://open-targets-data-releases/<release>/`; BigQuery `open-targets-prod.platform.*`
  (docs, checked; BigQuery not run).
- **Licence:** "Open Targets Platform is marked with CC0 1.0" (docs licence page, checked). Note: some upstream
  evidence (e.g. COSMIC CGC) has its own terms (see traps).
- **Schema change:** `Target.knownDrugs` no longer exists (query error, tested); drug data is under
  `drugAndClinicalCandidates`; target fields now include `depMapEssentiality`, `isEssential`, `hallmarks`.
- **Tested:**
  ```bash
  curl -s https://api.platform.opentargets.org/api/v4/graphql -H 'Content-Type: application/json' \
    -d '{"query":"{ meta { apiVersion { x y z } dataVersion { year month } } }"}'                                 # tested
  curl -s https://api.platform.opentargets.org/api/v4/graphql -H 'Content-Type: application/json' \
    -d '{"query":"{ target(ensemblId:\"ENSG00000146648\"){ approvedSymbol associatedDiseases(page:{index:0,size:2}){ count rows{ disease{name} score } } } }"}'
  # -> EGFR, 5860 associated diseases, top: non-small cell lung carcinoma 0.850 (tested 2026-12-11)
  ```
- **Role:** prior and annotation. **Circular** for validating CRISPR dependencies (it ingests DepMap essentiality
  and Project Score CRISPR evidence).

### B14. Human Protein Atlas

- **Version:** 26.0 (release page and site, checked; archived versions at `v##.proteinatlas.org`).
  `https://www.proteinatlas.org/download/proteinatlas.tsv.zip` 7,225,618 B, last-modified 2026-11-10 (HEAD, tested).
- **Licence:** "Creative Commons Attribution 4.0 International License" (licence page, checked).
- **Tested:** `curl -s 'https://www.proteinatlas.org/api/search_download.php?search=EGFR&format=json&columns=g,gs,eg&compress=no' | head -c 300` (tested; note it returns fuzzy matches — EGFR, FLT4, KDR...).
- **Questions:** is a dependency gene expressed in normal tissues (toxicity window), tumour vs normal protein
  levels, cell-line RNA. Role: context, not replication.

### B15. DrugBank

- **Version:** 5.1.22, 2026-06-27 (releases page via fetch, checked). Full dataset under "Creative Common's
  Attribution-NonCommercial 4.0 International License"; "All Academic DrugBank dataset downloads are temporarily
  paused while we update how we distribute DrugBank data" (same page, checked). "DrugBank Open Data" vocabulary
  and structures files are CC0. Direct curl hits a Cloudflare bot check. (Second verifier could not re-open the releases page — 403 to
  curl and WebFetch — so version, licence and "paused" notice are **unverified** by the second check.)
- **Role:** annotation only; prefer ChEMBL + openFDA + Open Targets for anything redistributed.

### B16. DGIdb

- **Access:** GraphQL `https://dgidb.org/api/graphql` (tested: BRAF → binimetinib, PLX-4720, ... with
  `interactionScore`). Code licence MIT (GitHub dgidb/dgidb-v5 LICENSE, checked). Data licence and current version
  **(unverified)**; it aggregates sources with their own terms (incl. some non-commercial ones).
- **Tested:**
  ```bash
  curl -s https://dgidb.org/api/graphql -H 'Content-Type: application/json' \
    -d '{"query":"{ genes(names:[\"BRAF\"]){ nodes{ name interactions{ drug{ name approved } interactionScore } } } }"}' | head -c 400
  ```
- **Role:** quick "is there any compound for gene G" lookup; interaction scores are not potency.

### B17. CIViC

- **Content/licence:** "released under the Creative Commons Public Domain Dedication (CC0 1.0 Universal)"; code MIT
  (CIViC FAQ, checked). 11,841 evidence items; BRAF has 115 variants (GraphQL, tested).
- **Tested:**
  ```bash
  curl -s https://civicdb.org/api/graphql -H 'Content-Type: application/json' -d '{"query":"{ evidenceItems(first:1){ totalCount } }"}'
  ```
- **Role:** clinical-evidence prior; the safest clinical KB to redistribute.

### B18. OncoKB

- **Version:** `dataVersion v7.8, 11/25/2026`, OncoTree `oncotree_2025_10_03` (`/api/v1/info`, tested without
  token). `/api/v1/utils/allCuratedGenes.txt` answers without a token (tested); variant annotation endpoints need a
  token (per cBioPortal docs, via search).
- **Licence:** academic research use free with an OncoKB licence/registration; commercial and hospital use require a
  fee-based licence (MSK/cBioPortal pages via search — the oncokb.org terms page is a JS app and could not be read:
  **unverified wording**).
- **Role:** levelled actionability for interpreting a finding; do not redistribute OncoKB content in the repo.

### B19. COSMIC and Cancer Gene Census

- **Version:** COSMIC v105 is referenced in a 2026-11-18 news item on https://www.cosmickb.org/ (checked); the old
  blog is retired.
- **Licence:** "COSMIC data is free for the academic community, enabling those educating and conducting research in
  non-profit settings"; "R&D in a commercial setting", commercial products and "Patient services and clinical
  reporting" require a commercial licence (https://www.cosmickb.org/licensing/, checked). Downloads need login;
  commercial users go via QIAGEN (COSMIC login page text, checked).
- **Role:** driver/hallmark annotation (CGC). Not redistributable.

### B20. MSigDB (incl. Hallmark gene sets)

- **Version:** Human MSigDB **v2026.2.Hs**, "updated October 2026" (checked). Registration (free) required to
  download.
- **Licence:** "MSigDB v6.0 to v7.5.1, and v2022.1 and above are available under a Creative Commons style license,
  plus additional terms for some gene sets" (licence list page, checked). It is **not** stated as plain CC BY 4.0;
  some collections (e.g. KEGG-derived) carry extra terms (exact list unverified).
- **Role:** pathway/hallmark scoring of dependency or drug-response profiles. Note "cancer hallmarks" in Open
  Targets/COSMIC are a different, literature-curated annotation.

### B21. Reactome

- **Version:** release **98** (`ContentService/data/database/version`, tested).
- **Licence:** "All data in the Reactome database and files derived from that data are licensed under the Creative
  Commons Public Domain Dedication (CC0)"; illustrations CC BY 4.0; software Apache 2.0 (licence page, checked).
- **Role:** redistributable pathway definitions (preferable to MSigDB/KEGG when publishing gene sets).

### B22. STRING

- **Version:** 12.5, "current: since September 29, 2026"; 59,309,604 proteins, 12,535 organisms (checked; API
  `https://string-db.org/api/json/version` tested). Stable address `https://version-12-5.string-db.org`.
- **Licence:** "All data and download files in STRING are freely available under the Creative Commons Attribution 4.0
  (CC BY 4.0) license" (checked).
- **Role:** network priors (co-dependency modules vs PPI). Beware circularity: STRING includes co-expression and
  text-mining channels.

### B23. BioGRID ORCS (Open Repository of CRISPR Screens)

- **Version:** 2.0.18 ("searches 418 publications and 94,219 genes to return 2,217 CRISPR screens from 5 major model
  organism species, 825 cell lines", https://orcs.thebiogrid.org/, checked). Downloads:
  `https://downloads.thebiogrid.org/BioGRID-ORCS/Release-Archive/BIOGRID-ORCS-2.0.18/` (archive listing checked).
  REST webservice at https://orcsws.thebiogrid.org/ requires a free access key (unverified details).
- **Licence:** BioGRID terms page shows MIT-style permission text (checked).
- **Role:** extra replication for dependencies from many small, independent labs (heterogeneous libraries and
  scoring; harmonise to ranks).

### B24. CancerModels.org (formerly PDXFinder / PDCM Finder)

- **Status:** https://cancermodels.org/2025-changes now 301-redirects to the BioStudies `CancerModelsOrg`
  collection (tested). Search results (via WebSearch) report the CancerModels.org API and helpdesk were
  discontinued from 2025-09-01, data to Release 6.7 kept on the EBI FTP — the redirect is consistent; the FTP
  release text itself **(unverified)**. The old `www.cancermodels.org/api/...` returned an HTML 500 (tested).
- **Tested:** `curl -s 'https://www.ebi.ac.uk/biostudies/api/v1/CancerModelsOrg/search?pageSize=2'` → `totalHits
  10348`, e.g. S-CMO10361 "[AHS] [PDX] [PDX_AML-979] Acute Myeloid Leukemia" (tested 2026-12-11). FTP
  `https://ftp.ebi.ac.uk/pub/databases/cancermodels/` lists `cbio_portal/` (tested).
- **Role:** in-vivo context (PDX treatment responses where deposited). Patient-level clinical fields: do not mirror.

### B25. ClinicalTrials.gov API v2 and AACT

- **ClinicalTrials.gov:** `apiVersion 2.0.5`, `dataTimestamp 2026-12-11T10:00:07` (tested). Example: completed
  glioblastoma studies `totalCount 1043` (tested).
  ```bash
  curl -s 'https://clinicaltrials.gov/api/v2/version'
  curl -sg 'https://clinicaltrials.gov/api/v2/studies?query.cond=glioblastoma&filter.overallStatus=COMPLETED&countTotal=true&pageSize=1&fields=NCTId,BriefTitle,HasResults'
  ```
- **AACT** (CTTI): "public relational database with all protocol and results data for every study on
  ClinicalTrials.gov — refreshed daily", 40+ tables; account needed for the cloud Postgres (home page, checked;
  download page URL moved, unverified).
- **Role:** check whether a cell-line-predicted drug–biomarker pair was ever tested in humans and with what outcome.
  Registry results are sparse and unadjudicated; treat as context.

### B26. openFDA drug labels

- **Tested:** `curl -sg 'https://api.fda.gov/drug/label.json?search=openfda.generic_name:%22osimertinib%22&limit=1'`
  → TAGRISSO, `effective_time 20260914`, meta `last_updated 2026-12-11` (tested). Licence: CC0 1.0 unless otherwise
  noted (https://open.fda.gov/license/, checked). Disclaimer: "Do not rely on openFDA to make decisions regarding
  medical care".
- **Role:** approved-indication ground truth for "known biology" positive controls.

### B27. SynLethDB 2.0

- **Content:** "Over 16 000 new SLs and 26 types of other relationships ... among 14 100 genes, 53 cancers, 1898
  drugs" (Wang et al. 2022 abstract). Site https://synlethdb.sist.shanghaitech.edu.cn/ now 301-redirects to
  https://www.synlethdb.com/ (200, a JavaScript app); `/api/` returns 404 on both hosts (tested). Download files and licence **(unverified)**.
- **Role:** prior list of SL pairs to test in DepMap (discovery) and Project Score (replication); many entries come
  from single screens or text mining — expect low replication.

### Other resources noted but not checked in detail today
CellMinerCDB (NCI; site answered 200), Achilles/Avana raw read counts (DepMap portal only), DepMap "OncRef"/newer
PRISM releases (portal only, unverified), Novartis DRIVE (inside DEMETER2), NCI PDMR (pdmr.cancer.gov, unverified),
BeatAML (ORCESTRA PSet), FIMM/UHNBreast/GRAY (PharmacoDB).

## Key papers (all verified on PubMed today: authors, title, venue, DOI)

| Paper | What it established (from abstract) |
| --- | --- |
| Barretina J et al. "The Cancer Cell Line Encyclopedia enables predictive modelling of anticancer drug sensitivity." Nature 2012;483:603-7. doi:10.1038/nature11003 | Original CCLE resource (title-level check). |
| Garnett MJ et al. "Systematic identification of genomic markers of drug sensitivity in cancer cells." Nature 2012;483:570-5. doi:10.1038/nature11005 | Original GDSC (CGP) resource (title-level check). |
| **Haibe-Kains B et al. "Inconsistency in large pharmacogenomic studies." Nature 2013;504:389-93. doi:10.1038/nature12831** | "Genomic data are well correlated between studies; however, the measured drug response data are highly discordant." (GDSC vs CCLE; 15 drugs, 471 shared lines per the 2016 follow-up.) **Verified.** |
| Cancer Cell Line Encyclopedia Consortium; GDSC Consortium. "Pharmacogenomic agreement between two cancer cell line data sets." Nature 2015;528:84-7. doi:10.1038/nature15736 | The two consortia report "substantial agreement and biological consilience" in sensitivity measurements and genomic predictors. |
| Haverty PM et al. "Reproducible pharmacogenomic profiling of cancer cell line panels." Nature 2016;533:333-7. doi:10.1038/nature17987 | Using independent Genentech (gCSI) data, "consistency is achievable"; gives best practices. |
| Safikhani Z et al. "Revisiting inconsistency in large pharmacogenomic studies." F1000Res 2016;5:2333. doi:10.12688/f1000research.9611.3 | Re-analysis "supports our previous finding that gene expression data are significantly more consistent than drug sensitivity measurements." |
| Bouhaddou M et al. "Drug response consistency in CCLE and CGP." Nature 2016;540:E9-E10. doi:10.1038/nature20580 | Brief Communication Arising on the same debate (no abstract on PubMed; content not checked). |
| Mpindi JP et al. "Consistency in drug response profiling." Nature 2016;540:E5-E6. doi:10.1038/nature20171 | Brief Communication Arising (no abstract; content not checked). |
| Tsherniak A et al. "Defining a Cancer Dependency Map." Cell 2017;170:564-576.e16. doi:10.1016/j.cell.2017.06.010 | DepMap RNAi framework (title-level check). |
| Meyers RM et al. "Computational correction of copy number effect improves specificity of CRISPR-Cas9 essentiality screens in cancer cells." Nat Genet 2017;49:1779-84. doi:10.1038/ng.3984 | CERES copy-number correction (title-level check). |
| McFarland JM et al. "Improved estimation of cancer dependencies from large-scale RNAi screens using model-based normalization and data integration." Nat Commun 2018;9:4610. doi:10.1038/s41467-018-06916-5 | DEMETER2 (title-level check). |
| Dempster JM et al. "Chronos: a cell population dynamics model of CRISPR experiments that improves inference of gene fitness effects." Genome Biol 2021;22:343. doi:10.1186/s13059-021-02540-7 | Chronos, the current DepMap gene-effect model (title-level check). |
| Behan FM et al. "Prioritization of cancer therapeutic targets using CRISPR-Cas9 screens." Nature 2019;568:511-6. doi:10.1038/s41586-019-1103-9 | Project Score: CRISPR screens in 324 lines/30 cancer types; WRN validated as synthetic-lethal target in MSI tumours. |
| **Dempster JM et al. "Agreement between two large pan-cancer CRISPR-Cas9 gene dependency data sets." Nat Commun 2019;10:5817. doi:10.1038/s41467-019-13805-y** | Broad and Sanger screens "highly concordant"; biomarkers found in one are recovered in the other; batch effects driven by "the reagent library and the assay length". |
| Pacini C et al. "Integrated cross-study datasets of genetic dependencies in cancer." Nat Commun 2021;12:1661. doi:10.1038/s41467-021-21898-7 | Integrates Broad and Sanger CRISPR screens with corrections for sgRNA efficiency, CN effects and batch. |
| Pacini C et al. "A comprehensive clinically informed map of dependencies in cancer cells and framework for target prioritization." Cancer Cell 2024;42:301-316.e9. doi:10.1016/j.ccell.2023.12.016 | Extended Sanger/Broad map used by current Project Score files (title-level check). |
| Kim E et al. "Improved analysis of CRISPR fitness screens and reduced off-target effects with the BAGEL2 gene essentiality classifier." Genome Med 2021;13:2. doi:10.1186/s13073-020-00809-3 | BAGEL2 scoring used by Sanger (title-level check). |
| Ghandi M et al. "Next-generation characterization of the Cancer Cell Line Encyclopedia." Nature 2019;569:503-8. doi:10.1038/s41586-019-1186-3 | CCLE multi-omics expansion (title-level check). |
| Iorio F et al. "A Landscape of Pharmacogenomic Interactions in Cancer." Cell 2016;166:740-54. doi:10.1016/j.cell.2016.06.017 | GDSC1000 (cited by Sanger docs as GDSC1 publication). |
| Seashore-Ludlow B et al. "Harnessing Connectivity in a Large-Scale Small-Molecule Sensitivity Dataset." Cancer Discov 2015;5:1210-23. doi:10.1158/2159-8290.CD-15-0235 | Introduces CTRP v2, "the largest CCL sensitivity dataset yet available". |
| Rees MG et al. "Correlating chemical sensitivity and basal gene expression reveals mechanism of action." Nat Chem Biol 2016;12:109-16. doi:10.1038/nchembio.1986 | CTRP expression-correlation analysis (title-level check). |
| Corsello SM et al. "Discovering the anti-cancer potential of non-oncology drugs by systematic viability profiling." Nat Cancer 2020;1:235-48. doi:10.1038/s43018-019-0018-6 | PRISM repurposing: 4,518 drugs × 578 lines; many non-oncology drugs selectively kill, predictably from molecular features. |
| Jaaks P et al. "Effective drug combinations in breast, colon and pancreatic cancer cells." Nature 2022;603:166-73. doi:10.1038/s41586-022-04437-2 | GDSC² combination screen (title-level check). |
| Lamb J et al. "The Connectivity Map: using gene-expression signatures to connect small molecules, genes, and disease." Science 2006;313:1929-35. doi:10.1126/science.1132939 | Original CMap (title-level check). |
| Subramanian A et al. "A Next Generation Connectivity Map: L1000 Platform and the First 1,000,000 Profiles." Cell 2017;171:1437-52.e17. doi:10.1016/j.cell.2017.10.049 | L1000 / GSE92742 (title-level check). |
| Shoemaker RH. "The NCI60 human tumour cell line anticancer drug screen." Nat Rev Cancer 2006;6:813-23. doi:10.1038/nrc1951 | NCI-60 review (title-level check). |
| Smirnov P et al. "PharmacoGx: an R package for analysis of large pharmacogenomic datasets." Bioinformatics 2016;32:1244-6. doi:10.1093/bioinformatics/btv723 | (title-level check) |
| Smirnov P et al. "PharmacoDB: an integrative database for mining in vitro anticancer drug screening studies." NAR 2018;46:D994-D1002. doi:10.1093/nar/gkx911; Feizi N et al. "PharmacoDB 2.0 ..." NAR 2022;50:D1348-57. doi:10.1093/nar/gkab1084 | (title-level check) |
| Wang J et al. "SynLethDB 2.0: a web-based knowledge graph database on synthetic lethality for novel anticancer drug discovery." Database 2022. doi:10.1093/database/baac030 | >16,000 new SL pairs, knowledge graph. |
| Perova Z et al. "PDCM Finder: an open global research platform for patient-derived cancer models." NAR 2023;51:D1360-6. doi:10.1093/nar/gkac1021 | (title-level check) |
| Griffith M et al. "CIViC is a community knowledgebase ..." Nat Genet 2017;49:170-4. doi:10.1038/ng.3774; Chakravarty D et al. "OncoKB: A Precision Oncology Knowledge Base." JCO Precis Oncol 2017. doi:10.1200/PO.17.00011; Tate JG et al. "COSMIC: the Catalogue Of Somatic Mutations In Cancer." NAR 2019;47:D941-7. doi:10.1093/nar/gky1015 | (title-level checks) |
| Suveges D et al. "Open Targets Platform: a unified resource for target-disease associations and therapeutic hypothesis building." NAR 2026. doi:10.1093/nar/gkag1232; Buniello A et al. NAR 2025;53:D1467-75. doi:10.1093/nar/gkae1128 | (title-level checks) |
| Oughtred R et al. "The BioGRID database: A comprehensive biomedical resource of curated protein, genetic, and chemical interactions." Protein Sci 2021;30:187-200. doi:10.1002/pro.3978 | (title-level check) |

## Discovery ↔ replication pairs for cell-model analyses

| Finding type | Discovery | Replication (independent) | Shared lines / caveat |
| --- | --- | --- | --- |
| Gene dependency (CRISPR) | DepMap Chronos (pin release; 24Q4 is the last figshare snapshot) | Project Score **Sanger-screened lines only** (KY library, BAGEL2/CRISPRcleanR) | 177 lines screened by both in CMP's table (Broad 21Q2 vs Sanger); do not use the integrated "Sanger v2 + Broad" matrix |
| Gene dependency (technology check) | DepMap CRISPR | DEMETER2 RNAi (Achilles/DRIVE/Marcotte, 712 lines) | Same lines largely; different perturbation — tests technology artefacts, not lab |
| Gene dependency (many labs) | DepMap or Project Score | BioGRID ORCS 2.0.18 screens | Heterogeneous scoring; use rank-based agreement |
| Drug–biomarker association | GDSC2 | gCSI | 415 shared tested lines; gCSI only 44 drugs |
| Drug–biomarker association | GDSC1/GDSC2 | CTRPv2 | 587 / 511 shared; CTRP shares institute with CCLE/PRISM |
| Drug–biomarker association | CTRPv2 or PRISM | GDSC2 | 511 / 311 shared; PRISM is single-dose pooled (24Q2) |
| Drug–biomarker association | any of the above | NCI-60 | 60 lines; old SRB protocol; pattern-level only |
| Drug ↔ gene (on-target) | PRISM/GDSC sensitivity correlated with DepMap CRISPR effect of the target | Same pair in GDSC2 × Project Score | Both sides from a different institute |
| Mechanism of a hit | L1000 (GSE92742/GSE70138) | LINCS2020 new cell lines, or CRISPR signatures | Few cell lines |
| In vivo relevance | cell-line result | CancerModels.org PDX data (BioStudies) | Sparse treatment data |
| Clinical relevance | cell-line result | CIViC / OncoKB levels, ClinicalTrials.gov results, openFDA labels | Context only — not statistical replication |

Rules of thumb for the checker: report (i) discovery-set effect, (ii) replication effect on lines *not* in the
discovery set, (iii) effect on shared lines (measurement agreement), all with the exact release/file checksums.
Pre-register the drug-response metric (AAC vs IC50 vs LFC) because conclusions depend on it (Haibe-Kains 2013 debate).

## Licence traps

1. **Broad vs Sanger:** Broad DepMap data are CC BY 4.0, but the Cancer Dependency Map at Sanger (CMP, GDSC,
   Project Score, API) is **CC BY-NC-ND 4.0** — non-commercial *and no derivatives*. Publishing a re-fitted or
   merged GDSC/Project Score matrix may breach "ND"; publish code + checksums, not derived matrices. Commercial use
   needs consent from depmap@sanger.ac.uk.
2. **COSMIC / CGC:** academic non-profit only; never copy into the repo. Open Targets (CC0) ingests CGC evidence —
   the CC0 mark does not obviously launder COSMIC terms (owner should check before redistributing that evidence).
3. **DrugBank:** CC BY-NC 4.0 and academic downloads currently paused; only the Open Data vocabulary/structures are
   CC0.
4. **OncoKB:** licence/token for annotation; commercial and clinical use paid. **MSigDB:** "Creative Commons style"
   plus extra terms for some sets (e.g. KEGG-derived) — prefer Reactome (CC0) for published gene sets.
5. **ChEMBL is CC BY-SA 3.0:** derived datasets you publish must be share-alike.
6. **Figshare records without a licence field** (PRISM 24Q2, DEMETER2): assume DepMap terms and cite; do not
   assume CC0.
7. **DepMap ≥25Q2 is portal-only behind a bot check:** an automated agent cannot fetch it reproducibly; either pin
   24Q4 (figshare, scriptable) or have a human download and record checksums.

## What remains unverified / for the owner

- CTRP raw-data new location (old CTD² path redirects), gCSI and CTRP licence terms, DGIdb version and data licence,
  SynLethDB downloads/licence, OncoKB terms wording, CancerModels FTP release text, NCI-60 terms, LINCS clue.io
  registration terms, newer PRISM releases on the DepMap portal.
- Decisions: (a) whether agents may use non-commercial (Sanger CC BY-NC-ND, COSMIC, DrugBank, OncoKB) data at all
  given the project's licence; (b) who downloads DepMap 25Q2+ manually; (c) free registrations needed: clue.io,
  MSigDB, OncoKB, COSMIC, AACT, BioGRID ORCS REST key — none should store credentials in the repo.

## Verification (second agent, 2026-12-12)

Run independently on 2026-12-11/12 (UTC). Only metadata queries, tiny files and byte-ranges were used; scratch files
stayed outside the repository.

- **Papers:** all 37 DOIs resolved on PubMed (esearch `[doi]` + esummary). First author, journal, year,
  volume and pages agree with the table for every paper. Quoted abstract phrases were checked in efetch abstracts:
  Haibe-Kains 2013 "highly discordant"; Safikhani 2016 (15 drugs, 471 lines; "significantly more consistent");
  Dempster 2019 ("highly concordant", "reagent library and the assay length"); Behan 2019 (324 lines, 30 types,
  WRN/MSI); Corsello 2020 (4,518 × 578); CCLE/GDSC 2015 ("substantial agreement and biological consilience");
  Haverty 2016 ("consistency is achievable"); Seashore-Ludlow 2015 ("largest"); SynLethDB 2.0 (16 000/14 100/1898).
  Suveges 2026 (gkag1232) is PMID 43122383 (NAR 2026 Dec 2, no volume yet).
- **Commands re-run (≈40, all still work as described):** DepMap forum JSON (26Q3 2026-10-05 … 24Q4 2024-09-10;
  26Q3 notes on 150 models, chrY centring, the regularisation bug and the 96 genes confirmed); portal and download API
  → "DepMap — Verification" HTML 200; figshare 27993248 (CC BY 4.0, 73 files, CRISPRGeneEffect 428,678,699 B,
  header begins `,A1BG (1),…`); forum topics 4424 and 130 (quotes confirmed); figshare 25917643 (licence null, 1514 =
  1280 + 234, 906/859 lines, LFC 479,352,899 B); DEMETER2 6025238 v6 2020-04-09 (712 lines, licence null) and
  9170975 (`gene_effect.csv` 169,170,790 B); Bioc 3.24: depmap 1.28.0, PharmacoGx 3.18.0 GPL (>= 3); CMP API `/models`
  and SIDM00003 (M14); Sanger data-usage-policy quotes; GDSC1/2 xlsx HEAD sizes; compound list (621 rows,
  Erlotinib 1/MGH and 1168/SANGER); cancerrxgene 410; score.depmap 404; Project_Score2 zip 198,873,260 B; Sanger
  drug-sensitivity and CRISPR documentation (970/403, 969/297, assays, 16 additional screens, day-18→day-14,
  "preferentially selected"); PharmacoDB `dataset_stats` and `type_tested_on_dataset` for all 10 datasets; ORCESTRA
  (24 canonical PSets, DOIs as listed); CTRP portal (481 × 860); CTD² path 301 → studycatalog.cancer.gov; NCI-60
  wiki page (October 2026 release, DOSERESP 333 Mb/2.37 Gb, GI50 37 Mb, 60 + 11 lines, QC warning); CellMiner 200;
  GEO esummary titles and GSE92742 file list incl. SHA512SUMS; LINCS2020 siginfo_beta 465,242,319 B; clue.io API
  401; ChEMBL status (ChEMBL_37, 2026-05-01, counts as stated) and CHEMBL553 (ERLOTINIB, phase 4); ChEMBL CC BY-SA
  3.0; Open Targets meta (26.9.0 / 26.09), EGFR (5860 diseases, NSCLC 0.850), `knownDrugs` error, new Target fields,
  FTP 26.12 folders, CC0 docs page; HPA zip (7,225,618 B, 2026-11-10), search API, v26.0, CC BY 4.0; DGIdb BRAF
  (binimetinib first, PLX-4720 present) and MIT LICENSE; CIViC (11,841 evidence items; BRAF 115 variants);
  OncoKB `/info` (v7.8, 11/25/2026, oncotree_2025_10_03) and allCuratedGenes.txt without token; COSMIC v105 news
  dated 18 Nov 2026 and licensing quotes; MSigDB v2026.2.Hs (October 2026) and licence-list quote; Reactome 98 and
  its CC0 quote; STRING 12.5 (since 2026-09-29, 59,309,604 proteins, 12,535 organisms, CC BY 4.0; stable address
  answers 200); BioGRID ORCS 2.0.18 counts, archive listing (2.0.18 is the newest), MIT-style terms on
  wiki.thebiogrid.org; cancermodels.org/2025-changes 301 → BioStudies, BioStudies search (10,348 hits, S-CMO10361),
  FTP `cbio_portal/`, old API 500; ClinicalTrials.gov version (2.0.5, dataTimestamp 2026-12-11T10:00:07) and
  glioblastoma COMPLETED count 1043; openFDA osimertinib (TAGRISSO, 20260914, last_updated 2026-12-11) and CC0
  licence; AACT "refreshed daily".
- **Counts:** the overlap table was recomputed from the PharmacoDB tested-cell-line lists. All 12 values match
  (808, 587, 511, 484, 442, 474, 415, 311, 447, 346, 292, and 343 for the three-way overlap), and so do the tested
  totals (CCLE 503, CTRPv2 887, GDSC1 987, GDSC2 809, PRISM 480, gCSI 569). The CMP `model_list_20261013.csv` holds
  2,292 models (2,010 cell lines, 282 organoids), 1,770 of them with a BROAD_ID. The availability table
  `model_dataset_availability_20260727.csv` gives CRISPR Broad 757, CRISPR Sanger 350, both 177, Sanger organoids
  162 and GDSC2 964. The discovery ↔ replication table matches these numbers and is plausible.
- **Corrections made:**
  1. B1: rows of 24Q4 `Model.csv` with a `SangerModelID` are 1,218, not 1,217. There are 1,217 distinct IDs
     because SIDM00117 appears twice.
  2. B4: the example `model_list_latest.csv.gz` is stale. It was last modified 2021-04-27 and has 1,984 models.
     The example now reads the dated `model_list_20261013.csv`.
  3. B10: NCI-ALMANAC and HTS384 do not appear in the NCI-60 page HTML. That item is marked unverified.
  4. B27: the SynLethDB host now 301-redirects to https://www.synlethdb.com/.
  5. B15: DrugBank returned 403 to the second verifier, so its version, licence and "paused" notice are marked
     unverified by the second check.
- **Not re-checked:** the CCLE terms page, the DepMap per-file licence panel (it needs a browser), the OncoKB terms,
  AACT's "40+ tables", the gCSI and CTRP licences, and the DGIdb version. These were already flagged unverified.
