# Part A — Tumour genomics, clinical, imaging, literature

Catalogue of public data sources for `research/cancer/` investigations (tumour side). Compiled 2026-12-11; this
section extends and re-checks `dossiers/_data/cancer-evolution.md`. Cell-line, drug-screen and model-system data
(DepMap, GDSC, COSMIC, ...) are out of scope here and belong to the sibling part.

**Verification convention.** Every number, version and URL below was opened or queried on 2026-12-11 unless marked
"(unverified)". Commands marked *tested 2026-12-11* were run with tiny metadata/summary queries; their output is
quoted. Nothing was downloaded beyond a few bytes (HTTP range requests used to read file sizes). Findings built on
these data are hypotheses, never medical advice.

**Agent rules (repeated because they matter).** Open tier only. Never apply for, request, download or mirror
controlled-access or patient-level data; never store tokens in the repo; never commit data files (record URL +
version + checksum/size instead). Where a source needs a personal registration (GENIE, SEER), the *owner* decides;
agents only document.

### Access legend

| Code | Meaning |
| --- | --- |
| OPEN | Anonymous download or API, no sign-in. |
| REG | Free, but needs an account and click-through terms (a human must register). |
| CTRL | Data access committee approval of a named researcher (dbGaP, DACO, EGA, Hartwig DAR). Agents never. |
| LIC | Non-commercial licence or redistribution restriction. |

---

## A.0 Summary table

| # | Source | Content (tumour side) | Size (checked) | Access | Version / release (checked) | Role |
| --- | --- | --- | --- | --- | --- | --- |
| A1 | NCI GDC (TCGA, TARGET, CPTAC genomic, CGCI, HCMI, FM, CCDI, ...) | Harmonised mutations (masked MAF), CNV, RNA-seq counts, methylation, RPPA, clinical, biospecimen, diagnostic slides | 50,571 cases, 93 projects; 390,418 open / 946,942 controlled files | OPEN tier + CTRL | Data Release 46.0 (2026-08-10), API tag 8.5.0 | Discovery (TCGA); replication across programmes |
| A2 | TCGA PanCanAtlas supplementary files | MC3 MAF, EB++ RNA, TCGA-CDR clinical/survival, ABSOLUTE purity/ploidy, RPPA, methylation | ~11k patients, 33 types; MC3 MAF 753 MB, RNA 1.88 GB | OPEN (one file CTRL) | Frozen 2018 freeze | Discovery |
| A3 | ICGC 25K (Release 28) + PCAWG open bucket | Simple somatic mutations, CNV, expression (per project); PCAWG consensus SNV/indel/CNV/SV, drivers, signatures, timing, subclonal | 24,289 donors, 86 projects; PCAWG 2,658 genomes; consensus MAF 925 MB | OPEN (S3-compatible) + CTRL (SFTP) | Release 28 (summary dated 2019-03-27); portal retired June 2024 | Replication for non-US projects; discovery for WGS questions |
| A4 | ICGC ARGO | Uniformly processed tumour/normal + clinical | 7,056 donors (via search) | CTRL (DACO) except some open variant calls | Data release 14.0 (2026-03-09) | Note only |
| A5 | cBioPortal (public instance, API, datahub, weekly DB dumps) | Study-level mutations, CNA, expression, clinical for curated studies | 556 studies, 415,408 samples (sum of `allSampleCount`) | OPEN | Portal v7.2.8, DB schema 3.1.0 | Gateway to most replication cohorts |
| A6 | CPTAC proteogenomics via PDC | MS proteomics/phosphoproteomics, processed reports | 286 studies, 8 programs, 33 projects, 218,259 files, 21,842 proteins | OPEN (open studies) | PDC Data Release V6.6 (2026-12-10) | Replication at protein level (CPTAC-3 and CPTAC-2 *prospective*); discovery for proteogenomics |
| A7 | AACR Project GENIE | Clinical panel sequencing + limited clinical; BPC curated outcomes | 289k+ samples, 242k+ patients, 20 institutions | REG (Synapse terms) | Public release 20.0 (July 2026) | Large replication cohort (overlaps MSK) |
| A8 | SEER | Population incidence/survival | US registries, 1975–2023 data | REG + strict DUA (AI clause) | Nov 2025 submission, released April 2026 | Population baseline; agents use public aggregates only |
| A9 | TCIA + NCI Imaging Data Commons (IDC) | Radiology/pathology DICOM, many linked to TCGA/CPTAC | TCIA 157 collections (API); IDC v25: 179 collections, 86,324 patients, 99.9 TB | OPEN (most CC BY) + some restricted | IDC v25 (idc-index-data 25.1.1) | Imaging replication / multimodal |
| A10 | GTEx | Normal-tissue RNA-seq baseline, eQTL | v10/v11: 946 donors, 19,788 RNA-seq samples, 54 tissues | OPEN (expression, QTL summaries) + CTRL (genotypes, BAMs) | v11 listed in API (GENCODE v47) | Normal baseline |
| A11 | GEO | Thousands of cancer expression series | 69,462 human GSE with MeSH neoplasms | OPEN | live | Main source of independent replication cohorts |
| A12 | ArrayExpress / BioStudies | European functional genomics archive | "cancer" query ~6,089 studies (non-exact) | OPEN | live | Replication cohorts |
| A13 | UCSC Xena hubs (PanCanAtlas, Toil, GDC, TCGA legacy, PCAWG) | Pre-processed matrices; Toil uniform recompute of TCGA+TARGET+GTEx | Toil: 19,131 samples; hub datasets: 24 / 54 / 889 / 760 / 64 | OPEN | live hubs | Convenience layer; tumour-vs-normal with GTEx |
| A14 | Hartwig Medical Foundation | Metastatic WGS + treatment data | 2,520 tumour/normal pairs in 2019 paper; current size unverified | CTRL (DAR, GCP) | n/a | Note only |
| A15 | Independent cohorts in cBioPortal/GEO (METABRIC, SCAN-B, MSK-IMPACT 2017, MSK-CHORD, CPTAC-3, ICGC non-US, GEO series) | see A.4 | see A.4 | OPEN | see A.4 | Replication |
| A16 | NHGRI-EBI GWAS Catalog | Germline associations incl. cancer traits | 1,213,683 associations; 223,326 summary-stat sets (stats endpoint) | OPEN | stats dated 2026-12-08, Ensembl 116, EFO v3.96.0 | Germline context |
| A17 | ClinicalTrials.gov API v2 | Trial registry | e.g. 2,445 recruiting breast cancer trials | OPEN | API 2.0.5, data timestamp 2026-12-11T10:00 | Clinical context |
| A18 | PubMed E-utilities, PMC Open Access (S3), Europe PMC REST | Literature metadata + OA full text | PubMed `neoplasms[mh]`: 4,327,554 records | OPEN | live | Literature mining / priors |
| A19 | NCI CRDC cloud: ISB-CGC (BigQuery), Seven Bridges CGC | Cloud copies of GDC/PDC/IDC data | n/a | OPEN tables, but GCP/SB account + billing | n/a | Compute option (cost) |
| A20 | OncoTree | Tumour-type ontology used by cBioPortal/GENIE | n/a | OPEN | `oncotree_latest_stable` = 2026-11-20 | Harmonising labels |
| A21 | Ensembl / GENCODE | Gene/transcript reference | n/a | OPEN | Ensembl 116; GENCODE release_50 directory; GDC uses GRCh38.d1.vd1 + GENCODE v36 | Reference |
| A22 | CIViC | Curated clinical interpretation of variants | 11,841 evidence items, 757 genes | OPEN, CC0 | monthly release 01-Dec-2026 | Annotation |

---

## A.1 Per-source entries

### A1. NCI Genomic Data Commons (GDC)

- **Content.** Harmonised (GRCh38.d1.vd1) data for TCGA, TARGET, CPTAC (genomic arm), CGCI, HCMI, Foundation Medicine
  (FM), CCDI, MMRF, BEATAML1.0 and others. Open tier: "high level genomic data that is not individually
  identifiable", most clinical data and all biospecimen data; controlled: low-level reads, germline variants, SNP6
  genotypes and some clinical elements (GDC data access page, checked).
- **Size (tested 2026-12-11).** 50,571 cases; 93 projects; files: 390,418 open, 946,942 controlled. Cases per
  programme: FM 18,004; TCGA 11,428; TARGET 6,543; CCDI 3,076; CPTAC 2,208; MP2PRT 1,562; ALCHEMIST 1,176;
  MMRF 995; BEATAML1.0 882; HCMI 805; CGCI 645; ... (27 programmes). Projects: CPTAC-3 1,866 cases, CPTAC-2 342,
  HCMI-CMDC 805, CGCI-BLGSP 324, TARGET-AML 2,492, TARGET-NBL 1,132 etc. Open TCGA files by type: Gene Expression
  Quantification 11,505; Masked Somatic Mutation 10,640; Methylation Beta Value 12,527; Protein Expression
  Quantification 7,906; Clinical Supplement 12,708; **Slide Image 30,326** (diagnostic/tissue slides are open);
  Gene Level Copy Number 33,902. Total data volume in TB: (unverified).
- **Version.** `Data Release 46.0 - August 10, 2026`, API tag 8.5.0. Annotation: GENCODE v36 (confirmed by the
  verifier: the header of an open STAR-count file reads `# gene-model: GENCODE v36`, gene ids like
  `ENSG00000000003.15`).
- **Licence/terms.** NIH GDC data access policies; open tier needs no login. Exact open-data citation terms: see
  https://gdc.cancer.gov/access-data/data-access-policies (unverified content).
- **Access method (tested 2026-12-11).**
  ```bash
  curl 'https://api.gdc.cancer.gov/status'                  # -> "Data Release 46.0 - August 10, 2026"
  curl 'https://api.gdc.cancer.gov/cases?size=0&facets=project.program.name&format=json'
  # open STAR gene-count files of TCGA-BRCA (3 hits shown; each ~4.2 MB)
  curl -s -X POST https://api.gdc.cancer.gov/files -H 'Content-Type: application/json' -d '{"size":"3",
    "fields":"file_id,file_name,data_type,file_size",
    "filters":{"op":"and","content":[
      {"op":"=","content":{"field":"cases.project.project_id","value":"TCGA-BRCA"}},
      {"op":"=","content":{"field":"data_type","value":"Gene Expression Quantification"}},
      {"op":"=","content":{"field":"access","value":"open"}}]}}'
  # a file is fetched with https://api.gdc.cancer.gov/data/<file_id>; bulk with gdc-client + manifest
  ```
  TCGA-BRCA has 1,098 cases in GDC (tested).
- **Questions it answers.** Somatic driver frequencies by type/subtype; expression/methylation subtypes; CNA
  landscapes; mutation–survival associations (use TCGA-CDR, A2, for outcomes); histology from slides; tumour vs
  adjacent normal (few normals; pair with GTEx via Toil, A13).
- **Role.** DISCOVERY (TCGA is the default discovery cohort). Internal programmes are mutually independent cohorts
  (TARGET paediatric vs TCGA adult; CPTAC-3 prospective vs TCGA; HCMI models), but FM/MMRF etc. need checking per
  question. Note that cohorts *downstream* of TCGA (PanCanAtlas, Xena TCGA hubs, cBioPortal TCGA studies, PCAWG
  `-US` donors, CPTAC-2 retrospective proteomics, ISB-CGC tables) are **not** independent replications of TCGA.

### A2. TCGA PanCanAtlas supplementary data (GDC publication page)

- **Content.** Page https://gdc.cancer.gov/about-data/publications/pancanatlas (checked) lists 15 files, served as
  `https://api.gdc.cancer.gov/data/<uuid>`. Sizes read by 1-byte range request (tested 2026-12-11):

  | File | UUID | Size |
  | --- | --- | --- |
  | `mc3.v0.2.8.PUBLIC.maf.gz` (MC3 somatic mutations) | 1c8cfe5f-e52d-41ba-94da-f15ea1337efc | 753,339,089 B |
  | `TCGA-CDR-SupplementalTableS1.xlsx` (clinical + 4 survival endpoints) | 1b5f413e-a8d1-4d10-92eb-7c4ae739ed81 | 2,945,129 B |
  | `EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv` | 3586c0da-64d0-4b74-a449-5ff4d9136611 | 1,882,540,959 B |
  | `TCGA_mastercalls.abs_tables_JSedit.fixed.txt` (ABSOLUTE purity/ploidy) | 4f277128-f793-4354-a13d-30cc7fe9f6b5 | 901,812 B |

  Others: RPPA, 450K and 27K+450K methylation, miRNA, SNP6 segments, ABSOLUTE seg file, clinical with follow-up,
  merged sample quality annotations, PARADIGM. The ABSOLUTE-annotated MAF is **controlled**.
- **Size.** ~11,000 patients / 33 cancer types (TCGA-CDR abstract).
- **Version.** Frozen 2018 Pan-Cancer Atlas freeze; record the UUID and byte size in any investigation.
- **Access.** OPEN; `curl -r 0-0 -D - -o /dev/null https://api.gdc.cancer.gov/data/<uuid>` to check size (tested).
- **Questions.** Pan-cancer survival models (use CDR endpoints OS/DSS/DFI/PFI as recommended by Liu et al.),
  purity-corrected mutation/CNA analyses, mutation × expression × outcome.
- **Role.** DISCOVERY. Same patients as GDC TCGA — never a replication of a TCGA finding.
- **Papers.**
  - Liu J et al. "An Integrated TCGA Pan-Cancer Clinical Data Resource to Drive High-Quality Survival Outcome
    Analytics." Cell 2018. doi:10.1016/j.cell.2018.02.052, PMID 29625055 — built the standardised TCGA-CDR with
    four outcome endpoints for >11,000 tumours / 33 types.
  - Ellrott K et al. "Scalable Open Science Approach for Mutation Calling of Tumor Exomes Using Multiple Genomic
    Pipelines." Cell Syst 2018. doi:10.1016/j.cels.2018.03.002, PMID 29596782 — the MC3 ensemble of seven callers
    over >10,000 TCGA tumour–normal exome pairs.
  - Hoadley KA et al. "Cell-of-Origin Patterns Dominate the Molecular Classification of 10,000 Tumors from 33 Types
    of Cancer." Cell 2018. doi:10.1016/j.cell.2018.03.022, PMID 29625048 — integrative clustering is organised
    mainly by histology/tissue of origin (except aneuploidy).

### A3. ICGC 25K (Data Portal Release 28) and PCAWG — open object storage

- **New location.** The ICGC Data Portal (dcc.icgc.org) was retired in June 2024; open data are in an
  S3-compatible bucket **not on AWS**: endpoint `https://object.genomeinformatics.org`, bucket `icgc25k-open`, no
  authentication (https://docs.icgc-argo.org/docs/data-access/icgc-25k-data, checked). Top-level prefixes (tested):
  `PCAWG/`, `Supplementary/`, `release_28/`. Controlled data: SFTP `icgc-legacy-sftp.platform.icgc-argo.org:2222`
  for DACO-approved users only (agents: never).
- **Content/size.** Release 28 README (tested): 86 projects, 22 primary sites, 22,330 donors with molecular data,
  24,289 total donors, 81,782,588 simple somatic mutations, 57,905 mutated genes. Per-project, per-donor parts in
  `release_28/data/<PROJECT>/<DONOR>/<type>/part-*.gz` (types seen for ALL-US donors: donor, specimen, sample,
  cnsm, exp_array; others per project unverified); aggregated
  `release_28/summary_files/simple_somatic_mutation.aggregated.vcf.gz` (1,533,564,676 B). PCAWG has ~40 subfolders,
  e.g. `consensus_snv_indel/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz` (925,418,964 B),
  `consensus_cnv/`, `consensus_sv/`, `drivers/`, `mutational_signatures/`, `evolution_and_heterogeneity/`,
  `subclonal_reconstruction/`, `clinical_and_histology/pcawg_donor_clinical_August2016_v9.xlsx` (202,952 B),
  `transcriptome/`, `hla_and_neoantigen/`. The consensus MAF file name says `icgc.public`, i.e. the open ICGC
  subset; TCGA raw data and "affiliated PCAWG data" are controlled under dbGaP phs000178 (docs page).
- **Access (tested 2026-12-11).**
  ```bash
  curl 'https://object.genomeinformatics.org/icgc25k-open?list-type=2&delimiter=/'
  curl 'https://object.genomeinformatics.org/icgc25k-open?list-type=2&prefix=PCAWG/consensus_snv_indel/'
  curl 'https://object.genomeinformatics.org/icgc25k-open/release_28/README.txt'
  # or: aws s3 ls s3://icgc25k-open --endpoint-url https://object.genomeinformatics.org --no-sign-request
  ```
- **Licence/terms.** ICGC/ARGO publication and data-use policies (no named licence on the page). The README's PCAWG
  embargo ended (July 2019 or the marker paper, whichever earlier).
- **Questions.** Non-coding drivers, mutational signatures, SV landscapes, timing of drivers/WGD, subclonal
  architecture (WGS-only questions TCGA exomes cannot answer); per-country cohorts (e.g. LIRI-JP liver, PACA-AU/CA
  pancreas, BRCA-EU breast) for population replication.
- **Role.** `-US` project folders (BRCA-US, LUAD-US, ...) are TCGA/TARGET mirrors → **not** independent of TCGA.
  Non-US projects (`*-JP, *-AU, *-CA, *-CN, *-FR, *-UK, *-EU, *-KR, *-DE` ...) are independent tumour cohorts →
  REPLICATION for TCGA-derived findings (check data types per project; many lack expression).
- **Papers.**
  - ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium. "Pan-cancer analysis of whole genomes." Nature 2020.
    doi:10.1038/s41586-020-1969-6, PMID 32025007 — 2,658 whole cancer genomes across 38 types; on average 4–5 driver
    mutations per genome when coding and non-coding are combined.
  - Gerstung M et al. "The evolutionary history of 2,658 cancers." Nature 2020. doi:10.1038/s41586-019-1907-7,
    PMID 32025013 (CC BY, OA) — reconstructs timing of driver mutations and mutational-process changes in 38 types.
  - Rheinbay E et al. "Analyses of non-coding somatic drivers in 2,658 cancer whole genomes." Nature 2020.
    doi:10.1038/s41586-020-1965-x, PMID 32025015 (abstract not read; title only).

### A4. ICGC ARGO (note only)

- Data release 14.0 went live 2026-03-09 (+1,528 donors, 495 updated); releases are cumulative, ~4 per year
  (https://docs.icgc-argo.org/docs/release-notes/data-releases, checked). 7,056 donors / ~14,800 samples per ARGO
  news and platform home page (via search, unverified directly). Molecular data CTRL via DACO; release 5.0 introduced
  "open-access variant calls" for some programmes (release notes, checked), scope unclear. **Agents: browse only.**

### A5. cBioPortal for Cancer Genomics

- **Content.** Curated study-level mutations, CNA, SV, mRNA, methylation, protein and clinical attributes
  (survival, stage, treatment where curated) for TCGA (Firehose legacy and PanCanAtlas), MSK, CPTAC, ICGC-derived,
  TARGET, and hundreds of published cohorts.
- **Size/version (tested 2026-12-11).** `/api/info`: portalVersion v7.2.8, dbVersion 3.1.0, gene table
  hgnc_v7_2025.10.7; 556 studies; summed `allSampleCount` 415,408 (samples, may double-count patients across
  studies); 32 `*_pan_can_atlas_2018` studies.
- **Licence.** Datahub README (checked): ODC Open Database Licence (ODbL, share-alike, attribution); TCGA data under
  the Broad GDAC TCGA Analysis Pipeline licence. Individual studies may carry their own publication terms.
- **Bulk download.** (a) per-study zip from https://www.cbioportal.org/datasets (HTTP 200 today); the old
  `cbioportal-datahub.s3.amazonaws.com/<study>.tar.gz` URLs answered **403** today; (b) git-lfs:
  ```bash
  git lfs install --skip-repo --skip-smudge
  git clone https://github.com/cBioPortal/datahub.git && cd datahub && git lfs install --local --skip-smudge
  git -c lfs.fetchexclude="" lfs pull -I public/brca_metabric     # from datahub README (not run)
  ```
  (c) whole database: https://public-db-dump.assets.cbioportal.org/ now serves **weekly ClickHouse exports as
  Parquet files + schema.sql** (page checked); the README still calls it a MySQL export — out of date.
- **API (tested 2026-12-11).**
  ```bash
  curl 'https://www.cbioportal.org/api/info'
  curl 'https://www.cbioportal.org/api/studies?projection=SUMMARY&pageSize=10000'     # 556 studies
  curl 'https://www.cbioportal.org/api/studies/brca_metabric/molecular-profiles?projection=SUMMARY'
  curl -X POST 'https://www.cbioportal.org/api/molecular-profiles/brca_metabric_mutations/mutations/fetch?projection=SUMMARY&pageSize=3' \
       -H 'Content-Type: application/json' -d '{"sampleListId":"brca_metabric_all","entrezGeneIds":[7157]}'
  # -> first hit MB-0002 TP53 H178P Missense_Mutation (GRCh37)
  ```
- **Questions.** Fast cross-cohort replication of mutation frequency, co-occurrence/mutual exclusivity,
  mutation–outcome associations, subtype composition.
- **Role.** Gateway; independence depends on the study (see A.4). Beware duplicates: e.g. `brca_tcga`,
  `brca_tcga_pan_can_atlas_2018`, `brca_tcga_pub*` are the same patients; `msk_impact_2017`, `msk_chord_2024` and
  GENIE's MSK part overlap.
- **Paper.** Cerami E et al. "The cBio cancer genomics portal: an open platform for exploring multidimensional
  cancer genomics data." Cancer Discov 2012. doi:10.1158/2159-8290.CD-12-0095, PMID 22588877 (abstract not
  re-read today).

### A6. CPTAC proteomics via the Proteomic Data Commons (PDC)

- **Content.** Mass-spectrometry proteome, phosphoproteome, glycoproteome etc. (raw, mzML/PSM, processed gene-level
  reports) for CPTAC-2, CPTAC-3, PTRC, CPTAC-KF-CCDI paediatric and other programmes; genomic/clinical arm of CPTAC is
  in GDC (CPTAC-3, CPTAC-2 projects) and in cBioPortal (`*_cptac_gdc`, `*_cptac_2020/2021` studies).
- **Size (tested 2026-12-11, `pdcDataStats`).** 8 programs, 33 projects, 286 studies, 218,259 files, 357,282,294
  spectra, 21,842 proteins, `data_size` 86 (unit not stated; plausibly TB — unverified).
- **Version.** Release notes list **V6.6 (December 10, 2026)** as latest
  (https://pdc-release-notes.s3.amazonaws.com/PDC_Data_Release_Notes.htm, tested).
- **Access (tested 2026-12-11).** GraphQL endpoint `https://pdc.cancer.gov/graphql`, no login for open studies:
  ```bash
  curl -s -X POST https://pdc.cancer.gov/graphql -H 'Content-Type: application/json' \
    -d '{"query":"{ pdcDataStats { program study protein data_file } }"}'
  curl -s -X POST https://pdc.cancer.gov/graphql -H 'Content-Type: application/json' \
    -d '{"query":"{ study(pdc_study_id: \"PDC000120\") { study_name disease_type experiment_type cases_count } }"}'
  # -> "Prospective Breast BI Proteome", TMT10, 127 cases
  ```
  Python: `cptac` package 1.5.14 (PyPI, Apache-2.0) wraps harmonised CPTAC tables (not run).
- **Licence/terms.** NCI CRDC/PDC policies (specific licence text unverified).
- **Questions.** Does an mRNA-level finding hold at protein/phosphosite level? cis/trans effects of drivers;
  kinase activity states.
- **Role.** PDC project `CPTAC-TCGA` is named "CPTAC2 Retrospective" (tested) — proteomics of **TCGA tumours**, so
  not independent of TCGA. CPTAC-3 "Discovery and Confirmatory" (prospective cohorts) **is** independent of TCGA →
  REPLICATION cohort (multi-omic, but n ≈ 100–200 per type). *Verifier correction:* "CPTAC-2" is not all
  retrospective — PDC project `CPTAC-2` is named "CPTAC2 Confirmatory" (e.g. PDC000120 above), and the GDC project
  `CPTAC-2` (342 cases; breast, colon, ovary; submitter ids like `22BR005`, `17OV028`) holds these prospective
  CPTAC-2 cases, which are **not** TCGA patients. Only "CPTAC2 Retrospective" (`CPTAC-TCGA`) is TCGA. Within
  cBioPortal, `*_cptac_gdc` studies (2025) re-present the same patients as the older `*_cptac_2019/2020/2021`
  studies (e.g. `luad_cptac_gdc` vs `luad_cptac_2020`) — never use both as two cohorts.
- **Papers.**
  - Thangudu RR et al. "NCI's Proteomic Data Commons: A Cloud-Based Proteomics Repository Empowering Comprehensive
    Cancer Analysis through Cross-Referencing with Genomic and Imaging Data." Cancer Res Commun 2024.
    doi:10.1158/2767-9764.CRC-24-0243, PMID 39225545 — describes PDC as the CRDC proteomics repository linked to
    genomic and imaging data.
  - Li Y et al. "Pan-cancer proteogenomics connects oncogenic drivers to functional states." Cell 2023.
    doi:10.1016/j.cell.2023.07.014, PMID 37582357 — cis/trans effects of drivers at RNA, protein and phosphoprotein
    level across CPTAC cohorts; cancer genes converge on similar kinase-activity states.

### A7. AACR Project GENIE

- **Content.** Clinical-grade targeted panel sequencing (mutations, CNA, SV) with limited clinical data; BioPharma
  Collaborative (BPC) cohorts with curated treatment/outcome data.
- **Size/version.** "Version 20.0, as of July 2026"; 289k+ samples, 242k+ patients, 20 institutions, 6 countries
  (https://aacrprojectgenie.org/, checked).
- **Access.** REG: Synapse account + acceptance of terms (https://aacrprojectgenie.org/data/, checked); also via a
  GENIE cBioPortal instance. BPC phase-2 cohorts become public as each two-year embargo expires. Terms text not read
  (unverified). Client: `synapseclient` 4.15.0 (PyPI) — needs a personal token; **owner decision**.
- **Questions.** Rare alleles and rare tumour types; co-mutation patterns with power; real-world outcome
  (BPC only).
- **Role.** REPLICATION for TCGA/ICGC findings at mutation level (panel genes only). **Not independent of MSK-IMPACT
  / MSK-CHORD** (MSK is a contributor) — de-duplicate before using both.
- **Paper.** AACR Project GENIE Consortium. "AACR Project GENIE: Powering Precision Medicine through an
  International Consortium." Cancer Discov 2017. doi:10.1158/2159-8290.CD-17-0151, PMID 28572459 — describes the
  consortium and the first public release of ~19,000 samples.

### A8. SEER (Surveillance, Epidemiology, and End Results)

- **Content.** Population-based US cancer incidence, stage, treatment flags and survival.
- **Version.** November 2025 submission (incidence through diagnosis year 2023), official statistics released
  April 2026; SEER*Explorer "Statistics through 2023, Released April 22, 2026" (via search of seer.cancer.gov pages).
- **Access.** REG: Research Data require a request in the Data Request System, acknowledgement of the Research Data
  Use Agreement and Treatment Data Limitations, then SEER*Stat (Windows) with Login.gov/ID.me; Research Plus/NCCR
  need eRA Commons/HHS account and institutional email (https://seer.cancer.gov/data/access.html, checked).
- **Terms (DUA Nov 2025, checked).** No re-identification; **no individual-level linkage** to other data or between
  SEER releases; no redistribution; counts 1–4 suppressed in publications; **data may not be entered into AI/ML tools
  that send it to an outside provider**; AI-generated results need human review; cite the dataset version.
- **Consequence.** Agents must **not** handle SEER case-level files. Use public aggregate statistics (SEER*Explorer,
  Cancer Stat Facts) as population baselines; any case-level SEER analysis must be run by a registered human on
  local tools. Owner decision.
- **Role.** Population baseline (incidence, survival by stage) against which tumour-cohort survival models can be
  sanity-checked; not a replication cohort for molecular findings.

### A9. TCIA and NCI Imaging Data Commons (IDC)

- **TCIA content/size.** DICOM radiology (CT/MR/PET), pathology, many collections linked to TCGA/CPTAC patients.
  NBIA API lists **157 collections** (tested); e.g. TCGA-BRCA has 139 patients with images (tested); CPTAC-LUAD
  modalities CT, MR, PT (tested).
- **Licence (checked).** Most collections CC BY 3.0/4.0; a few CC BY-NC; datasets needing a data use agreement
  moved to CRDC with access via dbGaP (April 2025). Users must not identify participants and must cite the dataset
  DOI. Licence shown per collection.
- **TCIA API (tested 2026-12-11).**
  ```bash
  curl 'https://services.cancerimagingarchive.net/nbia-api/services/v1/getCollectionValues'
  curl 'https://services.cancerimagingarchive.net/nbia-api/services/v1/getPatient?Collection=TCGA-BRCA'
  curl 'https://services.cancerimagingarchive.net/nbia-api/services/v1/getModalityValues?Collection=CPTAC-LUAD'
  ```
- **IDC (tested 2026-12-11).** IDC v2 API returns 410 (deprecated); v3 base
  `https://api.imaging.datacommons.cancer.gov/v3` (beta, no auth). `/v3/version` → idc_version v25,
  idc_index_data 25.1.1, api 3.0.0b8; `/v3/stats` → 179 collections, 26 analysis results, 86,324 patients,
  168,447 studies, 1,043,762 series, 58,679,925 instances, **99.884 TB**. Files come from public S3/GCS buckets;
  Python client `idc-index` 0.13.7 (MIT) (not run).
- **Questions.** Radiogenomics (imaging features vs TCGA/CPTAC molecular data), pathology-image models, response
  imaging in trials (ACRIN collections).
- **Role.** Imaging replication of image-based findings across collections; TCGA-linked collections are the same
  patients as GDC (not independent for molecular claims).
- **Papers.** Clark K et al. "The Cancer Imaging Archive (TCIA): maintaining and operating a public information
  repository." J Digit Imaging 2013. doi:10.1007/s10278-013-9622-7, PMID 23884657 (abstract not re-read).
  Fedorov A et al. "NCI Imaging Data Commons." Cancer Res 2021. doi:10.1158/0008-5472.CAN-21-0950, PMID 34185678
  — IDC co-locates de-identified imaging collections with cloud compute as part of CRDC (pilot October 2020).

### A10. GTEx (normal tissue baseline)

- **Content.** Bulk RNA-seq of non-diseased post-mortem tissues, eQTL/sQTL summary statistics.
- **Size/version (tested 2026-12-11, `/api/v2/metadata/dataset`).** gtex_v8: 948 donors, 17,382 RNA-seq samples, 54
  tissues, GENCODE v26; gtex_v10: 946 donors, 19,788 samples, 54 tissues, GENCODE v39; gtex_v11: 946 donors,
  19,788 samples, GENCODE v47. Whether v11 is the portal's "current" release was not confirmed on a release page
  (unverified); note the same API still labels gtex_v8 "Current GTEx Release" in its description (stale text).
- **Access.** Open tier (gene/transcript TPM, read counts, QTL summaries) on the portal and in the public GCS
  bucket `adult-gtex` (tested listing: `bulk-gex/v3 ... v11/`; e.g.
  `bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_tpm.gct.gz` 2,256,625,137 B,
  `..._gene_median_tpm.gct.gz` 8,846,936 B). Genotypes and BAMs are CTRL (dbGaP phs000424; AnVIL).
  ```bash
  curl 'https://gtexportal.org/api/v2/metadata/dataset'
  curl 'https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId=ENSG00000141510.18&datasetId=gtex_v10&tissueSiteDetailId=Breast_Mammary_Tissue'
  # -> TP53 median 24.1744 TPM in Breast_Mammary_Tissue (v10). Note: gencodeId version must match the release.
  curl 'https://storage.googleapis.com/storage/v1/b/adult-gtex/o?prefix=bulk-gex/&delimiter=/'
  ```
  (all tested 2026-12-11). Licence/terms of the open tier: (unverified).
- **Questions.** Is a "tumour-specific" gene actually expressed in normal tissue? Tissue-of-origin baselines for
  differential expression; eQTL context for cancer GWAS loci (A16).
- **Role.** Normal comparator, independent donors from TCGA. Combine only via uniformly processed data (Toil, A13)
  to avoid pipeline batch effects.
- **Paper.** GTEx Consortium. "The GTEx Consortium atlas of genetic regulatory effects across human tissues."
  Science 2020. doi:10.1126/science.aaz1776, PMID 32913098 — v8: 15,201 RNA-seq samples, 49 tissues, 838 donors;
  regulatory associations found for almost all genes.

### A11. GEO (Gene Expression Omnibus)

- **Content.** Submitter-deposited series (GSE) with processed matrices (`series_matrix.txt.gz`) and often
  clinical annotations in sample characteristics; raw data via SRA.
- **Size (tested 2026-12-11).** `neoplasms[MeSH] AND gse[ETYP] AND "Homo sapiens"[ORGN]` → 69,462 series;
  `"breast neoplasms"[MeSH]` → 8,717 series.
- **Query method (tested 2026-12-11).**
  ```bash
  curl 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term=%22breast+neoplasms%22%5BMeSH%5D+AND+gse%5BETYP%5D+AND+%22Homo+sapiens%22%5BORGN%5D&retmax=0&retmode=json'
  curl 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&id=200096058&retmode=json'   # GSE96058
  curl 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96058/matrix/'   # 2 series_matrix files (2 platforms)
  ```
  Pitfall found today: in bash, `curl` globs `[...]`, so URL-encode brackets (`%5B`/`%5D`) or use `curl -g`;
  `gse[entry_type]` is silently mapped to All Fields — use `gse[ETYP]`. Rate limits: 3 requests/s without an NCBI API
  key, 10/s with one (NCBI docs via search). Python: GEOparse / R GEOquery (versions unverified).
- **Licence.** NCBI places no restrictions on GEO data use, but submitters may claim rights (unverified policy text).
- **Verified example cohorts (esummary, tested 2026-12-11).**

  | Accession | Title (truncated) | Samples | Platform | Released |
  | --- | --- | --- | --- | --- |
  | GSE96058 | Clinical Value of RNA Sequencing–Based Classifiers ... Sweden Cancerome Analysis Network—Breast Initiative [cohort 3273] (SCAN-B) | 3,409 | GPL11154; GPL18573 | 2018-03-12 |
  | GSE2034 | Breast cancer relapse free survival | 286 | GPL96 | 2005-02-23 |
  | GSE72094 | KRAS mutation-associated gene expression, p53 and STK11 mutations, ... in lung adenocarcinoma | 442 | GPL15048 | 2015-10-21 |
  | GSE68465 | caArray_jacob-00182: Gene expression-based survival prediction in lung adenocarcinoma: a multi-site, blinded validation study | 462 | GPL96 | 2015-05-02 |
  | GSE39582 | Gene expression Classification of Colon Cancer defines six molecular subtypes ... [Expression] | 585 | GPL570 | 2013-05-22 |
  | GSE62254 | Molecular analysis of gastric cancer identifies discrete subtypes ... the ACRG study [gastric tumors] | 300 | GPL570 | 2015-04-17 |
  | GSE14520 | Gene expression data of human hepatocellular carcinoma (HCC) | 488 | GPL3921; GPL571 | 2010-12-01 |

  *Verifier note — samples ≠ patients/tumours (from the GEO summaries):* GSE96058 = 3,273 patients (title says
  "cohort 3273"; the 136 extra samples are replicates); GSE68465 = 442 adenocarcinomas (rest non-tumour);
  GSE39582 = 566 colon cancers (443 + 123) + 19 non-tumoral mucosas; GSE14520 = HCC tumour **plus paired non-tumour
  and healthy-donor liver**, so roughly half the 488 samples are not tumours; GSE2034 = 286 node-negative patients
  (180 relapse-free, 106 distant metastasis). Count tumours, not GSMs, and drop replicates/normals before analysis.
  Clinical fields (survival, stage) in each series must be checked per study (not verified here).
- **Role.** Main pool of REPLICATION cohorts independent of TCGA (different patients, often different platforms —
  plan for cross-platform normalisation and prespecify the gene signature).
- **Paper (SCAN-B).** Brueffer C et al. "Clinical Value of RNA Sequencing–Based Classifiers for Prediction of the
  Five Conventional Breast Cancer Biomarkers: A Report From the Population-Based Multicenter Sweden Cancerome
  Analysis Network—Breast Initiative." JCO Precis Oncol 2018. doi:10.1200/PO.17.00135, PMID 32913985 — RNA-seq
  classifiers for ER, PgR, HER2, Ki67 and grade in 3,678 patients.

### A12. ArrayExpress / BioStudies (EMBL-EBI)

- **Content.** ArrayExpress (E-MTAB-*, E-GEOD-* imports) now served through BioStudies.
- **Query (tested 2026-12-11).**
  ```bash
  curl 'https://www.ebi.ac.uk/biostudies/api/v1/arrayexpress/search?query=cancer&pageSize=2'   # totalHits 6089, isTotalHitsExact=false
  curl 'https://www.ebi.ac.uk/biostudies/api/v1/studies/E-MTAB-2770/info'   # -> httpLink/ftpLink for files
  curl 'https://www.ebi.ac.uk/biostudies/api/v1/studies/E-MTAB-2770'        # -> JSON metadata (title: RNA-seq of 1019 CCLE lines)
  ```
  Files at `https://ftp.ebi.ac.uk/biostudies/fire/<relPath>` (from `/info`). Licence per study (EMBL-EBI terms;
  unverified).
- **Role.** REPLICATION cohorts, especially European studies not in GEO. Many E-GEOD entries duplicate GEO series —
  de-duplicate by original GSE accession.

### A13. UCSC Xena (PanCanAtlas hub, Toil recompute, GDC, legacy TCGA, PCAWG)

- **Content/size (tested 2026-12-11, `query` on each hub).** Dataset counts: pancanatlas 24, toil 54, gdc 889,
  tcga (legacy) 760, pcawg 64. The PanCanAtlas hub mirrors A2 (e.g. `mc3.v0.2.8.PUBLIC.xena`,
  `EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena`, `Survival_SupplementalTable_S1_20171025_xena_sp`,
  `TCGA.HRD_withSampleID.txt`, immune subtypes, stemness scores). The Toil hub holds **TCGA + TARGET + GTEx
  recomputed with one pipeline** (RSEM): `TcgaTargetGtex_rsem_gene_tpm` (19,131 samples),
  `TcgaTargetGtex_expected_count`, isoform tables, phenotype `TcgaTargetGTEX_phenotype.txt` (19,131 rows).
- **Access (tested 2026-12-11).**
  ```bash
  curl -X POST https://toil.xenahubs.net/data/ -H 'Content-Type: text/plain' \
    -d '(query {:select [:name :rows] :from [:dataset] :where [:like :name "%TcgaTargetGtex%"]})'
  ```
  Python `xenaPython` 1.0.14 (Apache-2.0); R `UCSCXenaTools` 1.7.0 (GPL-3) (versions from PyPI/CRAN, not run).
  Direct S3 file URLs (`toil-xena-hub.s3.us-east-1.amazonaws.com/download/...`) returned **403** to us today; use
  the hub API / client packages or the xenabrowser download links (unverified whether they work from this sandbox).
- **Licence.** Inherited from sources (TCGA/GTEx/ICGC policies); the Xena code is open source.
- **Role.** Convenience; Toil's uniform processing is the cleanest open route to tumour-vs-GTEx-normal
  comparisons. Not a separate cohort.
- **Papers.** Goldman MJ et al. "Visualizing and interpreting cancer genomics data via the Xena platform." Nat
  Biotechnol 2020. doi:10.1038/s41587-020-0546-8, PMID 32444850; Vivian J et al. "Toil enables reproducible, open
  source, big biomedical data analyses." Nat Biotechnol 2017. doi:10.1038/nbt.3772, PMID 28398314. (Both are
  correspondence pieces without PubMed abstracts; content summarised from titles only.)

### A14. Hartwig Medical Foundation (controlled — note only)

- Metastatic-tumour WGS with treatment/response data. Access by Data Access Request (email to Hartwig, Board
  approval, General Terms & Conditions, initial term max 2 years, extendable to 6; needs a Google Cloud account;
  fees not stated) (https://hartwigmedicalfoundation.org/en/data/data-access-request/, checked). Current cohort size
  (unverified). The ICGC open bucket has a `PCAWG/Hartwig/` folder (contents not inspected).
- Paper: Priestley P et al. "Pan-cancer whole-genome analyses of metastatic solid tumours." Nature 2019.
  doi:10.1038/s41586-019-1689-y, PMID 31645765 — WGS of 2,520 metastatic tumour/normal pairs.
- Role: would be the natural independent metastatic replication for PCAWG primary-tumour WGS findings, but CTRL →
  **owner decision**, never agents.

### A15. Independent tumour cohorts useful for replication (open)

| Cohort | Where | Size (tested) | Data | Independent of | Notes |
| --- | --- | --- | --- | --- | --- |
| METABRIC breast | cBioPortal `brca_metabric` | 2,509 samples | CNA, mRNA (array), targeted mutations (173 genes), methylation (RRBS promoters), clinical incl. OS/RFS, PAM50/claudin, IntClust | TCGA-BRCA, SCAN-B | GRCh37; profiles tested today |
| SCAN-B breast | GEO GSE96058 | 3,409 samples = 3,273 patients + replicates | RNA-seq, biomarker status | TCGA, METABRIC | outcome fields to check; de-duplicate replicates |
| MSK-IMPACT 2017 | cBioPortal `msk_impact_2017` | 10,945 samples | panel mutations/CNA, metastatic-heavy | TCGA, ICGC | overlaps GENIE (MSK) and MSK-CHORD |
| MSK-CHORD | cBioPortal `msk_chord_2024` | 25,040 samples | panel + NLP-derived clinical, outcomes | TCGA | overlaps MSK-IMPACT/GENIE |
| CPTAC-3 (+ CPTAC-2 prospective) | GDC (CPTAC-3; CPTAC-2 = prospective breast/colon/ovary, 342), PDC, cBioPortal `*_cptac_gdc` (e.g. `luad_cptac_gdc` 241, `uec_cptac_gdc` 442, `rcc_cptac_gdc` 354; also `breast_`/`coad_`/`ovary_cptac_gdc`) | 1,866 cases (GDC CPTAC-3) | WES/WGS, RNA, proteome, phospho, clinical | TCGA | only CPTAC-2 *retrospective* (PDC `CPTAC-TCGA`) is TCGA; `*_cptac_gdc` and `*_cptac_20xx` studies are the same patients |
| ICGC non-US projects | `icgc25k-open/release_28/data/<PROJ>` and cBioPortal (`chol_icgc_2017` 489, `paad_icgc` 99, `mbl_icgc` 125, `escc_icgc` 88) | 86 projects total incl. US mirrors | SSM, CNSM, some expression | TCGA (non-US only) | data types vary by project |
| PCAWG | cBioPortal `pancan_pcawg_2020` (2,922 samples) + open bucket | 2,658 genomes | WGS-derived | partly TCGA (US donors) | split by project code |
| TARGET paediatric | GDC / cBioPortal (`aml_target_gdc` 2,766 etc.) | 6,543 cases (GDC) | WGS/WXS, RNA, clinical | TCGA (adult) | different disease spectrum |
| TRACERx 2017 lung | cBioPortal `nsclc_tracerx_2017` | 447 samples | multi-region exome-derived calls | TCGA-LUAD/LUSC | only the open cBioPortal derivative; raw is CTRL (EGA) |
| SU2C/PCF mCRPC | cBioPortal `prad_su2c_2019` | 444 samples | WES, RNA, clinical | TCGA-PRAD (primary) | metastatic vs primary |
| GEO lung/colon/gastric/liver | A11 table | 300–585 each | arrays | TCGA | platform effects |

Papers for the main replication cohorts:
- Curtis C et al. "The genomic and transcriptomic architecture of 2,000 breast tumours reveals novel subgroups."
  Nature 2012. doi:10.1038/nature10983, PMID 22522925 — integrated CNA and expression in a discovery (997) and
  validation (995) set of primary breast tumours with long-term follow-up (METABRIC; itself split
  discovery/validation).
- Pereira B et al. "The somatic mutation profiles of 2,433 breast cancers refines their genomic and transcriptomic
  landscapes." Nat Commun 2016. doi:10.1038/ncomms11479, PMID 27161491 — 173-gene sequencing of 2,433 METABRIC
  tumours; 40 mutation-driver genes and their clinical associations.
- Zehir A et al. "Mutational landscape of metastatic cancer revealed from prospective clinical sequencing of 10,000
  patients." Nat Med 2017. doi:10.1038/nm.4333, PMID 28481359 (erratum doi:10.1038/nm0817-1004c) — MSK-IMPACT
  prospective tumour/matched-normal panel sequencing.

### A16. NHGRI-EBI GWAS Catalog

- **Changes found today.** The legacy REST API (`/gwas/rest/api/efoTraits/...`) answers "no longer available";
  the old summary-statistics API is deprecated. Use **REST API v2** `https://www.ebi.ac.uk/gwas/rest/api/v2/`.
- **Size/version (tested 2026-12-11, `/gwas/api/search/stats`).** date 2026-12-08; associations 1,213,683;
  "studies" 7,931 (field label as returned; likely publications — unverified); SNPs 574,374; summary statistics
  223,326; Ensembl 116, dbSNP 156, GRCh38.p14, EFO v3.96.0.
- **Access (tested 2026-12-11).**
  ```bash
  curl 'https://www.ebi.ac.uk/gwas/rest/api/v2/studies?efo_trait=breast%20carcinoma&size=1'      # MONDO_0004989
  curl 'https://www.ebi.ac.uk/gwas/rest/api/v2/associations?efo_trait=breast%20carcinoma&size=1'  # totalElements 2094
  curl 'https://www.ebi.ac.uk/gwas/api/search/stats'
  # bulk: https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/ (associations zip, studies/ancestries TSV v1.0.3.1)
  ```
  Note `efo_id=EFO_0000305` returned 0 associations; traits are now keyed by MONDO ids (e.g. MONDO_0004989).
- **Licence.** Study records point to EMBL-EBI terms of use (`terms_of_license` field); summary statistics licences
  vary by dataset (unverified).
- **Role.** Germline context (risk loci near somatic drivers, eQTL colocalisation with GTEx); replication of
  germline findings across ancestries is within-catalogue (different GCSTs).
- **Paper.** Cerezo M et al. "The NHGRI-EBI GWAS Catalog: standards for reusability, sustainability and diversity."
  Nucleic Acids Res 2025. doi:10.1093/nar/gkae1070, PMID 39530240 — ~7,000 publications, >15,000 traits, >625,000
  lead associations, 85,000 full summary-statistics datasets at the time of writing.

### A17. ClinicalTrials.gov API v2

- **Tested 2026-12-11.**
  ```bash
  curl 'https://clinicaltrials.gov/api/v2/version'     # apiVersion 2.0.5, dataTimestamp 2026-12-11T10:00:07
  curl 'https://clinicaltrials.gov/api/v2/studies?query.cond=breast+cancer&filter.overallStatus=RECRUITING&countTotal=true&pageSize=1&fields=NCTId,BriefTitle'
  # totalCount 2445; paginate with nextPageToken
  ```
- Rate limit: not officially published in what we read; third-party docs suggest ~50 req/min — keep ≤ 1 req/s
  (unverified). Terms of reuse: (unverified).
- **Role.** Map hypotheses to ongoing trials (targets, biomarkers); count trials by biomarker; never a source of
  patient-level outcomes (results modules are summary-level).

### A18. Literature: PubMed E-utilities, PMC Open Access, Europe PMC

- **PubMed (tested 2026-12-11).** `esearch.fcgi?db=pubmed&term=neoplasms[mh]` → 4,327,554 records;
  `esummary`/`efetch` gave every citation in this file. Limits: 3 req/s without key, 10 with (NCBI, via search).
- **PMC Open Access.** The legacy OA web service `https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi` returned
  **404** today. The PMC article dataset on AWS works anonymously (tested):
  ```bash
  curl 'https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix=PMC7054212.1/'
  curl 'https://pmc-oa-opendata.s3.amazonaws.com/PMC7054212.1/PMC7054212.1.json'
  # -> is_pmc_openaccess true, license_code "CC BY", xml_url/text_url/pdf_url with md5
  ```
  Per-article licence is in the JSON; only CC BY/CC0 articles should be text-mined into shared outputs without
  checking terms.
- **Europe PMC REST (tested 2026-12-11).**
  ```bash
  curl 'https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%22TP53%22%20AND%20%22breast%20cancer%22%20AND%20OPEN_ACCESS:y&format=json&pageSize=1&resultType=lite'
  # version 6.9, hitCount 43046, cursorMark pagination
  curl 'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7054212/fullTextXML'   # JATS XML of Gerstung 2020
  ```
  (One full-text request, PMC7386072, returned HTTP 500 — not every PMC id has Europe PMC full text.)
- **Role.** Priors and prior-art checks: before claiming a "new" association, search the literature; use OA text
  for automated extraction of reported cohorts/effect sizes. Not a data source for replication.

### A19. NCI CRDC cloud access: ISB-CGC, Seven Bridges CGC (cost)

- **ISB-CGC.** Open-access BigQuery tables for TCGA, TARGET, CCLE, GTEx etc.; "dbGaP authorization is not required
  to access most tables" (ISB-CGC docs, checked). Project `isb-cgc-bq`, datasets `TCGA` (current) and
  `TCGA_versioned` (e.g. `clinical_gdc_r24`) (via search). Table browser: https://bq-search.isb-cgc.org (unverified
  opened). Needs a Google Cloud project; ISB-CGC docs state the GCP free tier allows querying up to 1 TB/month free.
  **Not tested**: `bq ls --project_id=isb-cgc-bq` failed with "Invalid Credentials" in this sandbox.
- **Seven Bridges CGC (Velsera).** >850 curated tools, CWL/WDL/Nextflow, JupyterLab/RStudio, integrated billing
  (CRDC page, checked). New users get $300 in credits (NCI blog/OSTR page via search; current terms unverified).
- **Cost note.** Open-tier analyses in this catalogue fit on a laptop (largest open files ~1–2 GB). Cloud is only
  needed for raw imaging/sequence-scale work; any spend is an **owner decision**.

### A20. OncoTree

- **Tested 2026-12-11.** `curl https://oncotree.mskcc.org/api/versions` → `oncotree_latest_stable` released
  2026-11-20 (previous 2025-10-03); `curl 'https://oncotree.mskcc.org/api/tumorTypes/search/code/LUAD?exactMatch=true&version=oncotree_latest_stable'`
  → LUAD, parent NSCLC, NCI C3512, UMLS C0152013.
- **Role.** Harmonise tumour-type labels across cBioPortal, GENIE, MSK; pin the version in each investigation.
- **Paper.** Kundra R et al. "OncoTree: A Cancer Classification System for Precision Oncology." JCO Clin Cancer
  Inform 2021. doi:10.1200/CCI.20.00108, PMID 33625877 — open-source, committee-maintained cancer classification
  for genomic reporting.

### A21. Ensembl / GENCODE (reference)

- **Tested 2026-12-11.** `curl -H 'Content-Type: application/json' https://rest.ensembl.org/info/data/` →
  releases [116]; `.../lookup/symbol/homo_sapiens/TP53` → ENSG00000141510, GRCh38, canonical ENST00000269305.9.
  GENCODE human FTP lists up to `release_50/`. GTEx v11 uses GENCODE v47, GDC GENCODE v36, METABRIC/MSK-IMPACT
  in cBioPortal GRCh37 — **liftover / ID-version mismatches are a frequent replication bug** (e.g. GTEx API needs
  ENSG00000141510.18 for v10 and .19 for v47).

### A22. CIViC (clinical interpretation; extra)

- **Tested 2026-12-11.** `curl -X POST https://civicdb.org/api/graphql -H 'Content-Type: application/json' -d
  '{"query":"{ evidenceItems(first:1){ totalCount } genes(first:1){ totalCount } }"}'` → 11,841 evidence items,
  757 genes; monthly data releases, latest 01-Dec-2026. Licence CC0 1.0 (CIViC FAQ, checked). Useful as an open
  alternative to OncoKB (OncoKB licence not checked).

### Other sources noted but not verified today

- NCI Cancer Data Aggregator (CRDC cross-commons search), CCDI Hub, Kids First, Genomics England (CTRL), EGA
  study metadata, CDC USCS public-use database (2001–2023 technical documentation seen in a search result only),
  LinkedOmics, TCGA immune-landscape files beyond those on the PanCanAtlas hub: all (unverified).

---

## A.2 Pitfalls that break replication (observed today)

1. **Hidden overlap.** TCGA patients reappear in PanCanAtlas, Xena, cBioPortal (≥3 TCGA versions per type),
   ICGC `-US` projects, PCAWG, CPTAC-2 retrospective, ISB-CGC and TCIA TCGA collections. MSK patients reappear in
   MSK-IMPACT 2017, MSK-CHORD and GENIE. Always de-duplicate by patient ID and state the overlap.
2. **Build/annotation drift.** GRCh37 (METABRIC, MSK-IMPACT in cBioPortal, ICGC R28) vs GRCh38 (GDC, GTEx);
   GENCODE v26/v36/v39/v47.
3. **Endpoints moved/deprecated** (all found today): ICGC portal → S3 bucket; IDC API v2 → v3; GWAS Catalog legacy
   REST → v2; PMC OA web service → AWS dataset; cBioPortal datahub S3 tarballs → 403, DB dump now ClickHouse
   Parquet. Record the exact URL used.
4. **Survival endpoints.** Use TCGA-CDR endpoints rather than raw GDC clinical fields for TCGA survival.
5. **SEER and GENIE terms** constrain what an agent may touch (A7, A8).

## A.3 Discovery ↔ replication pairs (tumour-side analyses)

| Analysis type | Discovery (open) | Independent replication (open unless noted) | Independence note |
| --- | --- | --- | --- |
| Breast expression subtype / signature → survival | TCGA-BRCA (GDC STAR counts + TCGA-CDR) | METABRIC (`brca_metabric`, arrays) and SCAN-B (GSE96058, RNA-seq); GSE2034 | Different patients, countries, platforms; METABRIC also has internal discovery/validation split |
| Breast driver mutation ↔ clinical association | TCGA-BRCA MC3 | METABRIC 173-gene panel (Pereira 2016); GENIE breast (REG) | Panel genes only in replication |
| Pan-cancer mutation frequency / co-occurrence | TCGA MC3 (A2) | MSK-IMPACT 2017 or GENIE (REG), ICGC non-US projects | Do not use MSK-IMPACT and GENIE together without de-duplication |
| Primary vs metastatic genomic differences | TCGA / PCAWG primaries | MSK-IMPACT 2017, `prad_su2c_2019`; Hartwig (CTRL, owner only) | Metastatic cohorts independent of TCGA |
| Whole-genome features (non-coding drivers, SVs, timing, signatures) | PCAWG ICGC open part | PCAWG TCGA part (CTRL) or Hartwig (CTRL); open alternative: split PCAWG by non-overlapping projects | Weakest pair: few open WGS cohorts |
| mRNA → protein/phospho consequence of a driver | TCGA RNA + CPTAC-2 retrospective proteomics | CPTAC-3 prospective (PDC + GDC); CPTAC-2 prospective/confirmatory (breast, colon, ovary) | CPTAC-2 retro = TCGA tumours; CPTAC-3 and CPTAC-2 prospective independent |
| Lung adenocarcinoma expression → survival | TCGA-LUAD | GSE72094 (442), GSE68465 (442 tumours / 462 samples), CPTAC-3 LUAD (`luad_cptac_gdc`) | Clinical fields to verify per GEO series. Verifier caution: GSE72094 (Moffitt) and GSE68465 (Director's Challenge; Moffitt was one of its sites) both draw on Moffitt tissue — patient overlap not excluded (unverified); do not pool them as two independent cohorts without checking |
| Colon / gastric / liver subtype → outcome | TCGA-COAD/READ, STAD, LIHC | GSE39582 (colon, 566 tumours / 585 samples; contains its own 443/123 discovery/validation split), GSE62254 (gastric, 300), GSE14520 (HCC; 488 samples incl. paired non-tumour), ICGC LIRI-JP | Platform effects; prespecify signature |
| Tumour-vs-normal "tumour-specific" expression | TCGA tumours vs GTEx (Toil hub, uniform) | CPTAC-3 tumour/normal-adjacent pairs; independent GEO tumour/normal series | Toil puts TCGA and GTEx in one pipeline; GTEx donors independent |
| Paediatric vs adult driver landscapes | TARGET (GDC) | CCDI / other paediatric GDC projects; `*_target_2018_pub` studies are TARGET again | Check TARGET duplicates across GDC/cBioPortal |
| Imaging phenotype ↔ molecular subtype | TCIA TCGA-BRCA/LUAD (+ GDC) | TCIA/IDC CPTAC collections (+ CPTAC-3 molecular) | Independent patients |
| Germline risk locus ↔ somatic/expression effect | GWAS Catalog (v2 API) + GTEx eQTL | Replication GCSTs in other ancestries; TCGA germline is CTRL | Within-catalogue independence only |
| Population incidence/survival context | SEER public aggregates | Other registries (not covered here) | Agents never use SEER case-level data |

Rule for investigations: write the hypothesis and the replication cohort (with accession and version from this
table) **before** opening the replication data; record overlap checks in the results.

## Verification (second agent, 2026-12-12)

Independent re-check run 2026-12-11/12 (scratch in the verifier's session only; metadata queries and 1-byte range
requests, nothing controlled touched).

- **Re-run commands (≈45, all reproduced the quoted output):** GDC `/status` (Release 46.0, tag 8.5.0), case facets
  (50,571; 27 programmes; FM 18,004 … CGCI 645), 93 projects, file access split (390,418 / 946,942), open TCGA
  data-type counts, TCGA-BRCA STAR-count query (~4.2 MB files), 7 project case counts; PanCanAtlas 4 UUID sizes
  (exact bytes) and 15 files on the page (14 links + 1 controlled MAF); ICGC bucket prefixes, PCAWG MAF size,
  aggregated VCF size, PCAWG clinical xlsx size, R28 README numbers, ALL-US data types, ICGC 25K docs page; ARGO DR
  14.0 (2026-03-09, still latest); cBioPortal `/api/info`, 556 studies / 415,408 samples / 32 PanCanAtlas studies,
  every study size in A15, METABRIC profiles, TP53 fetch (MB-0002 H178P), datasets page 200, datahub S3 403, DB-dump
  page (ClickHouse/Parquet), datahub README ODbL; PDC stats, PDC000120, release notes V6.6; GENIE home (20.0, July
  2026, 289k+/242k+/20/6); SEER access page and April 22, 2026 release; TCIA 157 collections, TCGA-BRCA 139, CPTAC-LUAD
  CT/MR/PT, April 2025 DUA move; IDC v3 version/stats, v2 → 410; GTEx dataset metadata, TP53 median 24.1744 (v10) and
  `.19` working for v11, GCS listing and two file sizes; GEO esearch counts (69,462; 8,717), esummary of all 7 GSE,
  GSE96058 matrix files; BioStudies search (6,089, non-exact), E-MTAB-2770 info/title; Xena dataset counts
  (24/54/889/760/64), Toil 19,131 rows, Toil S3 403; GWAS stats, v2 studies/associations (2,094), EFO_0000305 → 0,
  legacy API message; ClinicalTrials.gov version and 2,445; PubMed 4,327,554; PMC oa.fcgi 404, PMC S3 JSON (CC BY);
  Europe PMC 6.9 / 43,046 and Gerstung full text; OncoTree versions and LUAD; Ensembl 116 and TP53; GENCODE
  release_50; CIViC 11,841 / 757.
- **Citations:** all 22 PMIDs checked with PubMed esummary — first author, journal, year and DOI match in every case;
  abstract claims spot-checked for PCAWG (2,658 genomes, 38 types, 4–5 drivers), GENIE (~19,000), Cerezo 2025 (~7,000
  publications, >15,000 traits, >625,000 associations, 85,000 summary stats), Brueffer (3,678 patients). Zehir erratum
  DOI resolves.
- **Corrections made in place:** (1) CPTAC-2 is not only "retrospective = TCGA": PDC `CPTAC-2` = "CPTAC2
  Confirmatory" and GDC `CPTAC-2` (342 cases) are prospective, non-TCGA patients (A6, A.0, A15, A.3). (2) GEO table
  titles replaced by the real GEO titles (the SCAN-B and GSE72094 rows were paraphrases). (3) Samples ≠ tumours:
  GSE96058 3,273 patients (+136 replicates), GSE68465 442 tumours, GSE39582 566 tumours + 19 normals, GSE14520
  includes paired non-tumour/healthy liver (A11, A15, A.3). (4) GDC GENCODE v36 now confirmed from a file header.
- **Hidden-overlap findings (A.3):** added cautions that cBioPortal `*_cptac_gdc` and `*_cptac_20xx` studies are the
  same patients; that GSE72094 and GSE68465 both contain Moffitt tissue (overlap possible, unverified); and that
  GSE39582 and METABRIC each carry an internal discovery/validation split that must not be counted as an external
  replication. Other pairs (METABRIC/SCAN-B/GSE2034 vs TCGA-BRCA; ACRG, GSE14520, LIRI-JP; TRACERx; SU2C) look
  independent of TCGA as stated. Existing warnings on TCGA mirrors, ICGC `-US`, MSK-IMPACT/MSK-CHORD/GENIE stand.
- **Still unverified:** GDC total TB, PDC `data_size` unit, ARGO donor count, GENIE/GTEx/ClinicalTrials.gov terms
  text, ISB-CGC tables (no GCP credentials), Hartwig cohort size, chol_icgc_2017 cohort composition.
