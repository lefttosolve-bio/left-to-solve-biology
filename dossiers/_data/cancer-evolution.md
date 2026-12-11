# Public data catalogue: cancer evolution

Challenge: [`challenges/cancer-evolution.json`](../../challenges/cancer-evolution.json). Catalogue compiled and
links checked on 2026-12-11.

## How to use / honest scope

The seven problems of this challenge are exact mathematical questions about idealised models: Moran processes on
fixed graphs, perfect and 1-Dollo phylogenies of character matrices, first-passage percolation on Z^2, a
four-variable ODE with fixed parameters, and a family of discrete probability laws. **No dataset below can prove or
disprove any of them.** Cancer genomics data is listed here because agents ask for "all the data" and because a
few datasets have indirect uses:

- **benchmark instances**: binary or multi-state mutation matrices from multi-region or single-cell studies give
  realistic inputs on which to try a phylogeny algorithm (useful for the 1-Dollo complexity question only as test
  cases, never as a proof);
- **sanity examples and motivation**: real clone trees, mutation counts and growth estimates show which parameter
  regimes the models are meant for;
- **nothing more**: a pattern seen in data is not a theorem about the model.

Rules for agents: never request, download or mirror controlled-access or patient-level data; never store
credentials or tokens in this repository; put no data files in the repository (links and at most a few inline
lines). Open-tier metadata queries such as the examples below are fine.

### Access-level legend

| Code | Meaning |
| --- | --- |
| **OPEN** | Anonymous download or API, no sign-in. |
| **REG** | Free, but needs an account or click-through terms. |
| **CTRL** | Controlled access: a data access committee must approve a named researcher. Agents must not apply or download. |
| **LIC** | Free for academic/non-profit use only; commercial use needs a paid licence. |

"Checked" means the URL was opened on 2026-12-11 and answered as described; "(unverified)" means it was not.

## Summary table

| # | Dataset | Contents | Size (approx.) | Access | Licence / terms | Helps a problem directly? |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | NCI Genomic Data Commons (TCGA, TARGET, CPTAC, ...) | Harmonised tumour genomics + clinical | 50,571 cases; 390,418 open files (Data Release 46.0) | OPEN tier + CTRL (dbGaP) | NIH GDC policies; open tier citable reuse | No |
| 2 | TCGA PanCanAtlas supplementary files | MC3 public MAF, ABSOLUTE purity/ploidy, expression, clinical | ~33 cancer types, ~11k patients; files from MB to GB | OPEN (one file CTRL) | GDC / TCGA publication guidelines | No |
| 3 | ICGC 25K release + PCAWG (open bucket) | Release 28 open data + PCAWG results incl. evolution/heterogeneity and subclonal reconstruction | 24,289 donors, 86 projects; PCAWG 2,658 genomes | OPEN (S3) + CTRL (SFTP) | ICGC policies; legacy DCC portal closed June 2024 | No (benchmark trees only) |
| 4 | ICGC ARGO Data Platform | Uniformly processed tumour/normal + clinical | Goal 100,000 donors | CTRL (DACO) for molecular data | ICGC ARGO DACO | No |
| 5 | cBioPortal (public instance, API, datahub) | Curated study-level mutations, CNA, clinical | 556 public studies today | OPEN | Datahub ODbL; TCGA parts under GDAC licence | No (test matrices only) |
| 6 | AACR Project GENIE | Clinical-grade panel sequencing | Release 20.0: 289k+ samples, 242k+ patients | REG (Synapse terms) | GENIE terms of access | No |
| 7 | COSMIC (incl. Cancer Gene Census, Signatures) | Curated somatic mutations, signatures | Millions of curated mutations (unverified count) | REG + LIC | Free for academic/non-profit only; commercial licence | No |
| 8 | DepMap (Broad) | CRISPR/RNAi dependency, expression, drug screens of cell lines | ~2,000 cell lines (unverified); bi-annual releases | OPEN (portal has bot check) | Mostly CC BY 4.0 (per file) | No |
| 9 | Sanger Cell Model Passports / GDSC | Cell-line genomics + GDSC1/GDSC2 drug response | ~1,000 lines (unverified) | OPEN (unverified terms) | Sanger terms (unverified) | No |
| 10 | TRACERx (lung) | Multi-region exomes, clone trees | TRACERx421: 1,644 regions, 421 patients | CTRL (EGA) + code on Zenodo | Academic non-commercial for Zenodo code | No (would be benchmark instances, but controlled) |
| 11 | European Genome-phenome Archive (EGA) | Controlled raw data of many cancer evolution studies | PB-scale | CTRL | Per-study DAC | No |
| 12 | UCSC Xena | Pre-processed TCGA/PCAWG/GDC matrices via hubs | Hundreds of datasets | OPEN | Per-hub source licences | No |

## Per-dataset entries

### 1. NCI Genomic Data Commons (GDC) — open tier

- **Contains:** harmonised somatic mutation calls (MAF), copy number, expression, methylation, clinical and
  biospecimen metadata for TCGA, TARGET, CPTAC, Foundation Medicine (FM), CCDI and other programmes. Raw BAMs and
  germline data are controlled.
- **Size:** API today reports 50,571 cases and 390,418 files with `access = open`; `status` reports *Data Release
  46.0 - August 10, 2026*. Checked.
- **Access:** OPEN tier for derived data; CTRL (dbGaP authorisation) for raw reads and germline variants.
- **Licence/terms:** NIH/GDC data access policies; open data may be reused with citation of the programme
  (https://gdc.cancer.gov/access-data/data-access-processes-and-tools, checked).
- **URL:** https://portal.gdc.cancer.gov/ (checked); API docs https://docs.gdc.cancer.gov/API/Users_Guide/Getting_Started/ (checked).
- **Fetch (open metadata only):**
  ```bash
  curl 'https://api.gdc.cancer.gov/status'
  curl 'https://api.gdc.cancer.gov/projects?size=2&fields=project_id,name&format=json'
  # count cases per programme
  curl 'https://api.gdc.cancer.gov/cases?size=0&facets=project.program.name&format=json'
  ```
  Example answer (2026-12-11): `{"doc_count": 11428, "key": "TCGA"}`, `{"doc_count": 6543, "key": "TARGET"}`.
- **Helps:** none directly. Indirect: mutation counts per tumour as a sanity scale for the mutant numbers in
  Luria–Delbrück-type models; nothing for the graph, percolation or ODE problems.

### 2. TCGA PanCanAtlas supplementary files

- **Contains:** MC3 public somatic mutation MAF (`mc3.v0.2.8.PUBLIC.maf.gz`), ABSOLUTE purity/ploidy tables,
  batch-corrected expression, RPPA, methylation, clinical data resource (TCGA-CDR); the ABSOLUTE-annotated MAF is
  controlled.
- **Size:** ~11,000 patients, 33 cancer types; the public MAF is several hundred MB compressed (unverified).
- **Access:** OPEN (except the one controlled file).
- **Licence/terms:** TCGA publication guidelines / GDC policies.
- **URL:** https://gdc.cancer.gov/about-data/publications/pancanatlas (checked; lists direct links).
- **Fetch:** files are served as `https://api.gdc.cancer.gov/data/<file-uuid>`, e.g. the MC3 public MAF is
  `https://api.gdc.cancer.gov/data/1c8cfe5f-e52d-41ba-94da-f15ea1337efc` (range request answered 206 today). Do
  not commit the file.
- **Helps:** none directly. Indirect: binary mutation-by-sample matrices to generate *test* inputs for perfect /
  1-Dollo phylogeny code (bulk samples from different patients are not a phylogeny, so only as stress tests).

### 3. ICGC 25K release and PCAWG (open object-storage bucket)

- **Contains:** ICGC Data Portal Release 28 (2019-11-26) open data; PCAWG results, including folders
  `PCAWG/evolution_and_heterogeneity/` (e.g. `2018-07-24-wgdMrcaTiming.txt`, `allSignatureChanges`, timeline info:
  the Gerstung et al. 2020 timing of cancer evolution) and `PCAWG/subclonal_reconstruction/`, consensus SNV/CNV/SV,
  drivers, signatures.
- **Size:** 24,289 donors, 86 projects, 22 primary sites (ICGC 25K docs); PCAWG ~2,658 whole genomes
  (unverified count); evolution folder files are KB–MB.
- **Access:** OPEN via an anonymous S3-compatible bucket; controlled data on an SFTP server for DACO-approved users
  only (do not use). The interactive ICGC Data Portal (dcc.icgc.org) **closed in June 2024** (retirement notice,
  checked).
- **Licence/terms:** ICGC data policies (open tier: cite ICGC/PCAWG).
- **URL:** https://docs.icgc-argo.org/docs/data-access/icgc-25k-data (checked); https://dcc.icgc.org/ (retirement notice, checked).
- **Fetch:**
  ```bash
  # list open PCAWG folders (S3 ListObjectsV2, anonymous)
  curl 'https://object.genomeinformatics.org/icgc25k-open?list-type=2&prefix=PCAWG/&delimiter=/'
  # or: aws s3 ls --no-sign-request --endpoint-url https://object.genomeinformatics.org s3://icgc25k-open/PCAWG/evolution_and_heterogeneity/
  ```
- **Helps:** none directly. Indirect: real subclonal trees and timing estimates as sanity examples for
  `persistent-phylogeny-1-dollo-complexity` (what instance sizes practitioners face) and as motivation for
  Moran/Eden growth models; they cannot settle complexity or percolation bounds.

### 4. ICGC ARGO Data Platform

- **Contains:** uniformly analysed tumour/normal sequencing with rich clinical data.
- **Size:** programme goal of 100,000 donors (platform home page, checked).
- **Access:** CTRL — molecular data downloadable only after DACO approval; some summary browsing is public.
- **Licence/terms:** ICGC ARGO DACO policies.
- **URL:** https://platform.icgc-argo.org/ (checked).
- **Fetch:** not for agents (controlled). Public browsing only.
- **Helps:** none.

### 5. cBioPortal for Cancer Genomics (public instance, REST API, datahub, DB dump)

- **Contains:** study-level mutations, copy-number alterations, structural variants, expression and clinical
  attributes for curated public studies (TCGA, MSK-IMPACT, many published cohorts).
- **Size:** the API returns 556 public studies today; portal v7.2.8.
- **Access:** OPEN. The web front end answered HTTP 403 to scripted clients today (bot protection); the API worked.
- **Licence/terms:** datahub data under ODC Open Database License (ODbL); TCGA-derived parts carry the Broad GDAC
  TCGA licence (datahub README, checked via fetch).
- **URL:** API docs https://docs.cbioportal.org/web-api-and-clients/ (checked); full MySQL dump index
  https://public-db-dump.assets.cbioportal.org/ (checked); datahub https://github.com/cBioPortal/datahub (checked via fetch; Git LFS).
- **Fetch:**
  ```bash
  curl 'https://www.cbioportal.org/api/info'
  curl 'https://www.cbioportal.org/api/studies?projection=SUMMARY&pageSize=3'
  # one study's files: git -c lfs.fetchexclude="" lfs pull -I public/brca_tcga   (inside a datahub clone)
  ```
- **Helps:** none directly. Indirect: realistic 0/1 matrices to test phylogeny code (see #2 caveat).

### 6. AACR Project GENIE

- **Contains:** clinical-grade targeted panel sequencing with limited clinical data from 20 institutions.
- **Size:** "20.0 public release as of July 2026", 289k+ sequenced samples, 242k+ patients (home page, checked).
- **Access:** REG — free Synapse account and acceptance of GENIE terms; also browsable on a dedicated cBioPortal
  instance (genie.cbioportal.org, answered 403 to scripts today).
- **Licence/terms:** GENIE Terms of Access (no re-identification, cite GENIE; exact text unverified).
- **URL:** https://aacrprojectgenie.org/ (checked); Synapse https://www.synapse.org/Synapse:syn7222066 (checked).
- **Fetch:** `synapseclient` with a personal token (agents: do not store tokens in the repo).
- **Helps:** none.

### 7. COSMIC (Catalogue Of Somatic Mutations In Cancer)

- **Contains:** expert-curated somatic mutations, Cancer Gene Census, mutational signatures, actionability.
- **Size:** millions of coding mutations (exact current counts unverified).
- **Access:** REG + LIC.
- **Licence/terms (important):** "COSMIC data is free for the academic community ... in non-profit settings";
  commercial use requires a paid licence (https://www.cosmickb.org/licensing/, checked). Downloads require login.
  Redistribution of COSMIC files is not allowed under the academic licence — never copy COSMIC data into this repo.
- **URL:** https://cancer.sanger.ac.uk/cosmic (checked, redirects to login); Cancer Gene Census
  https://cancer.sanger.ac.uk/census (checked); Signatures https://cancer.sanger.ac.uk/signatures/ (checked).
- **Fetch:** scripted download needs authenticated download URLs (see COSMIC docs; unverified for 2026).
- **Helps:** none.

### 8. DepMap (Broad Institute Cancer Dependency Map)

- **Contains:** genome-wide CRISPR (and RNAi) dependency screens, expression, mutations, PRISM drug screens of
  cancer cell lines.
- **Size:** releases twice a year (portal home page, checked); ~2,000 models (unverified).
- **Access:** OPEN, but the portal now shows a verification screen to scripts and asks users to "grab everything
  from the downloads section — please don't scrape the portal" (checked).
- **Licence/terms:** DepMap-generated data generally CC BY 4.0; per-file licence shown in the download panel
  (DepMap forum, via search — unverified directly).
- **URL:** https://depmap.org/portal/ (checked); https://depmap.org/portal/data_page/ (verification screen).
- **Fetch:** release files are also deposited on Figshare per release (e.g. "DepMap 24Q2 Public"); Bioconductor
  package `depmap` (unverified current version).
- **Helps:** none.

### 9. Sanger Cell Model Passports / GDSC

- **Contains:** cell-line genomics; GDSC1 and GDSC2 drug-sensitivity data.
- **Size:** ~1,000 cell lines (unverified).
- **Access:** OPEN (terms unverified).
- **Note:** https://www.cancerrxgene.org/ now answers **HTTP 410** with a notice that GDSC data have been
  integrated into the Sanger DepMap and are downloadable from Cell Model Passports (checked).
- **URL:** https://cellmodelpassports.sanger.ac.uk/ (checked).
- **Helps:** none.

### 10. TRACERx (Tracking Cancer Evolution through therapy, lung)

- **Contains:** multi-region whole-exome sequencing with phylogenetic (clone) trees, the closest real analogue to
  the phylogeny problems.
- **Size:** TRACERx421: 1,644 tumour regions from 421 patients (Nature 2023, via search).
- **Access:** CTRL — raw and per-patient data in EGA (e.g. EGAS00001002415, TRACERx100 metastatic samples;
  https://ega-archive.org/studies/EGAS00001002415 checked). Figure-reproduction scripts and derived data on Zenodo
  record 7822002, "academic non-commercial use only" (via search; Zenodo answered 403 to scripts today).
  The project site www.tracerx.co.uk redirected to an unrelated host and answered 403 today (unverified).
- **Fetch:** none for agents (controlled).
- **Helps:** none directly; published *figures* of clone trees are fine as motivation for 1-Dollo/perfect
  phylogeny examples.

### 11. European Genome-phenome Archive (EGA)

- **Contains:** controlled raw sequencing for most European cancer evolution studies.
- **Access:** CTRL (per-study data access committee). Study metadata pages are public.
- **URL:** https://ega-archive.org/ (checked).
- **Helps:** none.

### 12. UCSC Xena

- **Contains:** pre-processed matrices from TCGA, PCAWG, GDC, TARGET and others through public hubs.
- **Access:** OPEN.
- **Licence/terms:** inherited from each source (TCGA/ICGC policies).
- **URL:** https://xenabrowser.net/datapages/ (checked).
- **Fetch:** Python `xenaPython` or R `UCSCXenaTools` (unverified versions).
- **Helps:** none.

## Problems × datasets

| Problem id | Relevant datasets | Why (one line) |
| --- | --- | --- |
| `ell-graph-suppressors-moran-bd` | none | A statement about every graph of a family under Bd updating; tissue data has no graph to check. |
| `bd-reducers-of-fixation-exist` | none | Existence of a weighted graph with fixation below the well-mixed value; a construction or proof, not data. |
| `perfect-phylogeny-local-obstructions-four-states` | none directly; #3, #10 (figures) as motivation | Combinatorial bound f(4); real 4-state characters (e.g. copy-number states) can only give toy instances. |
| `eden-fpp-time-constant-z2` | none | Rigorous bounds on an i.i.d. Exp(1) lattice constant; no measurement of tumour growth constrains it. |
| `oncolytic-virotherapy-abernathy-conjecture` | none | Parameters are fixed in the statement (Kim et al. values); data cannot replace the dynamical proof. |
| `persistent-phylogeny-1-dollo-complexity` | #3 (open PCAWG subclonal results), #2/#5 (test matrices) | Benchmark inputs for algorithms only; P vs NP-completeness cannot be settled by instances. |
| `luria-delbruck-dsd-threshold` | none | A monotonicity property of an explicit sequence ψ_γ; pure analysis. |

No dataset in this file can count as evidence for a `certified` or `lean` contribution.
