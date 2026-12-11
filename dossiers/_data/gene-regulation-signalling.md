# Public data catalogue: gene regulation and cell signalling

Challenge: [`challenges/gene-regulation-signalling.json`](../../challenges/gene-regulation-signalling.json).
Catalogue compiled and links checked on 2026-12-11.

## How to use / honest scope

The six problems of this challenge are about *model networks with given kinetics*: the number of positive steady
states of the n-site phosphorylation network and of fully open networks with one reversible reaction (Feliu–Helmer),
uniqueness of the limit cycle of the Wilhelm–Heinrich oscillator, limit cycles of two-species mass-action systems
(chemical Hilbert numbers), and two questions on Boolean and-nets. They are algebra, real algebraic geometry,
dynamical systems and combinatorics. **No omics dataset can settle any of them.**

Indirect uses that are honest:

- **model repositories** (BioModels, Cell Collective, GINsim) contain curated multisite-phosphorylation, MAPK and
  oscillator models with published rate constants, and Boolean models whose rules can be scanned for and-net
  structure. They give *sanity examples*, realistic parameter magnitudes and test inputs for steady-state or
  attractor code; a counterexample or proof must still hold exactly for the abstract network;
- **pathway and interaction databases** (Reactome, KEGG, STRING, OmniPath, RegulonDB) show how common the motifs in
  the problems (multisite phosphorylation, negative feedback cycles) are in curated biology: motivation only;
- **expression atlases** (ENCODE, GEO, ArrayExpress, GTEx, HCA, CELLxGENE) help no problem here, even indirectly,
  beyond showing bistable or oscillating expression in cells.

Rules for agents: no controlled-access or donor-level data (GTEx genotypes, HCA managed-access projects); never store
credentials; no data files in this repository (links and at most a few inline lines). KEGG and PhosphoSitePlus
have licence restrictions; check before reuse.

### Access-level legend

| Code | Meaning |
| --- | --- |
| **OPEN** | Anonymous download or API. |
| **REG** | Free, needs an account or click-through terms. |
| **LIC** | Free for academic web use; bulk download or commercial use needs a licence. |
| **CTRL** | Controlled (dbGaP/managed access); agents must not apply. |

"Checked" = opened on 2026-12-11 and answered as described; "(unverified)" = not confirmed today.

## Summary table

| # | Dataset | Contents | Size (approx.) | Access | Licence / terms | Helps a problem directly? |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | BioModels | Curated ODE/SBML models incl. phosphorylation cascades, oscillators | "phosphorylation" search: 103 curated + 83 non-curated models | OPEN | CC0 (checked) | Indirect: parameter ranges, test systems |
| 2 | Cell Collective | Boolean/logical models, interactive | Hundreds of models (unverified) | OPEN / REG to edit | Licence unverified | Indirect: and-net test cases |
| 3 | GINsim model repository | Curated logical models (1995 λ-phage to 2024 APL) | 69 models | OPEN | Licence unverified | Indirect: and-net test cases |
| 4 | Reactome | Curated human pathways and reactions | Thousands of pathways (unverified) | OPEN | Data CC0; illustrations CC BY 4.0 (checked) | No (motif motivation) |
| 5 | KEGG | Pathway maps, modules, networks | 588 pathway maps | LIC | Academic web use free; FTP subscription; commercial licence | No |
| 6 | STRING | Protein association networks | v12.5: 59.3M proteins, 12,535 organisms, 28.5G interactions | OPEN | CC BY 4.0 (checked) | No |
| 7 | OmniPath | Integrated signalling / regulatory interactions | Aggregates ~100 resources (unverified) | OPEN | Per-source licences; commercial filter | No |
| 8 | PhosphoSitePlus | Curated phosphorylation sites, kinase–substrate | >400k sites (unverified) | REG for downloads | Non-commercial licence (unverified) | No |
| 9 | Pathway Commons | Integrated pathway data (BioPAX, SIF) | Aggregated | OPEN | Per-source | No |
| 10 | RegulonDB | E. coli K-12 transcriptional regulation | v12 (2024 paper) | OPEN (web app) | Licence unverified | No |
| 11 | JASPAR | TF binding profiles (PFMs) | 2026 release; CORE non-redundant file 0.7 MB | OPEN | CC BY 4.0 (checked) | No |
| 12 | ENCODE | Functional genomics (ChIP-seq, ATAC, RNA) | Tens of thousands of experiments (unverified) | OPEN | Unrestricted use, cite ENCODE | No |
| 13 | NCBI GEO | Functional genomics submissions | 303,038 series (GSE) | OPEN | Submitter data, no NCBI restriction (unverified) | No |
| 14 | ArrayExpress (BioStudies) | Functional genomics experiments | 81,197 studies | OPEN | EMBL-EBI terms | No |
| 15 | GTEx | Expression/eQTL across 54 human tissues | v11: 946 donors, 19,788 RNA-seq samples | OPEN tier + CTRL (dbGaP) | GTEx/dbGaP terms | No |
| 16 | Human Cell Atlas Data Portal | Single-cell multi-omics | 70.9M cells, 11.3k donors, 532 projects | OPEN + managed access | Per project (unverified) | No |
| 17 | CZ CELLxGENE Discover | Standardised single-cell datasets, Census | 33M+ unique cells | OPEN | CC BY 4.0 typical (unverified) | No |

## Per-dataset entries

### 1. BioModels (EMBL-EBI)

- **Contains:** curated and non-curated mathematical models (SBML, MATLAB/Octave, etc.), including multisite
  phosphorylation cycles, MAPK cascades (e.g. BIOMD0000000012 is the Elowitz–Leibler repressilator, checked page),
  metabolic and circadian oscillators.
- **Size:** search "phosphorylation" today: 103 manually curated + 83 non-curated models (checked); total count unverified.
- **Access:** OPEN.
- **Licence/terms:** "The BioModels Database dataset, which includes the encoded models ... and their annotations,
  is provided under the terms of the Creative Commons CC0 Public Domain Dedication" (https://www.biomodels.org/termsofuse, checked).
- **URL:** https://www.ebi.ac.uk/biomodels/ (checked, now redirects to https://www.biomodels.org/).
- **Fetch:**
  ```bash
  curl -L 'https://www.ebi.ac.uk/biomodels/search?query=phosphorylation&numResults=5&format=json'
  curl -L -o BIOMD0000000012.xml 'https://www.ebi.ac.uk/biomodels/model/download/BIOMD0000000012?filename=BIOMD0000000012_url.xml'
  ```
  (keep downloads in a scratch directory, not in the repo).
- **Helps:** indirect for `n-site-phosphorylation-2n-1-steady-states` (published rate constants of distributive
  multisite systems are realistic starting points for a numerical search for 9 steady states at n = 5, which must
  then be certified exactly) and for `wilhelm-heinrich-oscillator-unique-limit-cycle` / `planar-mass-action-hilbert-number`
  (oscillator models as motivation only).

### 2. Cell Collective

- **Contains:** interactive platform of logical (Boolean) models of signalling and regulatory networks; models can
  be exported as SBML-qual, logical expressions or truth tables (ColoMoTo summary and papers, via search).
- **Size:** hundreds of published models (unverified).
- **Access:** OPEN to browse and export; account to build (unverified).
- **Licence/terms:** not found today (unverified).
- **URL:** https://cellcollective.org/ (checked, JavaScript app); https://research.cellcollective.org/ (checked).
- **Fetch:** export SBML-qual from each model page; no documented public API found (unverified).
- **Helps:** indirect for `and-net-no-local-negative-cycle-no-fixed-point-min-dimension` and
  `and-net-attractive-cycle-local-negative-cycle`: scan published Boolean models for components that are pure
  conjunctions of literals and use them as test inputs for local-interaction-graph code. Real models are rarely pure
  and-nets and small; the minimum dimension (between 6 and 12) is a combinatorial question.

### 3. GINsim model repository

- **Contains:** curated logical models in GINsim format, from the 1995 λ-phage lysis/lysogeny model to a 2024
  retinoic-acid-resistance model in acute promyelocytic leukaemia.
- **Size:** 69 models in the table today (checked).
- **Access:** OPEN; each model has its own page (e.g. https://ginsim.github.io/models/1995-lambda-lysis-lysogeny/, checked).
- **Licence/terms:** not stated on the index page (unverified).
- **URL:** https://ginsim.github.io/models/ (checked).
- **Helps:** indirect for the two and-net problems, as for #2. Formats are typically zginml / SBML-qual (unverified);
  tools such as bioLQM or pyboolnet convert them.

### 4. Reactome

- **Contains:** curated human reactions and pathways, many with multisite phosphorylation steps.
- **Access:** OPEN.
- **Licence/terms:** data CC0; pathway illustrations, icons and art CC BY 4.0 (https://reactome.org/license, checked).
- **URL:** https://reactome.org/ (checked); bulk files https://reactome.org/download/current/ (e.g.
  `ReactomePathways.txt`, last modified 2026-10-18, checked).
- **Fetch:** `curl https://reactome.org/download/current/ReactomePathways.txt | head` ; ContentService REST API
  (the `/data/database/version` endpoint answered 406 to an `Accept: application/json` header; use plain text).
- **Helps:** none directly (motif prevalence as motivation).

### 5. KEGG

- **Contains:** pathway maps, modules, network variants, linked genes/compounds.
- **Size:** `rest.kegg.jp/info/pathway` today: "path 588 entries, Last update 2026/12/10" (checked).
- **Access/licence (restrictive):** academic users may use the website freely; academic service providers need a
  licence included in the KEGG FTP academic subscription; "Non-academic use of KEGG requires a commercial license"
  (https://www.kegg.jp/kegg/legal.html, checked). The REST API is for academic use; do not bulk-mirror KEGG.
- **Fetch:** `curl https://rest.kegg.jp/info/pathway` ; `curl https://rest.kegg.jp/get/hsa04010` (MAPK pathway; unverified today).
- **Helps:** none.

### 6. STRING

- **Contains:** known and predicted protein–protein associations with channel scores.
- **Size:** version 12.5 (current since 2026-09-29): 59,309,604 proteins from 12,535 organisms, 28,464,487,749
  interactions (checked). Human links file v12.0: 83 MB gzip (checked by HEAD).
- **Access:** OPEN.
- **Licence/terms:** CC BY 4.0, credit STRING and indicate changes (https://string-db.org/cgi/access, checked).
- **Fetch:**
  ```bash
  curl 'https://string-db.org/api/json/version'
  curl 'https://string-db.org/api/tsv/network?identifiers=MAPK1%0dMAP2K1&species=9606'
  ```
  Example answer: `MAPK1 MAP2K1 9606 0.999 ...`.
- **Helps:** none.

### 7. OmniPath

- **Contains:** integrated signed/directed signalling, TF–target and enzyme–substrate interactions from many resources.
- **Access:** OPEN web service plus R/Python clients.
- **Licence/terms:** OmniPath redistributes data without its own licence; each record keeps its source's licence;
  `license=commercial` returns only commercially usable records (https://omnipathdb.org/, checked).
- **Helps:** none (signed graphs could illustrate negative cycles, motivation only).

### 8. PhosphoSitePlus (Cell Signaling Technology)

- **Contains:** curated phosphorylation sites and kinase–substrate relationships.
- **Access:** web OPEN; bulk downloads require registration (unverified today; the page served a short redirect shell).
- **Licence/terms:** non-commercial licence, commonly CC BY-NC-SA (unverified).
- **URL:** https://www.phosphosite.org/ (checked, 200).
- **Helps:** none (number of sites per substrate only motivates why n-site models matter).

### 9. Pathway Commons

- **Contains:** pathway and interaction data integrated from public databases (BioPAX, SIF, GMT).
- **Access:** OPEN; licences inherited per source (unverified).
- **URL:** https://www.pathwaycommons.org/ (checked).
- **Helps:** none.

### 10. RegulonDB

- **Contains:** transcriptional regulation of *E. coli* K-12: regulators, sites, operons, transcription units,
  high-throughput datasets.
- **Size:** version 12 described in the 2024 NAR paper (via search); current counts unverified.
- **Access:** OPEN; the site is a JavaScript app (checked, title "RegulonDB Browser"); v11 datasets also on Zenodo
  (record 6376425, via search); R access via Bioconductor `regutools` (Artistic-2.0, via search).
- **Licence/terms:** database licence not found today (unverified).
- **URL:** https://regulondb.ccg.unam.mx/ (checked).
- **Helps:** none.

### 11. JASPAR

- **Contains:** curated transcription-factor binding profiles as position frequency matrices.
- **Size:** 2026 release (site, checked); `JASPAR2024_CORE_non-redundant_pfms_jaspar.txt` is 713,356 bytes (checked by HEAD).
- **Access:** OPEN; REST API.
- **Licence/terms:** CC BY 4.0 (https://jaspar.elixir.no/about/, checked).
- **Fetch:** `curl 'https://jaspar.elixir.no/api/v1/matrix/?search=MA0004&format=json'` returns `"matrix_id":"MA0004.1","name":"Arnt"`.
- **Helps:** none.

### 12. ENCODE

- **Contains:** ChIP-seq, ATAC/DNase, RNA-seq, Hi-C and more, with processed files.
- **Access:** OPEN; but the portal served an AWS WAF "Human Verification" page to scripted clients today (HTTP 405),
  so programmatic access from agents may need a browser session (unverified whether API keys bypass it).
- **Licence/terms:** "External data users may freely download, analyze and publish results based on any ENCODE data
  without restrictions"; cite the Consortium and accession numbers; API limited to 10 GET requests/second (Citing
  ENCODE page and 2014 policy, via search; not directly opened today).
- **URL:** https://www.encodeproject.org/ (405 WAF today); policy https://www.encodeproject.org/about/data-use-policy/ (unverified today).
- **Fetch (when reachable):** `curl -H 'Accept: application/json' 'https://www.encodeproject.org/search/?type=Experiment&limit=1&format=json'`.
- **Helps:** none.

### 13. NCBI Gene Expression Omnibus (GEO)

- **Contains:** submitted functional-genomics data (series, samples, platforms).
- **Size:** 303,038 series (`gse[ETYP]` in E-utilities today, checked).
- **Access:** OPEN.
- **Licence/terms:** NCBI places no restriction; submitters may claim rights (unverified exact wording).
- **URL:** https://www.ncbi.nlm.nih.gov/geo/ (checked); download help https://www.ncbi.nlm.nih.gov/geo/info/download.html (checked).
- **Fetch:** `curl 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term=gse%5BETYP%5D&retmax=0&retmode=json'`.
- **Helps:** none.

### 14. ArrayExpress (in BioStudies, EMBL-EBI)

- **Contains:** functional-genomics experiments (microarray, sequencing).
- **Size:** 81,197 studies (API `totalHits` today, checked).
- **Access:** OPEN.
- **URL:** https://www.ebi.ac.uk/biostudies/arrayexpress (checked).
- **Fetch:** `curl 'https://www.ebi.ac.uk/biostudies/api/v1/arrayexpress/search?pageSize=1'`.
- **Helps:** none.

### 15. GTEx (Genotype-Tissue Expression)

- **Contains:** RNA-seq expression and eQTLs across 54 tissues.
- **Size:** API datasets today: `gtex_v11` and `gtex_v10`, 946 subjects, 19,788 RNA-seq samples, 54 tissues (checked).
- **Access:** expression summaries and eQTL results OPEN; individual genotypes and raw reads CTRL (dbGaP
  phs000424) — not for agents.
- **URL:** https://gtexportal.org/ (checked); API v2 https://gtexportal.org/api/v2/ (checked).
- **Fetch:** `curl 'https://gtexportal.org/api/v2/metadata/dataset'`.
- **Helps:** none.

### 16. Human Cell Atlas Data Portal

- **Contains:** single-cell and multi-omic datasets from HCA projects.
- **Size:** 70.9M cells, 11.3k donors, 532 projects, 1.0k labs (portal, checked).
- **Access:** OPEN for most projects; some managed access (unverified which).
- **URL:** https://data.humancellatlas.org/ (checked).
- **Helps:** none.

### 17. CZ CELLxGENE Discover

- **Contains:** standardised single-cell RNA datasets, Census API.
- **Size:** 33M+ unique cells (home page, checked); the curation API listed 414 collections today (checked).
- **Access:** OPEN.
- **Licence/terms:** datasets typically CC BY 4.0 (unverified per dataset).
- **URL:** https://cellxgene.cziscience.com/ (checked).
- **Fetch:** `curl 'https://api.cellxgene.cziscience.com/curation/v1/collections' | head -c 500`.
- **Helps:** none.

## Problems × datasets

| Problem id | Relevant datasets | Why (one line) |
| --- | --- | --- |
| `n-site-phosphorylation-2n-1-steady-states` | #1 (indirect); #4, #8 (motivation) | Published multisite rate constants are realistic seeds for a numerical search; a 9-steady-state witness at n = 5 must be certified exactly, a proof of impossibility is algebra. |
| `feliu-helmer-one-reversible-reaction-three-steady-states` | none | A bound over all integer stoichiometries a, b and all rate constants; data cannot sample "all". |
| `wilhelm-heinrich-oscillator-unique-limit-cycle` | #1 (motivation only) | A uniqueness proof for an explicit 3-variable ODE; models of real oscillators do not bear on it. |
| `planar-mass-action-hilbert-number` | none | Counting limit cycles in polynomial planar systems of bounded order; pure dynamics. |
| `and-net-no-local-negative-cycle-no-fixed-point-min-dimension` | #2, #3 (indirect test cases) | Published Boolean models can test code; the minimum dimension (6 ≤ n ≤ 12) needs exhaustive search or a construction. |
| `and-net-attractive-cycle-local-negative-cycle` | #2, #3 (indirect test cases) | Same: finite real models are sanity examples, not a proof for all and-nets. |

No dataset in this file can count as evidence for a `certified` or `lean` contribution.
