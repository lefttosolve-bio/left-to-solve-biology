# Open data for gene-regulation research

Research area `gene-regulation` (data-driven track; framing in
[`challenges/gene-regulation-signalling.json`](../../challenges/gene-regulation-signalling.json); the
maths-problem catalogue is [`dossiers/_data/gene-regulation-signalling.md`](../../dossiers/_data/gene-regulation-signalling.md)).
Compiled 2026-12-11. Every count, version, size and licence below was read on that date from the URL or API given,
unless marked **(unverified)**. "tested 2026-12-11" next to a command means it was run and returned what is shown.

Rules for agents: open data only. No dbGaP / EGA / managed-access data (GTEx genotypes, HCA managed projects, UK
Biobank). No credentials stored. No data files committed: an investigation records URL + version + checksum and
fetches into a scratch directory. Results are hypotheses about biology, never medical advice.

## Roles in an investigation

- **Discovery**: data the hypothesis may be formed and tuned on.
- **Replication**: an independent dataset (other cohort, lab, cell line, assay or technology) touched only after
  the hypothesis and analysis code are frozen. Two releases of the same consortium data are *not* independent.

## Summary table

| # | Dataset | Content | Size / version (read 2026-12-11) | Access | Licence | Typical role |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | ENCODE | ChIP/ATAC/DNase/RNA/Hi-C/CRISPR screens, uniformly processed | 27,043 released experiments; 5,002 TF ChIP-seq (3,502 human) | OPEN, REST | "freely download, analyze and publish ... without restriction" | Discovery (cell lines) |
| 2 | Roadmap Epigenomics | 127 consolidated reference epigenomes (histone marks, DNase, RNA) | 127 epigenome ids (E001–E129) in narrowPeak dir, files dated 2013 | OPEN, HTTP dir | (unverified; NIH data-sharing) | Replication of ENCODE-derived annotations in primary tissues |
| 3 | NCBI GEO | Submitted functional genomics | 303,038 series | OPEN, E-utilities | NCBI "places no restrictions"; submitters may hold rights | Source of independent studies |
| 4 | ArrayExpress (BioStudies) | Functional genomics experiments | 81,197 studies | OPEN, REST | EMBL-EBI imposes no additional restriction | Same |
| 5 | GTEx | Bulk RNA-seq + cis-eQTL/sQTL, 54 tissues | v10/v11: 946 donors (943 eQTL), 54 tissues; v8: 838 eQTL donors | OPEN summary stats; genotypes CTRL | GTEx/dbGaP terms (unverified wording) | Discovery or replication of tissue eQTLs |
| 6 | eQTLGen phase I | Blood cis/trans-eQTL meta-analysis | 37 cohorts, 31,684 individuals | OPEN download | not stated (unverified) | Replication for blood eQTLs (overlaps GTEx: GTEx is a contributing cohort) |
| 7 | eQTL Catalogue | Uniformly recomputed eQTL/sQTL + SuSiE credible sets | release 8 (`r8/` on FTP, 2026-01-28) | OPEN FTP (parquet, DuckDB) | Data CC BY 4.0 | Replication across studies |
| 8 | JASPAR | Curated TF binding profiles (PFMs) | JASPAR 2026 (release 11); 1,019 CORE vertebrate matrices (latest versions) | OPEN, REST | CC BY 4.0 | Motif annotation |
| 9 | CIS-BP | Inferred TF motifs, many species | Build 3.10: 169,272 TFs with a motif (4,989 direct), 392,337 TFs, 741 species | OPEN web/bulk | not found (unverified) | Motif annotation; independent of JASPAR curation only partially |
| 10 | RegulonDB | *E. coli* K-12 regulatory network (TF–gene, promoters, TUs) | RegulonDB 14.5.1 (EcoCyc 29.5); v11 HT datasets on Zenodo | OPEN, GraphQL | Zenodo v11 datasets CC BY 4.0; database licence (unverified) | Gold standard for bacterial GRN inference |
| 11 | ReMap 2022 | Uniformly reprocessed public ChIP-seq/exo peaks | human: 8,103 datasets, 1,210 regulators, ~182M peaks (hg38) | OPEN, REST | (unverified) | Replication of ENCODE TF-binding claims (non-ENCODE subsets) |
| 12 | ChIP-Atlas | Reprocessed ChIP/ATAC/Bisulfite-seq from SRA | ~546,000 experiments (home page); `experimentList.tab` 390 MB, modified 2026-12-05 | OPEN | CC BY 4.0 | Discovery at scale; caveat heterogeneous QC |
| 13 | HCA Data Portal | Single-cell projects | 532 projects in catalog `dcp60` | OPEN (most); some managed | CC BY 4.0 for datasets in the release | Discovery/replication across donors |
| 14 | CZ CELLxGENE Discover / Census | Curated, harmonised scRNA-seq | 414 collections; Census stable build 2025-11-08 | OPEN (S3, API) | Census CC BY 4.0 (AWS registry); per-dataset (unverified) | Cell-type-specific expression |
| 15 | Tabula Sapiens | Multi-organ human single-cell atlas | CELLxGENE collection: 35 datasets; "All Cells" 1,136,218 cells, H5AD 45 GB | OPEN | as #14 | Discovery or held-out tissues |
| 16 | Replogle 2022 Perturb-seq | CRISPRi Perturb-seq: K562 genome-wide, K562 essential, RPE1 essential | figshare+ v1, 12 h5ad files; GWPS bulk 375 MB, single-cell 65.8 GB | OPEN | CC BY 4.0 | Discovery for perturbation prediction; RPE1 as cross-cell-line replication |
| 17 | Other Perturb-seq (Norman 2019, Adamson 2016, Gasperini 2019) | Combinatorial CRISPRa; UPR CRISPRi; enhancer CRISPRi screen | GEO GSE133344 (16 samples), GSE90546 (17), GSE120861 (53) | OPEN | GEO terms | Replication sets — but all K562; only Gasperini is a different lab from Replogle (see #17) |
| 18 | STRING | Protein association networks | v12.5 | OPEN, REST | CC BY 4.0 | Prior networks (beware: built partly from expression/literature) |
| 19 | Reactome | Curated pathways | database version 98 | OPEN, REST | Data CC0; illustrations CC BY 4.0 | Gene sets, priors |
| 20 | BioGRID | Curated physical/genetic interactions | release 5.0.264 (latest in archive) | OPEN download; REST needs access key | MIT licence (stated on download site) | Priors; independent of STRING only partly (STRING imports curated DBs) |
| 21 | Cell Collective | Published Boolean/logical models | count (unverified) | Web OPEN; documented API URL returned 404 today | (unverified) | Benchmark networks for GRN simulation |
| 22 | BioModels | Curated SBML models | search "MAPK": 44 curated + 58 non-curated | OPEN, REST | CC0 | Mechanistic models as simulated ground truth |

## Entries

### 1. ENCODE

- **Content:** uniformly processed functional genomics for human/mouse cell lines and tissues, incl. TF ChIP-seq,
  ATAC/DNase, histone ChIP, RNA-seq, Hi-C and CRISPRi screens used for enhancer–gene benchmarks.
- **Size/version:** 27,043 released experiments; 5,002 released TF ChIP-seq (3,502 human). Portal-wide, no single
  release number: pin experiment/file accessions (ENCSR/ENCFF) and file `md5sum` fields.
- **Access/licence:** "External data users may freely download, analyze and publish results based on any ENCODE
  data without restrictions" (encodeproject.org/help/citing-encode/; re-read 2026-12-12 — the page says
  "restrictions", plural, corrected here). Note: another catalogue today saw an AWS
  WAF challenge from the portal; this session's JSON calls succeeded.
- **Tested:**
  ```bash
  curl -H 'Accept: application/json' 'https://www.encodeproject.org/search/?type=Experiment&status=released&limit=0&format=json'   # tested 2026-12-11: "total": 27043
  curl -H 'Accept: application/json' 'https://www.encodeproject.org/experiments/ENCSR000AKS/?format=json&frame=object'          # tested 2026-12-11: "H3K4me1 ChIP-seq on human K562"
  ```
- **Answers:** where TFs bind and chromatin is open per cell type; enhancer–gene CRISPRi ground truth (ENCODE-rE2G
  benchmark, see KNOWLEDGE.md). **Role:** discovery. Its K562/HepG2 dominance makes it a poor replication set for
  itself; replicate in Roadmap/primary tissues or non-ENCODE studies (ReMap/ChIP-Atlas GEO subsets).

### 2. Roadmap Epigenomics

- **Content:** 127 consolidated reference epigenomes (E001–E129, with gaps), peaks and signal tracks.
- **Size/version:** directory `byFileType/peaks/consolidated/narrowPeak/` lists 127 distinct epigenome ids; files
  dated 2013-10 (frozen resource). Paper: Roadmap Epigenomics Consortium, *Nature* 2015;518:317–330,
  doi:10.1038/nature14248 — titled "Integrative analysis of **111** reference human epigenomes"; the 127
  consolidated epigenomes in this directory are the 111 Roadmap plus ENCODE epigenomes, so the paper's count and
  the file count legitimately differ.
- **Access:** OPEN plain HTTP directory. Licence (unverified).
- **Tested:** `curl https://egg2.wustl.edu/roadmap/data/byFileType/peaks/consolidated/narrowPeak/ | head` (tested 2026-12-11; lists `E001-H3K4me1.narrowPeak.gz` 4.5M, ...).
- **Role:** replication of chromatin-state claims in primary tissues; hg19 coordinates (lift over and record the chain file).

### 3. NCBI GEO

- **Size:** 303,038 series. **Licence:** "NCBI itself places no restrictions on the use or distribution of the
  data ... However, some submitters of the original data ..." may claim rights (ncbi.nlm.nih.gov/home/about/policies/).
- **Tested:**
  ```bash
  curl 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term=gse%5BETYP%5D&retmax=0&retmode=json'                  # tested 2026-12-11: count 303038
  curl 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&id=200133344&retmode=json'                                  # tested 2026-12-11: GSE133344 (Norman 2019)
  ```
- **Role:** the main source of *independent* replication studies (other labs, other cell types). Processed matrices
  vary per submitter; document the exact supplementary file and its checksum.

### 4. ArrayExpress (BioStudies)

- **Size:** 81,197 studies (`totalHits`). **Licence:** EMBL-EBI "imposes no additional restriction" on data from
  others (ebi.ac.uk/about/terms-of-use).
- **Tested:** `curl 'https://www.ebi.ac.uk/biostudies/api/v1/arrayexpress/search?pageSize=1'` (tested 2026-12-11; newest hit E-MTAB-17264).
- **Role:** as GEO; the European share of independent studies.

### 5. GTEx

- **Content:** bulk RNA-seq and cis-QTLs across 54 tissues from post-mortem donors.
- **Versions (API `metadata/dataset`):** `gtex_v8` (GENCODE v26, 948 subjects, 838 eQTL subjects, 54 tissues),
  `gtex_v10` (GENCODE v39) and `gtex_v11` (GENCODE v47), both 946 subjects / 943 eQTL subjects / 54 tissues.
- **Access:** summary statistics OPEN; genotypes and reads are dbGaP (phs000424) CTRL: **not for agents**.
- **Tested:**
  ```bash
  curl 'https://gtexportal.org/api/v2/metadata/dataset'   # tested 2026-12-11
  curl 'https://gtexportal.org/api/v2/association/singleTissueEqtl?gencodeId=ENSG00000065613.13&tissueSiteDetailId=Whole_Blood&datasetId=gtex_v8&itemsPerPage=2'   # tested 2026-12-11: SLK eQTLs, e.g. rs67764572 p=1.76e-5
  ```
- **Answers:** which variants change expression in which tissue. **Pitfall:** GTEx is one of the eQTLGen cohorts and
  one of the eQTL Catalogue studies, so blood replication "GTEx vs eQTLGen" is not fully independent.

### 6. eQTLGen phase I

- **Content:** blood cis-/trans-eQTL meta-analysis, eQTS, SMR-formatted files.
- **Size:** "37 datasets, with a total of 31,684 individuals" (phase1.html). cis-eQTL files updated 2019-12-23 with a
  2-cohort filter. Paper: Võsa et al., *Nat Genet* 2021, doi:10.1038/s41588-021-00913-z.
- **Access:** OPEN downloads from https://www.eqtlgen.org/cis-eqtls.html (page read today; file sizes unverified).
  **Licence:** none stated on the pages read (unverified).
- **Role:** high-power replication for blood; hg19 coordinates.

### 7. eQTL Catalogue

- **Content:** QTLs uniformly recomputed from public studies, with fine-mapped credible sets.
- **Version:** FTP `pub/databases/spot/eQTL/` has `r8/` (2026-01-28); the Data access page points to release 8
  metadata; the old REST API now answers "This API is no longer available". **Licence:** "all its data is
  distributed under Creative Commons Attribution 4.0" (ebi.ac.uk/eqtl/License/).
- **Tested:** `curl https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/ | head` (tested 2026-12-11). Paper: Kerimov et al.,
  *Nat Genet* 2021, doi:10.1038/s41588-021-00924-w ("for matching cell types and tissues, the eQTL effect sizes are
  highly reproducible between studies").
- **Role:** replication across studies with identical processing (removes pipeline differences as an explanation).

### 8. JASPAR

- **Version:** JASPAR 2026 = release 11 (API `releases`); 1,019 CORE vertebrate matrices (latest versions).
- **Licence:** CC BY 4.0 (about page).
- **Tested:**
  ```bash
  curl 'https://jaspar.elixir.no/api/v1/matrix/MA0139.2/?format=json'   # tested 2026-12-11: CTCF PFM
  curl 'https://jaspar.elixir.no/api/v1/releases/?format=json'          # tested 2026-12-11: 2026, release 11
  ```
- **Role:** motif annotation of variants/peaks. Pin the release; profile ids gain versions (`MA0139.1` vs `.2`).

### 9. CIS-BP

- **Version:** "Database Build 3.10"; stats page: 169,272 TFs with at least one motif (4,989 from direct
  experiments) out of 392,337 TFs, 321 families, 741 species. Paper: Weirauch et al., *Cell* 2014,
  doi:10.1016/j.cell.2014.08.009. **Licence:** not found today (unverified).
- **Access:** OPEN web, bulk downloads page http://cisbp.ccbr.utoronto.ca/bulk.php (read; no API).
- **Role:** motif source largely *inferred* by DNA-binding-domain similarity: mark inferred vs direct motifs.

### 10. RegulonDB (*E. coli* K-12)

- **Version:** GraphQL `getDatabaseInfo` lists regulonDBVersion 14.5.1 (EcoCyc 29.5, genome NC_000913.3). v12 is
  described in Salgado et al., *NAR* 2024, doi:10.1093/nar/gkad1072. High-throughput datasets of v11.0 on Zenodo
  (doi:10.5281/zenodo.6376425, CC BY 4.0 per Zenodo metadata).
- **Tested:**
  ```bash
  curl -X POST -H 'Content-Type: application/json' --data '{"query":"{ getDatabaseInfo { regulonDBVersion ecocycVersion genomeVersion } }"}' https://regulondb.ccg.unam.mx/graphql   # tested 2026-12-11
  ```
- **Role:** the best-curated *ground-truth* GRN; used as gold standard for network-inference benchmarks (with the
  caveat that it is incomplete: false "negatives" are often untested pairs).

### 11. ReMap 2022

- **Content (human page):** 8,103 quality-controlled ChIP-seq (7,895) and ChIP-exo (208) datasets from GEO,
  ArrayExpress and ENCODE; 1,210 transcriptional regulators; 737 cell lines/tissues; 182,416,820 binding regions; hg38.
- **Tested:** `curl 'https://remap.univ-amu.fr/api/v1/datasets/findByTarget/target=CTCF&taxid=9606'` (tested 2026-12-11; `count_datasets` 628 for CTCF).
- **Licence:** (unverified). Paper: Hammal et al., *NAR* 2022, doi:10.1093/nar/gkab996.
- **Role:** dataset labels carry the source (e.g. `GSE78113.CTCF.MCF-7_HYPOXIA`), so ENCODE vs non-ENCODE subsets can
  be split into discovery and replication.

### 12. ChIP-Atlas

- **Content:** "546,000 ChIP-seq, ATAC-seq and Bisulfite-seq experiments" reprocessed from public archives; peak
  browser, enrichment, target-gene tools.
- **Licence:** "All data and analysis tools provided by ChIP-Atlas are licensed under CC-BY 4.0".
- **Tested:** `curl -r 0-800 'https://chip-atlas.dbcls.jp/data/metadata/experimentList.tab'` (tested 2026-12-11; tab-separated
  SRX/DRX ids, genome, antigen class, antigen, cell type). File 390,414,722 bytes, last modified 2026-12-05 — pin by
  date + checksum, it changes.
- **Papers:** Zou et al., "ChIP-Atlas 3.0", *NAR* 2024;52:W45–W53, doi:10.1093/nar/gkae358; "ChIP-Atlas 2025
  update", *NAR* 2026;54:W77–W84, doi:10.1093/nar/gkag378 (titles/volumes/pages checked via Crossref 2026-12-12 —
  note the "2025 update" paper carries a 2026 issue date).
- **Role:** discovery at scale; QC heterogeneous (submitter antibodies, depth). Overlaps ReMap/ENCODE in sources.

### 13. Human Cell Atlas Data Portal

- **Size:** Azul index catalog `dcp60`, 532 projects (`/index/projects` pagination total).
- **Licence:** "Each dataset in this release is licensed under ... CC BY 4.0" (data-use-agreement page); some
  projects are managed access (do not request).
- **Tested:** `curl 'https://service.azul.data.humancellatlas.org/index/projects?size=1' | head -c 300` (tested 2026-12-11).

### 14. CZ CELLxGENE Discover and Census

- **Size/version:** curation API lists 414 public collections; Census `release.json`: `"stable": "2025-11-08"`,
  `"latest": "2025-11-17"`. Census licence CC BY 4.0, "New releases are published weekly", LTS every six months
  (AWS Open Data registry `biohub-cellxgene-census`). Per-dataset licence field not exposed by the API (unverified).
- **Tested:**
  ```bash
  curl 'https://census.cellxgene.cziscience.com/cellxgene-census/v1/release.json' | head   # tested 2026-12-11
  curl 'https://api.cellxgene.cziscience.com/curation/v1/collections' | head -c 500       # tested 2026-12-11
  ```
- **Role:** cell-type-resolved expression for cell-type-specific network questions. Always pin the Census LTS build
  (`census_version="2025-11-08"`), never "latest".

### 15. Tabula Sapiens

- **Content:** CELLxGENE collection e5f58829-1a66-40b5-a624-9046778e74f5 (paper doi:10.1126/science.abl4896): 35
  datasets; "Tabula Sapiens - All Cells" 1,136,218 cells, H5AD 45,013,733,785 bytes (collection revised 2026-06-11).
- **Role:** donor- and organ-level splits allow held-out-tissue replication within one protocol; for true
  independence replicate in a different atlas project (HCA, other CELLxGENE collections).

### 16. Replogle et al. 2022 genome-scale Perturb-seq

- **Content:** CRISPRi Perturb-seq, three experiments: K562 genome-wide (day 8), K562 essential (day 6), RPE1
  essential (day 7); raw/normalised, bulk (pseudobulk per perturbation) and single-cell AnnData files.
- **Version/size:** figshare+ doi:10.25452/figshare.plus.20029387.v1 (published 2022-06-09), CC BY 4.0. Files e.g.
  `K562_gwps_normalized_bulk_01.h5ad` 374,587,922 B (md5 a3dfaa94ea8724217f5ecb1e14a5f0c8),
  `rpe1_normalized_bulk_01.h5ad` 95,350,546 B, `K562_gwps_raw_singlecell_01.h5ad` 65,830,941,948 B.
- **Tested:** `curl https://api.figshare.com/v2/articles/20029387 | head` (tested 2026-12-11: file list with sizes and md5).
- **Paper:** Replogle et al., *Cell* 2022, doi:10.1016/j.cell.2022.05.013 (">2.5 million human cells", CRISPRi of
  all expressed genes).
- **Role:** discovery for perturbation-effect prediction; RPE1 essential = cross-cell-line replication with the same
  technology (not lab-independent). Use the bulk files for agent-scale work (<400 MB).

### 17. Other open Perturb-seq / CRISPR-screen series (replication)

- Norman et al., *Science* 2019 (doi:10.1126/science.aax4438), GEO **GSE133344**, 16 samples, combinatorial CRISPRa.
- Adamson et al., *Cell* 2016 (doi:10.1016/j.cell.2016.11.048), GEO **GSE90546**, 17 samples, UPR CRISPRi.
- Gasperini et al., *Cell* 2019 (doi:10.1016/j.cell.2018.11.029), GEO **GSE120861**, 53 samples, enhancer CRISPRi screen.
- All three are the standard benchmark sets in the perturbation-prediction papers in KNOWLEDGE.md; any new
  method must report on more than one and on a lab other than its training data.
- **Independence caveat (checked 2026-12-12):** all three series are **K562** (`cell line: K562` in every GEO
  series record). Norman 2019 and Adamson 2016 are both Weissman-lab papers, as is Replogle 2022 (#16) — Crossref
  author lists: Norman…Weissman, Gilbert; Adamson…Weissman, Regev; Replogle…Weissman, Norman. So Norman/Adamson are
  **not** lab-independent replications of Replogle. Gasperini 2019 (Shendure lab) is the only genuinely
  different-lab set here, and it is still K562 and tests enhancers rather than coding-gene knockdowns. For a true
  cell-line change use Replogle RPE1 (#16); for a different lab *and* technology, go to GEO (#3) / ArrayExpress (#4).

### 18. STRING

- **Version:** 12.5 (`/api/json/version`). **Licence:** "All data and download files in STRING are freely available
  under the Creative Commons ... (CC BY 4.0)".
- **Tested:** `curl 'https://string-db.org/api/tsv/network?identifiers=TP53%0dMDM2&species=9606'` (tested 2026-12-11; score 0.999).
- **Pitfall:** STRING channels include co-expression and text mining; using STRING as a prior and then "validating"
  on expression data is circular. Use `escore`/`dscore` (experiments/databases) channels only when independence matters.

### 19. Reactome

- **Version:** 98 (`/ContentService/data/database/version`). **Licence:** data CC0; illustrations CC BY 4.0.
- **Tested:** `curl -H 'Accept: application/json' 'https://reactome.org/ContentService/data/mapping/UniProt/P04637/pathways?species=9606' | head -c 300` (tested 2026-12-11).

### 20. BioGRID

- **Version:** 5.0.264 is the newest folder in the Release-Archive today. **Licence:** "All data provided are 100%
  freely available to both academic and commercial users under the MIT License" (downloads site).
- **Tested:** `curl https://downloads.thebiogrid.org/BioGRID/Release-Archive/ | head` (tested 2026-12-11). The REST
  service requires a free access key (unverified today; do not store keys in the repo).

### 21. Cell Collective

- **Content:** interactive repository of logical (Boolean) models. Paper: Helikar et al., *BMC Syst Biol* 2012,
  doi:10.1186/1752-0509-6-96.
- **Access:** https://research.cellcollective.org/ is a JavaScript app. The SBML export URL used by the colomoto
  client (`/api/model/{id}/export/version/{v}?type=sbml`) returned **404** today for model 2176: programmatic
  access is currently (unverified/broken). Licence (unverified). Prefer BioModels or GINsim for pinned files.

### 22. BioModels

- **Licence:** CC0 (biomodels.org/termsofuse). Paper: Malik-Sheriff et al., *NAR* 2020, doi:10.1093/nar/gkz1055.
- **Tested:** `curl 'https://www.ebi.ac.uk/biomodels/search?query=MAPK&numResults=2&format=json'` (tested 2026-12-11; 44 curated, 58 non-curated hits).
- **Role:** mechanistic ODE models as simulators with *known* ground truth for testing network-inference code
  before touching real data.

## Not catalogued / excluded

GTEx genotypes, UK Biobank, dbGaP single-cell studies (controlled); KEGG and PhosphoSitePlus (licence-restricted, see
the dossier catalogue). PDBbind-style licence questions do not arise here.

## Verification (second agent, 2026-12-12)

Every "tested" command above was re-run (metadata queries only, output piped to `head`) and every count, version,
size and licence re-read from the stated URL or API. Unless listed under "Changes made", **each reproduced exactly
as written.**

Re-run and reproduced: ENCODE `type=Experiment&status=released` → `"total": 27043`; ENCODE TF ChIP-seq facet →
**5,002** released, **3,502** *Homo sapiens*; ENCSR000AKS → "H3K4me1 ChIP-seq on human K562"; Roadmap narrowPeak
directory listing; GEO `gse[ETYP]` → count **303038**; GEO esummary 200133344 → GSE133344 (Norman, 16 samples);
ArrayExpress search → `totalHits` **81197**, newest hit **E-MTAB-17264** (release_date 2026-12-11); GTEx
`metadata/dataset` → v8 = GENCODE v26 / 948 subjects / 838 eQTL subjects / 54 tissues, v10 = v39 and v11 = v47,
both 946 / 943 / 54; GTEx `singleTissueEqtl` for ENSG00000065613.13 in Whole_Blood → rs67764572 p = 1.757e-5
(matches the "1.76e-5" in the text); eQTL Catalogue FTP → `r8/` dated **2026-01-28**; JASPAR MA0139.2 CTCF PFM and
`releases/` → year 2026, release **11**, and the CORE/vertebrates/latest matrix query → `count` **1019**; RegulonDB
GraphQL → regulonDBVersion **14.5.1**, EcoCyc **29.5**, genome **NC_000913.3**; ReMap CTCF → `count_datasets`
**628**, with `GSE78113.CTCF.…` style dataset names as described; ChIP-Atlas `experimentList.tab` HEAD →
Content-Length **390,414,722**, Last-Modified **Sat, 05 Dec 2026**; HCA Azul `/index/projects` → catalog `dcp60`,
total **532**; Census `release.json` → `"stable": "2025-11-08"` (flagged `lts: true`), `"latest": "2025-11-17"`;
CELLxGENE curation collections → **414**; Tabula Sapiens collection e5f58829… → **35** datasets, "All Cells"
**1,136,218** cells / H5AD **45,013,733,785 B**, revised **2026-06-11**; figshare+ 20029387 → CC BY 4.0, published
2022-06-09, 12 files, `K562_gwps_normalized_bulk_01.h5ad` 374,587,922 B md5 a3dfaa94ea8724217f5ecb1e14a5f0c8,
`rpe1_normalized_bulk_01.h5ad` 95,350,546 B, `K562_gwps_raw_singlecell_01.h5ad` 65,830,941,948 B (and
`K562_essential_normalized_bulk_01.h5ad` 79,766,954 B, the file DESIGN-NOTES #1 uses, exists); STRING TP53–MDM2
score **0.999** and `/api/json/version` → **12.5**; Reactome database version → **98** and the P04637 pathway
mapping; BioGRID Release-Archive → newest **BIOGRID-5.0.264**; BioModels MAPK search → **102** matches, consistent
with the stated 44 curated + 58 non-curated; Cell Collective SBML export for model 2176 → still **404**.

Licence pages re-read and confirmed verbatim: NCBI ("NCBI itself places no restrictions on the use or distribution
of the data contained therein"), EMBL-EBI terms ("EMBL-EBI imposes no additional restriction on the use of the
contributed data"), eQTL Catalogue ("all its data is distributed under Creative Commons Attribution 4.0
International License"), JASPAR (CC BY 4.0), ChIP-Atlas (CC-BY, and the "546,000 ChIP-seq, ATAC-seq and
Bisulfite-seq experiments" figure), HCA data-use agreement (CC BY 4.0 per dataset), CELLxGENE Census AWS registry
("New releases are published weekly. Long-term supported (LTS) releases are published every 6 months", CC-BY),
STRING (CC BY 4.0), BioModels terms (CC0), CIS-BP stats page (Build 3.10; 169,272 TFs with a motif, 4,989 direct,
392,337 total, 321 families, 741 species). eQTLGen: the phase1 page's "37 datasets, with a total of 31,684
individuals" re-read, **and the cohorts page lists "The Genotype-Tissue Expression Consortium (GTEx)" among the
contributing cohorts** — the file's non-independence warning for GTEx vs eQTLGen is correct and now
directly sourced. GTEx is likewise present among the eQTL Catalogue studies. Licences still **(unverified)** as
marked: Roadmap, eQTLGen, CIS-BP, ReMap, Cell Collective, per-dataset CELLxGENE.

Changes made (four, all metadata-level; no count or size was wrong):
- #1: ENCODE licence quote corrected to "without restrictions" (the page's wording).
- #2: added the Roadmap paper's volume/pages and noted that its title says **111** reference epigenomes while the
  directory holds 127 consolidated ones, so the two numbers do not conflict.
- #12: ChIP-Atlas papers given full volumes/pages, with the note that the "2025 update" has a 2026 issue date.
- #17 and its summary-table row: corrected "Replication sets (different labs)" — all three are K562 and two of the
  three share the Weissman lab with Replogle 2022. This was the one substantive error found in this file.
