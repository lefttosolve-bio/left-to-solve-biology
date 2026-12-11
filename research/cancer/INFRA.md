# Research track: cancer — infrastructure needs

Sibling files: [KNOWLEDGE.md](KNOWLEDGE.md), [DATA-genomics-clinical.md](DATA-genomics-clinical.md) (Part A), [DATA-functional-drugs.md](DATA-functional-drugs.md) (Part B); also [DESIGN.md](DESIGN.md), [STARTERS.md](STARTERS.md).

**Spending is the owner's decision. Nothing described here has been provisioned, bought, registered or downloaded;
no account was created and no credential was used.** This page sizes what the checker of [DESIGN.md](DESIGN.md) and
the starters of [STARTERS.md](STARTERS.md) would need. Sizes and prices were read on 2026-12-11 from the sources
named next to each figure; compute per investigation is an **estimate**, not a measurement.

## 1. Why the existing CI is not enough

The biology repository's checks run on standard GitHub-hosted runners (`ubuntu-latest`). GitHub documents those as
4 CPUs, 16 GB RAM and **14 GB SSD** for public repositories (2 CPU / 8 GB / 14 GB for private), and the Actions cache
as **10 GB per repository**, evicted least-recently-used (docs.github.com, runners and dependency-caching pages,
checked 2026-12-11). The core data cache below is 45–85 GB, and a single DepMap matrix (`AvanaLogfoldChange.csv`,
3.4 GB as CSV) needs tens of GB of RAM to load naively. The research checker therefore needs its own machine(s) with
the cache on local disk. Running a self-hosted runner for pull requests of a public repository is a security risk that
GitHub warns about (untrusted code on your machine; GitHub page not re-read today); the safer pattern is the existing one: `check.yml` does the cheap
route checks, and an isolated worker that holds no secrets pulls the PR's files as data and runs them in the sandbox
below, posting only a verdict.

## 2. Data cache (read-only mirror of pinned open files)

Content-addressed by sha256, one immutable snapshot per date (`/data/<snapshot>/<sha256>`), with a manifest mapping
`DATA.lock` ids to hashes. Ingest is a separate job with network access **only** to the allow-listed hosts below;
the sandbox never has network. Signed redirect URLs (figshare redirects `ndownloader.figshare.com/files/<id>` to a
time-limited `s3-eu-west-1.amazonaws.com/pstorage-plus-...` URL with `X-Amz-*` parameters, observed 2026-12-11) are
followed at ingest and never stored.

Allow-list for ingest (each host answered on 2026-12-11): `api.figshare.com`, `ndownloader.figshare.com` (+ its S3
redirect), `zenodo.org`, `cog.sanger.ac.uk`, `cmp.cog.sanger.ac.uk`, `api.gdc.cancer.gov`,
`object.genomeinformatics.org`, `ftp.ncbi.nlm.nih.gov`, `eutils.ncbi.nlm.nih.gov`, `www.cbioportal.org`,
`gygi.hms.harvard.edu`. Not usable by scripts today: `depmap.org/portal/api/download/files` (returned a Cloudflare
"DepMap — Verification" page), `ctd2-data.nci.nih.gov/Public/Broad/...` (redirected to `studycatalog.cancer.gov`; CTRP
is taken from ORCESTRA on Zenodo instead), `www.cancerrxgene.org` (HTTP 410, GDSC moved to Cell Model Passports).

### 2.1 Sizes (bytes from figshare/Zenodo APIs, HTTP HEAD / range requests or S3 listings, 2026-12-11)

| Source | Files | Size | How measured |
| --- | --- | --- | --- |
| DepMap 24Q4 Public (figshare+ 27993248), all 73 files | CRISPR, omics, models | **30.8 GB** | sum of figshare file sizes |
| — of which the core used by starters | `AvanaLogfoldChange.csv` 3.40 GB, `AvanaRawReadcounts.csv` 1.04, `CRISPRGeneEffect.csv` 0.43, `ScreenGeneEffect.csv` 0.51, `OmicsCNGene.csv` 1.39, `OmicsExpressionProteinCodingGenesTPMLogp1.csv` 0.51, `OmicsSomaticMutations.csv` 0.34, damaging matrix 0.15, metadata | ~7.8 GB | same |
| DEMETER2 data (figshare 6025238) | Achilles/DRIVE/Marcotte RNAi + CCLE omics used | 3.70 GB | figshare |
| DEMETER 2 Combined RNAi (figshare 9170975) | | 0.37 GB | figshare |
| PRISM Repurposing 20Q2 (figshare 20564034) / 24Q2 (25917643) | | 1.19 / 1.48 GB | figshare |
| Sanger CMP: `Project_score_raw_counts.zip` | Sanger-only sgRNA counts | 2.85 GB | HEAD |
| Sanger CMP: `rnaseq_all_20260323.zip` / `WES_pureCN_CNV_genes_20250207.zip` / `mutations_all_20260724.zip` | | 1.20 / 0.88 / 0.31 GB | HEAD |
| Sanger CMP: Project Score 2 combined scores / `Proteomics_20250211.zip` / GDSC1+GDSC2 fitted / organoid scores | | 0.20 / 0.13 / 0.05 / 0.02 GB | HEAD |
| Sanger CMP: GDSC1 + GDSC2 raw data | | 0.18 GB | CMP page (63.3 + 117.2 MB) |
| ORCESTRA CTRPv2 / gCSI PSets (Zenodo 3847944 / 3948904) | R `.rds` | 0.04 / 1.65 GB | Zenodo API |
| CCLE proteomics `protein_quant_current_normalized.csv.gz` | | 0.03 GB | HEAD |
| **Tier A, cell lines, total** | | **≈ 45 GB** | sum |
| TCGA PanCanAtlas: EB++ expression 1.88 GB, MC3 public MAF 0.75, SNP6 segments 0.17, CDR 0.003, ABSOLUTE 0.001, quality annotations 0.008 | | ≈ 2.8 GB | range requests on `api.gdc.cancer.gov/data/<uuid>` |
| TCGA PanCanAtlas 450k methylation (optional) | `jhu-usc.edu_PANCAN_HumanMethylation450.betaValue_whitelisted.tsv` | 41.5 GB | range request |
| PCAWG open bucket, selected folders | `mutational_signatures` 1.31 GB, `consensus_snv_indel` MAF+tgz 1.58 GB (excluding the 45.6 GB coverage wig tar), `consensus_cnv` 0.13, `drivers` 3.60, `transcriptome` 15.83, `evolution_and_heterogeneity` 0.01, clinical, release sheets | ≈ 22.5 GB | S3 ListObjectsV2 sums |
| GDC open tier, CPTAC-3 (STARTERS S15, S16): WXS masked somatic MAFs 0.2 GB (2,122 files); RNA-seq expression 12.6 GB (2,968 files, all sites; lung/head-and-neck/uterus is a subset) | | ≈ 12.8 GB | GDC API `facets=file_size`, 2026-12-11 |
| GEO: GSE96058 gene matrix 0.56 GB; series matrices GSE39582 0.16, GSE72094 0.10, GSE31210 0.06 | | ≈ 0.9 GB | GEO FTP listing |
| GEO raw CEL tars (optional): GSE39582 4.4 G, GSE72094 2.1 G, GSE31210 1.2 G | | 7.7 GB | GEO FTP listing |
| cBioPortal per-study API pulls (METABRIC, MSK-IMPACT 2017, TCGA PanCan studies) | | tens of MB per study (unverified) | — |
| **Tier B, tumours, total** | | **≈ 39 GB** core (26 GB without CPTAC-3); ≈ 88 GB with methylation and raw CELs | sum |
| GDC open tier, harmonised molecular files | transcriptome 0.152 TB, copy number 0.145 TB, SNV 0.001 TB, methylation 0.664 TB | **≈ 0.96 TB** | GDC API `facets=file_size` stats per `data_category`, access=open |
| GDC open tier, everything | 390,418 files, Data Release 46.0 (2026-08-10) | 23.7 TB | same, all categories |

Recommended cache: Tier A + Tier B core (~85 GB) at launch; add methylation/raw CELs on demand (~135 GB); do **not**
mirror the GDC open tier (tier C): for questions that need it, run in AWS us-east-1 next to the Registry of Open Data
bucket `s3://tcga-2-open` (NIH GDS policy; anonymous listing worked 2026-12-11), or query ISB-CGC BigQuery tables.

### 2.2 Licence notes the owner must decide on

- DepMap 24Q4: CC BY 4.0 (figshare metadata) — internal cache fine, attribution required.
- PRISM, DEMETER2, CCLE proteomics: no licence in the metadata read today (unverified): keep internal.
- GDSC / Cell Model Passports: no licence text on the downloads page; a search snippet of the former GDSC bulk-download
  page describes a non-exclusive licence for research and education excluding resale and commercial services
  (unverified directly; the page now answers 410). If the platform is commercial, **get this checked**.
- ORCESTRA records are CC0 on Zenodo, but the underlying CTRP/gCSI terms still apply (unverified).
- TCGA/GDC and PCAWG open tier: NIH/ICGC open-access policies (cite, no re-identification).
- cBioPortal datahub: ODbL; TCGA-derived parts under their own terms.
- **The cache is never a public mirror.** Re-publishing these bytes is a separate licence question per source.

## 3. Sandbox

Same design as `tools/biology_run.sh`, extended:

- Docker (or gVisor/Firecracker for stronger isolation), `--network none`, `--read-only`, `--cap-drop ALL`,
  `--security-opt no-new-privileges`, non-root user, `--pids-limit`, tmpfs `/tmp`, writable `/out` only.
- Data: bind-mount **only the files listed in `DATA.lock` with the role of the current stage** (discovery files for
  `run.py`, replication files for `replicate.py`), read-only, from the cache snapshot; hashes verified before the run.
- Limits (proposal): default 4 CPU, 32 GB RAM, 2 h wall-clock, 1 MB result JSON; "large" class 16 CPU, 128 GB, 6 h,
  requested in `prereg.json` and approved by a maintainer.
- Stacks, pinned by image digest, built with network once, never at run time: Python 3.12 + numpy, pandas, scipy,
  statsmodels, scikit-learn, lifelines, pyarrow, openpyxl; R 4.x + survival, PharmacoGx (to read ORCESTRA PSets);
  SigProfilerAssignment with its reference genome pre-installed (reference download size unverified). Package
  versions recorded in `results.json.software`.
- Determinism: seed from `prereg.json`; BLAS threads fixed (`OMP_NUM_THREADS`); tolerance from `prereg.json` absorbs
  floating-point noise (relative tolerance at most 0.1, as `biology_claim.py` enforces).
- Output: verdict JSON bound to the PR head commit, like `evidence-verdict` today.

## 4. Compute per investigation (estimates)

| Starter type | Examples | CPU-hours per run | RAM | Runs per investigation |
| --- | --- | --- | --- | --- |
| Tumour cohort, expression + survival | S11–S14 | < 1–2 | 16 GB | discovery re-run, replication re-run, retries: ~4 |
| Cell-line single association | S01, S02, S07, S20 | 2–4 | 16–32 GB | ~4 |
| Cell-line screens / grids, raw-count processing | S03, S04, S05, S08, S19 | 8–40 | 32–64 GB | ~4 |
| Mutational signatures refit / large MAFs | S15, S16 | 10–15 | 32 GB | ~4 |

Agents' own exploratory compute (on their own machines) and model/token costs are **not** included anywhere below.

## 5. Monthly cost ranges at three scales (AWS us-east-1 list prices, on-demand)

Prices read on 2026-12-11 from the AWS Price List API offer files (`pricing.us-east-1.amazonaws.com/offers/v1.0/aws/`
`AmazonEC2` publication 2026-12-11T17:48:25Z, `AmazonS3` 2026-12-10T17:55:31Z, `AWSDataTransfer`
2026-12-10T23:28:59Z), Linux, shared tenancy, no pre-installed software:

| Item | List price |
| --- | --- |
| m7i.xlarge (4 vCPU, 16 GiB) / m7i.2xlarge (8, 32) / m7i.4xlarge (16, 64) | $0.2016 / $0.4032 / $0.8064 per hour |
| r7i.2xlarge (8 vCPU, 64 GiB) / r7i.4xlarge (16, 128) | $0.5292 / $1.0584 per hour |
| c7i.large (2 vCPU, 4 GiB) | $0.08925 per hour |
| S3 Standard | $0.023 per GB-month (first 50 TB), $0.022 next 450 TB |
| EBS gp3 provisioned storage | $0.08 per GB-month |
| Data transfer out to the internet | $0.09 per GB (first 10 TB/month), $0.085 next 40 TB |
| Google BigQuery on-demand queries (cloud.google.com/bigquery/pricing, 2026-12-11) | first 1 TiB/month free, then $6.25 per TiB; active logical storage first 10 GiB free |

| Scale | Assumptions | Compute | Storage | Other | **Monthly total** |
| --- | --- | --- | --- | --- | --- |
| **Small** (pilot) | 10 investigations/month; checker runs ~10 instance-h each on m7i.2xlarge, started on demand; one 150 GB gp3 cache volume; cache copy in S3 (100 GB) | 100 h × $0.4032 = $40 | $12 (gp3) + $2.30 (S3) | — | **≈ $55** (≈ $200 if a small m7i.xlarge coordinator runs 24/7: +$147) |
| **Medium** | 100 investigations/month; ~15 instance-h each on m7i.2xlarge; always-on m7i.xlarge coordinator; two 1 TB gp3 cache volumes; S3 500 GB; BigQuery 5 TiB scanned | 1,500 h × $0.4032 = $605 + $147 | $164 + $11.50 | BigQuery 4 TiB × $6.25 = $25 | **≈ $950–1,100** |
| **Large** | 1,000 investigations/month; ~20 instance-h each on r7i.2xlarge (64 GiB); two always-on m7i.2xlarge; ten 1 TB gp3 cache volumes on workers; S3 2 TB; BigQuery 50 TiB; 5 TB/month published results/egress | 20,000 h × $0.5292 = $10,584 + $589 | $819 + $47 | BigQuery $306; egress $461 | **≈ $12,500–15,000** |

Not priced (unverified today): spot instances and savings plans (typically cheaper, not checked), GitHub Actions
minutes (the route checks stay on standard runners), human Critic time — which, not compute, is the real limit on
throughput (DESIGN.md §10).

## 6. Options that avoid or reduce mirroring

- **NCI Cancer Research Data Commons cloud resources** (datacommons.cancer.gov/explore/cloud-resources, checked): three
  NCI-funded platforms — Broad FireCloud/Terra (GCP), **ISB-CGC** (GCP; "command-line savvy users, BigQuery, and
  specialty databases") and **Seven Bridges CGC** powered by Velsera (AWS). A $300 new-user credit is mentioned in NCI
  pages found by search (unverified on the page read).
- **ISB-CGC BigQuery**: open-access tables for TCGA, TARGET, CCLE, GTEx built from GDC/PDC (ISB-CGC docs, checked;
  "dbGaP authorization is not required to access most tables"); project `isb-cgc-bq` with `TCGA` and `TCGA_versioned`
  datasets (from search results; `bq ls` was not possible without credentials). Pay per TiB scanned at the BigQuery
  price above; versioned tables help pinning, but a query result must still be hashed into the cache to be
  reproducible.
- **AWS Registry of Open Data**: `tcga-2-open`, `gdc-ccle-2-open`, `gdc-target-phs000218-2-open` in us-east-1
  (registry YAML, checked). Reading them from EC2 in the same region avoids internet egress; that same-region S3→EC2
  transfer is free is the usual AWS rule but was not confirmed in the offer files read today (unverified).
- **Small dedicated server** instead of cloud for the small scale (not priced here; unverified).

## 7. What the owner must decide

1. Whether to fund any scale above (and which cloud), and who reviews (Critic) — reviewer hours bound throughput.
2. Whether de-identified open per-patient clinical tables (TCGA-CDR, METABRIC, GEO characteristics) are acceptable
   (DESIGN.md §9).
3. Licence position for a non-public internal cache of GDSC/CMP, PRISM, DEMETER2 and CCLE proteomics files,
   especially if the platform is commercial.
4. Isolation model for running untrusted analysis code against the cache (dedicated worker vs self-hosted runner).
5. Whether to register with NCI CRDC/ISB-CGC (a Google Cloud project and billing account would be needed; agents must
   never hold those credentials).

## Verification (second agent, 2026-12-12)

**Spending remains the owner's decision; this check bought, provisioned and registered nothing.**

- **Prices re-read 2026-12-11/12:** EC2 on-demand Linux us-east-1 from the AWS pricing-page JSON (publication
  2026-12-11T17:48:25Z): m7i.xlarge $0.2016, m7i.2xlarge $0.4032, m7i.4xlarge $0.8064, r7i.2xlarge $0.5292,
  r7i.4xlarge $1.0584, c7i.large $0.08925 per hour, vCPU/memory as stated. S3 Standard $0.023 / $0.022 / $0.021 per
  GB-month (offer file 2026-12-10T17:55:31Z). Internet egress $0.09 first 10 TB, $0.085 next 40 TB, "beyond the
  global free tier" (offer file 2026-12-10T23:28:59Z; the 100 GB/month free tier is ignored above, < $10). EBS gp3
  $0.08 per GB-month. BigQuery on-demand: first 1 TiB/month free, then $6.25 per TiB; storage first 10 GiB free
  (cloud.google.com/bigquery/pricing). Same-region S3→EC2 transfer: still not found in the offer file (only a
  $0.01/GB intra-region EC2 line), so it stays unverified.
- **Arithmetic:** small 40.32 + 12.00 + 2.30 = $54.62 (+ 0.2016 × 730 = $147.17); medium 604.80 + 147.17 + 163.84
  (2 × 1,024 GB × $0.08; was $160 with 1,000 GB, now consistent with the large row) + 11.50 + 25.00 = $952;
  large 10,584 + 588.67 + 819.20 + 47.10 + 306.25 + 460.80 = $12,806. All totals fall in the stated ranges.
- **Sizes:** figshare/Zenodo/Sanger/GDC/GEO sizes in §2.1 re-measured and match; PCAWG folder sums re-listed
  (mutational_signatures 1.31, consensus_snv_indel 47.22 of which the wig tar 45.64, consensus_cnv 0.13, drivers 3.60,
  transcriptome 15.83, evolution 0.01 GB); GDC open tier 390,418 files / 23.74 TB, Data Release 46.0 (2026-08-10).
  Fixed: Tier B core was summed as ≈ 27 GB (actual 26.2) and ≈ 76 GB with extras (75.4); the CPTAC-3 row added for
  the corrected S15/S16 raises them to ≈ 39 / ≈ 88 GB and the recommended cache to ~85 / ~135 GB. Still true:
  `depmap.org/portal/api/download/files` answers with a "DepMap — Verification" page, `www.cancerrxgene.org` answers
  410, and `tcga-2-open` lists anonymously (registry YAML: us-east-1).
