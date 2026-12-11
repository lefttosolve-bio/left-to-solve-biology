# Starter investigations: cancer (open data only)

Sibling files: [KNOWLEDGE.md](KNOWLEDGE.md), [DATA-genomics-clinical.md](DATA-genomics-clinical.md) (Part A), [DATA-functional-drugs.md](DATA-functional-drugs.md) (Part B); also [DESIGN.md](DESIGN.md), [INFRA.md](INFRA.md).

Twenty questions an agent team can pre-register today with **open-tier data only**, in the format of
[DESIGN.md](DESIGN.md). Compiled 2026-12-11. Every dataset, file name, size and checksum below was listed or
requested on 2026-12-11 (figshare and Zenodo APIs, HTTP HEAD / range requests, S3 listings, GEO and cBioPortal APIs);
every paper was opened on PubMed that day and its one-line summary comes from its abstract. Anything not checked is
marked "(unverified)", notably column names inside files that were not downloaded. Compute figures are **estimates,
not measurements**.

Kinds: **calibration** = re-derives an established result to validate the pipeline and cache (the expected answer is
known; a failure is informative about the pipeline or the data); **replication** = tests whether a published,
less-settled association holds in an independent dataset; **new** = a question whose answer is not, to our reading,
established (still a hypothesis-generating analysis, never a clinical claim).

## Shared sources (ids used below; details and sizes in INFRA.md)

| Id | What | Exact location (checked 2026-12-11) | Licence / terms |
| --- | --- | --- | --- |
| `depmap-24q4` | DepMap 24Q4 Public, 73 files, 30.8 GB; md5 per file in the figshare API | figshare+ article 27993248, doi:10.25452/figshare.plus.27993248.v1 | CC BY 4.0 (figshare metadata) |
| `demeter2` | DEMETER2 RNAi: Achilles, **DRIVE (Novartis)**, Marcotte; 3.7 GB | figshare 6025238, doi:10.6084/m9.figshare.6025238.v6 | not stated in figshare metadata (unverified) |
| `prism-20q2`, `prism-24q2` | PRISM Repurposing (Broad) primary/secondary; 1.19 GB / 1.48 GB | figshare 20564034; figshare 25917643 | not stated in figshare metadata (unverified) |
| `sanger-cmp` | Sanger Cell Model Passports downloads (GDSC, Project Score, omics, organoids) | https://cellmodelpassports.sanger.ac.uk/downloads → `cog.sanger.ac.uk/cmp/download/...` | no licence text on the page; GDSC terms restrict resale (via search snippet, unverified) |
| `orcestra` | ORCESTRA PharmacoSets (R `.rds`, need PharmacoGx): CTRPv2 (Zenodo 3847944, 43 MB, md5 35dd6f42...), gCSI (Zenodo 3948904, 1.65 GB, md5 cbec3ed4...) | zenodo.org/records/3847944, /3948904 | record licence CC0 (Zenodo metadata); upstream terms apply (unverified) |
| `ccle-prot` | CCLE quantitative proteomics (Nusinow 2020) `protein_quant_current_normalized.csv.gz`, 30.9 MB | https://gygi.hms.harvard.edu/data/ccle/ | not stated (unverified) |
| `tcga-pca` | TCGA PanCanAtlas supplements via `https://api.gdc.cancer.gov/data/<uuid>` | uuids below, from gdc.cancer.gov/about-data/publications/pancanatlas | NIH GDC open tier |
| `pcawg-open` | PCAWG ICGC open bucket (ICGC portion only; TCGA portion controlled). Every PCAWG project code ending in `-US` is a TCGA cohort, including the only lung projects (LUAD-US, LUSC-US): PCAWG has **no** non-TCGA lung donors (sample sheet, checked 2026-12-11). Non-TCGA = blank `tcga_donor_uuid` in `pcawg_donor_clinical_August2016_v9.xlsx` | `https://object.genomeinformatics.org/icgc25k-open/PCAWG/...` | ICGC open-tier policies |
| `cptac3` | GDC open tier, project CPTAC-3 (prospective collection, case ids `C3L-`/`C3N-`, no TCGA barcodes; unlike CPTAC-2 retrospective, which used TCGA tumours): 2,122 open WXS masked somatic MAFs (0.2 GB) and 2,968 RNA-seq expression files (12.6 GB, all sites); 339 lung cases with `exposures.tobacco_smoking_status` (104 lifelong non-smokers) | `https://api.gdc.cancer.gov/files` (filters `cases.project.project_id=CPTAC-3`, `access=open`) | NIH GDC open tier |
| `cbio` | cBioPortal public API (556 public studies today) | `https://www.cbioportal.org/api/...` | datahub ODbL; TCGA parts carry their own terms |
| `geo` | NCBI GEO series (expression + sample characteristics) | `https://ftp.ncbi.nlm.nih.gov/geo/series/...` | GEO: submitter data, open |

Not used anywhere below: COSMIC (licence forbids redistribution; login), GENIE (registration + terms), ICGC ARGO,
TRACERx per-patient data, EGA/dbGaP anything (controlled).

**Independence warning that applies to most cell-line starters.** DepMap 24Q4's integrated `CRISPRGeneEffect.csv` and
`ScreenGeneEffect.csv` include Sanger Project Score screens (KY library; the 24Q4 README lists batch
`Project-Score-KY`), and Chronos is run jointly. A Broad→Sanger replication must therefore compute discovery from
**Avana-library data only** (`AvanaLogfoldChange.csv` + `AvanaGuideMap.csv` + `CRISPRScreenMap.csv`/`ScreenSequenceMap.csv`)
and replication from **Sanger's own raw counts** (`Project_score_raw_counts.zip`, 2.85 GB, 1,125 zip entries incl. folders, listed by range request, the
CMP page says "Raw count data for the Sanger generated dataset"), with a gene-level pipeline fixed in stage 1. The
Sanger file `Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip` is a *combined* Sanger+Broad dataset
(file names `Project_score_combined_Sanger_v2_Broad_21Q2_...`) and must not be used as an independent replication of
Broad data. Cell lines overlap between the two institutes: the replication is of the *experiment*, not of the
*biological sample*; report results on overlapping and non-overlapping lines separately. Lines are mapped through
`BROAD_ID` in `model_list_20261013.csv` (2,292 models: 2,010 cell lines, 282 organoids; `msi_status` MSS 1,200, MSI 99,
blank 993).

---

### S01 — MSI and WRN dependency (calibration)

- **Question:** Are microsatellite-unstable cancer cell lines more dependent on WRN than MSS lines, with an effect of
  the size reported, in screens from two institutes analysed with a pipeline we fix in advance?
- **Why:** Behan et al. 2019, *Prioritization of cancer therapeutic targets using CRISPR-Cas9 screens*, Nature,
  doi:10.1038/s41586-019-1103-9 (PMID 30971826): verified WRN as a synthetic-lethal target in MSI tumours of several
  types. Chan et al. 2019, *WRN helicase is a synthetic lethal target in microsatellite unstable cancers*, Nature,
  doi:10.1038/s41586-019-1102-x (PMID 30971823): WRN depletion caused DNA breaks and apoptosis selectively in MSI
  models, requiring its helicase activity.
- **Hypothesis:** WRN gene effect is lower (more essential) in MSI than MSS lines (directional).
- **Discovery:** `depmap-24q4`: `AvanaLogfoldChange.csv` (3.40 GB, md5 5e84369e...), `AvanaGuideMap.csv`,
  `CRISPRScreenMap.csv`, `OmicsSignatures.csv` (`MSIScore`, MSIsensor2 per README), `Model.csv`.
- **Replication:** `sanger-cmp`: `Project_score_raw_counts.zip` (2,848,002,413 bytes, last-modified 2025-06-20)
  processed with the stage-1 pipeline; MSI from `model_list_20261013.csv` `msi_status`. Second replication:
  `demeter2` `D2_DRIVE_gene_dep_scores.csv` (Novartis DRIVE shRNA; different lab, different technology).
- **Primary endpoint / test:** Hedges' g of WRN gene-level score, MSI vs MSS, restricted to colorectal, endometrial,
  gastric, ovarian lineages; one-sided Mann–Whitney; bootstrap 95% CI (10,000 resamples, fixed seed).
- **Confounders:** lineage (MSI concentrated in few lineages: stratify), MSI calling method differs between institutes
  (MSIsensor2 score vs CMP status: pre-register the threshold), CRISPR copy-number effect, screen quality.
- **Difficulty:** easy–medium (raw-count processing is the work). **Compute:** ~4 CPU-h, 32 GB RAM (the Avana LFC
  matrix is 3.4 GB as CSV).

### S02 — MTAP deletion and PRMT5 / MAT2A dependency (calibration)

- **Question:** Do MTAP-deleted lines depend more on PRMT5 (and MAT2A, RIOK1, WDR77) than MTAP-intact lines in CRISPR
  and in RNAi from another lab?
- **Why:** Kryukov et al. 2016, Science, doi:10.1126/science.aad5214 (PMID 26912360): MTAP deletion confers enhanced
  dependency on PRMT5; MTA inhibits PRMT5. Mavrakis et al. 2016, Science, doi:10.1126/science.aad5944 (PMID 26912361):
  MTA accumulation creates a hypomorphic PRMT5 state; MTAP reconstitution rescued PRMT5 dependence.
- **Hypothesis:** PRMT5 effect lower in MTAP-deleted lines; same for MAT2A (pre-registered family of 4 genes).
- **Discovery:** `depmap-24q4` Avana-only data as in S01; `OmicsCNGene.csv` (1.39 GB) for MTAP copy number.
- **Replication:** `demeter2` `D2_DRIVE_gene_dep_scores.csv` (58.7 MB) and `D2_DRIVE_CL_data.csv`; MTAP status from the
  bundle's `WES_SNP_CN_data.csv` (note: CCLE-derived copy number, so the *annotation* is shared, only the
  dependency measurement is independent: state it).
- **Endpoint / test:** difference in median gene effect (deleted − intact) per gene, Hedges' g, BH over 4 genes.
- **Confounders:** CDKN2A co-deletion (MTAP sits next to it), lineage (glioma, pancreas, mesothelioma enriched), CN
  threshold choice (pre-register), shRNA seed effects (use DEMETER2 gene scores, which model seeds).
- **Difficulty:** easy. **Compute:** ~2 CPU-h, 16 GB.

### S03 — Paralog buffering: loss of one paralog creates dependency on the other (replication)

- **Question:** Among paralog pairs pre-registered from a fixed public paralog list, which "loss of A → dependency on
  B" associations found in Broad Avana screens replicate in Sanger's own screens and in DRIVE RNAi?
- **Why:** De Kegel et al. 2021, *Comprehensive prediction of robust synthetic lethality between paralog pairs in
  cancer cell lines*, Cell Syst, doi:10.1016/j.cels.2021.08.006 (PMID 34529928): a classifier predicts which paralog
  pairs are synthetic lethal and distinguishes robust from line-specific pairs. Dede et al. 2020, Genome Biol,
  doi:10.1186/s13059-020-02173-2 (PMID 33059726): multiplex Cas12a screens found 24 synthetic-lethal paralog pairs
  masked in single-gene knockout screens.
- **Hypothesis:** discovery hits (FDR < 10%) replicate with the same sign at a rate above that of matched random gene
  pairs.
- **Discovery:** `depmap-24q4` Avana-only LFC + `OmicsSomaticMutationsMatrixDamaging.csv` (147.7 MB),
  `OmicsCNGene.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv` (506.6 MB) to define "loss".
- **Replication:** `sanger-cmp` raw counts (as S01) with `mutations_all_20260724.zip` (305 MB) and
  `WES_pureCN_CNV_genes_20250207.zip` (876 MB) for Sanger's own loss calls; `demeter2` DRIVE.
- **Paralog list:** Ensembl Compara paralogues via BioMart (unverified today; pin the Ensembl release in `DATA.lock`).
- **Endpoint / test:** replication rate (same sign and one-sided p < 0.05) among discovery hits, vs the rate for
  10,000 matched random pairs (permutation p); family size = number of pairs tested, reported.
- **Confounders:** expression-based "loss" is confounded with lineage; cutting toxicity; paralog sequence similarity
  (guides hitting both paralogs: drop multi-mapping guides, already flagged in the guide maps).
- **Difficulty:** medium–hard. **Compute:** ~20 CPU-h, 64 GB.

### S04 — How often do biomarker→dependency associations replicate between Broad and Sanger today? (replication)

- **Question:** Of all mutation/CN biomarker → gene dependency associations significant in Broad Avana data (a
  pre-registered test grid), what fraction replicate in Sanger raw-count screens, and does it depend on effect size,
  lineage restriction or library?
- **Why:** Dempster et al. 2019, *Agreement between two large pan-cancer CRISPR-Cas9 gene dependency data sets*, Nat
  Commun, doi:10.1038/s41467-019-13805-y (PMID 31862961): robust biomarkers found in one set are recovered in the other;
  batch effects are driven by library and assay length. Pacini et al. 2021, Nat Commun,
  doi:10.1038/s41467-021-21898-7 (PMID 33712601): integrated the two screens after correcting sgRNA efficiency, CN and
  batch effects.
- **Hypothesis:** replication rate > 50% for discovery associations with |g| > 1; lower for small effects.
- **Data:** as S01/S03 (discovery Avana-only; replication Sanger raw counts + CMP omics).
- **Endpoint / test:** replication rate with Wilson 95% CI, stratified by discovery effect-size tertile; BH within the
  discovery grid (family = full grid size, stated in advance).
- **Confounders:** overlapping cell lines (report overlap/non-overlap), biomarker calling differences between
  institutes, winner's curse (expect shrinkage; pre-register the shrinkage estimate as secondary).
- **Difficulty:** medium. **Compute:** ~40 CPU-h, 64 GB.

### S05 — Expression biomarkers of dependency: CRISPR (Broad) vs RNAi (Novartis) (replication)

- **Question:** Do the top expression-based predictors of gene dependency in Broad CRISPR data predict the same
  dependencies in Novartis DRIVE RNAi data?
- **Why:** Tsherniak et al. 2017, *Defining a Cancer Dependency Map*, Cell, doi:10.1016/j.cell.2017.06.010
  (PMID 28753430): in 82% of models the top biomarkers were expression-based. McDonald et al. 2017, *Project DRIVE*,
  Cell, doi:10.1016/j.cell.2017.07.005 (PMID 28753431): deep RNAi screening of cancer lines with relationships to
  genetic, expression and lineage features.
- **Hypothesis:** for selective dependencies (pre-registered list), the sign of the top expression predictor's
  correlation replicates in DRIVE above chance.
- **Discovery:** `depmap-24q4` `ScreenGeneEffect.csv` rows whose `ScreenID` is an Avana screen (Chronos run per library, README) or Avana LFC, expression TPM file. (`CRISPRGeneEffect.csv` is model-level and jointly fitted with KY and Humagne screens, so it cannot be "restricted to Avana"; for this Broad→Novartis comparison the KY content would not break independence, but keep the discovery Broad-only.)
- **Replication:** `demeter2` `D2_DRIVE_gene_dep_scores.csv` + `RNAseq_lRPKM_data.csv` (117.7 MB).
- **Endpoint / test:** fraction of pairs with concordant Spearman sign and p < 0.05; permutation null by shuffling
  gene labels within lineage.
- **Confounders:** lineage (dominant: use partial correlations conditioning on lineage), expression source shared
  (CCLE RNA-seq in both: state it), shRNA off-target seed effects.
- **Difficulty:** medium. **Compute:** ~10 CPU-h, 32 GB.

### S06 — GDSC2 drug–genomic associations in CTRPv2 and gCSI (replication)

- **Question:** Which GDSC2 mutation/CN → drug response associations replicate, for the same compound, in CTRPv2 and
  in gCSI?
- **Why:** Haibe-Kains et al. 2013, *Inconsistency in large pharmacogenomic studies*, Nature,
  doi:10.1038/nature12831 (PMID 24284626): genomic data agreed between studies but drug response was highly
  discordant. Haverty et al. 2016, *Reproducible pharmacogenomic profiling of cancer cell line panels*, Nature,
  doi:10.1038/nature17987 (PMID 27193678): with independent data, consistency is achievable; best practices given.
- **Hypothesis:** discovery associations at FDR < 5% replicate (same sign, p < 0.05) in each replication set at a rate
  above a matched-null rate.
- **Discovery:** `sanger-cmp` `GDSC2_fitted_dose_response_27Oct23.xlsx` (22.1 MB; IC50, AUC, Z-score per CMP page),
  `screened_compounds_rel_8.5_inchi.csv`, `mutations_summary_20260724.zip`, `driver_mutations_latest.csv`.
- **Replication:** `orcestra` CTRPv2.rds (Broad; Seashore-Ludlow et al. 2015, Cancer Discov,
  doi:10.1158/2159-8290.CD-15-0235, PMID 26482930) and gCSI.rds (Genentech) — two other institutions.
- **Endpoint / test:** replication rate (Wilson CI) per replication set; compound matching by InChI/name fixed in
  stage 1; response metric harmonised as AUC over the shared concentration range (pre-specified).
- **Confounders:** different concentration ranges and assays (CellTiter-Glo vs others), compound identity/salt forms,
  lineage, growth rate; the same cell lines recur in GDSC2, CTRPv2 and gCSI (a replication of the assay, not of the
  biological sample; report overlap), and genomic biomarker calls must come from each set's own source or the shared
  annotation must be stated.
- **Difficulty:** medium (R needed for PSets). **Compute:** ~6 CPU-h, 32 GB.

### S07 — Do PRISM (pooled, barcoded) and GDSC2 (arrayed) agree on the same compounds? (replication)

- **Question:** For compounds in both PRISM Repurposing secondary screen and GDSC2, how concordant are per-compound
  sensitivity profiles across shared cell lines, and does concordance depend on compound class?
- **Why:** Corsello et al. 2020, *Discovering the anti-cancer potential of non-oncology drugs by systematic viability
  profiling*, Nat Cancer, doi:10.1038/s43018-019-0018-6 (PMID 32613204): many non-oncology drugs selectively inhibited
  subsets of lines predictably from molecular features. Haverty 2016 (above).
- **Hypothesis:** median per-compound Spearman ρ > 0.3 for targeted agents; lower for cytotoxics (directional).
- **Discovery:** `prism-20q2` `prism-repurposing-20q2-secondary-screen-dose-response-curve-parameters.csv` (290.2 MB).
- **Replication:** `sanger-cmp` `GDSC2_fitted_dose_response_27Oct23.xlsx`.
- **Endpoint / test:** median ρ with bootstrap CI over compounds; Wilcoxon targeted vs cytotoxic.
- **Confounders:** assay duration and readout, pooled vs arrayed format, concentration range, line identity mapping.
- **Difficulty:** easy–medium. **Compute:** ~2 CPU-h, 16 GB.

### S08 — Drug response vs CRISPR knockout of the drug's target, across institutes (replication)

- **Question:** For targeted drugs, does the correlation between drug sensitivity and knockout of the annotated
  target found in Sanger data (GDSC2 + Project Score) replicate in Broad data (PRISM + Avana)?
- **Why:** Gonçalves et al. 2020, *Drug mechanism-of-action discovery through the integration of pharmacological and
  CRISPR screens*, Mol Syst Biol, doi:10.15252/msb.20199405 (PMID 32627965): linking drug and gene dependency
  elucidated mechanism of action and on/off-target activity.
- **Hypothesis:** drug–target pairs significant in Sanger data have the same-sign correlation in Broad data more
  often than random drug–gene pairs.
- **Discovery:** `sanger-cmp` GDSC2 fitted + Project Score raw counts. **Replication:** `prism-24q2`
  `Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv` (72.5 MB) / `prism-20q2` secondary, and
  `depmap-24q4` Avana-only.
- **Endpoint / test:** replication rate, permutation null of random drug–gene pairs with matched variance.
- **Confounders:** polypharmacology and target annotation quality, growth rate (fast lines look sensitive to
  everything), lineage.
- **Difficulty:** medium. **Compute:** ~10 CPU-h, 32 GB.

### S09 — Protein-level buffering of copy-number gains: Sanger vs CCLE proteomics (replication)

- **Question:** Which genes show attenuated protein increase with copy-number gain (dosage buffering) in one cell-line
  proteomics set, and does the gene-level buffering estimate replicate in the other?
- **Why:** Gonçalves et al. 2022, *Pan-cancer proteomic map of 949 human cell lines*, Cancer Cell,
  doi:10.1016/j.ccell.2022.06.010 (PMID 35839778): the proteome predicts drug response about as well as the
  transcriptome. Nusinow et al. 2020, *Quantitative Proteomics of the Cancer Cell Line Encyclopedia*, Cell,
  doi:10.1016/j.cell.2019.12.023 (PMID 31978347): MSI lines show dysregulated protein complexes; complexes associated
  with knockdown sensitivity.
- **Hypothesis:** subunits of stable complexes are more buffered than non-complex genes in both sets (secondary:
  gene-level slopes correlate across sets).
- **Discovery:** `sanger-cmp` `Proteomics_20250211.zip` (132.2 MB; contains `Protein_matrix_averaged_20250211.tsv`)
  + `WES_pureCN_CNV_genes_20250207.zip`. **Replication:** `ccle-prot` `protein_quant_current_normalized.csv.gz` +
  `depmap-24q4` `OmicsCNGene.csv`.
- **Endpoint / test:** Spearman ρ of gene-level protein~CN slopes between sets (CI by bootstrap over lines); odds
  ratio for complex membership among buffered genes (complex list pinned, e.g. CORUM release, unverified today).
- **Confounders:** mass-spec platform (DIA vs TMT), missing values (not at random), lineage, mRNA level (report
  protein~CN and mRNA~CN separately), overlapping lines.
- **Difficulty:** medium. **Compute:** ~4 CPU-h, 32 GB.

### S10 — Do lineage-selective dependencies of cell lines hold in organoids? (new)

- **Question:** Do dependencies that are selective for a lineage in 2D cell lines (pre-registered list from Avana
  data) also distinguish that lineage in Sanger's organoid CRISPR screens?
- **Why:** Pacini et al. 2024, *A comprehensive clinically informed map of dependencies in cancer cells and framework
  for target prioritization*, Cancer Cell, doi:10.1016/j.ccell.2023.12.016 (PMID 38215750): 370 priority targets for 27
  cancer types from cell-line dependencies. Whether these transfer to organoids is, to our reading, open.
- **Hypothesis:** at least half of the pre-registered lineage-selective dependencies are more essential in organoids
  of that lineage than in organoids of other lineages.
- **Discovery:** `depmap-24q4` Avana-only + `Model.csv` lineage. **Replication:** `sanger-cmp`
  `Organoids_fitness_scores_20260723.zip` (21.5 MB; fold-change, Bayes-factor, scaled BF, binary matrices); organoid
  metadata in `model_list_20261013.csv` (282 organoid models listed; how many have screens: unverified).
- **Endpoint / test:** per gene, difference in scaled score lineage vs others (Hedges' g); proportion replicating with
  Wilson CI.
- **Confounders:** organoid lineages are few (likely colorectal-dominated: check before pre-registering, power may be
  low), different library and pipeline (BAGEL-style scores vs Chronos), culture conditions.
- **Difficulty:** medium. **Compute:** ~3 CPU-h, 16 GB.

### S11 — A proliferation score and survival in ER+ breast cancer: TCGA → METABRIC and SCAN-B (calibration)

- **Question:** Is a pre-specified proliferation expression score associated with overall survival in ER+ breast
  cancer, adjusting for age, stage/size and nodes, in three cohorts?
- **Why:** Curtis et al. 2012, Nature, doi:10.1038/nature10983 (PMID 22522925): METABRIC, 2,000 tumours, CNA-driven
  subgroups with distinct outcomes. Brueffer et al. 2018, JCO Precis Oncol, doi:10.1200/PO.17.00135
  (PMID 32913985): SCAN-B RNA-seq classifiers matched histopathology for the 5 biomarkers and added prognostic value.
  Liu et al. 2018 (TCGA-CDR), Cell, doi:10.1016/j.cell.2018.02.052 (PMID 29625055): endpoint recommendations per type.
- **Hypothesis:** HR per SD of score > 1 in ER+ disease.
- **Discovery:** `tcga-pca` `EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv` (uuid
  3586c0da-64d0-4b74-a449-5ff4d9136611, 1,882,540,959 bytes), `TCGA-CDR-SupplementalTableS1.xlsx` (uuid
  1b5f413e-a8d1-4d10-92eb-7c4ae739ed81, 2,945,129 bytes). ER status from `clinical_PANCAN_patient_with_followup.tsv` (uuid
  0fc78496-818b-4896-bd83-52db1f533c5c) column `breast_carcinoma_estrogen_receptor_status` (cBioPortal
  `brca_tcga_pan_can_atlas_2018` has no ER attribute; the legacy study `brca_tcga` has `ER_STATUS_BY_IHC`).
- **Replication:** `cbio` study `brca_metabric` (2,509 samples; profiles `brca_metabric_mrna`,
  `brca_metabric_mrna_median_all_sample_Zscores`; attributes include `ER_STATUS`, `OS_MONTHS`, `OS_STATUS`,
  `TUMOR_SIZE`, `LYMPH_NODES_EXAMINED_POSITIVE`, `AGE_AT_DIAGNOSIS`); `geo` GSE96058 (3,409 samples;
  `GSE96058_gene_expression_3273_samples_and_136_replicates_transformed.csv.gz`, 564 MB; characteristics include
  `overall survival days`, `overall survival event`, `er status`).
- **Endpoint / test:** Cox HR per SD with 95% CI; Wald test; proportional-hazards check.
- **Confounders:** treatment (endocrine/chemo flags exist in GSE96058 and METABRIC), platform (RNA-seq vs Illumina
  arrays: z-score within cohort), follow-up length, TCGA's short follow-up (CDR advice).
- **Difficulty:** easy. **Compute:** ~1 CPU-h, 16 GB.

### S12 — STK11 mutation and immune-related expression in lung adenocarcinoma (calibration)

- **Question:** Are STK11-mutant lung adenocarcinomas lower on a pre-specified immune (T-cell/IFN) expression score,
  in TCGA and in the Moffitt cohort?
- **Why:** Schabath et al. 2016, Oncogene, doi:10.1038/onc.2015.375 (PMID 26477306): STK11 associated with suppression
  of immune surveillance, TP53 with proliferation. Thorsson et al. 2018, *The Immune Landscape of Cancer*, Immunity,
  doi:10.1016/j.immuni.2018.03.023 (PMID 29628290): driver mutations correlated with leukocyte levels.
- **Note:** GSE72094 is Schabath's own cohort, the source of the hypothesis: this is a calibration, not an independent
  test of a new claim.
- **Discovery:** `tcga-pca` EB++ expression + `mc3.v0.2.8.PUBLIC.maf.gz` (uuid 1c8cfe5f-e52d-41ba-94da-f15ea1337efc,
  753,339,089 bytes) + `TCGA_mastercalls.abs_tables_JSedit.fixed.txt` (ABSOLUTE purity, 901,812 bytes).
- **Replication:** `geo` GSE72094 (442 samples, GPL15048; `GSE72094_series_matrix.txt.gz` 101 MB; characteristics
  include `stk11_status`, `kras_status`, `tp53_status`, `smoking_status`).
- **Endpoint / test:** difference in mean score (mutant − WT), Hedges' g, adjusted for purity, KRAS status, smoking.
- **Confounders:** purity (immune score falls with purity), smoking/TMB, KRAS co-mutation.
- **Difficulty:** easy. **Compute:** <1 CPU-h, 16 GB.

### S13 — A TCGA-derived LUAD prognostic score in two Japanese/US cohorts (replication)

- **Question:** Does a gene-set score fixed on TCGA-LUAD (no fitting on replication data) stratify survival in
  stage I–II LUAD (GSE31210) and in a mixed-stage cohort (GSE72094)?
- **Why:** Okayama et al. 2012, Cancer Res, doi:10.1158/0008-5472.CAN-11-1403 (PMID 22080568): stage I–II LUAD
  expression data, triple-negative group A with worse prognosis. Liu 2018 TCGA-CDR (above) for endpoint choice.
- **Hypothesis:** HR per SD > 1 for OS in both cohorts after stage/age/sex adjustment.
- **Discovery:** `tcga-pca` EB++ + CDR. **Replication:** `geo` GSE31210 (246 samples; characteristics include
  `days before death/censor`, `death`, `exclude for prognosis analysis due to incomplete resection or adjuvant
  therapy`: honour that flag) and GSE72094 (`vital_status`, `survival_time_in_days`).
- **Endpoint / test:** Cox HR per SD (95% CI) in each cohort; random-effects pooled HR as secondary.
- **Confounders:** stage mix, EGFR/ALK prevalence (Japanese cohort), smoking, array vs RNA-seq platform.
- **Difficulty:** easy–medium (the score must be frozen in stage 1, including its gene list and weights).
  **Compute:** ~1 CPU-h, 16 GB.

### S14 — Is the poor prognosis of "mesenchymal" colon cancer explained by stromal content? (new)

- **Question:** Does a mesenchymal/CMS4-like expression score remain associated with relapse after adjusting for
  tumour purity, in TCGA and in the French CIT cohort?
- **Why:** Guinney et al. 2015, *The consensus molecular subtypes of colorectal cancer*, Nat Med,
  doi:10.1038/nm.3967 (PMID 26457759): four CMSs; CMS4 with TGF-β activation, stromal invasion and angiogenesis.
  Marisa et al. 2013, PLoS Med, doi:10.1371/journal.pmed.1001453 (PMID 23700391): six colon cancer subtypes with
  prognostic differences.
- **Hypothesis (two-sided, pre-registered as such):** the purity-adjusted HR is attenuated by > 50% vs unadjusted.
- **Discovery:** `tcga-pca` EB++ + CDR (PFI) + ABSOLUTE purity. **Replication:** `geo` GSE39582 (585 samples;
  `GSE39582_series_matrix.txt.gz` 164 MB; characteristics `rfs.event`, `rfs.delay`, `tnm.stage`, `mmr.status`,
  `chemotherapy.adjuvant`). Purity for GSE39582 must be estimated from expression (method fixed in stage 1, e.g. an
  ESTIMATE-like stromal score; no genomic purity is available).
- **Circularity warning:** GSE39582 *is* the CIT cohort of Marisa 2013 (its `cit.molecularsubtype` field), where the
  C4 "mesenchymal" subtype was defined, and was among the datasets used to build the CMS classifier (unverified
  here). The score must therefore be fixed from TCGA or from a gene set not derived from GSE39582; never the CIT
  centroids or the CMS classifier.
- **Endpoint / test:** ratio of adjusted to unadjusted log-HR with bootstrap CI.
- **Confounders:** purity measured differently in the two cohorts (a real limitation: say so), stage, MMR status,
  adjuvant chemotherapy.
- **Difficulty:** medium. **Compute:** ~2 CPU-h, 16 GB.

### S15 — Tobacco signature SBS4 and smoking history: TCGA lung → CPTAC-3 lung (calibration)

- **Question:** Is SBS4 activity higher in smokers than never-smokers among lung tumours, in TCGA exomes and in the
  independent CPTAC-3 lung exomes, with signatures re-fitted by the same pre-registered tool?
- **Why:** Alexandrov et al. 2016, *Mutational signatures associated with tobacco smoking in human cancer*, Science,
  doi:10.1126/science.aag0299 (PMID 27811275). Alexandrov et al. 2020, *The repertoire of mutational signatures in
  human cancer*, Nature, doi:10.1038/s41586-020-1943-3 (PMID 32025018): signature activities associated with exposures
  and repair defects; many signatures of unknown cause.
- **Correction (second verifier, 2026-12-11):** the first draft used "non-TCGA PCAWG lung donors" as discovery; there
  are none (PCAWG's only lung projects, LUAD-US and LUSC-US, are TCGA, and their consensus calls are controlled).
- **Discovery:** `tcga-pca` MC3 public MAF + `clinical_PANCAN_patient_with_followup.tsv` (uuid
  0fc78496-818b-4896-bd83-52db1f533c5c, 18,633,685 bytes; columns `tobacco_smoking_history`,
  `number_pack_years_smoked`), LUAD + LUSC.
- **Replication:** `cptac3` lung (LUAD + LSCC; 339 cases; open WXS masked somatic MAFs; smoking from GDC
  `exposures.tobacco_smoking_status`). Different collection, different caller (GDC pipeline vs MC3): state both.
- **Endpoint / test:** ratio of median SBS4 mutations per Mb, smokers vs lifelong never-smokers, Mann–Whitney; callable
  territory per assay pre-specified.
- **Confounders:** histology (LUAD vs LSCC: stratify), exome capture kit and caller, signature-fitting tool and
  reference set version (pin SigProfilerAssignment version and COSMIC reference: the COSMIC signature *definitions*
  licence must be checked; PCAWG's own published signature matrices in `PCAWG/mutational_signatures/Signatures/` are an
  open alternative), self-reported smoking, low exome mutation counts in never-smokers.
- **Difficulty:** medium. **Compute:** ~10 CPU-h, 32 GB (MAF parsing + refitting).

### S16 — APOBEC mutagenesis: APOBEC3A or APOBEC3B expression? (replication)

- **Question:** Across tumours, is APOBEC-signature burden (SBS2+SBS13) more associated with APOBEC3A or with
  APOBEC3B expression, after adjusting for purity and immune infiltration, in two cohorts?
- **Why:** Roberts et al. 2013, Nat Genet, doi:10.1038/ng.2702 (PMID 23852170): APOBEC pattern widespread in bladder,
  cervical, breast, head and neck, lung cancers. Chan et al. 2015, Nat Genet, doi:10.1038/ng.3378 (PMID 26258849):
  APOBEC3A-like samples have over tenfold more APOBEC-signature mutations than APOBEC3B-like samples.
- **Hypothesis:** partial correlation with A3A expression > with A3B (pre-registered difference test).
- **Correction (second verifier, 2026-12-11):** the first draft used PCAWG non-TCGA donors as discovery. The PCAWG
  expression matrix header has 584 non-TCGA aliquots, all from CLLE-ES, ESAD-UK, LIRI-JP, MALY-DE, OV-AU, PACA-AU and
  RECA-EU, none an APOBEC-rich type: hopelessly underpowered. Replaced by CPTAC-3.
- **Discovery:** `tcga-pca` MC3 MAF (re-fit signatures) + EB++ expression + ABSOLUTE purity, APOBEC-rich types.
- **Replication:** `cptac3` open WXS masked somatic MAFs + RNA-seq expression for lung, head-and-neck and uterine
  cases (types and counts fixed in stage 1); purity estimated from expression (method fixed in stage 1; no ABSOLUTE).
- **Endpoint / test:** difference of partial Spearman ρ (A3A vs A3B) with bootstrap CI, within cancer type, pooled by
  meta-analysis.
- **Confounders:** A3A is expressed by myeloid cells (immune infiltration!), A3A/A3B probe/read cross-mapping
  (high sequence similarity; GDC STAR counts drop multi-mapped reads), the A3B deletion polymorphism (germline: not
  available openly — a limit), cancer type, purity measured differently in the two cohorts.
- **Difficulty:** hard. **Compute:** ~15 CPU-h, 32 GB.

### S17 — Whole-genome doubling, TP53 and outcome: TCGA → PCAWG (calibration + replication)

- **Question:** Is WGD more frequent in TP53-mutant tumours (calibration), and is WGD associated with shorter survival
  within cancer types after stage/age adjustment (replication)?
- **Why:** Bielski et al. 2018, *Genome doubling shapes the evolution and prognosis of advanced cancers*, Nat Genet,
  doi:10.1038/s41588-018-0165-1 (PMID 30013179): WGD common and associated with poor prognosis independently of
  clinical factors (MSK-IMPACT cohort).
- **Discovery:** `tcga-pca` `TCGA_mastercalls.abs_tables_JSedit.fixed.txt` (ploidy/genome doublings), MC3 MAF, CDR.
- **Replication:** `pcawg-open` `PCAWG/evolution_and_heterogeneity/2018-07-24-wgdMrcaTiming.txt` (518 KB),
  consensus MAF (ICGC part), `pcawg_donor_clinical_August2016_v9.xlsx` (survival) and
  `pcawg_specimen_histology_August2016_v9.xlsx` (`tumour_stage`, coded differently per project); non-TCGA donors only.
- **Endpoint / test:** odds ratio WGD~TP53 (Mantel–Haenszel across types); stratified Cox HR for WGD.
- **Confounders:** cancer type, purity (ABSOLUTE ploidy calls depend on it), stage, different WGD callers in the two
  sources (state it).
- **Difficulty:** medium. **Compute:** ~3 CPU-h, 16 GB.

### S18 — Mutual exclusivity of driver pairs: TCGA exomes → MSK-IMPACT panel (replication)

- **Question:** Which driver-gene pairs are mutually exclusive beyond what varying tumour mutation rates explain, in
  TCGA, and do they replicate in MSK-IMPACT?
- **Why:** Canisius et al. 2016, Genome Biol, doi:10.1186/s13059-016-1114-x (PMID 27986087): the DISCOVER test controls
  for varying event rates; biology drives mutual exclusivity, chance explains most co-occurrence. Zehir et al. 2017,
  Nat Med, doi:10.1038/nm.4333 (PMID 28481359): 10,000 patients sequenced prospectively; results public.
- **Discovery:** `tcga-pca` MC3 MAF (genes restricted to those on the IMPACT panel). **Replication:** `cbio` study
  `msk_impact_2017` (10,945 samples), mutations profile via the API (different institution, panel sequencing,
  largely metastatic and treated).
- **Endpoint / test:** DISCOVER q-values; replication rate of discovery pairs (q < 0.05) with same direction,
  within cancer type.
- **Confounders:** TMB/MSI (the reason for DISCOVER), cancer-type mixture (test within type), panel coverage and
  version differences, primary vs metastatic samples, one sample per patient (pre-register selection rule).
- **Difficulty:** medium. **Compute:** ~4 CPU-h, 16 GB.

### S19 — CRISPR cutting toxicity in amplified regions, in raw data from two institutes (calibration)

- **Question:** Before copy-number correction, do sgRNAs targeting amplified regions deplete regardless of gene
  essentiality, in Sanger raw counts and in Broad Avana raw LFC, and does a pre-registered correction remove it?
- **Why:** Meyers et al. 2017, Nat Genet, doi:10.1038/ng.3984 (PMID 29083409): CERES decreased false positives from
  copy-number effects in 342 lines. Dempster et al. 2021, *Chronos*, Genome Biol, doi:10.1186/s13059-021-02540-7
  (PMID 34930405): Chronos has the lowest copy-number bias of evaluated methods.
- **Discovery:** `sanger-cmp` `Project_score_raw_counts.zip` + `WES_pureCN_CNV_genes_20250207.zip`.
  **Replication:** `depmap-24q4` `AvanaRawReadcounts.csv` (1.04 GB) / `AvanaLogfoldChange.csv` + `OmicsCNGene.csv`.
- **Endpoint / test:** slope of guide LFC on CN for non-expressed genes (expression TPM < 1, pre-specified), before vs
  after correction, with CI.
- **Value:** validates the raw-count pipeline every cell-line starter (S01–S05, S08) depends on.
- **Difficulty:** medium. **Compute:** ~8 CPU-h, 64 GB.

### S20 — KRAS allele and KRAS dependency: a power-aware question that may well end "inconclusive" (new)

- **Question:** Among KRAS-mutant lines, does KRAS dependency differ between G12C, G12D, G12V and other alleles,
  after lineage adjustment, in Broad CRISPR, Sanger CRISPR and Novartis RNAi?
- **Why:** Behan 2019 and McDonald 2017 (above) report KRAS among oncogene dependencies; allele-level differences are,
  to our reading, not settled in public screens. The point of this starter is method: a pre-registered power
  analysis and an honest `inconclusive` if the per-allele n is too small.
- **Discovery:** `depmap-24q4` Avana-only + `OmicsSomaticMutations.csv` (338.9 MB). **Replication:** `sanger-cmp` raw
  counts + `mutations_all_20260724.zip`; `demeter2` DRIVE.
- **Endpoint / test:** lineage-adjusted difference in KRAS effect, G12D vs G12C (primary), linear model; minimum
  detectable effect computed in stage 1 from allele counts.
- **Confounders:** lineage (alleles cluster by tissue: pancreas G12D, lung G12C), KRAS copy number/allelic imbalance,
  co-mutations (STK11, TP53).
- **Difficulty:** easy to run, hard to interpret. **Compute:** ~2 CPU-h, 32 GB.

---

## Summary table

| # | Kind | Discovery → replication | Difficulty | CPU-h (est.) |
| --- | --- | --- | --- | --- |
| S01 | calibration | Broad Avana → Sanger raw + DRIVE | easy–med | 4 |
| S02 | calibration | Broad Avana → DRIVE | easy | 2 |
| S03 | replication | Broad Avana → Sanger raw + DRIVE | med–hard | 20 |
| S04 | replication | Broad Avana → Sanger raw | med | 40 |
| S05 | replication | Broad CRISPR → DRIVE RNAi | med | 10 |
| S06 | replication | GDSC2 → CTRPv2, gCSI | med | 6 |
| S07 | replication | PRISM → GDSC2 | easy–med | 2 |
| S08 | replication | Sanger (GDSC2+CRISPR) → Broad (PRISM+Avana) | med | 10 |
| S09 | replication | Sanger proteomics → CCLE proteomics | med | 4 |
| S10 | new | Broad cell lines → Sanger organoids | med | 3 |
| S11 | calibration | TCGA → METABRIC, SCAN-B | easy | 1 |
| S12 | calibration | TCGA → GSE72094 | easy | <1 |
| S13 | replication | TCGA → GSE31210, GSE72094 | easy–med | 1 |
| S14 | new | TCGA → GSE39582 | med | 2 |
| S15 | calibration | TCGA lung → CPTAC-3 lung | med | 10 |
| S16 | replication | TCGA → CPTAC-3 | hard | 15 |
| S17 | calib.+repl. | TCGA → PCAWG-ICGC | med | 3 |
| S18 | replication | TCGA → MSK-IMPACT | med | 4 |
| S19 | calibration | Sanger raw → Broad raw | med | 8 |
| S20 | new | Broad → Sanger raw + DRIVE | easy/hard | 2 |

Before pre-registering any starter, the Scout re-opens each file (releases change: e.g. the DepMap forum announced 25Q3
on 2025-09-30 and 26Q1 on 2026-04-01, and the portal advertises 26Q3, but the newest DepMap release found on figshare
on 2026-12-11 is 24Q4; the portal's download API answered with a bot-verification page to scripts) and writes the
exact bytes into `DATA.lock`.

## Verification (second agent, 2026-12-12)

Adversarial re-check, run on 2026-12-11/12 with metadata calls only (figshare, Zenodo, GDC, cBioPortal, NCBI E-utilities
and GEO FTP listings, HTTP HEAD, zip central directories read by range request, S3 listings; no large download, no
controlled data).

- **Confirmed:** all 37 PMIDs resolve to the cited title, journal, year and DOI, and the abstracts read support the
  one-line claims (spot-read: Tsherniak 82%, Okayama group A, Gonçalves 2022, Chan 2015, Alexandrov 2016). All
  figshare sizes/md5 quoted (DepMap 24Q4 73 files / 30.8 GB, CC BY 4.0; DEMETER2 DRIVE files; PRISM 20Q2/24Q2), Zenodo
  CTRPv2/gCSI sizes and md5, CCLE proteomics 30,916,232 bytes, every Sanger CMP file size quoted, the zip contents of
  `Project_score_raw_counts.zip` (1,125 entries), `Project_Score2_..._combined` (4 combined Sanger+Broad matrices),
  `Proteomics_20250211.zip` and the organoid scores, `model_list_20261013.csv` counts (2,292; 2,010/282; MSS 1,200,
  MSI 99, blank 993), the GDC PanCanAtlas uuids and byte sizes, GEO sample counts, file sizes and characteristics
  fields, cBioPortal 556 studies, `brca_metabric` (2,509) and `msk_impact_2017` (10,945). The DepMap README confirms
  `Project-Score-KY` in the joint Chronos fit and MSIsensor2 for `MSIScore`.
- **Fixed:** S15 had no discovery data (PCAWG has no non-TCGA lung donors) → TCGA lung → CPTAC-3 lung. S16's
  non-TCGA PCAWG expression contains no APOBEC-rich tumour types → TCGA → CPTAC-3. S11's ER source (the PanCanAtlas
  BRCA study on cBioPortal has no ER attribute). S05 (`CRISPRGeneEffect.csv` cannot be restricted to Avana). S14
  circularity (GSE39582 is the cohort that defined the CIT mesenchymal subtype). S06 shared cell lines. S17 stage source.
- **Independence, checked per starter:** Broad↔Sanger CRISPR starters are non-circular only as written (Avana-only
  discovery, Sanger raw counts; never `CRISPRGeneEffect.csv`/`ScreenGeneEffect.csv` KY rows or the combined Project
  Score 2 file) and share cell lines (stated). DRIVE replications share CCLE annotation (stated in S02, S05). S12 is a
  calibration on the hypothesis' own cohort (stated). CPTAC-3 has no TCGA case ids (GDC query, 0 `TCGA*` submitter ids
  among 1,866 cases). No starter needs controlled data.
- **Still unverified:** organoid screen count (S10), CMS-classifier training membership of GSE39582 (S14), column names
  inside undownloaded files, and the newer DepMap releases (figshare search still shows 24Q4 as newest; the portal API
  still answers with a "DepMap — Verification" page).
