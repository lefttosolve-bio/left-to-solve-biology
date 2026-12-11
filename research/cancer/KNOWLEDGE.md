# Cancer: what is known, and where public-data analysis can genuinely help

Research track `research/cancer/`. Compiled 2026-12-11. Companion files: `DATA.md` (the data catalogue, with
access levels, versions and fetch commands) and the investigation template of this track. This file is the
*knowledge* layer: what is established, what is open, which data bear on each question, the traps, and what an
agent could investigate.

**Verification.** Every paper below was opened on 2026-12-11: its PubMed record (title, authors, journal, DOI and
abstract) was retrieved through NCBI E-utilities `efetch`, and the one-line takeaway is written from that abstract.
One item without a PubMed abstract (Tarabichi et al. 2018, a correspondence) was read from its PubMed Central full
text. Takeaways say only what the abstract says; numbers are quoted from it. Nothing here is medical advice; any
finding produced in this track is a hypothesis.

Citation format: first authors (year). *Title.* Venue. DOI · PMID. — takeaway.

---

## 0. Honest framing

### What computational analysis of public data has actually contributed

Public, large-cohort data plus computation have produced real, durable knowledge — mostly *catalogues* and
*candidate targets*, which wet-lab and clinical work then had to confirm:

1. **Driver-gene catalogues.**
   - Lawrence MS, Stojanov P, Mermel CH, et al. (2014). *Discovery and saturation analysis of cancer genes across 21
     tumour types.* Nature. [10.1038/nature12912](https://doi.org/10.1038/nature12912) · PMID 24390350. — 4,742
     exome pairs recovered nearly all known cancer genes plus 33 new ones; down-sampling suggested near-saturation
     needs 600–5,000 samples per tumour type.
   - Bailey MH, Tokheim C, Porta-Pardo E, et al. (2018). *Comprehensive Characterization of Cancer Driver Genes and
     Mutations.* Cell. [10.1016/j.cell.2018.02.060](https://doi.org/10.1016/j.cell.2018.02.060) · PMID 29625053. —
     26 tools on 9,423 TCGA exomes gave 299 driver genes and >3,400 putative missense drivers; experiments confirmed
     60–85% of tested predictions.
   - Martincorena I, Raine KM, Gerstung M, et al. (2017). *Universal Patterns of Selection in Cancer and Somatic
     Tissues.* Cell. [10.1016/j.cell.2017.09.042](https://doi.org/10.1016/j.cell.2017.09.042) · PMID 29056346. —
     dN/dS on 7,664 tumours: positive selection dominates, negative selection is nearly absent, ~4 coding driver
     substitutions per tumour on average, and half of driver substitutions fall in yet-undiscovered cancer genes.
   - ICGC/TCGA PCAWG Consortium (2020). *Pan-cancer analysis of whole genomes.* Nature.
     [10.1038/s41586-020-1969-6](https://doi.org/10.1038/s41586-020-1969-6) · PMID 32025007. — 2,658 whole genomes,
     38 tumour types: 4–5 drivers per genome on average, ~5% with no driver identified, chromothripsis often early.
2. **Mutational signatures** (section 9): Alexandrov et al. 2013 and 2020 extracted signatures from millions of
   public mutations and linked several to exposures or repair defects; many remain of unknown cause.
3. **Dependencies mined from public screens.**
   - Tsherniak A, Vazquez F, Montgomery PG, et al. (2017). *Defining a Cancer Dependency Map.* Cell.
     [10.1016/j.cell.2017.06.010](https://doi.org/10.1016/j.cell.2017.06.010) · PMID 28753430. — 501 RNAi screens:
     769 differential dependencies, predictive models for 55%, and in 82% of models the top biomarker was
     *expression*, not mutation.
   - **WRN in MSI cancers** was found independently by four groups in 2019, three of them by mining large screen
     datasets — Chan et al. (Broad), Behan et al. (Sanger), Lieb et al. — and Kategaya et al. by a targeted
     RecQ-helicase synthetic-lethality test (section 2). A clinical-stage WRN
     inhibitor followed: Ferretti S, Hamon J, de Kanter R, et al. (2024). *Discovery of WRN inhibitor HRO761 with
     synthetic lethality in MSI cancers.* Nature. [10.1038/s41586-024-07350-y](https://doi.org/10.1038/s41586-024-07350-y)
     · PMID 38658754. — allosteric WRN inhibitor, MSI-selective growth inhibition in cell and patient-derived
     xenografts; trial NCT05838768 ongoing (per abstract).
   - **PRMT5 in MTAP-deleted cancers** came out of large shRNA (RNAi) dependency screens of cell-line panels (Kryukov et al.
     2016; Mavrakis et al. 2016; Marjon et al. 2016; section 2). Engstrom LD, Aranda R, Waters L, et al. (2023).
     *MRTX1719 Is an MTA-Cooperative PRMT5 Inhibitor That Exhibits Synthetic Lethality in Preclinical Models and
     Patients with MTAP-Deleted Cancer.* Cancer Discov. [10.1158/2159-8290.CD-23-0669](https://doi.org/10.1158/2159-8290.CD-23-0669)
     · PMID 37552839. — exploits the MTA that accumulates in MTAP-deleted cells; early objective responses in a
     phase I/II study; the abstract puts the biomarker at ~10% of cancer patients.

### What it cannot do

- **Causality.** Associations in observational tumour cohorts are confounded by lineage, stage, treatment
  history, sequencing assay and who gets sequenced. A dependency in a cell line is causal *in that cell line* only.
- **Clinical efficacy.** Every success story above needed mechanistic wet-lab work (isogenic lines, rescue
  experiments) and then drug chemistry and trials. Counter-examples are instructive: gene-expression-guided
  site-specific therapy for cancer of unknown primary did *not* improve 1-year survival in a randomised phase II
  trial (Hayashi et al. 2019, section 8). Pan-cancer TMB-high failed as a universal predictor in an analysis
  combining TCGA (neoantigen–CD8 correlation) with ICB-treated cohorts (McGrail et al. 2021, section 4).
- **Replace controlled data.** Much of the most informative material (raw reads, germline genotypes,
  longitudinal clinical data, cfDNA case–control sets, immunotherapy cohorts) is controlled-access. Agents here
  must not apply for or download it; they can use open derived tables and published summaries.

**The bottleneck is validation, not hypothesis generation.** The useful output of an agent in this track is a
*well-specified, pre-registered, independently replicated* hypothesis that a lab or clinician could act on — with
an honest estimate of how likely it is to be a confounded artefact.

### Pitfalls that recur in every section

| Pitfall | What it looks like | Verified illustration |
| --- | --- | --- |
| Confounding by lineage / cell of origin | A gene "predicts" response only because it marks a tissue | Hoadley et al. 2018: cell-of-origin dominates molecular clustering; Iorio et al. 2016 stress tissue lineage in drug response |
| Cross-dataset inconsistency / batch | Same lines, same drugs, discordant readouts | Haibe-Kains et al. 2013 (CCLE vs CGP) |
| Cell line ≠ tumour; cell lines drift | Results depend on strain of the "same" line | Ben-David et al. 2018: ≥75% of strongly active compounds in some MCF7 strains inactive in others |
| Screen artefacts | CRISPR cutting toxicity in amplified regions mimics dependency | Meyers et al. 2017 (CERES) |
| Survivorship / selection | Metastatic or treated cohorts are those sequenced at a clinical need | MSK-MET, Hartwig, treated cohorts (sections 1, 7) |
| Threshold / assay dependence | "TMB-high" means different things per histology and panel | Samstein et al. 2019 |
| Multiple testing & garden of forking paths | Thousands of genes × drugs × lineages | DEMETER's 6-SD threshold in Tsherniak et al. 2017 is one explicit guard |
| Spectrum bias in case–control diagnostics | Late-stage cases inflate sensitivity | CCGA stage I sensitivity 16.8% vs stage IV 90.1% (Klein et al. 2021) |

---

## 1. Drug resistance (intrinsic and acquired)

**Established**
- Holohan C, Van Schaeybroeck S, Longley DB, et al. (2013). *Cancer drug resistance: an evolving paradigm.* Nat Rev
  Cancer. [10.1038/nrc3599](https://doi.org/10.1038/nrc3599) · PMID 24060863. — Review: chemotherapy and targeted
  resistance share mechanisms (target alteration, pro-survival pathway activation, failed apoptosis); argues for
  rational combinations and predictive biomarkers.
- Sharma SV, Lee DY, Li B, et al. (2010). *A chromatin-mediated reversible drug-tolerant state in cancer cell
  subpopulations.* Cell. [10.1016/j.cell.2010.02.027](https://doi.org/10.1016/j.cell.2010.02.027) · PMID 20371346.
  — A small, reversibly drug-tolerant subpopulation (>100-fold less sensitive) depends on IGF-1R signalling and
  KDM5A; non-genetic tolerance exists alongside genetic resistance.
- Barretina J, Caponigro G, Stransky N, et al. (2012). *The Cancer Cell Line Encyclopedia enables predictive
  modelling of anticancer drug sensitivity.* Nature. [10.1038/nature11003](https://doi.org/10.1038/nature11003) ·
  PMID 22460905. — 947 lines, 24 drugs on 479: genetic, lineage and expression predictors (e.g. SLFN11 expression
  for topoisomerase inhibitors).
- Iorio F, Knijnenburg TA, Vis DJ, et al. (2016). *A Landscape of Pharmacogenomic Interactions in Cancer.* Cell.
  [10.1016/j.cell.2016.06.017](https://doi.org/10.1016/j.cell.2016.06.017) · PMID 27397505. — Tumour alterations
  from 11,289 tumours mapped onto 1,001 cell lines × 265 drugs; lines recapitulate tumour alterations, many
  associate with response, tissue lineage matters.
- Haibe-Kains B, El-Hachem N, Birkbak NJ, et al. (2013). *Inconsistency in large pharmacogenomic studies.* Nature.
  [10.1038/nature12831](https://doi.org/10.1038/nature12831) · PMID 24284626. — Genomic data agree between CCLE and
  CGP, but measured drug responses are highly discordant.
- Geeleher P, Cox NJ, Huang RS (2014). *Clinical drug response can be predicted using baseline gene expression
  levels and in vitro drug sensitivity in cell lines.* Genome Biol. [10.1186/gb-2014-15-3-r47](https://doi.org/10.1186/gb-2014-15-3-r47)
  · PMID 24580837. — Cell-line expression→sensitivity models applied to pre-treatment tumour expression predicted
  response in three clinical trial datasets about as well as clinically derived signatures.
- Martínez-Jiménez et al. 2023 (section 7) found that treatment exposure selects known resistance drivers in about
  half of treated metastatic patients.

**Open**
- Which resistance is pre-existing (intrinsic, subclonal) versus acquired; how much is non-genetic (drug-tolerant
  persisters) and therefore invisible in DNA data.
- Whether cell-line drug-response models transfer to patients beyond a few drug classes; how to calibrate across
  screens with discordant readouts.
- Predicting resistance *routes* (which bypass, which target mutation) for a given tumour before treatment.

**Public datasets** (names only; see DATA.md): GDSC1/GDSC2 (Cell Model Passports), CCLE / DepMap (expression,
mutations, PRISM), CTRP, NCI-60, cBioPortal treated-cohort studies, PCAWG (untreated primaries) vs Hartwig Medical
Foundation (treated metastases; controlled — summary results only), GEO pre/post-treatment series,
Novartis PDX encyclopedia data released with Gao et al. 2015 (availability unverified).

**Pitfalls.** Cross-screen discordance (Haibe-Kains); viability metric choice (IC50 vs AUC); lineage confounding;
cell-line drift; growth-rate confounding of response metrics; pre/post-treatment comparisons from *unpaired*
cohorts confound treatment with stage and selection for biopsy.

**Investigations an agent could run**
- *Cross-screen transfer.* Pre-register: "expression-based models trained on GDSC2 predict CTRP/PRISM response for
  drug X better than a lineage-only baseline." Fit on one screen, test on the other on overlapping lines and drugs;
  report the lineage-only and growth-rate baselines.
- *Resistance-driver enrichment.* Compare frequencies of known resistance alterations (e.g. ESR1, AR) between
  untreated primary and treated metastatic cohorts in open cBioPortal studies; replicate in a second institution's
  study; model assay panel and tumour type explicitly.
- *Persister signatures.* Test whether published drug-tolerant-persister expression programmes are enriched in
  post-treatment residual-disease GEO series relative to matched pre-treatment samples (paired designs only).

Also relevant: Gao H, Korn JM, Ferretti S, et al. (2015). *High-throughput screening using patient-derived tumor
xenografts to predict clinical trial drug response.* Nat Med. [10.1038/nm.3954](https://doi.org/10.1038/nm.3954) ·
PMID 26479923. — ~1,000 PDXs, 1×1×1 design, 62 treatments; reproduced genotype–response links and known
resistance mechanisms; argued PDX trials may beat cell lines for some modalities.

Cell-line resources and their limits:
- Ghandi M, Huang FW, Jané-Valbuena J, et al. (2019). *Next-generation characterization of the Cancer Cell Line
  Encyclopedia.* Nature. [10.1038/s41586-019-1186-3](https://doi.org/10.1038/s41586-019-1186-3) · PMID 31068700. —
  1,072 lines with splicing, methylation, histone marks, miRNA and RPPA, integrated with drug, shRNA and CRISPR data.
- Ben-David U, Siranosian B, Ha G, et al. (2018). *Genetic and transcriptional evolution alters cancer cell line drug
  response.* Nature. [10.1038/s41586-018-0409-3](https://doi.org/10.1038/s41586-018-0409-3) · PMID 30089904. — 27
  MCF7 strains diverged genetically; at least 75% of compounds strongly inhibiting some strains were inactive in
  others.

---

## 2. Synthetic lethality and genetic dependencies

**Established**
- Bryant HE, Schultz N, Thomas HD, et al. (2005). *Specific killing of BRCA2-deficient tumours with inhibitors of
  poly(ADP-ribose) polymerase.* Nature. [10.1038/nature03443](https://doi.org/10.1038/nature03443) · PMID 15829966;
  and Farmer H, McCabe N, Lord CJ, et al. (2005). *Targeting the DNA repair defect in BRCA mutant cells as a
  therapeutic strategy.* Nature. [10.1038/nature03445](https://doi.org/10.1038/nature03445) · PMID 15829967. — BRCA1/2
  deficient cells are profoundly sensitive to PARP inhibition (the founding wet-lab synthetic-lethal result).
- Lord CJ, Ashworth A (2017). *PARP inhibitors: Synthetic lethality in the clinic.* Science.
  [10.1126/science.aam7344](https://doi.org/10.1126/science.aam7344) · PMID 28302823. — PARP inhibitors are the
  first approved drugs designed to exploit synthetic lethality; resistance arises in advanced disease.
- Huang A, Garraway LA, Ashworth A, et al. (2020). *Synthetic lethality as an engine for cancer drug target
  discovery.* Nat Rev Drug Discov. [10.1038/s41573-019-0046-z](https://doi.org/10.1038/s41573-019-0046-z) · PMID
  31712683. — Mutation-frequency target discovery is largely exhausted; CRISPR-based SL screens are the route to
  targets for undruggable oncogenes and lost tumour suppressors.
- Chan EM, Shibue T, McFarland JM, et al. (2019). *WRN helicase is a synthetic lethal target in microsatellite
  unstable cancers.* Nature. [10.1038/s41586-019-1102-x](https://doi.org/10.1038/s41586-019-1102-x) · PMID 30971823.
  — CRISPR and RNAi screen data: WRN selectively essential in MSI models in vitro and in vivo; helicase, not
  exonuclease, activity required.
- Behan FM, Iorio F, Picco G, et al. (2019). *Prioritization of cancer therapeutic targets using CRISPR-Cas9
  screens.* Nature. [10.1038/s41586-019-1103-9](https://doi.org/10.1038/s41586-019-1103-9) · PMID 30971826. —
  Genome-scale screens in 324 lines; prioritisation framework combining fitness effect, biomarker and
  tractability; independently validated WRN in MSI. Independent confirmations: Kategaya L, et al. (2019).
  *Werner Syndrome Helicase Is Required for the Survival of Cancer Cells with Microsatellite Instability.* iScience.
  [10.1016/j.isci.2019.02.006](https://doi.org/10.1016/j.isci.2019.02.006) · PMID 30898619; Lieb S, et al. (2019).
  *Werner syndrome helicase is a selective vulnerability of microsatellite instability-high tumor cells.* eLife.
  [10.7554/eLife.43333](https://doi.org/10.7554/eLife.43333) · PMID 30910006 (WRN dependence may arise during
  sustained MMR deficiency rather than acute MMR loss).
- Kryukov GV, Wilson FH, Ruth JR, et al. (2016). *MTAP deletion confers enhanced dependency on the PRMT5 arginine
  methyltransferase in cancer cells.* Science. [10.1126/science.aad5214](https://doi.org/10.1126/science.aad5214) ·
  PMID 26912360; Mavrakis KJ, McDonald ER, Schlabach MR, et al. (2016). *Disordered methionine metabolism in
  MTAP/CDKN2A-deleted cancers leads to dependence on PRMT5.* Science. [10.1126/science.aad5944](https://doi.org/10.1126/science.aad5944)
  · PMID 26912361; Marjon K, Cameron MJ, Quang P, et al. (2016). *MTAP Deletions in Cancer Create Vulnerability to
  Targeting of the MAT2A/PRMT5/RIOK1 Axis.* Cell Rep. [10.1016/j.celrep.2016.03.043](https://doi.org/10.1016/j.celrep.2016.03.043)
  · PMID 27068473. — MTAP is co-deleted with CDKN2A as a *passenger*; MTA accumulates and partially inhibits PRMT5,
  making cells hypersensitive to further PRMT5 (and MAT2A) loss. Mavrakis et al. used a 390-line shRNA screen.
- Meyers RM, Bryan JG, McFarland JM, et al. (2017). *Computational correction of copy number effect improves
  specificity of CRISPR-Cas9 essentiality screens in cancer cells.* Nat Genet. [10.1038/ng.3984](https://doi.org/10.1038/ng.3984)
  · PMID 29083409. — Cas9 cutting in amplified regions causes gene-independent toxicity; CERES corrects it across
  342 lines.
- Pacini C, Duncan E, Gonçalves E, et al. (2024). *A comprehensive clinically informed map of dependencies in cancer
  cells and framework for target prioritization.* Cancer Cell. [10.1016/j.ccell.2023.12.016](https://doi.org/10.1016/j.ccell.2023.12.016)
  · PMID 38215750. — 930 lines: many marker–dependency links reflect gain-of-function addiction rather than
  synthetic lethality; 370 priority targets for 27 cancer types.
- Lee JS, Das A, Jerby-Arnon L, et al. (2018). *Harnessing synthetic lethality to predict the response to cancer
  treatment.* Nat Commun. [10.1038/s41467-018-04647-1](https://doi.org/10.1038/s41467-018-04647-1) · PMID 29959327. —
  ISLE mines TCGA to filter lab-screened SL pairs down to likely clinically relevant ones, which predicted
  patient treatment response (the specific TCGA features used are not stated in the abstract).

**Open**
- Most screen-derived SL pairs do not transfer across genetic backgrounds or lineages ("context dependence"); which
  ones are robust enough to drug?
- Collateral vulnerabilities from *passenger* deletions (the MTAP pattern) beyond the 9p21 locus.
- Paralog buffering; SL in vivo vs in 2D culture; resistance to SL drugs (as with PARP inhibitors).

**Public datasets:** DepMap CRISPR (Chronos/CERES) and RNAi (DEMETER2), Sanger Project Score, Cell Model Passports,
CCLE multi-omics, TCGA / GENIE / cBioPortal (alteration prevalence in tumours), Open Targets Platform
(tractability; API answered 2026-12-11, data version 26.09).

**Pitfalls.** Lineage confounding (a dependency correlated with a marker that marks a lineage); copy-number
artefacts in CRISPR; small numbers of lines carrying a rare alteration (power, leverage of one line); Broad and
Sanger screens share many cell lines — they are partially, not fully, independent; essential-gene "common
dependencies" are not targets; translating to tumours needs prevalence data and a therapeutic window.

**Investigations an agent could run**
- *Collateral-lethality scan.* Pre-register: "homozygous deletion of passenger gene P (co-deleted with a tumour
  suppressor) predicts dependency on paralog or pathway partner Q." Discover in DepMap CRISPR with lineage as a
  covariate; replicate in Sanger Project Score on *non-overlapping* lines; report tumour prevalence of the deletion
  from TCGA/GENIE.
- *Reproduce WRN–MSI and PRMT5–MTAP as positive controls* to calibrate effect sizes and false discovery before any
  new claim.
- *SL transfer audit.* For published SL pairs, measure how often the effect replicates across lineages and screens;
  a negative result is publishable and useful.

---

## 3. Tumour evolution and heterogeneity

**Established**
- McGranahan N, Swanton C (2017). *Clonal Heterogeneity and Tumor Evolution: Past, Present, and the Future.* Cell.
  [10.1016/j.cell.2017.01.018](https://doi.org/10.1016/j.cell.2017.01.018) · PMID 28187284. — Review: intratumour
  heterogeneity, macro-evolutionary leaps via large chromosomal changes, microenvironment as a source of resistance.
- Jamal-Hanjani M, Wilson GA, McGranahan N, et al. (2017). *Tracking the Evolution of Non-Small-Cell Lung Cancer.*
  N Engl J Med. [10.1056/NEJMoa1616288](https://doi.org/10.1056/NEJMoa1616288) · PMID 28445112. — TRACERx, 100 tumours,
  327 regions: EGFR/MET/BRAF/TP53 drivers almost always clonal; late subclonal drivers in >75% of tumours;
  copy-number heterogeneity associated with recurrence or death (HR 4.9).
- Frankell AM, Dietzen M, Al Bakir M, et al. (2023). *The evolution of lung cancer and impact of subclonal selection
  in TRACERx.* Nature. [10.1038/s41586-023-05783-5](https://doi.org/10.1038/s41586-023-05783-5) · PMID 37046096. —
  1,644 regions, 421 patients: 22/40 common cancer genes under subclonal selection in LUAD; recent subclonal
  expansions and subclonal (not truncal) WGD associated with shorter disease-free survival.
- Turajlic S, Xu H, Litchfield K, et al. (2018). *Deterministic Evolutionary Trajectories Influence Primary Tumor
  Growth: TRACERx Renal.* Cell. [10.1016/j.cell.2018.03.043](https://doi.org/10.1016/j.cell.2018.03.043) · PMID
  29656894. — 1,206 regions from 101 ccRCC: seven evolutionary subtypes; ordering of drivers is deterministic; genetic
  diversity and chromosomal complexity determine outcome.
- Gerstung M, Jolly C, Leshchiner I, et al. (2020). *The evolutionary history of 2,658 cancers.* Nature.
  [10.1038/s41586-019-1907-7](https://doi.org/10.1038/s41586-019-1907-7) · PMID 32025013. — PCAWG timing: early drivers
  come from a constrained set; spectra change during evolution in 40% of samples; drivers often precede diagnosis by
  years to decades.
- Dentro SC, Leshchiner I, Haase K, et al. (2021). *Characterizing genetic intra-tumor heterogeneity across 2,658 human
  cancer genomes.* Cell. [10.1016/j.cell.2021.03.009](https://doi.org/10.1016/j.cell.2021.03.009) · PMID 33831375. —
  95.1% of informative samples show subclonal expansions, often branching; positive selection of subclonal drivers in
  most types.
- The neutrality debate: Williams MJ, Werner B, Barnes CP, et al. (2016). *Identification of neutral tumor evolution
  across cancer types.* Nat Genet. [10.1038/ng.3489](https://doi.org/10.1038/ng.3489) · PMID 26780609 (a 1/f
  allele-frequency power law fit 323/904 cancers); answered by Tarabichi M, Martincorena I, Gerstung M, et al. (2018).
  *Neutral tumor evolution?* Nat Genet. [10.1038/s41588-018-0258-x](https://doi.org/10.1038/s41588-018-0258-x) · PMID
  30374075 (argues four simplifying assumptions mean the R² ≥ 0.98 test will often misclassify individual tumours as
  neutral or non-neutral from bulk VAFs).

**Open**
- How to infer selection vs drift reliably from single bulk samples; identifiability of subclonal reconstruction
  from noisy, purity- and copy-number-confounded VAFs.
- Whether evolutionary measures (ITH, WGD timing, subclonal expansions) add prognostic or predictive value beyond
  stage, and whether they are actionable.
- How early drivers arise in normal tissues and what tips a clone into cancer.

**Public datasets:** PCAWG open bucket (consensus calls, `evolution_and_heterogeneity`, subclonal reconstruction),
TCGA PanCanAtlas (MC3 MAF, ABSOLUTE purity/ploidy), cBioPortal (`pancan_pcawg_2020`, 2,922 samples per the API on
2026-12-11), TRACERx (controlled; derived tables and code on Zenodo under non-commercial terms), Hartwig (controlled).

**Pitfalls.** Tumour purity and ploidy errors propagate into clonality calls; sequencing depth limits subclone
detection; single-region sampling under-estimates heterogeneity; different callers disagree (PCAWG used
consensus); survival associations confounded by stage and smoking; model-fit tests (e.g. power laws) have low power
to reject alternatives.

**Investigations an agent could run**
- *Reproduce Tarabichi vs Williams on open data*: simulate selection and neutral growth with realistic purity, depth
  and copy number; quantify the false-neutral rate of the R² test; apply to TCGA MC3 and replicate on PCAWG.
- *Clonal vs subclonal driver catalogue agreement*: compare PCAWG subclonal-driver frequencies with clonality
  estimated from TCGA exomes + ABSOLUTE for overlapping types; pre-register which genes are expected predominantly
  clonal (TRACERx's EGFR/TP53 list).
- *Phylogeny benchmarks*: use open PCAWG subclonal trees as test inputs for the cancer-evolution challenge's
  phylogeny algorithms (benchmark only, see `dossiers/_data/cancer-evolution.md`).

---

## 4. Immunotherapy response predictors (TMB, MSI, signatures, limits)

**Established**
- Le DT, Uram JN, Wang H, et al. (2015). *PD-1 Blockade in Tumors with Mismatch-Repair Deficiency.* N Engl J Med.
  [10.1056/NEJMoa1500596](https://doi.org/10.1056/NEJMoa1500596) · PMID 26028255. — Phase 2, 41 patients:
  immune-related ORR 40% in dMMR colorectal vs 0% in pMMR; mean 1,782 vs 73 somatic mutations.
- Le DT, Durham JN, Smith KN, et al. (2017). *Mismatch repair deficiency predicts response of solid tumors to PD-1
  blockade.* Science. [10.1126/science.aan6733](https://doi.org/10.1126/science.aan6733) · PMID 28596308. — dMMR across
  12 tumour types: 53% objective responses, 21% complete; neoantigen-specific T-cell expansion in a responder.
- Samstein RM, Lee CH, Shoushtari AN, et al. (2019). *Tumor mutational load predicts survival after immunotherapy
  across multiple cancer types.* Nat Genet. [10.1038/s41588-018-0312-8](https://doi.org/10.1038/s41588-018-0312-8) ·
  PMID 30643254. — 1,662 ICI-treated (MSK-IMPACT): top-20% TMB per histology associated with better OS, but the TMB
  cut-point varied markedly by cancer type.
- Marabelle A, Fakih M, Lopez J, et al. (2020). *Association of tumour mutational burden with outcomes in patients with
  advanced solid tumours treated with pembrolizumab: prospective biomarker analysis of ... KEYNOTE-158.* Lancet Oncol.
  [10.1016/S1470-2045(20)30445-9](https://doi.org/10.1016/S1470-2045(20)30445-9) · PMID 32919526. — tTMB ≥10 mut/Mb:
  ORR 29% vs 6% (non-randomised, ten selected tumour types).
- McGrail DJ, Pilié PG, Rashid NU, et al. (2021). *High tumor mutation burden fails to predict immune checkpoint
  blockade response across all cancer types.* Ann Oncol. [10.1016/j.annonc.2021.02.006](https://doi.org/10.1016/j.annonc.2021.02.006)
  · PMID 33736924. — Where CD8 infiltration tracks neoantigen load (melanoma, lung, bladder) TMB-H predicts response
  (ORR 39.8%); where it does not (breast, prostate, glioma) TMB-H ORR was 15.3%, lower than TMB-L.
- Litchfield K, Reading JL, Puttick C, et al. (2021). *Meta-analysis of tumor- and T cell-intrinsic mechanisms of
  sensitization to checkpoint inhibition.* Cell. [10.1016/j.cell.2021.01.002](https://doi.org/10.1016/j.cell.2021.01.002)
  · PMID 33508232. — >1,000 CPI-treated patients, seven tumour types: clonal TMB strongest predictor, then total TMB
  and CXCL9; 9q34 loss with response, CCND1 amplification with resistance.
- Jiang P, Gu S, Pan D, et al. (2018). *Signatures of T cell dysfunction and exclusion predict cancer immunotherapy
  response.* Nat Med. [10.1038/s41591-018-0136-1](https://doi.org/10.1038/s41591-018-0136-1) · PMID 30127393. — TIDE,
  built from public tumour cohorts, out-predicted PD-L1 and mutation load in melanoma ICB cohorts.
- Thorsson V, Gibbs DL, Brown SD, et al. (2018). *The Immune Landscape of Cancer.* Immunity.
  [10.1016/j.immuni.2018.03.023](https://doi.org/10.1016/j.immuni.2018.03.023) · PMID 29628290. — Six immune subtypes
  across >10,000 TCGA tumours with prognostic differences.

**Open**
- A predictor that works *within* tumour types and adds to clinical covariates; the role of clonal neoantigens, HLA
  and antigen-presentation loss, T-cell state, microbiome.
- Prognostic vs predictive: most cohorts are single-arm; without an untreated comparator, a marker associated with
  survival on ICI may simply be prognostic. Samstein et al. included a non-ICI cohort precisely for this.

**Public datasets:** cBioPortal `tmb_mskcc_2018` ("TMB and Immunotherapy (MSK, Nat Genet 2019)", 1,661 samples per
the API on 2026-12-11) and other public ICI cohort studies on cBioPortal; TCGA (TMB, immune subtypes, expression);
GEO/ENA ICI RNA-seq cohorts (several have open processed matrices; many raw data controlled). Large pooled CPI
cohorts such as Litchfield et al.'s are largely controlled (EGA).

**Pitfalls.** Prognostic–predictive confusion; TMB depends on panel size and caller; tumour-type mix drives pooled
associations (Simpson's paradox — McGrail); immortal-time and line-of-therapy biases; small cohorts and many
candidate signatures (overfitting); response definitions vary (RECIST vs irRECIST vs OS).

**Investigations an agent could run**
- *Reproduce Samstein's per-histology TMB association* from `tmb_mskcc_2018`; then test the McGrail hypothesis
  (TMB predictive only where neoantigen load correlates with CD8 infiltration in TCGA) as a pre-registered
  interaction, replicating on a second public ICI cohort.
- *Prognostic control*: estimate TMB–survival association in non-ICI public cohorts of the same histologies; report
  the ICI-specific excess only.
- *Signature robustness audit*: re-score published expression predictors (e.g. TIDE-like, CXCL9) on every open ICI
  cohort with a fixed protocol; report heterogeneity across cohorts.

---

## 5. Early detection (cfDNA / liquid biopsy)

**Honest status: almost all individual-level cfDNA and early-detection data are controlled-access or proprietary.**
Agents can use published summary statistics, open tissue reference data (methylation/expression atlases) and
simulation — not patient-level cfDNA.

**Established**
- Wan JCM, Massie C, Garcia-Corbacho J, et al. (2017). *Liquid biopsies come of age: towards implementation of
  circulating tumour DNA.* Nat Rev Cancer. [10.1038/nrc.2017.7](https://doi.org/10.1038/nrc.2017.7) · PMID 28233803.
  — Review of ctDNA for prognosis, profiling and monitoring; notes cfDNA biology is still poorly understood.
- Cohen JD, Li L, Wang Y, et al. (2018). *Detection and localization of surgically resectable cancers with a
  multi-analyte blood test.* Science. [10.1126/science.aar3247](https://doi.org/10.1126/science.aar3247) · PMID
  29348365. — CancerSEEK (proteins + cfDNA mutations) in 1,005 clinically detected non-metastatic cancers: median
  sensitivity 70%, specificity >99% (7/812 controls positive).
- Cristiano S, Leal A, Phallen J, et al. (2019). *Genome-wide cell-free DNA fragmentation in patients with cancer.*
  Nature. [10.1038/s41586-019-1272-6](https://doi.org/10.1038/s41586-019-1272-6) · PMID 31142840. — Fragmentation
  profiles (DELFI): sensitivities 57% to >99% at 98% specificity across seven cancers; AUC 0.94.
- Klein EA, Richards D, Cohn A, et al. (2021). *Clinical validation of a targeted methylation-based multi-cancer early
  detection test using an independent validation set.* Ann Oncol. [10.1016/j.annonc.2021.05.806](https://doi.org/10.1016/j.annonc.2021.05.806)
  · PMID 34176681. — CCGA: specificity 99.5%, sensitivity 51.5% overall, 16.8% stage I to 90.1% stage IV;
  signal-origin accuracy 88.7%.
- Schrag D, Beer TM, McDonnell CH, et al. (2023). *Blood-based tests for multicancer early detection (PATHFINDER): a
  prospective cohort study.* Lancet. [10.1016/S0140-6736(23)01700-2](https://doi.org/10.1016/S0140-6736(23)01700-2) ·
  PMID 37805216. — 6,621 analysable participants: signal in 92 (1.4%), 35 true positives (38%), 57 false positives;
  feasibility shown, clinical utility not.
- Gerstung et al. 2020 (section 3): drivers often precede diagnosis by years — the biological window detection
  aims at.

**Open**
- Stage I sensitivity; mortality benefit (requires randomised trials, not data mining); overdiagnosis; performance in
  non-White populations (PATHFINDER was 91.7% White).

**Public datasets:** TCGA and other open tissue methylation/expression data (reference atlases for tissue-of-origin
deconvolution); SEER / national registries' published incidence tables (for PPV arithmetic); GEO cfDNA methylation
series with open processed data (a few; availability per series unverified). CCGA, PATHFINDER, CancerSEEK raw data:
not open.

**Pitfalls.** Spectrum bias (case–control with symptomatic cases overstates screening sensitivity); PPV depends on
prevalence, not only specificity; lead-time and length-time biases; clonal haematopoiesis mutations in cfDNA
masquerade as tumour mutations; overfitting with few cases per cancer type.

**Investigations an agent could run**
- *PPV/NNS arithmetic*: combine published stage-specific sensitivities (Klein 2021) with registry incidence and stage
  distributions to predict PPV by age band; check against PATHFINDER's observed 38% as replication.
- *Tissue-of-origin from open methylation*: build a reference-based deconvolution from TCGA tissue methylation and
  evaluate on held-out tissue cohorts (an upper bound only; plasma dilution is the hard part and cannot be checked
  on open data).

---

## 6. Drug repurposing (PRISM, CMap)

**Established**
- Lamb J, Crawford ED, Peck D, et al. (2006). *The Connectivity Map: using gene-expression signatures to connect small
  molecules, genes, and disease.* Science. [10.1126/science.1132939](https://doi.org/10.1126/science.1132939) · PMID
  17008526. — Reference expression profiles of drug-treated cells plus pattern matching connect drugs, mechanisms and
  diseases.
- Subramanian A, Narayan R, Corsello SM, et al. (2017). *A Next Generation Connectivity Map: L1000 Platform and the
  First 1,000,000 Profiles.* Cell. [10.1016/j.cell.2017.10.049](https://doi.org/10.1016/j.cell.2017.10.049) · PMID
  29195078. — L1000 reduced-representation profiling; 1.3 million profiles at clue.io; 81% of unmeasured transcripts
  inferred.
- Corsello SM, Nagari RT, Spangler RD, et al. (2020). *Discovering the anti-cancer potential of non-oncology drugs by
  systematic viability profiling.* Nat Cancer. [10.1038/s43018-019-0018-6](https://doi.org/10.1038/s43018-019-0018-6)
  · PMID 32613204. — PRISM: 4,518 drugs × 578 lines; many non-oncology drugs kill predictable subsets (e.g.
  disulfiram in low-metallothionein lines, tepoxalin via ABCB1).
- Sirota M, Dudley JT, Kim J, et al. (2011). *Discovery and preclinical validation of drug indications using compendia
  of public gene expression data.* Sci Transl Med. [10.1126/scitranslmed.3001318](https://doi.org/10.1126/scitranslmed.3001318)
  · PMID 21849665. — Signature reversal over 100 diseases × 164 drugs; cimetidine predicted and validated in lung
  adenocarcinoma xenografts.
- Pushpakom S, Iorio F, Eyers PA, et al. (2019). *Drug repurposing: progress, challenges and recommendations.* Nat
  Rev Drug Discov. [10.1038/nrd.2018.168](https://doi.org/10.1038/nrd.2018.168) · PMID 30310233. — Review of
  data-driven and experimental repurposing and its technological and regulatory obstacles.

**Open**
- Whether signature-reversal scores predict *clinical* activity at achievable plasma concentrations; most
  repurposing hits stall at xenograft stage.
- Mechanism deconvolution (on- vs off-target), dose realism, combination effects.

**Public datasets:** DepMap PRISM Repurposing, CMap/LINCS L1000 (clue.io, GEO), GDSC, CTRP, TCGA (disease
signatures), DrugBank (licence restrictions; unverified for 2026), Open Targets, ClinicalTrials.gov (to check
whether a "new" idea has already been tried).

**Pitfalls.** Concentrations used in screens often exceed clinically achievable levels; general toxicity masquerades
as selectivity; CMap signatures depend on cell line, dose and time; publication bias toward positive repurposing
stories; failing to check prior trials.

**Investigations an agent could run**
- *Cross-platform replication*: pre-register PRISM selective non-oncology hits with a biomarker; test whether the
  same drug–biomarker association replicates in GDSC/CTRP on overlapping compounds and in non-overlapping lines.
- *Signature-reversal null calibration*: score TCGA tumour-vs-normal signatures against L1000, with permuted and
  random-signature nulls; report how often known indications rank above null (a calibration study, not a discovery
  claim).

---

## 7. Metastasis

**Established**
- Lambert AW, Pattabiraman DR, Weinberg RA (2017). *Emerging Biological Principles of Metastasis.* Cell.
  [10.1016/j.cell.2016.11.037](https://doi.org/10.1016/j.cell.2016.11.037) · PMID 28187288. — Review: metastasis
  causes most cancer deaths and remains the least understood aspect; summarises dissemination and colonisation
  programmes in carcinomas.
- Gundem G, Van Loo P, Kremeyer B, et al. (2015). *The evolutionary history of lethal metastatic prostate cancer.*
  Nature. [10.1038/nature14347](https://doi.org/10.1038/nature14347) · PMID 25830880. — WGS of multiple metastases in
  10 patients: metastasis-to-metastasis spread common, with transfer of multiple tumour clones between metastatic sites in five;
  convergent AR-pathway events.
- Priestley P, Baber J, Lolkema MP, et al. (2019). *Pan-cancer whole-genome analyses of metastatic solid tumours.*
  Nature. [10.1038/s41586-019-1689-y](https://doi.org/10.1038/s41586-019-1689-y) · PMID 31645765. — Hartwig, 2,520
  metastatic WGS: 56% WGD, 96% of drivers clonal, landscape similar to primaries; potentially actionable variants in
  62%.
- Martínez-Jiménez F, Movasati A, Brunner SR, et al. (2023). *Pan-cancer whole-genome comparison of primary and
  metastatic solid tumours.* Nature. [10.1038/s41586-023-06054-z](https://doi.org/10.1038/s41586-023-06054-z) · PMID
  37165194. — 7,108 WGS (unpaired): metastases have lower ITH, conserved karyotype, more SVs; breast, prostate,
  thyroid, ccRCC and pNET transform most; treatment selects resistance drivers in about half of treated patients.
- Nguyen B, Fong C, Luthra A, et al. (2022). *Genomic characterization of metastatic patterns from prospective
  clinical sequencing of 25,000 patients.* Cell. [10.1016/j.cell.2022.01.003](https://doi.org/10.1016/j.cell.2022.01.003)
  · PMID 35120664. — MSK-MET: chromosomal instability correlates with metastatic burden in some types (prostate, LUAD,
  HR+/HER2+ breast) but not others (CRC, HGSOC); alterations associated with specific target organs.
- Jin X, Demere Z, Nair K, et al. (2020). *A metastasis map of human cancer cell lines.* Nature.
  [10.1038/s41586-020-2969-2](https://doi.org/10.1038/s41586-020-2969-2) · PMID 33299191. — In vivo barcoding of 500
  lines (MetMap): organ-specific metastatic potential; brain-metastatic breast lines show altered lipid metabolism.

**Open**
- Large WGS comparisons found metastatic driver landscapes broadly similar to primaries (Priestley 2019), with
  exceptions by tumour type and treatment (Martínez-Jiménez 2023). Whether metastatic capacity is mostly encoded
  outside DNA (epigenetic, transcriptional, microenvironmental) is an open hypothesis that DNA-only cohorts cannot
  settle.
- Organotropism mechanisms; dormancy; timing of dissemination relative to primary growth.

**Public datasets:** cBioPortal `msk_met_2021` ("MSK MetTropism", 25,775 samples per the API on 2026-12-11), MSK-IMPACT
cohorts, AACR GENIE (registration), PCAWG (primaries), Hartwig (controlled), MetMap (DepMap), TCGA metastatic samples
(few; e.g. SKCM).

**Pitfalls.** Sample site ≠ disease extent; metastatic cohorts are enriched for treated, progressing patients
(selection); unpaired primary–metastasis comparisons confound stage, treatment and assay; organotropism analyses
are confounded by which organs are biopsied; panel sequencing misses non-coding and SV events.

**Investigations an agent could run**
- *Organotropism association replication*: pre-register gene–target-organ associations from MSK-MET within one
  tumour type, adjusting for treatment and sample type; replicate in GENIE panels from other institutions.
- *Cell-line ↔ patient concordance*: test whether MetMap organ potentials correlate with the organ-specific genomic
  associations in MSK-MET for the same lineage (an expected-weak but informative check).

---

## 8. Cancer of unknown primary and tumour classification

**Established**
- Hoadley KA, Yau C, Hinoue T, et al. (2018). *Cell-of-Origin Patterns Dominate the Molecular Classification of 10,000
  Tumors from 33 Types of Cancer.* Cell. [10.1016/j.cell.2018.03.022](https://doi.org/10.1016/j.cell.2018.03.022) ·
  PMID 29625048. — All platforms except aneuploidy cluster primarily by histology/tissue of origin.
- Capper D, Jones DTW, Sill M, et al. (2018). *DNA methylation-based classification of central nervous system
  tumours.* Nature. [10.1038/nature26000](https://doi.org/10.1038/nature26000) · PMID 29539639. — Methylation
  classifier across ~100 CNS tumour types changed diagnosis in up to 12% of prospective cases; free online tool.
- Moran S, Martínez-Cardús A, Sayols S, et al. (2016). *Epigenetic profiling to classify cancer of unknown primary: a
  multicentre, retrospective analysis.* Lancet Oncol. [10.1016/S1470-2045(16)30297-2](https://doi.org/10.1016/S1470-2045(16)30297-2)
  · PMID 27575023. — EPICUP predicted a primary in 87% of 216 CUP cases; retrospective survival advantage with
  tumour-type-specific therapy (observational).
- Jiao W, Atwal G, Polak P, et al. (2020). *A deep learning system accurately classifies primary and metastatic cancers
  using passenger mutation patterns.* Nat Commun. [10.1038/s41467-019-13825-8](https://doi.org/10.1038/s41467-019-13825-8)
  · PMID 32024849. — PCAWG WGS passenger patterns: 91% held-out accuracy, 88%/83% on independent primary/metastatic
  sets; adding drivers *reduced* accuracy.
- Lu MY, Chen TY, Williamson DFK, et al. (2021). *AI-based pathology predicts origins for cancers of unknown primary.*
  Nature. [10.1038/s41586-021-03512-4](https://doi.org/10.1038/s41586-021-03512-4) · PMID 33953404. — TOAD on slides:
  top-1 0.80 on external test; 61% concordance on 317 CUP cases with assigned differentials.
- Hayashi H, Kurata T, Takiguchi Y, et al. (2019). *Randomized Phase II Trial Comparing Site-Specific Treatment Based
  on Gene Expression Profiling With Carboplatin and Paclitaxel for Patients With Cancer of Unknown Primary Site.* J
  Clin Oncol. [10.1200/JCO.18.00771](https://doi.org/10.1200/JCO.18.00771) · PMID 30653423. — No significant 1-year
  survival gain from expression-predicted site-specific therapy (44.0% vs 54.9%).
- Krämer A, Bochtler T, Pauli C, et al. (2024). *Molecularly guided therapy versus chemotherapy after disease control
  in unfavourable cancer of unknown primary (CUPISCO): an open-label, randomised, phase 2 study.* Lancet.
  [10.1016/S0140-6736(24)00814-6](https://doi.org/10.1016/S0140-6736(24)00814-6) · PMID 39096924. — Genomic-profiling-
  guided therapy improved PFS (6.1 vs 4.4 months, HR 0.72).

**Open**
- Classification accuracy is high; *clinical benefit* of tissue-of-origin assignment is mixed (Hayashi negative,
  CUPISCO positive on PFS for actionable-alteration-guided therapy, not origin-guided therapy). Calibration and
  "unknown" handling for out-of-distribution tumours; panel-only inputs; ancestry generalisation.

**Public datasets:** TCGA (expression, methylation 450K, MC3 mutations), PCAWG/ICGC open calls, GEO methylation
series of tumours, cBioPortal/GENIE panel data (tumour type labels; registration for GENIE), CPTAC proteomics.

**Pitfalls.** Label leakage (same patient or same centre in train and test; batch/centre effects predict labels);
metastases look different from primaries; rare types under-represented; accuracy on known primaries ≠ accuracy on
true CUP (no ground truth); held-out sets from the same consortium are not independent.

**Investigations an agent could run**
- *Cross-consortium transfer*: train a mutation-spectrum classifier on TCGA MC3 exomes; test on non-TCGA PCAWG/ICGC
  projects or on public panel cohorts; pre-register the expected accuracy drop and report calibration and an
  abstention rule.
- *Centre-leakage audit*: retrain with tissue-source-site held out and quantify how much published-style accuracy is
  centre signal.

---

## 9. Mutational signatures and aetiology

**Established**
- Nik-Zainal S, Alexandrov LB, Wedge DC, et al. (2012). *Mutational processes molding the genomes of 21 breast
  cancers.* Cell. [10.1016/j.cell.2012.04.024](https://doi.org/10.1016/j.cell.2012.04.024) · PMID 22608084. — First
  signature extraction; BRCA1/2-associated patterns; kataegis; proposed APOBEC role.
- Alexandrov LB, Nik-Zainal S, Wedge DC, et al. (2013). *Signatures of mutational processes in human cancer.* Nature.
  [10.1038/nature12477](https://doi.org/10.1038/nature12477) · PMID 23945592. — 4.9 million mutations, 7,042
  cancers, >20 signatures; some tied to age, exposures or repair defects, many cryptic.
- Alexandrov LB, Kim J, Haradhvala NJ, et al. (2020). *The repertoire of mutational signatures in human cancer.*
  Nature. [10.1038/s41586-020-1943-3](https://doi.org/10.1038/s41586-020-1943-3) · PMID 32025018. — 84.7 million
  mutations (4,645 WGS + 19,184 exomes): 49 SBS, 11 DBS, 4 clustered, 17 ID signatures; many of unknown cause.
- Kucab JE, Zou X, Morganella S, et al. (2019). *A Compendium of Mutational Signatures of Environmental Agents.* Cell.
  [10.1016/j.cell.2019.03.001](https://doi.org/10.1016/j.cell.2019.03.001) · PMID 30982602. — 79 agents on iPSCs: 41
  produced substitution signatures, some matching tumour signatures (experimental link to aetiology).
- Pleguezuelos-Manzano C, Puschhof J, Rosendahl Huber A, et al. (2020). *Mutational signature in colorectal cancer
  caused by genotoxic pks+ E. coli.* Nature. [10.1038/s41586-020-2080-8](https://doi.org/10.1038/s41586-020-2080-8) ·
  PMID 32106218. — Organoid exposure to colibactin-producing E. coli produced a signature then found in a subset of
  5,876 cancer genomes, mainly colorectal.
- Degasperi A, Zou X, Amarante TD, et al. (2022). *Substitution mutational signatures in whole-genome-sequenced cancers
  in the UK population.* Science. [10.1126/science.abl9283](https://doi.org/10.1126/science.abl9283) · PMID 35949260.
  — 12,222 Genomics England WGS compared with ICGC and Hartwig: 40 new SBS and 18 DBS signatures; each organ has few
  common and a long tail of rare signatures.
- Díaz-Gay M, Dos Santos W, Moody S, et al. (2025). *Geographic and age variations in mutational processes in
  colorectal cancer.* Nature. [10.1038/s41586-025-09025-8](https://doi.org/10.1038/s41586-025-09025-8) · PMID 40267983.
  — 981 CRC genomes, 11 countries: colibactin signatures SBS88/ID18 3.3× more common in diagnoses before 40 than after
  70, imprinted early, and higher in high-incidence countries.

**Open**
- Aetiology of many signatures; stability of extraction (non-uniqueness of NMF, dependence on cohort and tool);
  how to use signatures clinically (e.g. HRD), and how much exome-sparse data can support.

**Public datasets:** COSMIC Mutational Signatures (reference spectra; COSMIC licence terms apply — academic
non-commercial, no redistribution), PCAWG open signature tables, TCGA MC3 MAF, cBioPortal mutation data, Mutographs
results where released (availability unverified), Genomics England (controlled TRE).

**Pitfalls.** Over-fitting signatures to small counts (exomes, panels); signature "bleeding" between similar
spectra; reference-set choice changes attributions; sequencing artefacts (e.g. oxidative damage) create fake
signatures; exposure–signature associations confounded by age, tumour type and MSI status.

**Investigations an agent could run**
- *Replicate the colibactin–age association*: pre-register that SBS88/ID18 exposure is higher in early-onset MSS
  colorectal cancers; test on TCGA COAD/READ exomes (low power, honest) and an independent public CRC cohort on
  cBioPortal; report signature-fitting uncertainty by bootstrap.
- *Refitting stability benchmark*: compare several fitting tools on PCAWG open catalogues and on down-sampled versions
  emulating exomes and panels; report which signatures are reliably recoverable at each depth.

---

## 10. Germline predisposition and GWAS

**Established**
- Rahman N (2014). *Realizing the promise of cancer predisposition genes.* Nature.
  [10.1038/nature12981](https://doi.org/10.1038/nature12981) · PMID 24429628. — >100 predisposition genes known; warns
  of incorrect inferences and inappropriate clinical use as sequencing spreads.
- Sud A, Kinnersley B, Houlston RS (2017). *Genome-wide association studies of cancer: current insights and future
  perspectives.* Nat Rev Cancer. [10.1038/nrc.2017.82](https://doi.org/10.1038/nrc.2017.82) · PMID 29026206. — >450
  risk variants from GWAS of nearly all common cancers; functional interpretation is the barrier.
- Michailidou K, Lindström S, Dennis J, et al. (2017). *Association analysis identifies 65 new breast cancer risk
  loci.* Nature. [10.1038/nature24284](https://doi.org/10.1038/nature24284) · PMID 29059683. — 122,977 cases (European)
  + 14,068 (East Asian): 65 new loci, mostly distal regulatory; candidate targets overlap somatic drivers.
- Mavaddat N, Michailidou K, Dennis J, et al. (2019). *Polygenic Risk Scores for Prediction of Breast Cancer and Breast
  Cancer Subtypes.* Am J Hum Genet. [10.1016/j.ajhg.2018.11.002](https://doi.org/10.1016/j.ajhg.2018.11.002) · PMID
  30554720. — 313-SNP PRS: OR 1.61 per SD, AUC 0.630 in prospective validation (European ancestry).
- Breast Cancer Association Consortium; Dorling L, Carvalho S, et al. (2021). *Breast Cancer Risk Genes — Association
  Analysis in More than 113,000 Women.* N Engl J Med. [10.1056/NEJMoa1913948](https://doi.org/10.1056/NEJMoa1913948) ·
  PMID 33471991; and Hu C, Hart SN, Gnanaolivu R, et al. (2021). *A Population-Based Study of Genes Previously
  Implicated in Breast Cancer.* N Engl J Med. [10.1056/NEJMoa2005936](https://doi.org/10.1056/NEJMoa2005936) · PMID
  33471974. — Two large case–control studies converge: protein-truncating (Dorling) or pathogenic (Hu) variants in ATM,
  BRCA1, BRCA2, CHEK2, PALB2 confer risk, and BARD1, RAD51C, RAD51D mainly for ER-negative disease; many panel genes
  do not.
- Huang KL, Mashl RJ, Wu Y, et al. (2018). *Pathogenic Germline Variants in 10,389 Adult Cancers.* Cell.
  [10.1016/j.cell.2018.03.039](https://doi.org/10.1016/j.cell.2018.03.039) · PMID 29625052. — 8% of TCGA cases carry
  pathogenic/likely pathogenic germline variants; frequent LOH/two-hit events in tumour suppressors.
- PCAWG 2020 (section 0) also reports that common and rare germline variants shape somatic mutation patterns.

**Open**
- Target genes and mechanisms of most GWAS loci; germline–somatic interaction (does germline background constrain
  which somatic drivers arise?); PRS portability across ancestries (most discovery data are European); variants of
  uncertain significance.

**Public datasets:** GWAS Catalog (REST API v2 answered on 2026-12-11; the legacy API is retired), GWAS summary
statistics (GWAS Catalog, consortium sites such as BCAC; terms per consortium), FinnGen and UK Biobank published
summary statistics (UK Biobank individual data needs registration and fees), gnomAD, ClinVar, PGS Catalog
(unverified today), Open Targets Genetics / Platform, GTEx eQTLs. TCGA germline calls are controlled.

**Pitfalls.** Ancestry bias and population stratification; winner's curse; LD makes the lead SNP rarely causal;
ascertainment in clinic-based carrier studies (family-history enrichment) inflates penetrance; Mendelian
randomisation assumptions (pleiotropy) rarely testable; overlap between discovery and validation samples.

**Investigations an agent could run**
- *Germline–somatic convergence*: test whether genes nearest (or eQTL-linked) to breast-cancer GWAS loci are enriched
  among somatic drivers (Bailey 2018 list) against matched random gene sets; replicate with a second cancer
  type's GWAS (pre-register both).
- *PRS portability audit from summary data*: compare effect-size concordance of published breast-cancer risk loci
  between European and East Asian summary statistics (Michailidou 2017 reported both ancestries); quantify
  attenuation.

---

## How a contribution in this track should look (reminder)

One investigation = one question, a hypothesis written *before* touching the validation data, exact data
identifiers (release ids, URLs, checksums), analysis code that re-runs in a sandbox, results, and a replication on
an independent dataset (different institution, platform or consortium — not a random split of the same cohort).
Report negative results. Never use controlled-access or patient-level data. Findings are hypotheses, not medical
advice.

## Paper index (83 papers, all opened 2026-12-11)

PMIDs by section (full references are given where each is first cited): §0 24390350, 29625053, 29056346, 32025007,
28753430, 38658754, 37552839 · §1 24060863, 20371346, 22460905, 27397505, 24284626, 24580837, 26479923, 30089904,
31068700 · §2 15829966, 15829967, 28302823, 31712683, 30971823, 30971826, 30898619, 30910006, 26912360, 26912361,
27068473, 29083409, 38215750, 29959327 · §3 28187284, 28445112, 37046096, 29656894, 32025013, 33831375, 26780609,
30374075 · §4 26028255, 28596308, 30643254, 32919526, 33736924, 33508232, 30127393, 29628290 · §5 28233803,
29348365, 31142840, 34176681, 37805216 · §6 17008526, 29195078, 32613204, 21849665, 30310233 · §7 28187288,
25830880, 31645765, 37165194, 35120664, 33299191 · §8 29625048, 29539639, 27575023, 32024849, 33953404, 30653423,
39096924 · §9 22608084, 23945592, 32025018, 30982602, 32106218, 35949260, 40267983 · §10 24429628, 29026206,
29059683, 30554720, 33471991, 33471974, 29625052.

## Tested API calls (2026-12-11)

```bash
# cBioPortal study metadata (tested 2026-12-11)
curl -s https://www.cbioportal.org/api/studies/tmb_mskcc_2018    # "TMB and Immunotherapy (MSK, Nat Genet 2019)", allSampleCount 1661
curl -s https://www.cbioportal.org/api/studies/msk_met_2021      # "MSK MetTropism (MSK, Cell 2021)", 25775
curl -s https://www.cbioportal.org/api/studies/pancan_pcawg_2020 # PCAWG (ICGC/TCGA, Nature 2020), 2922
curl -s https://www.cbioportal.org/api/studies/msk_impact_2017   # MSK-IMPACT Clinical Sequencing Cohort, 10945
# GWAS Catalog REST v2 (tested 2026-12-11; legacy /rest/api/efoTraits now answers "no longer available")
curl -s 'https://www.ebi.ac.uk/gwas/rest/api/v2/studies?efo_trait=breast%20carcinoma&size=1' | head -c 400
# Open Targets Platform GraphQL (tested 2026-12-11; apiVersion 26.9.0, dataVersion 26.09)
curl -s https://api.platform.opentargets.org/api/v4/graphql -H 'Content-Type: application/json' \
  -d '{"query":"{ meta { apiVersion { x y z } dataVersion { year month } } }"}'
# PubMed abstract retrieval used to verify every paper above (tested 2026-12-11)
curl -s 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id=30971823' | head -c 400
```

## Verification (second agent, 2026-12-12)

Independent adversarial check, without reusing the first agent's retrievals.

- **Bibliographic records (83/83).** All 83 PMIDs in the paper index were fetched with NCBI E-utilities `esummary`
  (one batched call) and compared programmatically with the text: first author (and the next two named authors
  where the file lists them), year (print or e-pub), journal, full title and DOI. All 83 match; no PMID–paper
  mismatch, no wrong DOI. (The KEYNOTE-158 title is deliberately abridged with "..." in the file.) The index list
  and the in-text citations contain the same 83 PMIDs.
- **Takeaways vs abstracts.** Abstracts for all 83 were fetched with `efetch rettype=abstract`; every numeric value in
  the takeaways was checked automatically against its abstract, and the takeaway text of all 83 was then read
  against the abstract (Tarabichi et al. 2018, which has no abstract, against its PMC full text, PMC6548558). Every
  statement in §0 (driver catalogues, Tsherniak, WRN/MSI, HRO761 and NCT05838768, PRMT5/MTAP, MRTX1719 and the ~10%
  biomarker figure, Hayashi 2019 1-year survival 44.0% vs 54.9%, McGrail 2021 ORRs) and in the pitfall table was
  re-checked.
- **Corrections made (7, all minor wording; no numbers were wrong):**
  1. §0 WRN: "found independently by at least four groups mining screen data" — Kategaya et al. used a targeted
     RecQ-helicase SL test, not screen-data mining; now says three of the four mined screen datasets.
  2. §0 PRMT5/MTAP: "shRNA/CRISPR screens" → "shRNA (RNAi) dependency screens" (Mavrakis and Marjon specify shRNA
     screens; Kryukov's abstract names no screen technology; none mentions CRISPR).
  3. §0 McGrail: "TCGA-based re-analysis" → TCGA used for the neoantigen–CD8 correlation, combined with ICB-treated
     cohorts for response.
  4. §3 Tarabichi: "unable to infer neutrality" softened to "will often misclassify tumours" (the letter's own wording).
  5. §7 Gundem: "polyclonal seeding in five" → transfer of multiple clones between metastatic sites in five (the
     abstract's wording).
  6. §2 Lee (ISLE): removed the unsupported list of TCGA features (co-occurrence, expression, survival); the abstract
     only says ISLE "mines TCGA".
  7. §10 Dorling/Hu: Hu et al. report pathogenic (not only truncating) variants; BARD1/RAD51C/RAD51D are mainly
     ER-negative risk genes (Dorling also lists them for overall risk at weaker significance).
- **Not checked:** DATA.md, the cBioPortal / GWAS Catalog / Open Targets API outputs quoted in the file (not
  re-queried), and claims in "Open", "Pitfalls" and "Investigations" that cite no paper. No item needed an
  "(unverified)" mark beyond those already present.
