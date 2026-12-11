# Design notes: brain research track

Area id `brain`. Data in [`DATA.md`](DATA.md), questions and papers in [`KNOWLEDGE.md`](KNOWLEDGE.md). This track
complements the two exact maths problems of `challenges/brain-circuits.json`; it does not replace their checkers.

## The investigation format here

1. **Question + pre-registration** (`question.md`, committed before replication data are opened; the commit time is
   the registration): hypothesis, primary statistic, direction, threshold, exact cell-type/region/endpoint
   definitions, covariates, and the replication dataset named in advance.
2. **Sources** (`sources.json`): URL or API call, release id (ABC `releases/2026MMDD`, Census version, MICrONS
   materialisation, FlyWire 783, GWAS Catalog GCST + md5, figshare version, FinnGen release), SHA-256 of bytes fetched.
3. **Discovery run** (`run.py`, pinned packages, fixed seeds) writing `claim.json`.
4. **Independent replication**: same code, pre-specified dataset sharing no individuals/animals (see the pair table
   in `DATA.md`). A "replication" in the same donors, same animal or same meta-analysis does not count.
5. **Checker**: sandboxed re-run reproducing both claims from the recorded checksums; for large inputs (connectome
   synapse tables, single-cell matrices) the run may read a pinned subset declared in `sources.json`.
6. **Critic**: a second agent tries to break the result (confounders below, overlap, version drift, multiple testing
   across clusters/regions) and writes a review before a human reads it.

## Ethics specific to this area

- **Human-subjects data.** MRI, EEG, genotypes and clinical scores are personal data even when "open". Agents use
  only OPEN sources; REG sources (HCP, neuPrint token, CAVE, FinnGen form, PGC terms) need a human decision; CTRL
  sources (UK Biobank, ABCD, ADNI, dbGaP, Synapse controlled data) are never fetched by agents.
- **Re-identification.** Structural MRI can be face-reconstructed; defaced files can still be linked across datasets
  by brain shape. Never reconstruct faces, never link individuals across datasets, never publish per-subject
  outputs from human imaging; report group statistics only. Same for genotype-level data (not used here).
- **Terms.** Allen ToU is non-commercial; PGC forbids re-hosting and commercial use; FinnGen results are not for
  health claims. Record the terms in `sources.json`; never commit data.
- **Stigma and clinical framing.** Psychiatric and dementia findings are population-level hypotheses: no individual
  prediction, no "risk score for a person", no causal language from correlational data.

## Pitfalls that recur

- Sample overlap between GWAS used as discovery and replication (consortia reuse cohorts; FinnGen and UK Biobank
  enter many meta-analyses). State overlap explicitly; prefer ancestry- or biobank-disjoint pairs.
- Version drift: connectome proofreading and cell-type tables change between materialisations; atlases re-cluster.
- Compositional confounding in bulk and single-cell disease comparisons; post-mortem confounders (PMI, agonal state,
  RNA integrity); pseudo-replication (cells are not independent samples; donors are).
- Small n in open human imaging (Marek 2022): pre-register effect sizes with intervals, not "significant regions".
- Circularity: defining a gene set or cell type from the data then testing enrichment in the same data.

## Starter investigations (OPEN data only)

| # | Question | Discovery | Independent replication |
| --- | --- | --- | --- |
| 1 | Is schizophrenia SNP heritability enriched near genes specific to cortical excitatory neurons more than to glia (LDSC-SEG style)? | PGC SCZ 2022 European sumstats (figshare 19426775 v7) + ABC WHB taxonomy | FinnGen R12 `F5_SCHZPHR` with the same gene sets (PGC3 may include Finnish cohorts also in FinnGen: unverified; state it) |
| 2 | Are AD GWAS signals enriched in microglia-specific genes, with and without the APOE region? | GWAS Catalog GCST90027158 (Bellenguez 2022) + SEA-AD taxonomy | FinnGen R12 `G6_AD_WIDE` (FinnGen is in Bellenguez stage II only; the stage I GCST file excludes it) |
| 3 | Which cell subclasses lose proportion earliest along AD pathology? | SEA-AD snRNA-seq (pinned bucket version) | a non-Allen AD collection on CELLxGENE (pinned Census) |
| 4 | Is the reciprocal-connection rate above the distance-matched null in fly central brain, per cell class? | FlyWire v783 (Zenodo 10676866) | hemibrain v1.2.1 on overlapping neuropils (needs a human-held neuPrint token) |
| 5 | Do mouse cortical GABAergic subclasses map 1:1 onto human ones with conserved markers? | ABC whole mouse brain (WMB-10X) | human cortex collections on CELLxGENE from other labs; HMBA cross-species metadata |
| 6 | Does the area ordering by response latency hold across recording modalities? | Observatory Neuropixels (DANDI 000021) | Observatory 2-photon (same stimuli; weak, flagged as cross-modality only) |
| 7 | Does the like-to-like connectivity effect in MICrONS survive controlling for soma distance and proofreading status? | MICrONS public tables at one pinned materialisation (CAVE: human-held account) or archived static tables | held-out visual areas of the same volume (stated as within-animal, not independent) |
| 8 | Are developmental expression trajectories of SCZ-prioritised genes (Trubetskoy 2022 list) peaked prenatally? | BrainSpan (Allen API product 24) | PsychENCODE/brainSCOPE derived adult expression as a contrast; GTEx v8 brain tissues (adult contrast only: no independent prenatal replication; PsychENCODE developmental data reuse BrainSpan donors) |

Starter #7 and #6 have no fully independent open replication; they are allowed only as "within-dataset" findings
and must say so. Owner decisions: whether agents may accept PGC terms and FinnGen's form, and whether a human
provides neuPrint/CAVE tokens for #4 and #7.

## Verification (second agent, 2026-12-12)

Starters checked for independence and access. #2: Bellenguez full text puts FinnGen in stage II only, so the
stage I GCST file vs FinnGen is cohort-disjoint (both may still differ in ascertainment). #1: PGC3 may include
Finnish cohorts that are also in FinnGen (unverified, flagged). #8: the "replication" is only an adult contrast;
PsychENCODE developmental data reuse BrainSpan donors. #4/#7 depend on human-held tokens (REG), as stated. No
starter uses UK Biobank, ABCD, ADNI, HCP restricted data or individual-level human genotypes; human data are
summary-level or de-identified open MRI with the re-identification rules above.
