# Design notes: investigations in `research/gene-regulation/`

Written 2026-12-11. Data in [DATA.md](DATA.md), literature and open questions in [KNOWLEDGE.md](KNOWLEDGE.md).

## How the investigation format applies here

1. **Preregistration** (committed before any validation data is opened): question; hypothesis with a direction and
   a numeric success criterion (e.g. "Spearman ρ of predicted vs observed log-fold-change over held-out
   perturbations ≥ baseline + 0.05"); the mandatory simple baseline(s); the exact discovery and replication
   datasets with accession/version/md5; the split rule (written as code); the metric(s).
2. **Discovery** on one dataset (or a frozen subset). Tuning allowed only here.
3. **Independent replication** on a dataset from another lab, cohort, cell line or technology, run once with the
   frozen code. Report it even when it fails; a failed replication is a valid result.
4. **Sandboxed re-run**: `run.py` fetches pinned files (URL + md5) into a cache, needs no credentials, finishes on a
   CPU in under ~1 h for the checker subset (use pseudobulk files, summary statistics, chromosome subsets), and
   writes the numbers it reports to a JSON file that the checker compares.
5. **Critic** step: a second agent tries to break the result: leakage audit (shared samples/cohorts/cell lines),
   baseline re-implementation, alternative metric, permutation/label-shuffle null.

## Area-specific pitfalls (check every one in the README of an investigation)

- Non-independence through shared origin: GTEx ⊂ eQTLGen and eQTL Catalogue; ENCODE ⊂ ReMap and ChIP-Atlas; STRING
  includes co-expression and text mining; sequence models were trained on ENCODE/GTEx tracks.
- Perturbation benchmarks: metric gaming (MSE on all genes favours the mean), "systematic variation" between
  perturbed and control cells (Systema), splits by cell instead of by perturbed gene.
- Enhancer–gene: distance to TSS is a strong baseline; CRISPRi truth is K562-heavy; promoter-proximal positives.
- Single-cell: batch/donor confounding, cell-type composition, dropout; pin Census LTS builds.
- Genome builds (hg19 vs hg38) and gene-id versions (GENCODE v26 vs v39/v47).
- Multiple testing across tissues/cell types/TFs: preregister the family and correction.
- Scale: genome-wide single-cell files are 10–66 GB; the checker must work from pseudobulk/summary files.

## Starter investigations (open data only)

1. **Do simple baselines still win on genome-wide Perturb-seq when generalising across cell lines?**
   Discovery: Replogle 2022 K562 essential bulk (figshare+ 20029387, `K562_essential_normalized_bulk_01.h5ad`).
   Replication: Replogle RPE1 essential bulk (same record) — the cross-cell-line test, same technology, same lab.
   Norman 2019 GSE133344 / Adamson 2016 GSE90546 are **not** lab-independent: both are Weissman-lab K562
   Perturb-seq, as is Replogle (checked 2026-12-12). Use them as additional K562 benchmarks, and declare in the
   prereg that no lab-independent replication exists inside this set.
   Baselines: training mean; linear model on gene embeddings (as in Ahlmann-Eltze 2025). Metric fixed in advance,
   plus the Systema-style perturbation-specific metric.
2. **Is ABC-style activity×contact better than distance on CRISPRi enhancer–gene pairs outside K562?**
   Discovery: ENCODE CRISPRi benchmark pairs and K562 DNase/H3K27ac (ENCODE accessions to be pinned).
   Replication: a **non-K562** ENCODE CRISPRi screen (the benchmark's `CellType` column carries GM12878, HCT116,
   Jurkat, WTC11 besides K562); held-out genes. **Not Gasperini 2019 as replication:** the ENCODE/Engreitz
   `CRISPR_comparison` benchmark already contains Gasperini2019 as one of its `Dataset` values (checked
   2026-12-12), so it is inside the discovery set, not outside it. If Gasperini is wanted as the replication, the
   discovery set must be filtered to exclude those rows and the filter pinned in the prereg.
3. **Do cell-type-specific eQTLs replicate across independent cohorts?**
   Discovery: eQTL Catalogue release 8, one purified-cell study. Replication: a different study of the same cell
   type in the catalogue (exclude GTEx when the discovery includes GTEx). Statistic: π1 / sign concordance.
4. **Does GTEx whole-blood cis-eQTL direction replicate in eQTLGen, excluding the GTEx cohort's influence?**
   Discovery: GTEx v8 whole blood (API). Replication: eQTLGen phase I (hg19; liftover pinned). Pre-declare that
   overlap exists (GTEx is an eQTLGen cohort) and estimate its effect; this is a methods investigation on
   dependence, not a discovery claim.
5. **Do sequence models get the sign of fine-mapped eQTL effects right for distal variants?**
   Discovery: fine-mapped eQTLs (eQTL Catalogue SuSiE, studies not in model training) with precomputed model scores
   where openly licensed. Replication: another tissue's credible sets. Baseline: distance + promoter overlap.
   Check model licences before running (AlphaGenome terms unverified).
6. **Can GRN inference recover RegulonDB edges from public *E. coli* expression compendia?**
   Discovery: GEO/ArrayExpress *E. coli* series (list pinned in prereg). Ground truth: RegulonDB 14.5.1 TF–gene
   interactions (v11 HT sets on Zenodo, CC BY 4.0). Replication: a disjoint set of series (other labs). Baseline:
   correlation ranking; random-network null.
7. **TF-motif support for trans-eQTL hubs.** Discovery: eQTLGen trans-eQTLs; motifs JASPAR 2026 CORE.
   Replication: motifs from CIS-BP 3.10 direct-evidence subset and binding from ReMap 2022 non-ENCODE datasets.
   Null: GC- and length-matched shuffled sequences.

## What not to do

No dbGaP/EGA/UK Biobank data; no claims about patients; no training on the replication set; no "validation" with
a dataset that shares samples with discovery without saying so.

## Verification (second agent, 2026-12-12)

The seven starter investigations were audited for whether the named replication set is genuinely independent of
discovery (shared cohort, shared cell line, shared lab, shared assay, or containment).

Two changed — both were containment or shared-origin problems, not wording:
- **#1**: Norman 2019 and Adamson 2016 were offered as replications for a Replogle discovery set. All three are
  K562 and all three are Weissman-lab Perturb-seq (Crossref author lists; `cell line: K562` in each GEO series).
  RPE1 remains a valid cross-cell-line replication and is now labelled as same-lab/same-technology.
- **#2**: Gasperini 2019 was offered as the replication for an "ENCODE CRISPRi benchmark" discovery set, but the
  ENCODE/Engreitz `CRISPR_comparison` benchmark table includes `Gasperini2019` as a `Dataset` value (its
  `resources/crispr_data/README.md` documents `Dataset [str: … Nasser2021, Gasperini2019, …]` and
  `CellType [str: K562, GM12878, HCT116, Jurkat, WTC11]`). Replication now points at a non-K562 cell type, with
  the exclusion filter stated as the alternative.

Judged sound as written: **#3** (different study of the same cell type in eQTL Catalogue r8, with GTEx excluded when
discovery includes it — correct, and GTEx's presence among the catalogue's studies was confirmed today). **#4**
(explicitly a methods investigation *about* the GTEx⊂eQTLGen dependence, with the overlap pre-declared; the eQTLGen
cohorts page does list GTEx, so the premise is sound). **#5** (fine-mapped eQTLs from studies not used in model
training; the AlphaGenome licence check before running is the right gate and its terms are still unverified).
**#6** (RegulonDB ground truth vs expression compendia, replication on a disjoint set of series from other labs —
the one investigation here with genuine lab independence; note RegulonDB's incompleteness means absent edges are
often untested rather than negative, as DATA.md #10 says). **#7** (JASPAR discovery vs CIS-BP direct-evidence +
ReMap non-ENCODE replication — acceptable, with the caveat DATA.md #9 already records that CIS-BP and JASPAR draw
partly on the same underlying PBM/ChIP experiments, so treat this as partial rather than full independence).

The "Area-specific pitfalls" list is accurate as written; its GTEx ⊂ eQTLGen / eQTL Catalogue and
ENCODE ⊂ ReMap / ChIP-Atlas claims were both confirmed against the sources today.
