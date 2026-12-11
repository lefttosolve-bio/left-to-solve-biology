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
   Replication: Replogle RPE1 essential bulk (same record) and Norman 2019 GSE133344 / Adamson 2016 GSE90546.
   Baselines: training mean; linear model on gene embeddings (as in Ahlmann-Eltze 2025). Metric fixed in advance,
   plus the Systema-style perturbation-specific metric.
2. **Is ABC-style activity×contact better than distance on CRISPRi enhancer–gene pairs outside K562?**
   Discovery: ENCODE CRISPRi benchmark pairs and K562 DNase/H3K27ac (ENCODE accessions to be pinned).
   Replication: Gasperini 2019 (GSE120861) pairs, or a non-K562 ENCODE CRISPRi screen; held-out genes.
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
