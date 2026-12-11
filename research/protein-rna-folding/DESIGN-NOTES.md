# Design notes: investigations in `research/protein-rna-folding/`

Written 2026-12-11. Data in [DATA.md](DATA.md), literature and open questions in [KNOWLEDGE.md](KNOWLEDGE.md).

## How the investigation format applies here

1. **Preregistration**, committed before any replication data is touched: the question; a hypothesis with a
   direction and a numeric criterion; the baseline(s) that must be beaten; the exact datasets with version, URL and
   md5; **the split rule as code** (identity threshold and clustering tool, or family/fold label source, or PDB
   release-date cutoff); the metric and how it is aggregated (per assay/target, then averaged).
2. **Discovery**: fit, tune, inspect on the discovery split only.
3. **Independent replication**: the frozen code, run once, on a set that is independent in the sense declared —
   below a sequence-identity cutoff, in different Pfam families or CATH topologies, from a different assay or lab,
   or deposited after a date. Report it whatever it shows.
4. **Sandboxed re-run**: `run.py` downloads the pinned files (checking md5) into a cache, runs offline afterwards,
   uses CPU only, and finishes in ~1 h on a subset defined in the prereg (e.g. the Tsuboyama `Data_tables_for_figs`
   tables instead of the 1 GB processed set; ProteinGym reference CSV + a named subset of assays; ArchiveII instead
   of all of bpRNA). It writes every reported number to a JSON file for exact comparison.
5. **Critic**: a second agent attempts (a) a leakage audit — compute the maximum similarity between each test item
   and the training set and report the distribution; (b) the baseline re-implemented independently; (c) a null
   (shuffled labels, randomised mutations, template-free subsets); (d) a check that the claimed licence permits what
   was done.

## Area-specific pitfalls

- **Homology leakage is the default failure.** Random splits of ProteinGym, SKEMPI, bpRNA, ArchiveII or PDB are not
  evidence. Use MMseqs2 clustering at a stated identity, or Pfam/CATH/Rfam labels, or a release-date cutoff.
- **Pretraining contamination.** ESM/AlphaFold saw UniProt and pre-2021 PDB; a "new" protein with an old homologue
  is not new. State what the model could have seen and why the test is still informative.
- **Benchmark overfitting.** These benchmarks are in every method paper's loop; prefer MaveDB score sets or PDB
  entries deposited after the benchmark's freeze.
- **Antisymmetry and physical validity**: ΔΔG(A→B) = −ΔΔG(B→A) (Usmanova 2018; Pancotti 2022); poses must pass
  PoseBusters-style checks; RNA structures must have valid base pairs.
- **RNA-specific**: PDB RNA entries are dominated by ribosomes/tRNA; template availability explains most CASP16
  accuracy; always report the best template similarity per target.
- **Redundancy weighting**: one complex yields many SKEMPI rows; one family yields thousands of bpRNA structures.
  Aggregate per target/family before averaging.
- **Licences**: ChEMBL CC BY-SA 3.0 (derived tables inherit share-alike); AlphaFold Kinome CC BY-NC;
  bpRNA, SCOP2, RNA-Puzzles repo licences unverified; **PDBbind unverified — do not use as a checker input.**
- **Size**: single files run to tens of GB (AlphaFold DB bulk, CELLxGENE-style atlases are not the issue here, but
  `Processed_K50_dG_datasets.zip` is 1 GB and ProteinGym score archives several GB). Pick the smallest sufficient file.

## Starter investigations (open data only)

1. **How much of ΔΔG-predictor accuracy survives a fold-level split?**
   Discovery: Tsuboyama mega-scale ΔG tables (Zenodo 7992926, v2_230420). Replication: domains in CATH topologies
   absent from the discovery split (CATH v4.4.0 labels). **Not** the ProteinGym v1.3 stability assays: 64 of its 66
   are Tsuboyama assays (checked 2026-12-12), so they are the same data; `A4_HUMAN_Seuma_2022` and
   `ESTA_BACSU_Nutschel_2020` are the only independent ones, and two assays are too few for a replication claim.
   Baselines: hydrophobicity/relative-solvent-accessibility linear model; substitution-matrix score. Also report the
   forward/reverse antisymmetry error.
2. **Do zero-shot variant-effect predictors hold up on assays published after ProteinGym v1.3?**
   Discovery: ProteinGym v1.3 scores for calibration only. Replication: MaveDB score sets published after
   2025-04-13 (the v1.3 file date) for proteins not in ProteinGym, licence checked per set. Baseline: per-position
   conservation from a Pfam/UniProt MSA.
3. **Is RNA 3D accuracy in CASP16 explained by template similarity alone?**
   Discovery: CASP16 nucleic-acid targets + released models (predictioncenter download area). Replication:
   RNA-Puzzles standardised submissions for puzzles not in CASP. Analysis: regress per-target accuracy on the best
   pre-cutoff PDB template similarity; the hypothesis to pre-register is that the residual ranking of methods is
   not significant (as Kretsch 2025 suggests).
4. **Secondary-structure models vs the thermodynamic baseline, leave-family-out.**
   Discovery: bpRNA-1m (deduplicated by family). Replication: ArchiveII from the Dryad CC0 copy
   (doi:10.5061/dryad.79cnp5j95), families disjoint from the discovery set. The family-disjoint split is what makes
   this a replication at all: ArchiveII and bpRNA-1m draw on the same upstream sources (CRW rRNA, tRNA, SRP,
   RNase P, tmRNA), so individual sequences recur between them — dedupe by sequence as well as by family. Baseline: Turner-parameter folding
   (RNAfold/ViennaRNA, pinned version). Metric: F1 of base pairs, per family then averaged.
5. **How much of interface ΔΔG prediction is complex memorisation?**
   Discovery: SKEMPI 2.0 rows for complexes in one half of a protein-similarity clustering. Replication: the other
   half (no shared partner above the stated identity). Baselines: mean ΔΔG; interface-burial-only model; a
   nearest-complex look-up (the Volkov 2022 memorisation control).
6. **Can public data detect alternative conformational states, and does pLDDT warn us?**
   Discovery: pairs of PDB entries for the same UniProt accession with large structural divergence (define the
   threshold in the prereg), sourced via the RCSB search API. Replication: a held-out set of fold-switching
   proteins (defined from PDB alone, with the Chakravarty 2022 list as a cross-check, not as training). Analysis:
   whether AlphaFold DB pLDDT distinguishes the two states' residues.
7. **Affinity prediction without PDBbind: a leakage-controlled baseline on open data.**
   Discovery: ChEMBL 37 activities for a target family (CC BY-SA; record that derived tables inherit it) or
   BindingDB staff-curated (CC BY 4.0) records. Replication: held-out targets below a stated sequence-identity
   threshold, plus BindingDB records added after a date. BindingDB *imports* ChEMBL, so a ChEMBL discovery set and a
   BindingDB replication set overlap unless the replication is filtered to BindingDB staff-curated rows (the
   licence column does this for you); state the filter in the prereg. Baselines: ligand-only model and nearest-ligand look-up.
8. **Does a model's apparent gain vanish under a PDB release-date cutoff?** (methods investigation)
   Take any published structure- or affinity-prediction comparison that used a random split, re-split by
   `rcsb_accession_info.initial_release_date`, and report the change. Discovery and replication are the two sides
   of the date cutoff; the claim is about evaluation, not about biology.

## What not to do

No controlled-access data (none is needed here); no PDBbind until its licence is verified; no wet-lab or clinical
claims; no training on the replication split; no reporting a random-split number as a generalisation result.

## Verification (second agent, 2026-12-12)

The eight starter investigations were audited specifically for whether the named replication set is genuinely
independent of the discovery set (homology, shared assay, shared lab, shared upstream database).

Three changed:
- **#1 (ΔΔG fold split)** had a real train/test identity problem: ProteinGym v1.3's stability assays are 64/66
  Tsuboyama 2023 assays, so they cannot replicate a Tsuboyama discovery set. Replaced with the CATH-topology split
  alone; see DATA.md #8/#10.
- **#4 (secondary structure)**: ArchiveII and bpRNA-1m share upstream source databases, so sequence-level dedupe is
  now required alongside the family-disjoint split.
- **#7 (affinity)**: BindingDB imports ChEMBL, so the staff-curated filter is now stated as load-bearing, not
  optional.

Judged sound as written: **#2** (MaveDB sets published after the 2025-04-13 ProteinGym v1.3 file date, for proteins
absent from ProteinGym — a clean temporal + disjoint-protein split; the v1.3 file date was re-confirmed from the
zip's Last-Modified header today). **#3** (CASP16 discovery, RNA-Puzzles puzzles *not in CASP* as replication — the
exclusion is necessary and is stated, since the RNA-Puzzles organisers co-assess the CASP RNA category and targets
are shared between the two; keep the exclusion list explicit in the prereg). **#5** (SKEMPI split by
protein-similarity clustering with no shared partner above the stated identity — the right unit, given that one
complex contributes many of the 7,085 rows). **#6** (fold-switching: PDB-derived definition with the Chakravarty
2022 list as cross-check, not as training — correctly avoids label circularity). **#8** (methods investigation on
a PDB release-date re-split; discovery/replication are the two sides of the cutoff, which is legitimate because the
claim is about evaluation rather than biology).

One residual caveat that no split can remove, and which the "Pretraining contamination" bullet already states: ESM
and AlphaFold saw UniProt and pre-2021 PDB, so for #1, #2, #5 and #6 the honest framing is "held out from
fine-tuning", not "unseen". Every investigation should report the maximum similarity between each test item and the
pretraining corpus, as the Critic step (a) requires.
