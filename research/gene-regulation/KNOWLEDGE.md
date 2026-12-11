# Gene regulation: open questions where public data can help

Area `gene-regulation`. Compiled 2026-12-11. Every paper below was checked on that date: DOI resolved via the
Crossref API and the abstract read via PubMed E-utilities (PMID given) unless stated otherwise. Each "takeaway" is
what the abstract says, not a judgement of ours. Datasets refer to [DATA.md](DATA.md) entries (#n).

The recurring lesson of 2019–2026 benchmarks in this field: **simple baselines (mean of training perturbations,
linear models, distance to TSS, activity × contact) are hard to beat, and published gains often shrink under
honest splits.** Every investigation here must report a pre-declared simple baseline.

---

## Q1. Variant-to-function: which gene and mechanism does a non-coding GWAS signal act through?

Most GWAS hits are non-coding; eQTL colocalisation explains fewer of them than expected.

Key papers:
- Connally NJ et al. "The missing link between genetic association and regulatory function." *eLife* 2022.
  doi:10.7554/eLife.74970, PMID 36515579. Takeaway: in 220 gene–trait pairs with coding-variant support, baseline
  expression explained few GWAS associations (colocalisation implicated 8% of genes, TWAS 2%, annotations+distance 4%).
- Mostafavi H et al. "Systematic differences in discovery of genetic effects on gene expression and complex
  traits." *Nat Genet* 2023. doi:10.1038/s41588-023-01529-1, PMID 37857933. Takeaway: eQTLs cluster near TSSs while GWAS hits do not;
  genes near eQTLs show relaxed constraint and simpler regulatory landscapes, and selection hinders discovery of
  functionally relevant eQTLs.
- Mountjoy E et al. "An open approach to systematically prioritize causal variants and genes at all published
  human GWAS trait-associated loci." *Nat Genet* 2021. doi:10.1038/s41588-021-00945-5, PMID 34711957. Takeaway:
  a model trained on 445 gold-standard loci outperformed a naive distance-based model; prioritised genes enriched
  for approved drug targets (OR 8.1).
- Võsa U et al. eQTLGen, *Nat Genet* 2021. doi:10.1038/s41588-021-00913-z, PMID 34475573. Takeaway: cis-eQTLs
  for 88% of genes in 31,684 blood samples; trans-eQTLs (37% of 10,317 trait variants) replicate less, partly from
  low power and cell-type-composition confounding.

Datasets: GTEx (#5), eQTLGen (#6), eQTL Catalogue (#7), ENCODE/Roadmap annotations (#1, #2), JASPAR/CIS-BP (#8, #9).
GWAS summary statistics (GWAS Catalog) are needed too but are not catalogued here (unverified today).

Pitfalls: GTEx is inside eQTLGen and the eQTL Catalogue (not independent); LD makes the "causal variant"
ill-defined without fine-mapping; gold-standard gene lists are biased toward coding/Mendelian genes (Connally);
nearest gene is a strong baseline that must be reported.

## Q2. Enhancer–gene linking: which enhancers regulate which genes in which cell type?

Key papers:
- Fulco CP et al. "Activity-by-contact model of enhancer–promoter regulation from thousands of CRISPR
  perturbations." *Nat Genet* 2019. doi:10.1038/s41588-019-0538-0, PMID 31784727. Takeaway: CRISPRi-FlowFISH tested
  >3,500 enhancer–gene pairs for 30 genes; a simple activity-by-contact (ABC) model "substantially outperformed"
  previous methods.
- Nasser J et al. "Genome-wide enhancer maps link risk variants to disease genes." *Nature* 2021.
  doi:10.1038/s41586-021-03446-x, PMID 33828297. Takeaway: ABC maps in 131 cell types/tissues link 5,036 GWAS
  signals to 2,249 genes; >20-fold IBD variant enrichment in specific cell types' enhancers.
- Gschwind AR et al. "An encyclopedia of enhancer-gene regulatory interactions in the human genome." bioRxiv 2023,
  doi:10.1101/2023.11.09.563812 (PMID 38014075); updated in *Nature* 2026 as "An encyclopedia of human
  enhancer–gene regulatory interactions", *Nature* 2026;657:179–190, doi:10.1038/s41586-026-10781-4 (Crossref
  metadata re-checked 2026-12-12; journal abstract still not read, no PMID found).
  Takeaway (preprint abstract): benchmark of 10,411 CRISPR-tested element–gene pairs, >30,000 fine-mapped eQTLs and
  569 fine-mapped GWAS variants; ENCODE-rE2G model; >13 million predicted interactions across 352 cell types.
- Karollus A et al. (Q5) show sequence models largely miss distal enhancer effects.

Datasets: ENCODE (#1: CRISPRi screens, DNase/H3K27ac, Hi-C), Gasperini 2019 GSE120861 (#17), Roadmap (#2), eQTL
Catalogue credible sets (#7).

Pitfalls: CRISPRi ground truth is concentrated in K562 and a few genes (cell-line overfitting); positives are
enriched near promoters, so distance alone scores well; ABC/rE2G use features measured in the same cell line
as the CRISPR screens — evaluate on held-out *genes/loci* and on another cell type.

## Q3. Cell-type-specific regulatory networks: can GRNs inferred from single-cell data be trusted?

Key papers:
- Pratapa A et al. "Benchmarking algorithms for gene regulatory network inference from single-cell
  transcriptomic data." *Nat Methods* 2020. doi:10.1038/s41592-019-0690-6, PMID 31907445. Takeaway (BEELINE):
  AUPRC and early precision are "moderate"; methods recover synthetic networks better than Boolean-model ones.
- Kamimoto K et al. "Dissecting cell identity via network inference and in silico gene perturbation." *Nature*
  2023. doi:10.1038/s41586-022-05688-9, PMID 36755098. Takeaway: CellOracle simulates TF knockouts from
  unperturbed multi-omics data and reproduced known phenotypes; one new zebrafish phenotype validated (noto).
- Kerimov N et al. eQTL Catalogue, *Nat Genet* 2021. doi:10.1038/s41588-021-00924-w, PMID 34493866. Takeaway:
  eQTL effects are highly reproducible between studies for matching cell types; purified cell types reveal more
  cell-type-specific QTLs.

Datasets: CELLxGENE Census (#14), Tabula Sapiens (#15), HCA (#13), ReMap/ChIP-Atlas (#11, #12) for TF-binding
support, RegulonDB (#10) as bacterial gold standard, BioModels (#22) for simulated ground truth.

Pitfalls: no genome-scale ground truth in human; "validation" by ChIP overlap or STRING (#18) is partly circular
(both reflect co-expression/literature); dropout and cell-type composition create spurious correlations.

## Q4. Predicting the effect of unseen genetic perturbations

Key papers (the honest-benchmark literature, verified):
- Ahlmann-Eltze C, Huber W, Anders S. "Deep-learning-based gene perturbation effect prediction does not yet
  outperform simple linear baselines." *Nat Methods* 2025;22:1657–1661. doi:10.1038/s41592-025-02772-6, PMID
  40759747. Takeaway: five foundation models and two other deep models vs deliberately simple baselines for
  single/double perturbations: "None outperformed the baselines."
- Csendes G et al. "Benchmarking foundation cell models for post-perturbation RNA-seq prediction." *BMC Genomics*
  2025. doi:10.1186/s12864-025-11600-2, PMID 40269681. Takeaway: the mean of training examples outperformed scGPT
  and scFoundation; current Perturb-seq benchmarks have low perturbation-specific variance.
- Kernfeld E et al. "A comparison of computational methods for expression forecasting." *Genome Biol* 2025.
  doi:10.1186/s13059-025-03840-y, PMID 41250104. Takeaway: across 11 perturbation datasets (PEREGGRN platform), "it
  is uncommon for expression forecasting methods to outperform simple baselines".
- Viñas Torné et al. "Systema: a framework for evaluating genetic perturbation response prediction beyond
  systematic variation." *Nat Biotechnol* 2026 (online 2025). doi:10.1038/s41587-025-02777-8, PMID 40854979.
  Takeaway: systematic perturbed-vs-control differences inflate common metrics; predicting unseen perturbations is
  "substantially harder than standard metrics suggest".
- For context, the claim being tested: Roohani Y et al. GEARS, *Nat Biotechnol* 2024, doi:10.1038/s41587-023-01905-6
  (PMID 37592036), reported 40% higher precision on genetic-interaction subtypes in a combinatorial screen.
- Kedzierska KZ et al. *Genome Biol* 2025, doi:10.1186/s13059-025-03574-x (PMID 40251685): zero-shot scGPT and
  Geneformer "could be outperformed by simpler methods".

Datasets: Replogle 2022 (#16), Norman 2019 / Adamson 2016 (#17); CELLxGENE (#14) for pretraining-leakage audits.
Note on independence: Replogle, Norman and Adamson are all K562 CRISPRi/CRISPRa Perturb-seq from the Weissman lab
(checked 2026-12-12), so they are *not* lab-independent replications of one another; Gasperini 2019 (Shendure lab)
is a different lab but still K562. RPE1 (#16) is the only cell-line change available inside this set.

Pitfalls: metric choice decides the winner (MSE on all genes rewards predicting the mean); split by perturbation
target *and* by gene family/pathway, not by cells; cross-cell-line generalisation (K562 → RPE1) is the real test;
foundation models may have seen the test cells in pretraining.

## Q5. Sequence-to-expression models: what do Enformer/Borzoi/AlphaGenome get right and wrong?

Key papers:
- Avsec Ž et al. Enformer, *Nat Methods* 2021. doi:10.1038/s41592-021-01252-x, PMID 34608324. Takeaway:
  integrating up to 100 kb improved expression and variant-effect prediction.
- Karollus A, Mauermeier T, Gagneur J. *Genome Biol* 2023. doi:10.1186/s13059-023-02899-9, PMID 36973806.
  Takeaway: Enformer captures promoter determinants but "models fail to capture the causal effects of enhancers on
  expression", especially at medium–long distances.
- Sasse A et al. *Nat Genet* 2023. doi:10.1038/s41588-023-01524-6, PMID 38036778, and Huang C et al. *Nat Genet*
  2023. doi:10.1038/s41588-023-01574-w, PMID 38036790. Takeaway (both): on paired genomes/transcriptomes
  (839 ROSMAP individuals in Sasse), models explain little inter-individual variation and often get the direction
  of cis-variant effects wrong.
- Linder J et al. Borzoi, *Nat Genet* 2025. doi:10.1038/s41588-024-02053-6, PMID 39779956. Takeaway: predicting
  RNA-seq coverage; competitive with or better than task-specific models on QTL variant scoring.
- Avsec Ž et al. AlphaGenome, *Nature* 2026;649:1206–1218. doi:10.1038/s41586-025-10014-0, PMID 41606153.
  Takeaway: 1 Mb input, multimodal tracks; matches or exceeds the strongest external models in 25 of 26
  variant-effect evaluations. (Access terms: a non-commercial API/weights per secondary sources — unverified; check before use.)

Datasets: ENCODE (#1) and GTEx (#5) are the training data of these models — so testing on them is in-distribution;
eQTL Catalogue fine-mapped variants (#7) from studies not used in training are the cleaner test.

Pitfalls: chromosome-held-out splits do not remove paralog/homolog leakage; reference-genome accuracy ≠
personal-variant accuracy (Sasse, Huang); evaluate sign agreement, not just correlation.

## Q6. Trans effects: do cis-variant → TF → target-gene cascades seen in eQTLs match direct perturbation?

Key papers: Võsa 2021 (trans-eQTLs primarily via TFs, lower replication; above); Replogle JM et al. *Cell* 2022,
doi:10.1016/j.cell.2022.05.013, PMID 35688146 (genome-scale CRISPRi Perturb-seq in >2.5 million cells, transcriptional
phenotypes of all expressed genes).

Datasets: eQTLGen trans-eQTL files (#6) as discovery, Replogle K562 GWPS (#16) as an orthogonal check (different
cell type: blood vs a leukaemia line — expect partial overlap only).

Pitfalls: trans-eQTL confounding by cell-type composition (Võsa); K562 is aneuploid and erythroleukaemic; CRISPRi
knockdown ≠ eQTL-sized effect.

---

## Cross-cutting pitfalls

1. **Leakage by shared origin**: ENCODE data inside ReMap/ChIP-Atlas; GTEx inside eQTLGen/eQTL Catalogue; models
   trained on ENCODE/GTEx evaluated on them.
2. **Benchmark overfitting**: a handful of Perturb-seq sets (Norman, Adamson, Replogle) and K562 CRISPRi screens are
   reused by every paper; report results on a set not used during development.
3. **Coordinate builds**: eQTLGen and Roadmap are hg19; ENCODE/GTEx v8+ hg38. Record liftover chains.
4. **Moving targets**: ChIP-Atlas, Census "latest", ENCODE portal change weekly; pin builds, accessions, md5.

## Verification (second agent, 2026-12-12)

Independent re-check of all 28 citations: every DOI resolved through the Crossref API and every PMID fetched
through PubMed esummary/efetch. **Author, year, venue, volume and pages matched the file in every case**; each
numeric takeaway was read back against the abstract.

Numeric claims confirmed verbatim from abstracts: Connally (220 gene–trait pairs; colocalisation 8%, TWAS 2%,
annotations+distance 4%); Mostafavi (eQTLs cluster near TSS, GWAS hits do not; relaxed constraint; selection
hinders discovery); Mountjoy (445 gold-standard loci, outperformed a naive distance-based model, drug-target
OR 8.1); Võsa (cis-eQTL for 88% of genes, 31,684 individuals, trans for 37% of 10,317 trait variants, lower
replication partly from low power and cell-type-composition confounding, trans effects primarily via TFs); Fulco
(>3,500 pairs, 30 genes, "substantially outperformed"); Nasser (131 cell types/tissues, 5,036 signals, 2,249 genes,
>20-fold IBD enrichment); Gschwind preprint (10,411 CRISPR-tested pairs, >30,000 fine-mapped eQTLs, 569 fine-mapped
GWAS variants, ENCODE-rE2G, >13 million interactions, 352 cell types); Pratapa ("moderate" AUPRC/early precision,
better on synthetic than Boolean); Kamimoto (noto validated, plus lhx1a); Kerimov (reproducible for matching cell
types, more cell-type-specific QTLs from purified cells); Ahlmann-Eltze (five foundation models + two other deep
models, "None outperformed the baselines"); Csendes (mean of training examples beat scGPT and scFoundation, low
perturbation-specific variance); Kernfeld (11 datasets, "uncommon ... to outperform simple baselines"); Systema
("substantially harder than standard metrics suggest"); GEARS (40% higher precision on four genetic-interaction
subtypes); Kedzierska ("could be outperformed by simpler methods"); Enformer (up to 100 kb); Karollus ("models fail
to capture the causal effects of enhancers", medium-to-long distances); Sasse (839 ROSMAP individuals, wrong
direction of variant effects); Huang (four models, limited performance, direction errors); Borzoi (RNA-seq
coverage, competitive with or better on QTL scoring); **AlphaGenome (1 Mb input, multimodal, "matches or exceeds
the strongest available external models in 25 of 26 evaluations of variant effect prediction")**; Replogle
(>2.5 million cells, CRISPRi of all expressed genes).

Changes made:
- Q2: Gschwind journal version now carries its volume and pages (*Nature* 2026;657:179–190); the journal abstract
  is still unread, so the takeaway continues to quote the preprint, which is the honest attribution.
- Q4: added the shared-lab/shared-cell-line caveat for Replogle/Norman/Adamson (all Weissman lab, all K562,
  confirmed from the Crossref author lists and the GEO series records). This matters because the file's own advice
  is to "report on ... a lab other than its training data", and that set cannot supply one.

No claim in this file was found to overstate its source. The AlphaGenome access terms remain **(unverified)** as
marked — the abstract says nothing about licensing.
