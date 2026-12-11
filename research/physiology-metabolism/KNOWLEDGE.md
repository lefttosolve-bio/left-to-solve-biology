# Research knowledge: physiology and metabolism

Open questions where analysis of public data can help. Every paper was checked on 2026-12-11 against Europe PMC
(title, authors, journal, year, DOI, PMID, abstract retrieved by DOI or PMID); each takeaway paraphrases the
abstract. Dataset numbers refer to [`DATA.md`](DATA.md). Findings are hypotheses, never medical advice: nothing here
should be used to diagnose, classify or treat a person.

## Q1. Is type 2 diabetes made of discrete subtypes, or of continuous processes?

Clustering of clinical variables gave "novel subgroups"; genetics gives soft clusters of loci by mechanism. Open:
whether subgroups add predictive value over simple continuous features, whether they are stable across ancestries
and over time, and how genetic clusters relate to clinical ones.

- Ahlqvist E et al., "Novel subgroups of adult-onset diabetes and their association with outcomes: a data-driven
  cluster analysis of six variables", *Lancet Diabetes Endocrinol* 2018, https://doi.org/10.1016/S2213-8587(18)30051-2,
  PMID 29503172. k-means/hierarchical clustering of 8,980 new cases on GADA, age, BMI, HbA1c, HOMA2-B and HOMA2-IR,
  linked to complications and medication, replicated in three cohorts.
- Dennis JM et al., "Disease progression and treatment response in data-driven subgroups of type 2 diabetes compared
  with models based on simple clinical features", *Lancet Diabetes Endocrinol* 2019,
  https://doi.org/10.1016/S2213-8587(19)30087-7, PMID 31047901. Re-derived the clusters in the ADOPT trial (n=4,351)
  and found the clusters reproduced, but age at diagnosis alone explained similar variation in glycaemic progression,
  baseline eGFR predicted kidney disease better, and simple clinical features outperformed clusters for choosing
  therapy.
- Udler MS et al., "Type 2 diabetes genetic loci informed by multi-trait associations point to disease mechanisms
  and subtypes: a soft clustering analysis", *PLoS Med* 2018, https://doi.org/10.1371/journal.pmed.1002654,
  PMID 30240442. Bayesian NMF on T2D loci × trait associations groups loci into mechanistic clusters.
- Suzuki K et al., "Genetic drivers of heterogeneity in type 2 diabetes pathophysiology", *Nature* 2024,
  https://doi.org/10.1038/s41586-024-07019-6, PMID 38374256. 2,535,601 people (428,452 cases); 1,289 signals at 611
  loci; eight clusters with distinct cardiometabolic profiles, enriched in islet, adipocyte, endothelial chromatin.
- Smith K et al., "Multi-ancestry polygenic mechanisms of type 2 diabetes", *Nat Med* 2024,
  https://doi.org/10.1038/s41591-024-02865-3, PMID 38443691. 650 variants × 110 traits from 37 GWAS (>1.4 M people)
  give 12 genetic clusters, assessed in two biobanks across five ancestry groups.

**Datasets:** #7 open T2D/MAGIC/GIANT sumstats (D), #10 FinnGen (R), #5 NHANES for clinical-variable distributions.
Clinical cluster replication needs cohort data that are CTRL (UK Biobank) — not available to agents.
**Pitfalls:** k-means always returns k clusters; clusters on HOMA indices inherit HOMA assumptions; Suzuki/Mahajan
full sumstats are not in the GWAS Catalog (DATA.md #8), so open replications use smaller GWAS; cluster labels are
not identifiable across runs (match by centroid/trait profile).

## Q2. What is the genetic architecture of insulin resistance and glycaemic traits?

- Lotta LA et al., "Integrative genomic analysis implicates limited peripheral adipose storage capacity in the
  pathogenesis of human insulin resistance", *Nat Genet* 2017, https://doi.org/10.1038/ng.3714, PMID 27841877.
  53 loci for an insulin-resistance phenotype (fasting insulin adj. BMI, low HDL, high TG), linked to lower
  peripheral fat mass; implicates CCDC92, DNAH10, L3MBTL3.
- Chen J et al., "The trans-ancestral genomic architecture of glycemic traits", *Nat Genet* 2021,
  https://doi.org/10.1038/s41588-021-00852-9, PMID 34059833. Up to 281,416 people without diabetes (30% non-European);
  242 loci for fasting glucose, 2-h glucose, HbA1c and fasting insulin; 80% without between-ancestry heterogeneity.
- Mahajan A et al., "Multi-ancestry genetic study of type 2 diabetes highlights the power of diverse populations for
  discovery and translation", *Nat Genet* 2022, https://doi.org/10.1038/s41588-022-01058-3, PMID 35551307.
  180,834 cases, 1,159,055 controls (48.9% non-European); 237 loci, 338 signals.

**Datasets:** #7 MAGIC sumstats per ancestry (GCST90002227–48), #10 FinnGen, #17 GTEx (adipose, liver, muscle).
**Pitfalls:** fasting insulin is noisy and assay-dependent; BMI adjustment can induce collider bias; HbA1c loci
include erythrocyte (non-glycaemic) loci; ancestry-specific LD for fine-mapping.

## Q3. How do adiposity loci act, and which tissue mediates them?

- Yengo L et al., "Meta-analysis of genome-wide association studies for height and body mass index in ∼700000
  individuals of European ancestry", *Hum Mol Genet* 2018, https://doi.org/10.1093/hmg/ddy271, PMID 30124842.
  GIANT + UK Biobank, N ~700,000; 941 near-independent BMI SNPs at P < 1×10^-8.
- Claussnitzer M et al., "FTO obesity variant circuitry and adipocyte browning in humans", *N Engl J Med* 2015,
  https://doi.org/10.1056/NEJMoa1502214, PMID 26287746. The FTO risk allele represses mitochondrial thermogenesis in
  adipocyte precursors via a regulatory circuit (shown with perturbations including CRISPR-Cas9 editing).

**Datasets:** #7 (GCST006900), #9 GIANT files, #17 GTEx. **Pitfalls:** expression-based tissue enrichment depends on the specificity metric; GIANT 2018 includes UK Biobank (pick
replication outside it, e.g. FinnGen BMI endpoints, unverified names).

## Q4. Can genome-scale metabolic models predict metabolic drug targets?

- Brunk E et al., "Recon3D enables a three-dimensional view of gene variation in human metabolism", *Nat Biotechnol*
  2018, https://doi.org/10.1038/nbt.4072, PMID 29457794. 3,288 ORFs, 13,543 reactions, 4,140 metabolites, linked to
  protein structures; used to characterise disease mutations and drug responses. (BiGG's Recon3D JSON today lists
  10,600 reactions: a different count/version of the model; record which one you use.)
- Thiele I et al., "Personalized whole-body models integrate metabolism, physiology, and the gut microbiome",
  *Mol Syst Biol* 2020, https://doi.org/10.15252/msb.20198982, PMID 32463598. Two sex-specific whole-body
  reconstructions (26 organs, 6 blood cell types, >80,000 reactions) recapitulate inter-organ cycles.
- Mardinoglu A et al., "Genome-scale metabolic modelling of hepatocytes reveals serine deficiency in patients with
  non-alcoholic fatty liver disease", *Nat Commun* 2014, https://doi.org/10.1038/ncomms4083, PMID 24419221.
  iHepatocytes2322 applied to NAFLD transcriptomes; proposes biomarkers and serine deficiency.
- Minikel EV et al., "Refining the impact of genetic evidence on clinical success", *Nature* 2024,
  https://doi.org/10.1038/s41586-024-07316-0, PMID 38632401. Drug mechanisms with genetic support are 2.6× more
  likely to succeed; success rises with confidence in the causal gene.

**Datasets:** #11 BiGG, #12 Recon3D/VMH, #17 GTEx (tissue contexts), #7 for genetic support, #18 trials as outcomes.
**Pitfalls:** flux-balance predictions depend on objective, exchange bounds and medium; gap-filled reactions are
weakly supported; "essential gene" predictions need comparison with an independent essentiality or trial outcome
set, defined before running the model.

## Q5. How heterogeneous are glucose responses in daily life, and what explains them?

- Hall H et al., "Glucotypes reveal new patterns of glucose dysregulation", *PLoS Biol* 2018,
  https://doi.org/10.1371/journal.pbio.2005143, PMID 30040822. CGM shows frequent postprandial elevations and
  between-person variability to identical meals; physiology underlying dysglycaemia varies widely.
- Zeevi D et al., "Personalized nutrition by prediction of glycemic responses", *Cell* 2015,
  https://doi.org/10.1016/j.cell.2015.11.001, PMID 26590418. 800 people, 46,898 meals: high variability to identical
  meals; a model using blood, diet, anthropometrics, activity and microbiome predicted responses, validated in 100.
- Zhao Q et al., "Chinese diabetes datasets for data-driven machine learning", *Sci Data* 2023,
  https://doi.org/10.1038/s41597-023-01940-7, PMID 36653358. Open CGM + clinical data for 12 T1D and 100 T2D patients.

**Datasets:** #1b CGMacros, #1a BIG IDEAs, #1c BUT CGM, #2 Shanghai. The Zeevi cohort data are not in this catalogue.
**Pitfalls:** tiny n (16–100 people); CGM sensor lag and calibration differ by device; self-reported meals;
within-person meals are not independent; NonCommercial-ShareAlike licence on CGMacros.

## Q6. Which circulating metabolites precede type 2 diabetes?

- Wang TJ et al., "Metabolite profiles and the risk of developing diabetes", *Nat Med* 2011,
  https://doi.org/10.1038/nm.2307, PMID 21423183. Among 2,422 normoglycaemic people followed 12 years, isoleucine,
  leucine, valine, tyrosine and phenylalanine predicted diabetes; replicated in an independent cohort.

**Datasets:** #15 MetaboLights, #16 Metabolomics Workbench (41 "diabetes" studies), #7 metabolite GWAS for MR.
**Pitfalls:** platforms (NMR vs LC-MS) and units differ; cross-sectional case–control studies cannot show precedence;
fasting status and medication (metformin) confound; per-study licences (often NC-ND).

## Q7. In which tissues and cell types do metabolic risk variants act?

- GTEx Consortium, "The GTEx Consortium atlas of genetic regulatory effects across human tissues", *Science* 2020,
  https://doi.org/10.1126/science.aaz1776, PMID 32913098. v8: 15,201 RNA-seq samples, 49 tissues, 838 donors;
  regulatory associations for almost all genes; cell composition is key to tissue specificity.
- Suzuki 2024 (Q1) reports cluster-specific enrichment in islet, adipocyte and endothelial open chromatin.

**Datasets:** #17 GTEx, #7 sumstats. **Pitfalls:** bulk pancreas is dominated by exocrine tissue, so islet signals are
diluted (general knowledge, not checked against GTEx documentation today); colocalisation needs matching builds (MAGIC files are GRCh37, Bellenguez-style files GRCh38) and LD.

## Verification (second agent, 2026-12-12)

All 19 papers (incl. Ahlqvist and Dennis, whose DOIs contain parentheses) resolved in Europe PMC with matching DOI,
first author, journal and year; takeaways re-read against abstracts, including Dennis 2019 ("simple clinical
features outperformed clusters to select therapy"), Suzuki 2024 (2,535,601; 428,452 cases; 1,289 signals, 611 loci),
Chen 2021 (281,416; 242 loci), Mahajan 2022 (180,834/1,159,055; 237 loci), Yengo 2018 (941 BMI SNPs), Recon3D
(13,543 reactions), Minikel 2024 (2.6×), Wang 2011 (2,422; 12 years). No errors found. Verma 2024 (DATA.md #7) also
confirmed (PMID 39024449).
