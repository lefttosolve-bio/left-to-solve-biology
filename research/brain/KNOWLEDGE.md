# Research knowledge: brain

Open questions where analysis of public data can help. Every paper below was checked on 2026-12-11 against Europe PMC
(title, authors, journal, year, DOI, PMID and abstract retrieved by DOI); each takeaway paraphrases the abstract.
Dataset numbers refer to [`DATA.md`](DATA.md). Findings from this track are hypotheses about biology, never medical
advice; nothing here diagnoses or treats a neurological or psychiatric condition.

## Q1. How stable is the cell-type taxonomy of the brain across species, donors and technologies?

Atlases now name thousands of transcriptomic clusters, but how many are robust units (reproduced in independent
donors and protocols) and how many conserved across mouse, primate and human is open, as is how to map a new
dataset onto a reference without inventing or merging types.

- Yao Z et al., "A high-resolution transcriptomic and spatial atlas of cell types in the whole mouse brain",
  *Nature* 2023, https://doi.org/10.1038/s41586-023-06812-z, PMID 38092916. ~4.0 M QC-passed scRNA-seq cells plus
  ~4.3 M MERFISH cells organised into 34 classes, 338 subclasses, 1,201 supertypes and 5,322 clusters.
- Siletti K et al., "Transcriptomic diversity of cell types across the adult human brain", *Science* 2023,
  https://doi.org/10.1126/science.add7046, PMID 37824663. >3 M nuclei from ~100 dissections of 3 donors; 461 clusters
  and 3,313 subclusters, organised largely by developmental origin.
- Bakken TE et al., "Comparative cellular analysis of motor cortex in human, marmoset and mouse", *Nature* 2021,
  https://doi.org/10.1038/s41586-021-03465-8, PMID 34616062. >450,000 nuclei; a conserved cross-species consensus
  classification, with species differences in proportions, expression and epigenome.
- Jorstad NL et al., "Comparative transcriptomics reveals human-specific cortical features", *Science* 2023,
  https://doi.org/10.1126/science.ade9516, PMID 37824638. Across five primates, glia diverged more than neurons and
  only a few hundred genes showed human-specific patterning.

**Datasets:** #2 ABC atlas (mouse WMB, human WHB, HMBA cross-species), #4 CELLxGENE (other labs), #1 Allen API.
**Pitfalls:** the human atlas rests on 3 donors, so "cluster reproducibility" across donors has little power;
cluster counts depend on resolution parameters; batch and dissection confound region; 10x v2/v3 and
single-cell vs single-nucleus differ systematically; ortholog mapping loses genes.

## Q2. How much does wiring predict function?

Dense connectomes with co-registered activity (MICrONS) and whole-brain fly connectomes allow tests of rules like
"similarly tuned neurons connect" and of connectome-constrained models; what generalises beyond one animal is open.

- MICrONS Consortium, "Functional connectomics spanning multiple areas of mouse visual cortex", *Nature* 2025,
  https://doi.org/10.1038/s41586-025-08790-w, PMID 40205214. Calcium imaging of ~75,000 neurons co-registered with
  an EM reconstruction of >200,000 cells and 0.5 billion synapses, released openly.
- Ding Z et al., "Functional connectomics reveals general wiring rule in mouse visual cortex", *Nature* 2025,
  https://doi.org/10.1038/s41586-025-08840-3, PMID 40205211. Like-to-like connectivity holds within and across
  layers and areas, including feedback; using a digital twin, they split tuning into feature and spatial components.
- Lappalainen JK et al., "Connectome-constrained networks predict neural activity across the fly visual system",
  *Nature* 2024, https://doi.org/10.1038/s41586-024-07939-3, PMID 39261740. A model with the measured connectivity of
  64 optic-lobe cell types and fitted unknown parameters predicted activity underlying motion computation.
- Dorkenwald S et al., "Neuronal wiring diagram of an adult brain", *Nature* 2024,
  https://doi.org/10.1038/s41586-024-07558-y, PMID 39358518. FlyWire: 139,255 neurons, 5×10^7 chemical synapses,
  with cell-type, nerve, hemilineage and neurotransmitter annotations.

**Datasets:** #6 MICrONS, #7 FlyWire, #8 neuPrint (token), #5 Observatory for functional priors.
**Pitfalls:** MICrONS is one animal (replicate across areas at most); proofreading completeness differs by cell and
materialisation version, so connection probabilities shift between versions (pin the version); synapse detection
false positives/negatives; distance-dependent connection probability must be controlled before claiming a rule.

## Q3. Is fly cell typing reproducible across connectomes?

- Schlegel P et al., "Whole-brain annotation and multi-connectome cell typing of *Drosophila*", *Nature* 2024,
  https://doi.org/10.1038/s41586-024-07686-5, PMID 39358521. 8,453 annotated types in FlyWire; about one-third of
  hemibrain types could not be reliably reidentified, motivating a cross-dataset definition of cell type.

**Datasets:** #7 vs #8 (independent animals). **Pitfalls:** different segmentation and synapse detectors; the
hemibrain covers part of the brain only; left/right comparisons inside one animal are not independent replication.

## Q4. Which genes and cell types carry the genetic risk of psychiatric disorders?

- Trubetskoy V et al., "Mapping genomic loci implicates genes and synaptic biology in schizophrenia", *Nature* 2022,
  https://doi.org/10.1038/s41586-022-04434-5, PMID 35396580. 76,755 cases, 243,649 controls; 287 loci; signal
  concentrated in genes expressed in excitatory and inhibitory CNS neurons; 120 prioritised genes.
- Singh T et al., "Rare coding variants in ten genes confer substantial risk for schizophrenia", *Nature* 2022,
  https://doi.org/10.1038/s41586-022-04556-w, PMID 35396579. 24,248 cases, 97,322 controls (exomes); ultra-rare
  variants in 10 genes (ORs 3–50), incl. GRIN2A and GRIA3; overlap with common-variant loci.
- Cross-Disorder Group of the PGC, "Genomic relationships, novel loci, and pleiotropic mechanisms across eight
  psychiatric disorders", *Cell* 2019, https://doi.org/10.1016/j.cell.2019.11.020, PMID 31835028. 232,964 cases;
  three groups of genetically correlated disorders; 109 pleiotropic loci.
- Skene NG et al., "Genetic identification of brain cell types underlying schizophrenia", *Nat Genet* 2018,
  https://doi.org/10.1038/s41588-018-0129-5, PMID 29785013. Common-variant signal mapped to pyramidal cells, medium
  spiny neurons and some interneurons, not consistently to progenitors or glia.
- Finucane HK et al., "Heritability enrichment of specifically expressed genes identifies disease-relevant tissues
  and cell types", *Nat Genet* 2018, https://doi.org/10.1038/s41588-018-0081-4, PMID 29632380. LDSC-SEG: stratified
  LD score regression on specifically expressed gene sets; 34 of 48 traits enriched in some tissue.

**Datasets:** #16 PGC, #17 FinnGen (R), #15 GWAS Catalog, #2/#4 for cell-type expression, #19 GTEx, #18 PsychENCODE.
**Pitfalls:** sample overlap between discovery and replication sumstats; LD reference must match ancestry; gene-set
size and expression-specificity metric drive enrichments; "neuronal" enrichment partly reflects long genes; PGC
terms forbid re-hosting.

## Q5. What links Alzheimer's disease genetics to cell types and pathology?

- Bellenguez C et al., "New insights into the genetic etiology of Alzheimer's disease and related dementias",
  *Nat Genet* 2022, https://doi.org/10.1038/s41588-022-01024-z, PMID 35379992. 111,326 clinical/proxy cases, 677,663
  controls; 75 loci (42 new); amyloid/tau pathways and microglia implicated.
- Jansen IE et al., "Genome-wide meta-analysis identifies new loci and functional pathways influencing Alzheimer's
  disease risk", *Nat Genet* 2019, https://doi.org/10.1038/s41588-018-0311-9, PMID 30617256. 71,880 cases (incl.
  AD-by-proxy, r_g 0.81 with clinical AD); 29 loci; genes expressed in immune tissues and microglia.
- Mathys H et al., "Single-cell transcriptomic analysis of Alzheimer's disease", *Nature* 2019,
  https://doi.org/10.1038/s41586-019-1195-2, PMID 31042697. 80,660 nuclei from 48 individuals; early changes were
  cell-type specific, late changes shared stress responses; sex differences in responses.

**Datasets:** #15 (GCST90027158), #17 FinnGen `G6_AD_WIDE`, #3 SEA-AD, #2 ABC (SEA-AD taxonomy), #4.
**Pitfalls:** proxy cases (parental history) dilute effects and add survival bias; APOE dominates, so report with and
without the APOE region; post-mortem tissue confounds disease with agonal state and PMI; cell proportions change
with disease (compositional effects); FinnGen may already be in a meta-analysis.

## Q6. When in development are disorder-associated genes expressed?

- Li M et al., "Integrative functional genomic analysis of human brain development and neuropsychiatric risks",
  *Science* 2018, https://doi.org/10.1126/science.aat7615, PMID 30545854. Prenatal-to-adult transcriptome and
  epigenome; a cup-shaped pattern with a late-fetal transition; risk genes converge in co-expression modules.
- Wang D et al., "Comprehensive functional genomic resource and integrative model for the human brain", *Science*
  2018, https://doi.org/10.1126/science.aat8464, PMID 30545857. PsychENCODE adult resource (1,866 individuals):
  enhancers, Hi-C, QTLs; cell-type proportions explain much cross-individual expression variation.
- Gandal MJ et al., "Shared molecular neuropathology across major psychiatric disorders parallels polygenic overlap",
  *Science* 2018, https://doi.org/10.1126/science.aad6469, PMID 29439242. Transcriptomic changes shared across
  autism, schizophrenia, bipolar disorder, depression and alcoholism track their genetic overlap.

**Datasets:** #1 BrainSpan (42 donors), #18 PsychENCODE derived files, #19 GTEx brain, #2 developing mouse cortex.
**Pitfalls:** few donors per developmental window; region sampling differs by age; RNA quality and cell composition
change with age; circularity when gene sets are defined from the same data; Li 2018 (PsychENCODE developmental) is
built on BrainSpan donors, so it is not independent of #1.

## Q7. Which brain–behaviour associations replicate?

- Marek S et al., "Reproducible brain-wide association studies require thousands of individuals", *Nature* 2022,
  https://doi.org/10.1038/s41586-022-04492-9, PMID 35296861. With the median imaging study at ~25 participants,
  brain-wide associations with cognition and mental health are small and need thousands of people to replicate.
- Botvinik-Nezer R et al., "Variability in the analysis of a single neuroimaging dataset by many teams", *Nature*
  2020, https://doi.org/10.1038/s41586-020-2314-9, PMID 32483374. 70 teams, same data and 9 hypotheses: no two
  identical workflows, sizeable variation in conclusions.

**Datasets:** #10 OpenNeuro, #11 FCP-INDI (ABIDE, ADHD-200, HBN). Large cohorts (#20–#22) are REG/CTRL.
**Pitfalls:** open samples are small (the whole point of Marek 2022); site/scanner effects; motion; analytic
flexibility (pre-register the pipeline, not just the hypothesis); never attempt re-identification from images.

## Q8. How is visual information transformed along the cortical hierarchy?

- de Vries SEJ et al., "A large-scale standardized physiological survey reveals functional organization of the
  mouse visual cortex", *Nat Neurosci* 2020, https://doi.org/10.1038/s41593-019-0550-9, PMID 31844315. ~60,000
  neurons, 6 areas, 243 mice; the largest functional class responds reliably to none of the stimuli.
- Siegle JH et al., "Survey of spiking in the mouse visual system reveals functional hierarchy", *Nature* 2021,
  https://doi.org/10.1038/s41586-020-03171-x, PMID 33473216. Neuropixels across 6 cortical and 2 thalamic regions;
  functional connectivity during stimulation mirrors the anatomical hierarchy.

**Datasets:** #5 (2-photon vs Neuropixels as cross-modality replication), #9 DANDI, #6 MICrONS (function + wiring).
**Pitfalls:** calcium indicators and spike sorting differ in which cells they see; anaesthesia/behavioural state;
stimulus sets shared by design, so "replication" across modalities is not independent of stimulus choice.

## Verification (second agent, 2026-12-12)

All 24 DOI/PMID pairs resolved in Europe PMC with matching DOI, first author, journal and year; every takeaway was
re-read against its abstract. Fixed: Gandal 2018 covers five disorders (alcoholism was omitted). Added: Li 2018 uses
BrainSpan donors (independence caveat for Q6). Numbers checked against abstracts include Yao (5,322 clusters),
Siletti (461/3,313), Trubetskoy (76,755/243,649; 287 loci), Singh (ORs 3–50), Bellenguez (111,326/677,663; 75 loci),
Jansen (71,880; r_g 0.81), Mathys (80,660 nuclei, 48 people), Wang (1,866), Botvinik-Nezer (70 teams), de Vries
(~60,000 neurons, 243 mice).
