# Protein and RNA structure/fitness: open questions where public data can help

Area `protein-rna-folding`. Compiled 2026-12-11. Every paper was checked that day: DOI resolved through the Crossref
API and the abstract read through PubMed E-utilities (PMID given), bioRxiv API, or the arXiv API, as noted. Each
takeaway is what the abstract states. Datasets refer to [DATA.md](DATA.md) entries (#n).

The recurring lesson here is different from gene regulation: the data is excellent, but **test sets leak through
homology**. A method that looks state of the art on a random split of PDB/PDBbind/bpRNA often collapses under a
sequence-identity, family or fold split, or a temporal cutoff.

---

## Q1. Variant effect prediction: how well do we predict function from sequence, honestly measured?

Key papers:
- Livesey BJ, Marsh JA. "Updated benchmarking of variant effect predictors using deep mutational scanning."
  *Mol Syst Biol* 2023;19:e11474. doi:10.15252/msb.202211474, PMID 37310135. Takeaway: 55 predictors on DMS data
  for 26 human proteins with "minimal data circularity"; many top performers are unsupervised (EVE, DeepSequence and
  ESM-1v, the last ranked first overall), though the abstract also notes strong recent supervised VEPs (VARITY);
  VEP–DMS agreement correlates with clinical-variant performance.
- Frazer J et al. EVE. *Nature* 2021;599:91–95. doi:10.1038/s41586-021-04043-8, PMID 34707284. Takeaway: a deep
  generative model trained only on sequence variation across organisms, with no disease labels, outperforms
  label-trained methods and is on par with high-throughput experiments.
- Cheng J et al. AlphaMissense. *Science* 2023;381:eadg7492. doi:10.1126/science.adg7492, PMID 37733863.
  Takeaway: structure-informed, fine-tuned on population frequency; state of the art across benchmarks without
  training on them; classifies 89% of possible human missense variants as likely benign or likely pathogenic.
- Notin P et al. ProteinGym. bioRxiv 2023, doi:10.1101/2023.12.07.570727 (abstract read via bioRxiv API).
  Takeaway: over 250 standardised DMS assays plus curated clinical sets, with zero-shot and supervised protocols,
  because comparing models across "distinct, often contrived" datasets is otherwise impossible.

Datasets: ProteinGym (#8) discovery; MaveDB (#9) score sets published after a model's cut-off for replication;
UniProt/Pfam/CATH (#4, #5, #7) for the split; clinical labels only as a secondary, circularity-prone endpoint.

Pitfalls: **circularity** — supervised predictors trained on ClinVar evaluated on ClinVar-derived labels; assay
quality varies enormously (Livesey: "some DMS datasets perform exceptionally ... others are poor"); ProteinGym is
public and in everyone's development loop; Spearman per assay then averaged, versus pooled, changes rankings.

## Q2. Protein stability (ΔΔG): do predictors generalise, and are they even antisymmetric?

Key papers:
- Tsuboyama K et al. "Mega-scale experimental analysis of protein folding stability in biology and design."
  *Nature* 2023;620:434–444. doi:10.1038/s41586-023-06328-6, PMID 37468638. Takeaway: cDNA display proteolysis
  measures up to 900,000 domains per week; ~776,000 curated stabilities for all single and selected double mutants
  of 331 natural and 148 designed domains (40–72 aa).
- Pancotti C et al. *Brief Bioinform* 2022;23:bbab555. doi:10.1093/bib/bbab555, PMID 35021190. Takeaway: on 669
  variants absent from the usual training sets, 21 tools reach Pearson 0.21–0.50 for direct variants and 0–0.45 for
  the reverse variants; antisymmetric methods do better (0.51–0.62) and all tools compress the ΔΔG range.
- Usmanova DR et al. *Bioinformatics* 2018;34:3653–3658. doi:10.1093/bioinformatics/bty340, PMID 29722803.
  Takeaway: a self-consistency (reciprocity) test with no experimental values reveals an inherent bias in FoldX,
  Eris, Rosetta and I-Mutant.
- Dieckhaus H et al. ThermoMPNN. *PNAS* 2024;121:e2314853121. doi:10.1073/pnas.2314853121, PMID 38285937.
  Takeaway: transfer learning from ProteinMPNN plus the mega-scale dataset gives state-of-the-art ΔΔG prediction
  with a lightweight model.

Datasets: Tsuboyama Zenodo (#10) discovery; MaveDB (#9) replication; CATH/SCOP (#5, #6) for fold-level splits.
**Not a replication for Tsuboyama:** 64 of the 66 `Stability` assays in ProteinGym v1.3 are Tsuboyama 2023 assays
(checked in `DMS_substitutions.csv`, 2026-12-12); only `A4_HUMAN_Seuma_2022` and `ESTA_BACSU_Nutschel_2020` are
independent of it.

Pitfalls: forward/reverse asymmetry (a valid free prereg check: ΔΔG(A→B) = −ΔΔG(B→A)); S669/Ssym-style sets overlap
older training data; Tsuboyama domains are tiny and partly de novo designed — generalisation to large multi-domain
proteins is the open question; range compression means correlation looks fine while absolute values do not.

## Q3. Binding and affinity: how much is memorisation?

Key papers:
- Volkov M et al. "On the Frustration to Predict Binding Affinities from Protein–Ligand Structures with Deep
  Neural Networks." *J Med Chem* 2022;65:7946–7958. doi:10.1021/acs.jmedchem.2c00487, PMID 35608179. Takeaway:
  explicit protein–ligand interaction descriptions give no advantage over ligand-only or protein-only descriptors;
  simple nearest-neighbour models do well, so "memorization largely dominates true learning".
- Buttenschoen M et al. PoseBusters. *Chem Sci* 2024;15:3130–3139. doi:10.1039/D3SC04185A, PMID 38425520.
  Takeaway: deep-learning docking methods often produce physically invalid poses and do not generalise to novel
  sequences; RMSD alone is not a sufficient criterion.
- Durairaj J et al. PLINDER. bioRxiv 2024, doi:10.1101/2024.07.17.603955 (abstract read). Takeaway: 449,383
  annotated protein–ligand systems with splits that minimise task-specific leakage; DiffDock retrained on
  different splits shows the difference.
- Jankauskaitė J et al. SKEMPI 2.0. *Bioinformatics* 2019;35:462–469. doi:10.1093/bioinformatics/bty635
  (Crossref title checked; abstract not read today). The standard interface-ΔΔG benchmark.
- Abramson J et al. AlphaFold 3. *Nature* 2024;630:493–500. doi:10.1038/s41586-024-07487-w, PMID 38718835.
  Takeaway: a single diffusion-based model reports far greater accuracy than docking tools for protein–ligand and
  than specialised predictors for protein–nucleic-acid complexes.

Datasets: SKEMPI 2.0 (#11), BindingDB (#21), ChEMBL 37 (#22), PLINDER (#23), PDB (#1). **Avoid PDBbind** as a
checker input: its licence could not be verified today (#20).

Pitfalls: ligand-similarity and pocket-similarity leakage; one complex contributing dozens of SKEMPI rows;
assay heterogeneity (Ki vs IC50 vs Kd, different labs) in ChEMBL/BindingDB; share-alike licence on ChEMBL-derived
tables.

## Q4. Conformational ensembles: single structures are not the answer

Key papers:
- Lane TJ. "Protein structure prediction has reached the single-structure frontier." *Nat Methods* 2023;20:170–173.
  doi:10.1038/s41592-022-01760-4, PMID 36639584. Takeaway: AlphaFold2 and peers are limited by predicting one
  structure rather than a distribution.
- Chakravarty D, Porter LL. "AlphaFold2 fails to predict protein fold switching." *Protein Sci* 2022;31:e4353.
  doi:10.1002/pro.4353, PMID 35634782. Takeaway: for 98 fold-switching proteins, 94% of predictions captured one
  experimental conformation but not the other, with moderate-to-high confidence for 74% of fold-switching residues.
- Wayment-Steele HK et al. AF-Cluster. *Nature* 2024;625:832–839. doi:10.1038/s41586-023-06832-9, PMID 37956700.
  Takeaway: clustering the MSA by sequence similarity lets AlphaFold2 sample alternative states (KaiB), confirmed
  by NMR and by three designed state-flipping mutations.

Datasets: PDB (#1) for proteins with multiple distinct experimental states; BMRB (#12) for shift/dynamics
evidence; UniProt/Pfam (#4, #7) for MSA construction.

Pitfalls: "alternative state" needs a definition (TM-score/lDDT threshold between experimental structures);
pLDDT is not a probability over conformations; MSA depth drives apparent diversity.

## Q5. RNA 3D structure prediction: still template-dependent

Key papers:
- Das R et al. "Assessment of three-dimensional RNA structure prediction in CASP15." *Proteins*
  2023;91:1747–1770. doi:10.1002/prot.26602, PMID 37876231. Takeaway: 42 groups on 12 RNA targets; both
  independent assessments ranked the same non-deep-learning groups first (AIchemy_RNA2, Chen, then RNAPolis/
  GeneSilico), and "predictions from deep learning approaches were significantly worse than these top ranked
  groups"; global folds were mostly right except for two RNA–protein complexes.
- Kretsch RC et al. "Assessment of Nucleic Acid Structure Prediction in CASP16." *Proteins* 2026;94:192–217.
  doi:10.1002/prot.70072, PMID 41165252 (journal version located 2026-12-12; preprint doi:10.1101/2025.05.06.652459,
  v2 2025-10-16, abstract read). 42 targets, 65 groups from 46 labs. Takeaway: 3D accuracy appeared to depend on the availability of closely related 3D structures;
  accounting for template availability, "there has not been a notable increase in nucleic acid modeling accuracy"
  since earlier blind challenges, and all top groups were human experts, not servers.
- Schneider B et al. "When will RNA get its AlphaFold moment?" *NAR* 2023;51:9522–9532. doi:10.1093/nar/gkad726,
  PMID 37702120. Takeaway: too few structures and alignments, and data that is biased and of uneven quality, are
  the limiting factors for data-hungry deep learning on RNA.

Datasets: PDB RNA entries (#1: 10,673 entries with an RNA entity), CASP/CASP16 (#13), RNA-Puzzles (#19), Rfam (#15)
for family labels, RNAcentral (#16).

Pitfalls: template leakage is the whole story here — measure and report the best available template's similarity
for every test target; 10,673 RNA-containing entries are dominated by ribosomes and tRNA; temporal splits by PDB
release date are the minimum control.

## Q6. RNA secondary structure prediction: intra-family scores do not transfer

Key papers:
- Szikszai M et al. "Deep learning models for RNA secondary structure prediction (probably) do not generalize
  across families." *Bioinformatics* 2022;38:3892–3899. doi:10.1093/bioinformatics/btac415, PMID 35748706.
  Takeaway: trivial CNN-generated pseudo-energies improve intra-family accuracy; with a rigorous inter-family
  cross-validation, "intra-family performance is insufficient proof of generalization" and many published models
  have not generalised.
- Sato K, Akiyama M, Sakakibara Y. MXfold2. *Nat Commun* 2021;12:941. doi:10.1038/s41467-021-21194-4,
  PMID 33574226. Takeaway: integrating learned folding scores with Turner nearest-neighbour thermodynamic
  parameters ("thermodynamic regularization") minimises overfitting and gives the most robust predictions for
  newly discovered ncRNAs.
- Danaee P et al. bpRNA. *NAR* 2018;46:5381–5394, doi:10.1093/nar/gky285, PMID 29746666 (Crossref title/pages
  checked; the dossier catalogue records the 102,318-structure composition).

Datasets: bpRNA-1m (#17) discovery, ArchiveII via the Dryad CC0 copy (#18) and Rfam families (#15) for
leave-family-out replication.

Pitfalls: rRNA/tRNA redundancy; "95% accuracy" on a random split of bpRNA is meaningless; comparison must include
a thermodynamic baseline (RNAfold/Turner parameters) because learned models often fail to beat it off-family.

## Q7. Protein design validation: what does public data actually support?

Key papers:
- Watson JL et al. RFdiffusion. *Nature* 2023;620:1089–1100. doi:10.1038/s41586-023-06415-8, PMID 37433327.
  Takeaway: fine-tuning RoseTTAFold on structure-denoising gives a generative backbone model usable for monomer,
  binder, symmetric-oligomer and active-site-scaffolding design, with hundreds of experimental characterisations.
- Dauparas J et al. "Robust deep learning-based protein sequence design using ProteinMPNN." *Science* 2022.
  *Science* 2022;378:49–56. doi:10.1126/science.add2187 (Crossref title/venue/year/pages checked; abstract not read).
- Bennett NR et al. "Improving de novo protein binder design with deep learning." *Nat Commun* 2023;14:2625.
  doi:10.1038/s41467-023-38328-5, PMID 37149653. Takeaway: using AlphaFold2/RoseTTAFold to filter designs raised
  binder design success rates nearly 10-fold — i.e. the *unfiltered* success rate is low.
- Tsuboyama 2023 (Q2) also evaluates design methods: measured stabilities of 148 de novo designed domains.

Datasets: Tsuboyama (#10) for designed-domain stabilities, PDB (#1) for solved designs, ProteinGym design metrics (#8).

Pitfalls: in-silico "success" measured by the same network used to design (self-consistency ≠ experiment); only
published (successful) designs are deposited — publication bias means public data cannot estimate true success
rates; no agent-run investigation can make a wet-lab claim.

---

## Cross-cutting pitfalls

1. **Homology leakage** is the dominant failure mode: split by sequence identity (MMseqs2 clustering; Steinegger &
   Söding, *Nat Biotechnol* 2017, doi:10.1038/nbt.3988, Crossref-checked), by Pfam family, by CATH topology, or by
   PDB release date — and say which.
2. **Benchmark overfitting**: ProteinGym, SKEMPI, ArchiveII, bpRNA and (where licensed) PDBbind splits are in every
   paper's development loop. Prefer a temporal or newly deposited hold-out.
3. **Pretraining contamination**: protein language models saw UniProt; AlphaFold saw pre-2021 PDB. A "held-out"
   protein whose homologue was in pretraining is not held out.
4. **Metrics**: report sign/direction agreement and physical validity (PoseBusters-style), not only correlation
   or RMSD; report per-target distributions, not just means.
5. **Licences**: ChEMBL is CC BY-SA 3.0 (share-alike); AlphaFold Kinome is non-commercial; PDBbind is unverified.

## Verification (second agent, 2026-12-12)

Independent re-check of every citation in this file: all 30 DOIs resolved through the Crossref API, and every PMID
given was fetched through PubMed esummary/efetch. **Author, year, venue, volume and pages matched in every case**,
and each numeric takeaway above was compared against the abstract text. Corrections made:

- Kretsch CASP16 now cited from the peer-reviewed version (*Proteins* 2026;94:192–217, doi:10.1002/prot.70072,
  PMID 41165252), found via PubMed; the preprint-only "details unverified" note is gone. Preprint v2 (2025-10-16)
  abstract supports the template-dependence and "no notable increase" claims verbatim.
- ProteinMPNN pages filled in (*Science* 2022;378:49–56) and bpRNA pages/PMID added (NAR 2018;46:5381–5394,
  PMID 29746666).
- Livesey Q1 takeaway reworded: the abstract attributes "ranked first overall" to ESM-1v specifically and also
  highlights supervised VARITY; the previous phrasing read as if all three unsupervised methods tied first.
- **Leakage found and fixed (Q2):** ProteinGym stability-type assays were listed as a *replication* set for a
  Tsuboyama discovery set. 64 of the 66 `coarse_selection_type == Stability` assays in ProteinGym v1.3's
  `DMS_substitutions.csv` are Tsuboyama 2023 assays (first_author field: Tsuboyama, Seuma, Nutschel only). Using
  them to replicate a Tsuboyama-trained model is near-total train/test identity, not replication.

Abstracts confirmed verbatim for the strong/numeric claims, including: CASP15 (42 groups, 12 targets, AIchemy_RNA2 /
Chen / RNAPolis-GeneSilico ranking, "deep learning approaches were significantly worse"); Chakravarty (98 proteins,
94%, 74%); Pancotti (669 variants, 0.21–0.5 direct, 0–0.45 reverse, 0.51–0.62 antisymmetric, ΔΔG compression);
Tsuboyama (900,000/week, ~776,000, 331 natural + 148 designed, 40–72 aa); Livesey (55 VEPs, 26 proteins);
AlphaMissense (89%); Bennett ("nearly 10-fold"); PoseBusters, Volkov ("memorization largely dominates"), PLINDER
(449,383), AlphaFold 3, Lane, AF-Cluster (KaiB, NMR, three designed mutations), Szikszai, MXfold2, Schneider.

Items left unverified, as marked in the text: SKEMPI 2.0 abstract (Crossref metadata only); the Gschwind-style
journal-abstract reads are not applicable here.
