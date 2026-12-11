# Public data catalogue: protein and RNA folding

Challenge: [`challenges/protein-rna-folding.json`](../../challenges/protein-rna-folding.json). Problems:
`hp-2d-square-benchmark-100mers`, `random-rna-max-base-pairs-constant`, `prion-general-incidence-global-stability`,
`smoluchowski-self-similar-uniqueness`.

Compiled 2026-12-11. Every URL below was opened on that date (HTTP 200 and, for the facts quoted, the page or API
response was read) unless it is marked **(unverified)**. Sizes and counts change; treat them as approximate.

## How to use / honest scope

Structural biology has some of the largest and best-organised open data in science (PDB, AlphaFold DB, UniProt,
ESM Atlas, Rfam, RNAcentral). This file lists them with programmatic access. But the four problems here are exact
questions about **idealised models**:

- `hp-2d-square-benchmark-100mers`: lower the energy of a fold of three fixed H/P strings on the square lattice, or
  prove a bound. The sequences are written in the problem file; real structures do not enter.
- `random-rna-max-base-pairs-constant`: certified bounds on β = lim E[N(X_n)]/n for **uniformly random** sequences
  under the Nussinov pairing rules. Real RNAs are not uniformly random, so their statistics do not bound β.
- `prion-general-incidence-global-stability` and `smoluchowski-self-similar-uniqueness`: global stability of an ODE
  and uniqueness of self-similar profiles of a coagulation equation; pure analysis, Lean contracts.

So: of the 15 entries below, **one is directly relevant** (the HP benchmark literature, to check the sequences and
the records), **a few have indirect uses** (spelled out per entry: e.g. empirical base-pair densities of real RNAs as
a sanity contrast for β, real HP-like hydrophobicity patterns as motivation), and **most help no problem
directly**. No dataset is relevant to the two aggregation problems. Never commit data files to the repository;
certified `run.py` programs run without network, so nothing here can be fetched at check time.

### Access-level legend

| Tag | Meaning |
| --- | --- |
| **OPEN** | Anonymous download or API, no account. |
| **REGISTRATION** | Free account or acceptance of terms before download. |
| **CONTROLLED** | Application or agreement required. (No entry in this file is controlled.) |

## Summary table

| # | Dataset | What | Approx. size | Access | Licence / terms | Helps which problem |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | HP-model benchmark literature (Lesh–Mitzenmacher–Whitesides 2003; Shmygelska–Hoos 2003; later papers) | Benchmark H/P sequences and record energies | a few dozen sequences | OPEN | Article copyright | `hp-2d-…` **directly** (check sequences/records) |
| 2 | PDB (wwPDB; RCSB PDB, PDBe) | Experimental 3D structures | 264,460 entries | OPEN | CC0 1.0 | none directly |
| 3 | AlphaFold DB | Predicted protein structures | >200 M models (unverified count); `sequences.fasta` 110 GB | OPEN | CC BY 4.0 (Kinome subset CC BY-NC 4.0) | none directly |
| 4 | UniProtKB | Protein sequences and annotation | 154,222,205 entries (576,073 reviewed), release 2026_04 | OPEN | CC BY 4.0 | none directly |
| 5 | ESM Metagenomic Atlas / ESM Atlas | Predicted metagenomic structures | v0/v2023_02: >617 M (+150 M) structures; v1: ~1.1 B structures | OPEN | CC BY 4.0 (some sets CC BY-SA 4.0) | none directly |
| 6 | CATH / Gene3D | Domain structure classification | CATH-Plus 4.4.0: 601,493 domains, 6,573 superfamilies | OPEN | CC BY 4.0 | none directly |
| 7 | SCOP2 | Structural classification | release 2022-06-29 | OPEN | (unverified) | none directly |
| 8 | InterPro / Pfam | Protein families, HMMs | InterPro 111.0, Pfam 39.0 | OPEN | CC0 (per InterPro docs; unverified on site) | none directly |
| 9 | Rfam | RNA families, covariance models, consensus structures | Rfam 15.1: 4,227 families; `Rfam.cm.gz` 44 MB | OPEN | CC0 | `random-rna-…` indirectly |
| 10 | bpRNA-1m | RNA secondary structures (dot-bracket, bpseq, ct) | 102,318 structures; `dbnFiles.zip` 45 MB | OPEN | none stated | `random-rna-…` indirectly |
| 11 | RNAcentral | Non-coding RNA sequences (aggregator) | very large (count unverified) | OPEN | CC0 (since release 20) | none directly |
| 12 | RNA STRAND | Known RNA secondary structures | 4,666 structures | OPEN | (unverified) | `random-rna-…` indirectly |
| 13 | ArchiveII / RNAStralign benchmarks | Standard secondary-structure benchmarks | ArchiveII 3,975 sequences (3,370 in the Dryad copy) | OPEN | Dryad copy CC0; originals: official links now 404 | `random-rna-…` indirectly |
| 14 | BMRB | NMR data of biomolecules | 18,093 macromolecule entries (API) | OPEN | public domain per secondary sources (unverified) | none directly |
| 15 | CASP prediction-center data | Targets, predictions, results of CASP1–CASP17 | 17 rounds | OPEN | none stated | none directly |

## Per-dataset entries

### 1. HP-model benchmark literature — the one directly relevant entry

- **What:** N. Lesh, M. Mitzenmacher, S. Whitesides, "A Complete and Effective Move Set for Simplified Protein
  Folding" (RECOMB 2003): Table 1 lists the four longest 2D HP benchmarks (S64, S85, S100a, S100b) with records
  −53 (S85), −48 (S100a), −50 (S100b), the values the problem uses. A. Shmygelska and H. Hoos, "An Improved Ant Colony Optimisation
  Algorithm for the 2D HP Protein Folding Problem" (2003): Table 1 lists eleven standard 2D benchmark instances with
  best known energies, including lengths 85 (−53) and 100 (−48, −50). arXiv:2502.20632, "Lattice Protein Folding with Variational Annealing", a recent
  method paper cited by the problem.
- **Access:** OPEN (author copies). **Licence:** article copyright; sequences are facts.
- **URLs checked:** https://www.cs.mcgill.ca/~sue/papers/hp-model.pdf (text extracted: title, Table 1, "two −48
  solutions for S100a … two −50 solutions for S100b"), https://www.cs.ubc.ca/~hoos/Publ/ShmHoo03.pdf,
  https://arxiv.org/abs/2502.20632
- **Fetch:** `curl -O https://www.cs.mcgill.ca/~sue/papers/hp-model.pdf && pdftotext hp-model.pdf -`;
  `curl 'https://export.arxiv.org/api/query?id_list=2502.20632'` (checked).
- **Helps:** `hp-2d-square-benchmark-100mers` **directly**: check the expanded run-length encodings in the problem
  file character by character against Table 1, and check later literature for any record below −48/−50/−53 before
  claiming one (the problem's target is to beat the best known value). Published low-energy folds are good seeds
  for local search (pull moves, as in Lesh et al.). A certified submission recomputes the energy from coordinates.

### 2. Protein Data Bank (wwPDB; RCSB PDB; PDBe)

- **What:** All experimentally determined macromolecular structures (X-ray, NMR, cryo-EM).
- **Size:** 264,460 entries (RCSB Search API `return_counts` today). **Access:** OPEN.
  **Licence:** CC0 1.0 (wwPDB usage policies; attribution to depositors encouraged).
- **URLs checked:** https://www.wwpdb.org/, https://www.wwpdb.org/about/usage-policies, https://www.rcsb.org/,
  https://data.rcsb.org/rest/v1/core/entry/4HHB, https://files.rcsb.org/download/4HHB.cif,
  https://www.rcsb.org/stats/growth/growth-released-structures, https://www.ebi.ac.uk/pdbe/,
  https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary/1cbs
- **Fetch:** `curl https://data.rcsb.org/rest/v1/core/entry/4HHB` (JSON metadata),
  `curl -O https://files.rcsb.org/download/4HHB.cif` (coordinates),
  `curl https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary/1cbs` (all checked). Bulk: rsync mirrors (unverified).
- **Helps:** none directly. Indirect: real proteins show hydrophobic cores, the intuition behind HP energy; one
  could derive H/P strings from PDB chains to pose new lattice benchmarks, but that is not this problem.

### 3. AlphaFold Protein Structure Database

- **What:** AlphaFold predictions with per-residue confidence (pLDDT), for UniProt sequences; current model
  version v6 (e.g. AF-P69905-F1, `latestVersion` 6).
- **Size:** FTP today: `sequences.fasta` 110 GB, `accession_ids.csv` 8.1 GB, `swissprot_pdb_v6.tar` 27 GB,
  `swissprot_cif_v6.tar` 37 GB; total model count "over 200 million" is general knowledge, not confirmed today.
- **Access:** OPEN. **Licence:** CC BY 4.0; AlphaFold Kinome data CC BY-NC 4.0 (download page).
- **URLs checked:** https://alphafold.ebi.ac.uk/, https://alphafold.ebi.ac.uk/download,
  https://alphafold.ebi.ac.uk/api/prediction/P69905, https://ftp.ebi.ac.uk/pub/databases/alphafold/ (and its
  `README.txt`, `latest/`)
- **Fetch:** `curl https://alphafold.ebi.ac.uk/api/prediction/P69905` (checked).
- **Helps:** none directly.

### 4. UniProtKB

- **What:** Protein sequences (Swiss-Prot reviewed, TrEMBL unreviewed) with functional annotation.
- **Size:** release 2026_04 (4 Nov 2026): 154,222,205 entries, 576,073 reviewed (REST `X-Total-Results`).
- **Access:** OPEN. **Licence:** CC BY 4.0 (`LICENSE` file on the UniProt FTP; the help page is a JavaScript app
  that did not render for the fetch tool).
- **URLs checked:** https://www.uniprot.org/, https://www.uniprot.org/help/license (rendered nothing),
  https://ftp.ebi.ac.uk/pub/databases/uniprot/LICENSE, https://rest.uniprot.org/uniprotkb/P69905.json
- **Fetch:** `curl https://rest.uniprot.org/uniprotkb/P69905.json` (checked);
  `curl 'https://rest.uniprot.org/uniprotkb/search?query=reviewed:true&size=1' -D -` for counts.
- **Helps:** none directly. Indirect: amino-acid hydrophobicity statistics show real sequences are far from
  uniformly random, which is why the HP benchmarks are fixed strings rather than random ones.

### 5. ESM Metagenomic Atlas (v0, v2023_02) and ESM Atlas v1

- **What:** ESMFold predictions for MGnify metagenomic proteins: >617 M structures in the 2022 release, plus 150 M in
  v2023_02 (per README mirrors). Now hosted by Chan Zuckerberg Biohub on AWS: Atlas v1 has ~1.1 B ESMFold2
  structures and SAE features for ~6.8 B proteins; the original releases are archived and not updated.
- **Access:** OPEN (S3 without credentials; legacy structure API still answers). **Licence:** CC BY 4.0 for Atlas
  data and the original atlas; the "Sequences" and "All Data" sets that include third-party data are CC BY-SA 4.0
  (AWS registry entry).
- **URLs checked:** https://esmatlas.com/, https://registry.opendata.aws/biohub-esm-atlas/,
  https://api.esmatlas.com/fetchPredictedStructure/MGYP000911143359.pdb,
  https://esm-protein-atlas.s3.us-west-2.amazonaws.com/?list-type=2&prefix=archive/public-files/esmatlas/&delimiter=/
  (https://github.com/facebookresearch/esm: GitHub not reachable from this session, unverified.)
- **Fetch:** `curl https://api.esmatlas.com/fetchPredictedStructure/MGYP000911143359.pdb` (checked);
  `aws s3 ls --no-sign-request s3://esm-protein-atlas/v1/` (unverified call; bucket listing checked over HTTPS).
- **Helps:** none directly.

### 6. CATH / Gene3D

- **What:** Hierarchical classification of protein domains (Class, Architecture, Topology, Homologous superfamily);
  Gene3D: 151,013,797 predicted CATH domains; TED for AlphaFold models.
- **Size:** CATH-Plus 4.4.0 (PDB of 2024-09-01): 601,493 domains, 6,573 superfamilies.
- **Access:** OPEN. **Licence:** CC BY 4.0.
- **URLs checked:** https://www.cathdb.info/
- **Fetch:** FTP `ftp://orengoftp.biochem.ucl.ac.uk/cath/releases/latest-release` (as stated on the page;
  unverified download).
- **Helps:** none directly.

### 7. SCOP2

- **What:** Structural Classification of Proteins 2 (families, superfamilies, folds; graph rather than tree). The
  MRC-LMB address now redirects to EBI.
- **Size:** release 2022-06-29 (based on PDB 2022-06-17), per the header of the classification file.
- **Access:** OPEN. **Licence:** not found today (unverified).
- **URLs checked:** https://scop.mrc-lmb.cam.ac.uk/ (redirect), https://www.ebi.ac.uk/pdbe/scop/,
  https://www.ebi.ac.uk/pdbe/scop/files/scop-cla-latest.txt, https://www.ebi.ac.uk/pdbe/scop/files/scop-des-latest.txt
- **Fetch:** `curl -O https://www.ebi.ac.uk/pdbe/scop/files/scop-cla-latest.txt` (checked).
- **Helps:** none directly.

### 8. InterPro and Pfam

- **What:** Protein family/domain signatures; Pfam HMMs are distributed through InterPro.
- **Size:** InterPro 111.0 (2026-11-05), Pfam 39.0 (2026-10-01) per the InterPro API. (The API's `/entry/pfam/`
  listing reports 53,275 entries today, which may include more than families; family count unverified.)
- **Access:** OPEN. **Licence:** CC0 1.0 for InterPro, Pfam, PRINTS and SFLD downloads (InterPro documentation,
  via search; not read on the site today: unverified).
- **URLs checked:** https://www.ebi.ac.uk/interpro/, https://www.ebi.ac.uk/interpro/api/,
  https://www.ebi.ac.uk/interpro/api/entry/pfam/PF00042
- **Fetch:** `curl https://www.ebi.ac.uk/interpro/api/entry/pfam/PF00042` (Globin; checked).
- **Helps:** none directly.

### 9. Rfam

- **What:** RNA families with hand-curated seed alignments, consensus secondary structures and covariance models.
- **Size:** Rfam 15.1, 4,227 families; `Rfam.cm.gz` 44 MB, `Rfam.seed.gz` 5.7 MB, `Rfam.full_region.gz` 120 MB.
- **Access:** OPEN. **Licence:** CC0 (README on the FTP: "Creative Commons Zero licence"; see `COPYING`).
- **URLs checked:** https://rfam.org/, https://rfam.org/family/RF00005?content-type=application/json,
  https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/ (and `README`)
- **Fetch:** `curl 'https://rfam.org/family/RF00005?content-type=application/json'` (checked);
  `curl -O https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/Rfam.seed.gz`.
- **Helps:** `random-rna-max-base-pairs-constant` **indirectly only**: comparing the Nussinov maximum N(x)/n on real
  families with Monte Carlo on random strings (≈ 0.39) illustrates how far biology is from the random model; it
  gives no bound on β. The problem's bounds must come from exact computation on uniformly random strings
  (superadditivity gives L from E[N(X_n)]/n for computable n; upper bounds need a separate argument).

### 10. bpRNA-1m

- **What:** Meta-database of RNA secondary structures annotated by bpRNA: CRW 55,600; tmRNA 728; SRP 959;
  Sprinzl tRNA 623; RNase P 466; Rfam 43,273; PDB 669 (total 102,318); a 90%-identity subset bpRNA-1m(90).
- **Size:** `dbnFiles.zip` 45,237,373 bytes (HEAD). **Access:** OPEN. **Licence:** none stated.
- **URLs checked:** https://bprna.cgrb.oregonstate.edu/, https://bprna.cgrb.oregonstate.edu/download.php,
  https://bprna.cgrb.oregonstate.edu/bpRNA_1m/dbnFiles.zip
- **Fetch:** `curl -O https://bprna.cgrb.oregonstate.edu/bpRNA_1m/dbnFiles.zip` (HEAD checked).
- **Helps:** `random-rna-…` indirectly (same contrast as Rfam, with real pairings including non-canonical ones that
  the Nussinov rules exclude).

### 11. RNAcentral

- **What:** Aggregated non-coding RNA sequences from expert databases, with URS identifiers.
- **Access:** OPEN (API, FTP). **Licence:** CC0 since release 20 (April 2022, per RNAcentral blog posts found by
  search). Note: https://rnacentral.org/license today shows the **Apache 2.0** licence of the software, not the
  data.
- **URLs checked:** https://rnacentral.org/, https://rnacentral.org/api/v1/rna/URS000075A546,
  https://rnacentral.org/license
- **Fetch:** `curl https://rnacentral.org/api/v1/rna/URS000075A546` (checked).
- **Helps:** none directly.

### 12. RNA STRAND

- **What:** Curated database of known RNA secondary structures of many types and organisms.
- **Size:** 4,666 secondary structures (home page). **Access:** OPEN. **Licence:** (unverified).
- **URLs checked:** http://www.rnasoft.ca/strand/
- **Fetch:** "Download" link on the home page (file URL not recorded; unverified).
- **Helps:** `random-rna-…` indirectly (as Rfam).

### 13. ArchiveII and RNAStralign benchmarks

- **What:** Standard benchmarks for secondary-structure prediction from the Mathews lab: ArchiveII (3,975 sequences
  in ten families, per literature) and RNAStralign.
- **Access:** the Mathews lab publications page still links `pub/archiveII.tar.gz` and `pub/RNAStralign.tar.gz`,
  but **both return HTTP 404 today**. A CC0 copy, `archiveII.json` (3,370 sequences after removing those longer than
  2,000 nt), is in the eFold Dryad record doi:10.5061/dryad.79cnp5j95 (licence CC0 1.0 per its metadata).
- **URLs checked:** https://rna.urmc.rochester.edu/publications.html, https://rna.urmc.rochester.edu/pub/archiveII.tar.gz
  (404), https://rna.urmc.rochester.edu/pub/RNAStralign.tar.gz (404),
  https://datadryad.org/dataset/doi:10.5061/dryad.79cnp5j95
- **Fetch:** from the Dryad record page (download URL not recorded; unverified).
- **Helps:** `random-rna-…` indirectly (as Rfam). Not used by the checker.

### 14. BMRB (Biological Magnetic Resonance Data Bank)

- **What:** NMR chemical shifts, restraints and related data for proteins, nucleic acids and metabolites.
- **Size:** the API lists 18,093 macromolecule entries. **Access:** OPEN.
  **Licence:** "public domain" per secondary sources; no licence page found today (unverified).
- **URLs checked:** https://bmrb.io/, https://api.bmrb.io/v2/entry/15000?format=json,
  https://api.bmrb.io/v2/list_entries?database=macromolecules
- **Fetch:** `curl 'https://api.bmrb.io/v2/entry/15000?format=json'` (checked).
- **Helps:** none directly.

### 15. CASP (Critical Assessment of protein Structure Prediction)

- **What:** Targets, sequences, submitted predictions and evaluation results of the CASP experiments; folders
  CASP1 … CASP17 plus CASP Commons and CASP-ROL. CASP16 contains `targets/`, `sequences/`, `predictions/`,
  `results/`, `extra_experiments/`.
- **Access:** OPEN. **Licence:** no statement on the download area.
- **URLs checked:** https://predictioncenter.org/, https://predictioncenter.org/download_area/,
  https://predictioncenter.org/download_area/CASP16/
- **Fetch:** `curl https://predictioncenter.org/download_area/CASP16/` (directory listing; checked).
- **Helps:** none directly. CASP is the reference for real structure prediction, which the challenge's
  `honest_scope` explicitly says these problems are not about.

## Problems × datasets

| Problem | Datasets that help | Why |
| --- | --- | --- |
| `hp-2d-square-benchmark-100mers` | **#1 directly**; #2–#5 none | The sequences and records are in the problem file and in Lesh et al. 2003 Table 1; a submission is a fold (coordinates) whose energy the checker recounts, or a certified lower bound. Literature folds are seeds for search; structure databases contain no lattice folds and do not bear on optimality. |
| `random-rna-max-base-pairs-constant` | #9, #10, #12, #13 indirectly only | β is defined for uniformly random strings over {A,C,G,U} with Nussinov rules (canonical + GU pairs, hairpin ≥ 3). Bounds come from exact enumeration/DP (lower: E[N(X_n)]/n for computable n by superadditivity; upper: a separate certified argument), never from real RNAs. Real-RNA base-pair densities are a contrast, not evidence. |
| `prion-general-incidence-global-stability` | none | A Lean proof (or an explicit periodic orbit) for a 3-variable ODE with parameters (λ, δ, τ, μ, ω, M_p, p, γ); kinetic measurements of prion aggregation would not constrain the general-parameter statement. |
| `smoluchowski-self-similar-uniqueness` | none | Uniqueness of a self-similar profile for explicit kernels K(x,y) = x^α y^β + x^β y^α is a theorem about an integro-differential equation; size distributions measured for amyloid fibrils could only motivate the kernels, not prove uniqueness. |

Not catalogued here because no problem needs them: amyloid/aggregation kinetics databases and prion strain data.
If a future problem in this challenge is about real data (e.g. lattice benchmarks derived from PDB chains, or
statistics of real RNA families), it should pin an exact, openly licensed release so the computation is reproducible
offline.
