# Open data for protein and RNA structure / fitness research

Research area `protein-rna-folding` (data-driven track; framing in
[`challenges/protein-rna-folding.json`](../../challenges/protein-rna-folding.json); the maths-problem catalogue is
[`dossiers/_data/protein-rna-folding.md`](../../dossiers/_data/protein-rna-folding.md), which this file extends).
Compiled 2026-12-11. Counts, versions, sizes and licences were read on that date from the URL/API given unless
marked **(unverified)**. "tested 2026-12-11" = the command was run and returned what is described.

Rules: open data only; no credentials; no data files committed (record URL + version + md5); results are
hypotheses, not clinical or drug-design advice.

## Roles

- **Discovery**: data the hypothesis/model is built on.
- **Replication**: an independent set — different proteins/RNA families at a stated sequence-identity or
  fold-level cutoff (homology split), a later release date (temporal split), or a different assay/lab. A random
  split of the same table is never a replication in this area.

## Summary table

| # | Dataset | Content | Size / version (read 2026-12-11) | Access | Licence | Typical role |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | PDB (RCSB, PDBe) | Experimental macromolecular structures | 264,050 experimental entries (RCSB search); 10,673 entries with ≥1 RNA entity | OPEN, REST/Search | CC0 1.0 | Ground truth; temporal splits by release date |
| 2 | AlphaFold DB | Predicted protein structures | >214M sequences (2024 NAR title); per-entry API | OPEN | CC BY 4.0 (Kinome subset CC BY-NC 4.0) | Features; not ground truth |
| 3 | ESM Metagenomic Atlas | ESMFold predictions of metagenomic proteins | >617M (v0); v1 ~1.1B (per dossier catalogue, not re-read) | OPEN (API, S3) | CC BY 4.0; third-party subsets CC BY-SA 4.0 | Features; remote-homology pools |
| 4 | UniProtKB | Sequences + annotation | release 2026_04; 576,073 reviewed | OPEN, REST | CC BY 4.0 | Sequence space, MSAs |
| 5 | CATH | Domain classification (C/A/T/H) | latest-release folders dated 2025-01-15; v4.4.0 API | OPEN, REST/FTP | CC BY 4.0 | Fold-level splits |
| 6 | SCOP2 | Structural classification | release 2022-06-29 | OPEN file | (unverified) | Fold/superfamily splits |
| 7 | InterPro / Pfam | Families, domains, HMMs | InterPro 111.0 (2026-11-05), Pfam 39.0 (2026-10-01) | OPEN, REST | CC0 1.0 | Family-level splits |
| 8 | ProteinGym | Standardised DMS + clinical benchmarks, model scores, CV folds | v1.3: 217 substitution assays, 2,465,767 mutants | OPEN | MIT (repository) | Variant-effect benchmark |
| 9 | MaveDB | Multiplexed assay of variant effect (MAVE) score sets | 3,076 published score sets | OPEN, REST | per score set (e.g. CC0) | Independent/new assays for replication |
| 10 | Mega-scale stability (Tsuboyama 2023) | cDNA-display proteolysis ΔG for domains 40–72 aa | ~776,000 curated ΔG; Zenodo v2_230420 | OPEN | CC BY 4.0 | Stability discovery set |
| 11 | SKEMPI 2.0 | ΔΔG/kinetics of mutations at protein–protein interfaces | 7,085 rows (CSV, 1.6 MB) | OPEN | CC BY 4.0 | Binding-affinity change benchmark |
| 12 | BMRB | NMR chemical shifts, restraints | entry API (18,093 macromolecule entries per dossier) | OPEN, REST | (unverified) | Dynamics/ensembles evidence |
| 13 | CASP | Blind-prediction targets, models, assessments | CASP1–CASP17 folders; CASP16 has targets/predictions/results | OPEN | not stated | Blind test sets |
| 14 | CAMEO | Continuous weekly blind evaluation | benchmarks 2026.01 (e.g. 733 complex targets after 2026-01-01 cutoff) | OPEN (web/API) | terms page (unverified) | Rolling temporal test |
| 15 | Rfam | RNA families, CMs, consensus structures | 15.1 (4,227 families per dossier catalogue) | OPEN | CC0 | Family-level RNA splits |
| 16 | RNAcentral | Non-coding RNA sequences | Release 28 (2026-10-07): 61,026,481 sequences, 59 expert DBs | OPEN | CC0 | Sequence pools |
| 17 | bpRNA-1m | Annotated RNA secondary structures | 102,318 structures; `dbnFiles.zip` 45,237,373 B | OPEN | none stated (unverified) | Secondary-structure training data |
| 18 | ArchiveII (Dryad copy) and eFold data | Secondary-structure benchmarks | Dryad doi:10.5061/dryad.79cnp5j95 version 7 (2026-01-29), 368 MB | OPEN | CC0 1.0 | Classic benchmark; family-split replication |
| 19 | RNA-Puzzles | Blind RNA 3D targets + standardised submissions | puzzles up to PZ79 (site) | OPEN (GitHub) | (unverified) | RNA 3D blind tests |
| 20 | PDBbind / PDBbind+ | Protein–ligand complexes with affinities | old site 403; new site JS-only | REG/possibly paid (unverified) | **unverified, likely restrictive** | Avoid as checker input |
| 21 | BindingDB | Measured binding affinities | 3,251,108 data, 11,527 proteins, ~1.45M molecules | OPEN, REST | BindingDB-curated CC BY 4.0; ChEMBL-derived CC BY-SA 3.0 | Affinity data |
| 22 | ChEMBL | Bioactivity database | ChEMBL 37 (2026-05-01): 24,527,044 activities, 18,552 targets | OPEN, REST/FTP | CC BY-SA 3.0 | Affinity data (share-alike!) |
| 23 | PLINDER | Protein–ligand systems with leakage-aware splits | 449,383 systems (preprint abstract) | OPEN (unverified details) | (unverified) | Open alternative to PDBbind splits |

## Entries

### 1. Protein Data Bank (wwPDB; RCSB PDB; PDBe)

- **Size:** RCSB Search API, `structure_determination_methodology = experimental`: 264,050 entries; entries with
  `polymer_entity_count_RNA > 0`: 10,673 (the dossier recorded 264,460 for a different query).
- **Licence:** "Data files contained in the PDB archive are available under the CC0 1.0 Universal" (wwpdb.org usage policies).
- **Tested:**
  ```bash
  curl https://data.rcsb.org/rest/v1/core/entry/4HHB | head -c 300                                  # tested 2026-12-11
  curl -X POST -H 'Content-Type: application/json' https://search.rcsb.org/rcsbsearch/v2/query \
   --data '{"query":{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_entry_info.polymer_entity_count_RNA","operator":"greater","value":0}},"return_type":"entry","request_options":{"return_counts":true}}'   # tested 2026-12-11: total_count 10673
  curl https://www.ebi.ac.uk/pdbe/api/pdb/entry/summary/1cbs | head -c 300                         # tested 2026-12-11
  ```
- **Role:** ground truth; `rcsb_accession_info.initial_release_date` enables temporal splits (train before date
  D, test after) — the standard leakage control for structure prediction.

### 2. AlphaFold Protein Structure Database

- **Size:** Varadi et al., *NAR* 2024, doi:10.1093/nar/gkad1011: "structure coverage for over 214 million protein
  sequences" (title). **Licence:** CC BY 4.0, except AlphaFold Kinome data CC BY-NC 4.0 (download page).
- **Tested:** `curl https://alphafold.ebi.ac.uk/api/prediction/P69905 | head -c 400` (tested 2026-12-11; AF-P69905-F1,
  global pLDDT 98.06, model created 2025-08-01).
- **Role:** input features / starting models. Never use AFDB models as "truth" for proteins whose experimental
  structure was in AlphaFold training (pre-2021 PDB): circular.

### 3. ESM Metagenomic Atlas

- **Licence:** Atlas data CC BY 4.0 unless under "Datasets Incorporating Third-Party Data" (AWS registry
  `biohub-esm-atlas`, read today); the original v0/v2023_02 atlas is archived and not updated.
- **Tested:** `curl https://api.esmatlas.com/fetchPredictedStructure/MGYP000911143359.pdb | head` (tested 2026-12-11; "ESMFOLD V0 PREDICTION").

### 4. UniProtKB

- **Version:** `X-UniProt-Release: 2026_04`; reviewed entries 576,073. **Licence:** CC BY 4.0 (FTP `LICENSE`).
- **Tested:** `curl 'https://rest.uniprot.org/uniprotkb/P69905?fields=accession,protein_name,length&format=tsv'` (tested 2026-12-11).
- **Role:** sequence sets for MSAs and for MMseqs2 clustering to build homology-split benchmarks.

### 5. CATH

- **Version:** `download.cathdb.info/cath/releases/latest-release/` subfolders dated 15-Jan-2025; REST at v4_4_0.
  **Licence:** CC BY 4.0 (home page).
- **Tested:** `curl https://www.cathdb.info/version/v4_4_0/api/rest/domain_summary/1cukA01 | head -c 300` (tested 2026-12-11).
- **Role:** topology/superfamily-level splits (stricter than sequence identity).

### 6. SCOP2

- **Version:** header of `scop-cla-latest.txt`: "SCOP release 2022-06-29 ... based on PDB release 2022-06-17".
  **Licence:** not found today (unverified).
- **Tested:** `curl -r 0-400 https://www.ebi.ac.uk/pdbe/scop/files/scop-cla-latest.txt` (tested 2026-12-11). Frozen since 2022.

### 7. InterPro / Pfam

- **Version:** InterPro 111.0 (2026-11-05), Pfam 39.0 (2026-10-01) (API root). **Licence:** "freely available under
  CC0 1.0" (interpro-documentation license page).
- **Tested:** `curl https://www.ebi.ac.uk/interpro/api/entry/pfam/PF00042 | head -c 300` (tested 2026-12-11; Globin).

### 8. ProteinGym

- **Content:** deep mutational scanning (DMS) substitution and indel assays, clinical variant sets, zero-shot and
  supervised model scores, MSAs, and predefined cross-validation folds (files `cv_folds_singles_substitutions.zip`
  etc., per README).
- **Version/size:** latest v1.3 (README). Reference file `DMS_substitutions.csv` lists **217 assays, 2,465,767
  mutants** (summed `DMS_total_number_mutants`). `DMS_ProteinGym_substitutions.zip` is 43,021,128 B compressed
  (1.0 GB unzipped per README), last modified 2025-04-13.
- **Licence:** repository MIT; the underlying assays come from the cited original publications (their terms were
  not checked individually).
- **Tested:**
  ```bash
  curl -sI https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/DMS_ProteinGym_substitutions.zip   # tested 2026-12-11: 200, 43021128 B
  curl -s https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/DMS_substitutions.csv | head -c 300 # tested 2026-12-11
  ```
- **Paper:** Notin P et al., bioRxiv 2023, doi:10.1101/2023.12.07.570727 ("over 250 standardized deep mutational
  scanning assays", >70 models; NeurIPS 2023 Datasets & Benchmarks per the project — venue unverified).
- **Role:** discovery benchmark for variant-effect prediction. Because it is public and heavily used, treat it as
  "seen" by every recent model; replicate on MaveDB sets deposited after ProteinGym v1.3. **Not independent of
  Tsuboyama (#10):** 64 of its 66 stability assays are Tsuboyama 2023 assays (first_author field in
  `DMS_substitutions.csv`, checked 2026-12-12), so the two cannot replicate each other for stability tasks.

### 9. MaveDB

- **Size:** 3,076 published score sets (`/statistics/record/score-set/published/count`).
- **Licence:** per score set; example `urn:mavedb:00000001-a-1` (UBE2I, 3,180 variants) is CC0.
- **Tested:**
  ```bash
  curl https://api.mavedb.org/api/v1/statistics/record/score-set/published/count       # tested 2026-12-11: {"count":3076}
  curl https://api.mavedb.org/api/v1/score-sets/urn:mavedb:00000001-a-1 | head -c 300  # tested 2026-12-11
  ```
- **Papers:** Esposito et al., *Genome Biol* 2019, doi:10.1186/s13059-019-1845-6; Rubin et al., "MaveDB 2024 ...
  over seven million variant effects", *Genome Biol* 2025, doi:10.1186/s13059-025-03476-y (title via Crossref).
- **Role:** replication: filter by publication date after a model's training cut-off and by proteins absent from
  ProteinGym. Check each score set's licence before redistribution.

### 10. Mega-scale protein stability (Tsuboyama et al. 2023)

- **Content:** cDNA display proteolysis; ~776,000 high-quality folding stabilities covering all single and selected
  double mutants of 331 natural and 148 de novo designed domains of 40–72 aa (abstract, PMID 37468638).
- **Version/files:** Zenodo doi:10.5281/zenodo.7992926, version `v2_230420`, CC BY 4.0. `Processed_K50_dG_datasets.zip`
  1,013,678,473 B (md5 f7e8c553efee734cf161ee6f2b0a09cf); `K50_dG_tables.zip` 449,818,840 B; `Data_tables_for_figs.zip`
  24,125,970 B (md5 c4b6a64345e30e1b9e2e40a266d14a68).
- **Tested:** `curl https://zenodo.org/api/records/7992926 | head -c 400` (tested 2026-12-11).
- **Role:** discovery for stability (ΔG, ΔΔG). Small domains only; replicate on larger proteins (literature ΔΔG
  sets, MaveDB) and on domains in other CATH topologies. **Do not replicate on ProteinGym "stability" assays:**
  64 of ProteinGym v1.3's 66 stability assays *are* Tsuboyama 2023 assays (checked 2026-12-12), so they are the
  same data, not an independent set.

### 11. SKEMPI 2.0

- **Content:** changes in binding free energy, kinetics and thermodynamics upon mutation for protein–protein
  complexes of known structure; includes a `Hold_out_type` column.
- **Size:** `skempi_v2.csv` 1,602,208 B, 7,086 lines (7,085 rows + header); home page: "Total number of mutations:
  7085"; files dated 2018-06. **Licence:** CC BY 4.0 (terms page).
- **Tested:** `curl -s https://life.bsc.es/pid/skempi2/database/download/skempi_v2.csv | head -3` (tested 2026-12-11).
- **Paper:** Jankauskaitė J et al., *Bioinformatics* 2019, doi:10.1093/bioinformatics/bty635.
- **Role:** ΔΔG-of-binding benchmark; split by complex (PDB id and partner homology), not by row — many rows share a complex.

### 12. BMRB

- **Tested:** `curl 'https://api.bmrb.io/v2/entry/15000?format=json' | head -c 300` (tested 2026-12-11; villin headpiece entry).
- **Licence:** no page found today (unverified). **Role:** chemical shifts / order parameters as experimental
  evidence on conformational heterogeneity (ensembles).

### 13. CASP

- **Tested:** `curl https://predictioncenter.org/download_area/CASP16/` (tested 2026-12-11; directory listing).
  CASP16 ran May–Aug 2024 (casp16 index page). **Licence:** none stated.
- **Role:** blind targets with released models from ~100 groups; nucleic-acid categories since CASP15.

### 14. CAMEO

- **Content (home page today):** fixed benchmarks "2026.01" for protein complexes (cutoffs 2026-01-01: 733 targets;
  2025-06-30: 1,204; 2021-09-30: 5,062) and "Runs N' Poses" ligand benchmark (705 targets); upload via API.
- **Tested:** `curl -sI https://www.cameo3d.org/` (tested 2026-12-11; 301 → https://cameo3d.org/, 200). Terms page (unverified).
- **Role:** temporal-cutoff test sets matched to a model's training date.

### 15. Rfam

- **Version:** README on FTP `CURRENT/`: "Release 15.1". **Licence:** "freely available and in the public domain
  under the Creative Commons Zero licence".
- **Tested:** `curl 'https://rfam.org/family/RF00005?content-type=application/json' | head -c 300` (tested 2026-12-11).
- **Role:** family labels for family-level (inter-family) splits of RNA data.

### 16. RNAcentral

- **Version:** "RNAcentral Release 28, 07/10/2026 ... 61,026,481 unique RNA sequences with 283,695,881
  cross-references to 59 Expert Databases" (release notes). **Licence:** "All RNAcentral data are freely available
  under the Creative Commons Zero license (CC0)" (rnacentral.org/help).
- **Tested:** `curl 'https://rnacentral.org/api/v1/rna/URS000075A546?format=json' | head -c 300` (tested 2026-12-11).

### 17. bpRNA-1m

- **Size:** `dbnFiles.zip` 45,237,373 B (HEAD today); 102,318 structures from CRW, tmRNA, SRP, tRNA, RNase P, Rfam,
  PDB (per dossier). **Licence:** none stated (unverified). Paper: Danaee P et al., *NAR* 2018, doi:10.1093/nar/gky285.
- **Tested:** `curl -sI https://bprna.cgrb.oregonstate.edu/bpRNA_1m/dbnFiles.zip` (tested 2026-12-11).
- **Pitfall:** heavily redundant (rRNA/tRNA dominate); dedupe by family before splitting.

### 18. ArchiveII (Dryad copy) and the eFold dataset

- **Record:** Dryad doi:10.5061/dryad.79cnp5j95, "Diverse database and machine learning model to narrow the
  generalization gap in RNA structure prediction", version 7, published 2026-01-29, storage 368,200,325 B, CC0 1.0
  (Dryad API). Contains an `archiveII.json` (3,370 sequences ≤2,000 nt, per dossier). The original Mathews-lab
  `archiveII.tar.gz` link returns 404 (per dossier).
- **Tested:** `curl 'https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.79cnp5j95'` (tested 2026-12-11).
- **Role:** classic secondary-structure benchmark; use its family labels for leave-family-out evaluation
  (Szikszai 2022, KNOWLEDGE.md).

### 19. RNA-Puzzles

- **Content:** blind RNA 3D prediction rounds; the site lists puzzles up to PZ79 and points to the RNA-Puzzles
  toolkit and the CASP15 `DasLab/casp-rna` metrics.
- **Tested:** `curl https://raw.githubusercontent.com/RNA-Puzzles/standardized_dataset/master/README.md | head` (tested
  2026-12-11; "Curated structures submitted to the RNA ..."). Licence of the repository (unverified; no LICENSE file
  at the path tried). Toolkit paper: Magnus M et al., *NAR* 2020, doi:10.1093/nar/gkz1108.

### 20. PDBbind / PDBbind+

- **Status today:** http://www.pdbbind.org.cn/ answers **403**; https://www.pdbbind-plus.org.cn/ is a JavaScript app
  that did not render. Secondary sources (search results only) describe registration and a paid tier for PDBbind+;
  one search snippet reported BioLiP removing PDBbind-derived affinity records in 2025 over licensing (page not
  reachable today).
- **Licence: unverified — treat as restricted.** Do not use as checker input or redistribute. Open alternatives:
  BindingDB (#21), ChEMBL (#22), PLINDER (#23); for leakage-controlled splits see LP-PDBBind (arXiv:2308.09639,
  abstract read today), which still requires the PDBbind data itself.

### 21. BindingDB

- **Size (info page):** "about 3,251,108 binding data for 11,527 proteins and over 1,451,627 drug-like molecules".
  **Licence:** ChEMBL-imported data CC BY-SA 3.0; "All data curated by BindingDB staff are provided under the
  Creative Commons Attribution 4.0 License".
- **Tested:** `curl 'https://bindingdb.org/rest/getLigandsByUniprots?uniprot=P00533&cutoff=10&response=application/json' | head -c 300` (tested 2026-12-11; EGFR Ki records with PMID/DOI).
- **Pitfall:** mixed-licence records; keep the source column and filter.

### 22. ChEMBL

- **Version:** ChEMBL_37 (2026-05-01): 24,527,044 activities, 2,921,148 distinct compounds, 18,552 targets (status API).
  **Licence:** CC BY-SA 3.0 Unported (FTP `LICENSE`); attribution and release number required (`REQUIRED.ATTRIBUTION`).
- **Tested:**
  ```bash
  curl https://www.ebi.ac.uk/chembl/api/data/status.json   # tested 2026-12-11
  curl 'https://www.ebi.ac.uk/chembl/api/data/activity.json?target_chembl_id=CHEMBL203&standard_type=IC50&limit=1&only=molecule_chembl_id,standard_value,standard_units,pchembl_value'   # tested 2026-12-11
  ```
- **Note:** share-alike: derived data tables published by an investigation inherit CC BY-SA.

### 23. PLINDER

- **Content:** Durairaj J et al., bioRxiv 2024, doi:10.1101/2024.07.17.603955 (v3 abstract read): 449,383
  protein–ligand systems with >500 annotations each, splits minimising task-specific leakage. Site
  https://www.plinder.sh/ (read). Licence and download size (unverified).

## Verification (second agent, 2026-12-12)

Every API example above was re-run (small metadata queries only) and every count, version, size, md5 and licence
re-read from the stated URL. Unless listed below, **each one reproduced exactly as written.**

Re-run and reproduced: RCSB entry 4HHB; RCSB search `polymer_entity_count_RNA > 0` → `total_count` **10673**;
RCSB `structure_determination_methodology = experimental` → **264050**; PDBe summary 1cbs; AlphaFold DB P69905
(pLDDT 98.06, model created 2025-08-01); ESM Atlas MGYP000911143359 ("ESMFOLD V0 PREDICTION"); UniProt P69905 TSV
plus response headers `x-uniprot-release: 2026_04`, `x-total-results: 576073` for `reviewed:true`; CATH
`domain_summary/1cukA01` (superfamily 2.40.50.140); SCOP2 header "SCOP release 2022-06-29 ... PDB release
2022-06-17"; InterPro API root → interpro **111.0** (2026-11-05), pfam **39.0** (2026-10-01), PF00042 = Globin;
ProteinGym zip HEAD 200 / **43,021,128 B** / Last-Modified 2025-04-13, and `DMS_substitutions.csv` re-parsed →
**217 assays, 2,465,767 mutants** (sum of `DMS_total_number_mutants`); MaveDB published score-set count
**{"count":3076}** and `urn:mavedb:00000001-a-1` = UBE2I, 3,180 variants, licence **CC0**; Zenodo 7992926 →
version **v2_230420**, `cc-by-4.0`, `Processed_K50_dG_datasets.zip` 1,013,678,473 B md5
f7e8c553efee734cf161ee6f2b0a09cf, `Data_tables_for_figs.zip` 24,125,970 B md5 c4b6a64345e30e1b9e2e40a266d14a68,
`K50_dG_tables.zip` 449,818,840 B; `skempi_v2.csv` **1,602,208 B, 7,086 lines**; BMRB entry 15000 (villin
headpiece); predictioncenter CASP16 directory (`targets/ predictions/ results/ sequences/ extra_experiments/`);
CAMEO 301 → cameo3d.org, cutoffs re-read as 2026-01-01 **733**, 2025-06-30 **1,204**, 2021-09-30 **5,062**, ligand
"Runs N' Poses" **705**; Rfam RF00005 and FTP CURRENT README "Release 15.1"; RNAcentral URS000075A546 and release
notes "Release 28, 07/10/2026 ... 61,026,481 unique RNA sequences ... 59 Expert Databases"; bpRNA `dbnFiles.zip`
HEAD 200 / **45,237,373 B** (Last-Modified 2018-03-21); Dryad doi:10.5061/dryad.79cnp5j95 → version **7**,
2026-01-29, **368,200,325 B**, CC0-1.0; RNA-Puzzles README raw fetch, and `LICENSE` still **404** (unverified, as
stated); BindingDB `getLigandsByUniprots` for P00533 (EGFR Ki records); ChEMBL `status.json` → **ChEMBL_37**,
2026-05-01, 24,527,044 activities, 2,921,148 distinct compounds, 18,552 targets; ChEMBL CHEMBL203 IC50 activity.

Licence pages re-read and confirmed verbatim: wwPDB usage policies (CC0 1.0), AlphaFold DB download page (CC BY 4.0
with Kinome CC BY-NC), ESM Atlas AWS registry (CC BY 4.0, third-party subsets CC BY-SA 4.0), CATH home page
(CC BY 4.0), InterPro docs (CC0 1.0), SKEMPI terms (Creative Commons Attribution), RNAcentral help (CC0).
PDBbind old site still **403**, `pdbbind-plus.org.cn` returns 200 but renders only via JavaScript — the
"unverified, treat as restricted" status stands. LP-PDBBind arXiv:2308.09639 title confirmed through the arXiv API
("Leak Proof PDBBind: A Reorganized Dataset of Protein-Ligand Complexes ...").

Changes made:
- #8 / #10: the ProteinGym↔Tsuboyama stability overlap documented above (the one substantive error found).
- #8 licence strengthened: `LICENSE` in OATML-Markslab/ProteinGym read today, **MIT**, confirmed by the GitHub API;
  the "NeurIPS 2023 Datasets & Benchmarks" venue remains **(unverified)** as marked.
- #13: the download area lists **CASP1–CASP17** (re-listed today), so that claim stands; CASP16's May–Aug 2024 dates
  were confirmed on the casp16 index page ("May 1, 2024 – Release of the first CASP16 modeling targets",
  "August 31, 2024 – End of the modeling season").
- #23 PLINDER site reachable (200); its licence and download size remain **(unverified)**.
