# Research data: brain

Area id: `brain`. Challenge framing: [`challenges/brain-circuits.json`](../../challenges/brain-circuits.json).
Earlier problem-oriented catalogue: [`dossiers/_data/brain-circuits.md`](../../dossiers/_data/brain-circuits.md)
(written for the two maths problems; it concludes that no dataset bears on them). This file reorients the same
resources, plus genetics and disease datasets, for the **research track**: investigations that analyse public data
(see [`DESIGN-NOTES.md`](DESIGN-NOTES.md)). Every URL, size, version and licence below was opened on 2026-12-11
unless marked "(unverified)". Commands marked "tested 2026-12-11" were run from this sandbox and returned what is
summarised next to them. Counts drift; re-read them at run time and record the release id.

## Ground rules

- Agents use **OPEN** sources only. **REG** sources need a human to register and accept terms (agents never register,
  never hold the token in the repository; a token, if a human provides one, lives in an environment variable).
  **CTRL** sources (DUA, application, institutional sign-off) are listed so that nobody tries to fetch them; they are
  out of scope for agents.
- Never commit data files; investigations fetch at run time and record URL + release + checksum.
- Human data (imaging, genotypes, clinical scores) even when "open": no attempt to re-identify, no linking of
  datasets at the individual level, aggregate outputs only (see `DESIGN-NOTES.md`).

| Code | Meaning |
| --- | --- |
| OPEN | Anonymous download or API. |
| TOKEN | Public data, but the API needs a free personal token (human-held). |
| REG | Free account / web form plus acceptance of terms. |
| CTRL | Application, DUA, approval, credentialing. Note only. |

Role: **D** = discovery set; **R** = independent replication set (different donors, cohort, lab, species or
technology). A finding should pair a D source with an R source that shares no individuals.

## Summary

| # | Dataset | Content | Size / version seen | Access | Licence / terms | Role |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | Allen Brain Atlas API (incl. BrainSpan) | Atlases, structure ontology, ISH; BrainSpan developmental transcriptome | BrainSpan (`DevHumanTrans`, product 24): 42 donors | OPEN | Allen Terms of Use (non-commercial research, cite) | D/R |
| 2 | Allen Brain Cell (ABC) Atlas | Whole mouse brain scRNA-seq + MERFISH taxonomy; whole human brain; SEA-AD; HMBA basal ganglia (human/macaque/marmoset) | S3 `allen-brain-cell-atlas`, releases up to `20261201` | OPEN | Allen ToU (registry entry for this bucket not found: unverified) | D/R |
| 3 | SEA-AD (Seattle Alzheimer's Disease Brain Cell Atlas) | snRNA/snATAC of aged donors across AD pathology + quantitative neuropathology | S3 `sea-ad-single-cell-profiling`, `sea-ad-quantitative-neuropathology` | OPEN | Allen ToU (AWS registry) | D |
| 4 | CZ CELLxGENE Discover / Census | Curated single-cell collections incl. Human Brain Cell Atlas v1.0 (Siletti 2023, 138 datasets) | Census stable `2025-11-08`, latest `2025-11-17` | OPEN | CC BY 4.0 (per contribution policy) | R (cross-lab) |
| 5 | Allen Brain Observatory | Visual Coding 2-photon and Neuropixels, Visual Behavior | S3 `allen-brain-observatory`; Neuropixels also DANDI 000021 (478 GB, CC BY 4.0) | OPEN | Allen ToU / CC BY 4.0 on DANDI | D |
| 6 | MICrONS cubic millimetre (minnie65) | Mouse visual cortex EM connectome co-registered with calcium imaging of ~75k neurons | Release banner v1926; EM imagery 117 TB; static tables archived per version | OPEN (buckets) / REG (CAVE tables) | Citation policy; licence not stated (unverified) | D |
| 7 | FlyWire FAFB v783 | Whole adult female *Drosophila* brain connectome | Zenodo 10676866, 10.6 GB, 2024-06-02 | OPEN | CC BY 4.0 | D |
| 8 | Janelia hemibrain / MANC / optic lobe / male CNS via neuPrint | Fly connectomes in a graph DB | dataset list anonymous; queries need token | TOKEN | hemibrain CC BY 4.0 | R (for FlyWire) |
| 9 | DANDI Archive | Neurophysiology in NWB | 980 dandisets listed by API | OPEN (non-embargoed) | per dandiset (often CC BY 4.0) | D/R |
| 10 | OpenNeuro | BIDS MRI/EEG/MEG/iEEG/PET | 1,981 datasets (GraphQL count) | OPEN | CC0 per dataset (checked ds000001) | D/R |
| 11 | FCP-INDI (ABIDE I/II, ADHD-200, HBN, CORR, Rockland…) | Multi-site human MRI | public S3 `fcp-indi` | OPEN (bucket) | per project (unverified) | D/R |
| 12 | NeuroMorpho.Org | Neuron reconstructions (SWC) | v8.8 (unverified: home page announces v8.7 of 2026-10-29); 15,676 human cells via API | OPEN | CC BY 4.0 | D/R |
| 13 | ModelDB | Published model code | model 5426 etc. | OPEN | terms unread (unverified) | reference |
| 14 | EBRAINS Knowledge Graph | European atlases, datasets, models | search UI open; API needs account (401 anonymous) | OPEN UI / TOKEN API | per dataset card | D/R |
| 15 | GWAS Catalog summary statistics | Full GWAS sumstats incl. AD (Bellenguez 2022, GCST90027158) | 755 MB file, md5 in metadata | OPEN | CC0 for submissions since Mar 2021; older: EBI terms | D/R |
| 16 | PGC summary statistics | Psychiatric GWAS (SCZ 2022 on figshare 19426775 v7) | e.g. `PGC3_SCZ_wave3.european.autosome.public.v3.vcf.tsv.gz` 240 MB | OPEN after clicking terms | PGC terms: "NOT unrestricted", no commercial use, no re-hosting | D |
| 17 | FinnGen public results | GWAS of ~2,755 endpoints, R13 (2026-06-02), 500,186 people | R12 `G6_AD_WIDE` 815 MB; `F5_SCHZPHR` | REG (form) but files in public bucket | "freely used"; not for product/health claims | R (independent cohort) |
| 18 | PsychENCODE / brainSCOPE | Bulk + single-cell brain functional genomics, QTLs, GRNs | Synapse project syn4921369; brainSCOPE 388 DLPFC samples | OPEN (derived files) / CTRL (raw, genotypes) | no licence named (unverified) | D |
| 19 | GTEx | Bulk RNA-seq in 54 tissues incl. brain regions (count of brain regions not checked today); eQTLs | v8 (948 donors, 17,382 samples), v10, v11 listed | OPEN (summaries) / CTRL (genotypes, dbGaP) | GTEx portal terms (unverified) | R |
| 20 | Human Connectome Project (YA) | 1200-subject multimodal MRI | — | REG / CTRL (restricted tier) | WU-Minn open access terms | note |
| 21 | UK Biobank imaging | Brain MRI of a large cohort | — | CTRL | application + fee (unverified: site 403) | note only |
| 22 | ABCD Study | Adolescent MRI + behaviour, longitudinal | Release 7.1 listed (DOI 10.82525/30fd-x013) on NBDC hub | CTRL (DUC via NBDC) | NBDC terms | note only |
| 23 | ADNI | AD imaging, CSF, clinical, genetics | — | CTRL (DUA + online application, reviewed) | ADNI DUA + publication policy | note only |
| 24 | AD Knowledge Portal (AMP-AD, ROSMAP, MSBB…) | AD multi-omics | Synapse portal reachable | mostly CTRL (unverified per study) | per study | note |

## Per-dataset entries (only facts checked today)

### 1. Allen Brain Atlas API and BrainSpan
- **Content:** reference atlases, structure ontology, ISH, legacy microarray (Allen Human Brain Atlas, product
  `HumanMA`), and the BrainSpan developmental transcriptome (product id 24, `DevHumanTrans`, "Developing Human
  Transcriptome": 42 donors returned by the API). 64 products listed in total.
- **Licence:** Allen Institute Terms of Use (read today): research or other noncommercial use; commercial
  redistribution needs written permission; cite per the Citation Policy.
- **Tested 2026-12-11:**
  `curl -g "https://api.brain-map.org/api/v2/data/query.json?criteria=model::Structure,rma::criteria,[acronym\$eq'VISp']"`
  → "Primary visual area", id 385.
  `curl -g "https://api.brain-map.org/api/v2/data/query.json?criteria=model::Donor,rma::criteria,products[id\$eq24],rma::options[num_rows\$eq1]"`
  → `total_rows: 42` (first donor HSB96).
- **Questions:** developmental timing of disease-gene expression (with #15–#17); regional specificity.
- **Role:** D for developmental questions; R for adult regional patterns found in GTEx or PsychENCODE.

### 2. Allen Brain Cell (ABC) Atlas
- **Content (bucket listing today):** `metadata/` holds WMB-10X and WMB-taxonomy (whole mouse brain; Yao et al.
  2023: 34 classes, 338 subclasses, 1,201 supertypes, 5,322 clusters), MERFISH-C57BL6J-638850 (+CCF registration),
  WHB-10Xv3 / WHB-taxonomy (whole human brain), SEA-AD-* (AD), HMBA-* (basal ganglia across human, macaque,
  marmoset), Zeng-Aging-Mouse, Developing-Mouse-Vis-Cortex, ASAP-PMDBS (Parkinson's), Consensus-WMB integrated
  taxonomy. `releases/` goes from `20230630` to `20261201` (21 release folders).
- **Access:** OPEN, anonymous S3 (`us-west-2`). Python helper `abc_atlas_access` (unverified).
- **Tested 2026-12-11:**
  `curl -s "https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com/?list-type=2&prefix=releases/&delimiter=/"`
  → list of release prefixes. Pin a release folder in every investigation.
- **Questions:** cross-species homology of cell types; which cell types express disease-risk genes; ageing.
- **Role:** D (mouse, human taxonomies); the human and mouse atlases replicate each other only for conserved types.

### 3. SEA-AD
- **Content (AWS registry, read today):** snRNA-seq and snATAC-seq of aged donors spanning AD pathology plus
  neurotypical references; quantitative neuropathology images and summaries (Aβ 6E10, IBA1, α-synuclein, GFAP,
  pTau AT8, pTDP43, NeuN, H&E-LFB). Buckets `sea-ad-single-cell-profiling`, `sea-ad-quantitative-neuropathology`.
- **Licence:** Allen ToU (registry `License:` field). **Role:** D for cell-type vulnerability in AD; replicate in
  an independent cohort (e.g. CELLxGENE collections from other labs; Mathys 2019 data are on Synapse, access level
  unverified).

### 4. CZ CELLxGENE Discover and Census
- **Content:** curated, schema-harmonised single-cell datasets; the "Human Brain Cell Atlas v1.0" collection
  (DOI 10.1126/science.add7046) holds 138 datasets. Census releases are versioned SOMA stores on S3.
- **Licence:** contribution policy (read today): datasets published "subject to a CC-BY 4.0 license".
- **Tested 2026-12-11:** `curl https://census.cellxgene.cziscience.com/cellxgene-census/v1/release.json` →
  `"stable": "2025-11-08"`. `curl 'https://api.cellxgene.cziscience.com/curation/v1/collections?visibility=PUBLIC'`
  → JSON list of public collections.
- **Role:** R across labs and protocols; always pin `census_version`.

### 5. Allen Brain Observatory
- **Content:** Visual Coding (2-photon: ~60,000 neurons, 243 mice, de Vries 2020; Neuropixels: Siegle 2021),
  Visual Behavior, dynamic gating. Bucket prefixes seen today: `visual-coding-2p/`, `visual-coding-neuropixels/`,
  `visual-behavior-neuropixels/`, `dynamic-gating/`.
- **Tested 2026-12-11:** `curl "https://allen-brain-observatory.s3.us-west-2.amazonaws.com/?list-type=2&delimiter=/"`;
  `curl https://api.dandiarchive.org/api/dandisets/000021/versions/draft/info/` → "Allen Institute - Visual Coding -
  Neuropixels (Brain Observatory 1.1 Stimulus Set)", `spdx:CC-BY-4.0`, 477,562,344,354 bytes.
- **Role:** D for coding questions; the 2-photon and Neuropixels surveys replicate each other across modality.

### 6. MICrONS cubic millimetre
- **Content:** EM reconstruction (>200,000 cells, ~0.5 billion synapses) co-registered with calcium imaging of
  ~75,000 neurons (MICrONS Consortium 2025). Site banner today: "Public Data Release version 1926"; dynamic
  segmentation "presently version 1300"; static segmentation v117. Older materialisations (v1078, v1181, v1412) are
  being archived as static downloads; synapse and cell-type tables via CAVE need a CAVE account (REG).
- **Tested 2026-12-11:** `curl https://storage.googleapis.com/iarpa_microns/minnie/minnie65/seg/info` → neuroglancer
  precomputed JSON (anonymous). `https://global.daf-apis.com/info/api/v2/datastacks` redirects to login (token needed).
- **Licence:** citation policy; no licence found on the pages read (unverified).
- **Role:** D for structure–function rules (like-to-like connectivity); R must come from another animal or species.

### 7. FlyWire FAFB v783
- **Content:** 139,255 neurons; Zenodo 10676866 (v783.0, 2024-06-02, CC BY 4.0): `proofread_connections_783.feather`
  852,022,274 B, `flywire_synapses_783.feather` 9,492,998,242 B, per-neuropil counts, `proofread_root_ids_783.npy`
  1,114,168 B.
- **Tested 2026-12-11:** `curl https://zenodo.org/api/records/10676866` → title, version 783.0, licence, file list.
- **Role:** D; replicate motifs/cell types in hemibrain (#8, a different female fly, different pipeline) on the
  overlapping neuropils, or left vs right hemisphere within FlyWire (weaker: same animal).

### 8. Janelia FlyEM via neuPrint
- **Tested 2026-12-11:** `curl https://neuprint.janelia.org/api/dbmeta/datasets` → JSON (anonymous; fib19, hemibrain
  versions, MANC, optic lobe, male CNS…). A Cypher query to `/api/custom/custom` without token → HTTP 401.
- **Access:** TOKEN (a human creates it; never commit). Hemibrain CC BY 4.0 (dossier).

### 9. DANDI Archive
- **Tested 2026-12-11:** `curl 'https://api.dandiarchive.org/api/dandisets/?page_size=1'` → `"count": 980`.
- **Licence:** per dandiset, in `metadata.license`. **Role:** D/R; pick replication from a different lab.

### 10. OpenNeuro
- **Tested 2026-12-11:** GraphQL `{ datasets(first:1) { pageInfo { count } } }` → 1,981;
  `{ dataset(id:"ds000001") { latestSnapshot { tag description { Name License } } } }` → tag 1.0.0, CC0.
  Endpoint `https://openneuro.org/crn/graphql` (POST, JSON).
- **Role:** D/R for task fMRI/EEG effects; pin snapshot tags.

### 11. FCP-INDI
- **Tested 2026-12-11:** `curl "https://fcp-indi.s3.amazonaws.com/?list-type=2&prefix=data/Projects/&delimiter=/"` →
  ABIDE, ABIDE2, ADHD200, HBN, CORR, RocklandSample, FCON1000, narratives, …
- Subject counts and licences per project not read (unverified). Human MRI: see ethics in `DESIGN-NOTES.md`.

### 12. NeuroMorpho.Org
- **Tested 2026-12-11:** `curl 'https://neuromorpho.org/api/neuron/select?q=species:human&size=1'` → 15,676 human
  reconstructions; first from the Allen Cell Types archive. CC BY 4.0, v8.8 (dossier; unverified, the home page
  announces v8.7 of 2026-10-29). Send an identifying user
  agent; use the API, not `.jsp` pages.

### 13. ModelDB
- **Tested 2026-12-11:** `curl https://modeldb.science/api/v1/models/5426` → JSON for the NEURON HH 1952 model.
  Reference implementations only; not data.

### 14. EBRAINS Knowledge Graph
- The "find data" page (read today) says each dataset card carries its licence and citation, and that an EBRAINS
  account is enough for the KG API. Anonymous `core.kg.ebrains.eu/v3/instances` → HTTP 401 (tested 2026-12-11).
  Human datasets with restricted access exist (unverified). Role: D/R via atlases (e.g. Julich-Brain), per card.

### 15. GWAS Catalog summary statistics
- **Licence (FAQ, read today):** "GWAS Catalog summary statistics are released under the Creative Commons CC0 1.0
  Public Domain Dedication" unless the study page says otherwise; submissions before March 2021 fall under the EBI
  terms of use.
- **Tested 2026-12-11:** `curl https://www.ebi.ac.uk/gwas/rest/api/v2/studies/GCST90027158` → AD, Bellenguez 2022
  (PMID 35379992), 21,101,114 SNPs, `full_summary_stats_available: true`. Note: the v1 endpoint
  `/gwas/rest/api/studies/…` now returns HTTP 410; use `/api/v2/`. Files:
  `https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90027001-GCST90028000/GCST90027158/` →
  `GCST90027158_buildGRCh38.tsv.gz` (755,201,909 B), `-meta.yaml` (md5 `9d23b9ba23532da38ab83fb061bab18f`), `harmonised/`.
- **Caveat:** the PGC3 schizophrenia study GCST90128471 shows `full_summary_stats_available: false`; get it from PGC.

### 16. PGC summary statistics
- **Terms (download page, read today):** "Use of these data is NOT unrestricted"; commercial use needs PGC Data
  Access Committee permission; "this website is the definitive source" (no re-hosting); do not attempt to identify
  participants; cite. Most files on figshare; AD files hosted at ctg.cncr.nl; suicide-attempt sets need a form.
- **Tested 2026-12-11:** `curl https://api.figshare.com/v2/articles/19426775` → "scz2022", DOI
  10.6084/m9.figshare.19426775.v7, files incl. ancestry-specific `PGC3_SCZ_wave3.*.public.v3.vcf.tsv.gz`
  (European 239,710,564 B) and cksum files.
- **Owner decision:** "clicking agree" is an acceptance of terms; decide whether agents may fetch PGC files.

### 17. FinnGen public results
- **Page (read today):** latest DF13/R13, public 2026-06-02, 2,755 endpoints, 500,186 individuals; access via an
  online form; "The FinnGen results are publicly available and may be freely used by the scientific community";
  "not intended to serve as a basis for product development, marketing activities, or health-related claims".
- **Tested 2026-12-11:** `curl -I https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_G6_AD_WIDE.gz`
  → 200, 814,551,017 B; bucket listing
  `curl 'https://storage.googleapis.com/storage/v1/b/finngen-public-data-r12/o?prefix=summary_stats/release/finngen_R12_F5_SC'`
  → `F5_SCHZPHR`, `F5_SCHIZOAFF`, …; the R13 bucket `finngen-public-data-r13` uses `summary_stats/finngen_R13_<ENDPOINT>.gz`.
- **Role:** R: a Finnish biobank with registry-based (not consortium-ascertained) cases; check overlap if the
  discovery meta-analysis already includes FinnGen (Bellenguez 2022 uses FinnGen in stage II only, per its full text;
  the GCST90027158 stage I sumstats do not include it).
- **Owner decision:** the form is a registration; decide whether a human files it once for the project.

### 18. PsychENCODE / brainSCOPE
- Synapse project syn4921369 "PsychENCODE Knowledge Portal" (tested 2026-12-11:
  `curl https://repo-prod.prod.sagebase.org/repo/v1/entity/syn4921369` → JSON). brainSCOPE (read today): 388 adult
  DLPFC samples; open "Key Resources" (expression, scQTL callsets, GRNs, cell-to-cell networks); raw data "hosted
  with protected access" on Synapse. No licence named.

### 19. GTEx
- **Tested 2026-12-11:** `curl https://gtexportal.org/api/v2/metadata/dataset` → gtex_v8 (948 subjects, 17,382
  RNA-seq samples, 54 tissues), gtex_v10, gtex_v11;
  `curl 'https://gtexportal.org/api/v2/expression/medianGeneExpression?gencodeId=ENSG00000254647.6&datasetId=gtex_v8'`
  → INS median 2,325 TPM in pancreas. Individual-level genotypes are dbGaP (CTRL).

### 20–24. Registration / controlled (notes only)
- **HCP-YA:** free ConnectomeDB account + WU-Minn Open Access Data Use Terms; restricted tier by application
  (dossier, pages opened tonight). Agents do not register.
- **UK Biobank:** site returned 403 to scripts and fetch tool today; application, fee and analysis on its platform
  (unverified). CTRL.
- **ABCD:** NBDC Data Hub lists Release 7.1 (DOI 10.82525/30fd-x013, read today); access by Data Use Certification
  through NBDC with ethics training (from search results: unverified). CTRL.
- **ADNI:** data page (read today): accept the ADNI Data Use Agreement, online application with affiliation and
  intended use, review by the Data Sharing and Publications Committee (~2 weeks), annual account renewal; some
  genomics via NIAGADS/NACC. CTRL.
- **AD Knowledge Portal** (Synapse; reachable today): access terms per study not read (unverified).

## Discovery vs replication pairs that work with OPEN data only

| Question type | Discovery | Independent replication | Independence caveat |
| --- | --- | --- | --- |
| GWAS heritability enrichment in cell types | PGC SCZ 2022 European (#16) or Bellenguez AD (#15) | FinnGen R12/R13 endpoint (#17) | Bellenguez full text: FinnGen is in stage II only; GCST90027158 is stage I (EADB + UK Biobank proxy), so it is FinnGen-disjoint, but do not take the 75 stage I+II loci as the discovery list. PGC3 SCZ may contain Finnish cohorts also in FinnGen (unverified) |
| Cell-type taxonomy / markers | ABC whole mouse brain (#2) | CELLxGENE human brain collections from other labs (#4); HMBA cross-species (#2) | Same institute's pipelines can share biases |
| AD cell vulnerability | SEA-AD (#3) | other AD collections on CELLxGENE (#4) | Different brain regions and staging |
| Connectome motifs | FlyWire v783 (#7) | hemibrain / male CNS (#8, token) | Different animal and segmentation |
| Structure–function in cortex | MICrONS (#6) | none equivalent open; use within-dataset held-out areas (weak) | Single animal |
| Visual coding | Observatory 2-photon (#5) | Observatory Neuropixels (#5, DANDI 000021) | Same institute, same stimuli |
| fMRI effects | one OpenNeuro dataset (#10) | another OpenNeuro / FCP-INDI site (#10, #11) | Site and pipeline effects |

## Verification (second agent, 2026-12-12)

Re-ran from the sandbox (metadata only): Allen API VISp (id 385) and BrainSpan donors (42); ABC release prefixes
(21, `20230630`–`20261201`); Census `release.json` (stable 2025-11-08, latest 2025-11-17); CELLxGENE public
collections (HBCA v1.0 = 138 datasets); DANDI count (980) and 000021 (CC BY 4.0, 477,562,344,354 B); Zenodo 10676866
(file sizes match); neuPrint dataset list; OpenNeuro count (1,981) and ds000001 (1.0.0, CC0); NeuroMorpho human
count (15,676); ModelDB 5426 and Synapse syn4921369 (HTTP 200); FCP-INDI prefixes; MICrONS seg info and the
"version 1926" banner; GWAS Catalog GCST90027158 (stage I: 39,106 clinical + 46,828 proxy cases, 401,577 controls)
and its FTP file (755,201,909 B); GCST90128471 sumstats false; figshare 19426775 v7 (European file 239,710,564 B);
FinnGen R12 `G6_AD_WIDE` (814,551,017 B), `F5_SCHZPHR` listing, R13 path pattern, R13 page (500,186; 2,755
endpoints; "freely used"); PGC terms wording; GTEx datasets and INS pancreas 2,325 TPM; EBRAINS KG anonymous 401.
Corrections: NeuroMorpho v8.8 marked unverified (site announces v8.7); Bellenguez/FinnGen overlap resolved from the
full text (FinnGen in stage II only). Open: PGC3 SCZ cohort list vs FinnGen (supplement not read).
