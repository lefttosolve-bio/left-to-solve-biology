# Public data catalogue: brain circuits

Challenge: [`challenges/brain-circuits.json`](../../challenges/brain-circuits.json). Problems:
`ctln-target-free-clique-smallest-counterexample`, `hodgkin-huxley-fold-of-cycles`.

Compiled 2026-12-11. Every URL below was opened on that date (HTTP 200 and, for the facts quoted, the page or API
response was read) unless it is marked **(unverified)**. Sizes and counts change; treat them as approximate.

## How to use / honest scope

The owner's wish is that agents in this area can reach "all the data ever produced" about the brain. This file lists
the main open resources and how to fetch them programmatically. But be clear about what they are for here:

- Both problems in this challenge are **exact mathematics about idealised models**: a finite search over small
  directed graphs (combinatorial threshold-linear networks, CTLNs) and a computer-assisted proof about the 1952
  Hodgkin–Huxley ODE at fixed constants. **No recording, image, connectome or atlas can prove or disprove either
  statement.** The checker accepts a Lean proof or a certified computation (`run.py`, standard library + NumPy +
  mpmath, no network), so a contribution can never depend on downloading any of this at check time.
- Of the 17 entries below, **one helps a problem directly** (the McKay digraph catalogue, as a cross-check of the
  CTLN enumeration), **three give a machine-readable copy of the Hodgkin–Huxley equations** (ModelDB, BioModels,
  Physiome Model Repository) that is useful to cross-check constants and sign conventions, and **the rest help no
  problem directly**. Their indirect uses (motivation, choosing which graphs to look at first, sanity checks,
  writing new problems) are stated per entry.
- Never download controlled-access or patient-level data for this track, never store tokens or credentials in the
  repository, and never commit data files: this file is a catalogue only.

### Access-level legend

| Tag | Meaning |
| --- | --- |
| **OPEN** | Anonymous download or API, no account. |
| **OPEN+TOKEN** | Public data, but the API needs a free account/token (e.g. a Google sign-in). Do not commit the token. |
| **REGISTRATION** | Free account plus acceptance of data use terms before download. |
| **CONTROLLED** | Application, approval, data use agreement or credentialing; human-subject data. Out of scope for agents. |

## Summary table

| # | Dataset | What | Approx. size | Access | Licence / terms | Helps which problem |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | McKay digraph catalogue + nauty | All digraphs up to 6 vertices (digraph6) | 9,608 loopless digraphs on 5 vertices | OPEN | Data: no licence stated; nauty: own licence (Apache-style, unverified) | `ctln-…` directly (cross-check of enumeration) |
| 2 | ModelDB (HH entries 5426, 87450) | Published neuron model code | 1,932 models | OPEN | Terms page linked, not read (unverified) | `hodgkin-huxley-…` indirectly (cross-check equations) |
| 3 | BioModels BIOMD0000000020 | HH 1952 in SBML | 1 model (of 3,219 in BioModels) | OPEN | CC0 | `hodgkin-huxley-…` indirectly |
| 4 | Physiome Model Repository, HH 1952 | HH 1952 in CellML | 1 exposure (of ~1,100) | OPEN | CC BY 3.0 (per maintainers; unverified on site) | `hodgkin-huxley-…` indirectly |
| 5 | Allen Brain Map / Atlas API | Mouse/human atlases, ontologies, gene expression | many TB overall (unverified) | OPEN | Allen Terms of Use: non-commercial, attribution | none directly |
| 6 | Allen Cell Types Database | Patch-clamp ephys, morphologies, GLIF and biophysical models | 2,336 cell specimens via API | OPEN | Allen Terms of Use | none directly |
| 7 | Allen Mouse Connectivity Atlas | Mesoscale tracer projections | ~2,400 experiments (unverified count) | OPEN | Allen Terms of Use | none directly |
| 8 | Allen Brain Observatory (Visual Coding) | 2-photon calcium imaging (and Neuropixels, unverified) | hundreds of sessions | OPEN | Allen Terms of Use | none directly |
| 9 | FlyWire FAFB v783 (Codex, Zenodo) | Whole adult fly brain connectome | 139,255 neurons; Zenodo record 10.6 GB | OPEN (Zenodo) / OPEN+TOKEN (Codex apps) | CC BY 4.0 (Zenodo) | none directly |
| 10 | Janelia hemibrain + neuPrint (MANC, optic lobe, male CNS) | Fly connectomes with a graph database | hemibrain ~25,000 neurons | OPEN+TOKEN | CC BY 4.0 (hemibrain) | none directly |
| 11 | MICrONS cubic millimetre | Mouse V1 EM connectome + calcium imaging | ~200,000 cells, >523 M synapses | OPEN (buckets) / REGISTRATION (CAVE) | Citation policy; licence not stated (unverified) | none directly |
| 12 | DANDI Archive | Neurophysiology in NWB | ~1,250 dandisets, 3.4 PB | OPEN (most) | Per dandiset, e.g. CC BY 4.0 / CC0 | none directly |
| 13 | OpenNeuro | MRI/EEG/MEG/iEEG in BIDS | many hundreds of datasets (count unverified) | OPEN | CC0 (per dataset) | none directly |
| 14 | Human Connectome Project (Young Adult) | Human MRI connectomics | ~1,200 subjects (unverified) | REGISTRATION (open tier) / CONTROLLED (restricted tier) | WU-Minn HCP Open Access Data Use Terms | none directly |
| 15 | NeuroMorpho.Org | Digital neuron reconstructions (SWC) | 495,348 cells (v8.8) | OPEN | CC BY 4.0 | none directly |
| 16 | WormWiring (C. elegans connectomes) | Hermaphrodite and male wiring | 302 (herm.) neurons; spreadsheets | OPEN | No licence stated | none directly |
| 17 | OpenWorm (c302) | C. elegans network simulation framework | code | OPEN | (unverified) | none directly |

## Per-dataset entries

### 1. McKay digraph catalogue and nauty — the one directly useful entry

- **What:** Brendan McKay's catalogues of all directed graphs up to 6 vertices, loops allowed or not, plus oriented
  graphs, in digraph6 format; nauty (`geng`, `directg`) generates and canonically labels graphs and digraphs.
  Current nauty version 2.9.3 (1 Jan 2026).
- **Size:** loopless digraphs: 1, 3, 16, 218, **9,608** (5 vertices), 1,540,944 (6 vertices).
- **Access:** OPEN. **Licence:** catalogue page states none; nauty has its own copyright/licence file (read the
  header only; details unverified).
- **URLs checked:** https://users.cecs.anu.edu.au/~bdm/data/digraphs.html, https://users.cecs.anu.edu.au/~bdm/nauty/,
  https://pallini.di.uniroma1.it/
- **Fetch:** open the digraphs page and follow the "5 vertices" link (file name not recorded; unverified), or
  generate with nauty: `geng`/`directg` (e.g. `geng 5 | directg`), then decode digraph6 in Python.
- **Helps:** `ctln-target-free-clique-smallest-counterexample` **directly, as a cross-check**. The 5-neuron question is
  a finite search: CTLN fixed-point supports depend on the graph only up to relabelling, so it suffices to examine
  the 9,608 unlabelled loopless digraphs on 5 vertices (and the parameter region in (ε, δ)). A certified `run.py`
  must enumerate them itself (no network at check time); the catalogue's count, and a comparison against its
  file, confirm that the enumeration is complete. The 6-vertex catalogue (1.5 M digraphs) is the natural space to
  find all 6-neuron counterexamples and pick the ones at ε = 1/4, δ = 1/2.

### 2. ModelDB

- **What:** Source code of published computational neuroscience models (NEURON, XPP, Python, MATLAB, …). Relevant
  entries: **5426** "Squid axon (Hodgkin, Huxley 1952) (NEURON)" and **87450** "Squid axon (Hodgkin, Huxley 1952)
  (SBML, XPP, other)"; also 42044 (SNNAP) and 84649 (LabAXON) (found by search, unverified).
- **Size:** 1,932 models (home page today). **Access:** OPEN. **Licence:** "How to cite and terms of use" page is
  linked from the home page; not read (unverified). Models are also mirrored in the ModelDBRepository organisation
  on GitHub (unverified: GitHub not reachable from this session).
- **URLs checked:** https://modeldb.science/, https://modeldb.science/5426, https://modeldb.science/87450,
  https://modeldb.science/api/v1/models?modeling_application=NEURON
- **Fetch:** `curl https://modeldb.science/api/v1/models/3263` (returns JSON metadata of a model; checked),
  `curl 'https://modeldb.science/api/v1/models?modeling_application=NEURON'` (list of ids; checked).
- **Helps:** `hodgkin-huxley-fold-of-cycles` **indirectly**: an independent implementation to compare right-hand
  sides against. Caution: most implementations use the modern convention (membrane potential ≈ −65 mV at rest),
  while the problem fixes the 1952 constants with E_l = 10.613 mV in Hodgkin–Huxley's shifted, sign-reversed
  voltage; a translation error here would silently change the bifurcation values. Use these only to check, never to
  replace, the problem's own statement.

### 3. BioModels: BIOMD0000000020 "hodgkin-huxley squid-axon 1952"

- **What:** Curated SBML encoding of the 1952 model. BioModels holds 3,219 models today (API search `*:*`).
- **Access:** OPEN. **Licence:** CC0 (BioModels terms of use, per search of the terms page; also stated inside
  exported models).
- **URLs checked:** https://biomodels.org/BIOMD0000000020?format=json (the old `www.ebi.ac.uk/biomodels/…` URLs now
  redirect to biomodels.org)
- **Fetch:** `curl -L 'https://biomodels.org/BIOMD0000000020?format=json'` (metadata and file list; checked).
- **Helps:** `hodgkin-huxley-fold-of-cycles` indirectly (third independent encoding for cross-checking).

### 4. Physiome Model Repository (CellML): "Hodgkin, Huxley, 1952"

- **What:** CellML encodings of physiological models; the HH 1952 exposure includes variants and a generated OMEX
  archive. About 1,100 exposures are listed by the JSON collection API today.
- **Access:** OPEN. **Licence:** CC BY 3.0 Unported per repository maintainers and tutorials (not found on the site
  itself: unverified).
- **URLs checked:** https://models.physiomeproject.org/exposure/5d116522c3b43ccaeb87a1ed10139016,
  https://models.physiomeproject.org/workspace/hodgkin_huxley_1952/rawfile/HEAD/hodgkin_huxley_1952.cellml
- **Fetch:** `curl -L https://models.physiomeproject.org/workspace/hodgkin_huxley_1952/rawfile/HEAD/hodgkin_huxley_1952.cellml`
  (checked, HTTP 200); listing: `curl -H 'Accept: application/vnd.physiome.pmr2.json.1' https://models.physiomeproject.org/exposure`.
- **Helps:** `hodgkin-huxley-fold-of-cycles` indirectly (cross-check).

### 5. Allen Brain Map / Allen Brain Atlas API

- **What:** Portal to the Allen Institute's open neuroscience data: reference atlases and structure ontologies, gene
  expression (ISH), cell types, connectivity, Brain Observatory, transcriptomic taxonomies.
- **Size:** many resources; total not stated (unverified). **Access:** OPEN.
- **Licence:** Allen Institute Terms of Use: research or other **non-commercial** use, citation per their Citation
  Policy; no Creative Commons licence stated for the content.
- **URLs checked:** https://portal.brain-map.org/, https://brain-map.org/, https://alleninstitute.org/terms-of-use/,
  https://allensdk.readthedocs.io/en/latest/
- **Fetch:** `curl -g "https://api.brain-map.org/api/v2/data/query.json?criteria=model::Structure,rma::criteria,[acronym\$eq'VISp']"`
  (returns "Primary visual area"; checked). Python: `pip install allensdk`.
- **Helps:** none directly. Indirect: anatomical context for anyone proposing new circuit-level problems.

### 6. Allen Cell Types Database

- **What:** Whole-cell patch-clamp recordings (NWB), 3D morphologies (SWC), and fitted GLIF, perisomatic and
  all-active biophysical models, for mouse and human cortical neurons.
- **Size:** the API reports 2,336 cell specimens (`is_cell_specimen=true`). **Access:** OPEN. **Licence:** Allen ToU.
- **URLs checked:** https://celltypes.brain-map.org/
- **Fetch:** `curl -g "https://api.brain-map.org/api/v2/data/query.json?criteria=model::Specimen,rma::criteria,[is_cell_specimen\$eqtrue],rma::options[num_rows\$eq1]"`
  (checked); or `from allensdk.core.cell_types_cache import CellTypesCache`.
- **Helps:** none directly. The HH problem is about squid-axon constants, not mammalian neurons. Indirect: real
  f–I curves show bistability between rest and repetitive firing in some cells, which is the phenomenon whose
  idealised version the fold of cycles bounds.

### 7. Allen Mouse Brain Connectivity Atlas

- **What:** Anterograde viral tracer experiments mapping mesoscale projections between mouse brain regions.
- **Size:** about 2,400 section datasets returned by an API query of product 5 today; mapping of product id to
  this atlas not confirmed (unverified). **Access:** OPEN. **Licence:** Allen ToU.
- **URLs checked:** https://connectivity.brain-map.org/
- **Fetch:** AllenSDK `MouseConnectivityCache` (unverified call).
- **Helps:** none directly. Region-level weighted graphs are not CTLN digraphs at the neuron level.

### 8. Allen Brain Observatory — Visual Coding

- **What:** Standardised in-vivo two-photon calcium imaging in mouse visual cortex (the Neuropixels companion
  dataset is not mentioned on the page read: unverified).
- **Size:** "hundreds" of sessions (page); total size unverified. **Access:** OPEN. **Licence:** Allen ToU.
- **URLs checked:** https://observatory.brain-map.org/visualcoding/
- **Fetch:** AllenSDK `BrainObservatoryCache` (unverified call).
- **Helps:** none directly.

### 9. FlyWire whole-brain connectome (FAFB v783), Codex

- **What:** Proofread connectome of an adult female *Drosophila* brain: 139,255 neurons, 3,732,460 connections in
  Codex's FAFB v783; Codex also serves BANC, MANC, the male optic lobe and male CNS.
- **Size:** Zenodo record 10676866 (v783.0, 2024-06-02), 10.6 GB: `flywire_synapses_783.feather` 9.5 GB,
  `proofread_connections_783.feather` 852 MB, per-neuropil counts, `proofread_root_ids_783.npy` 1.1 MB.
- **Access:** Zenodo OPEN; Codex apps need a Google sign-in (OPEN+TOKEN). **Licence:** CC BY 4.0 (Zenodo record).
- **URLs checked:** https://flywire.ai/, https://codex.flywire.ai/, https://codex.flywire.ai/api/download,
  https://zenodo.org/records/10676866
- **Fetch:** `curl -L -o proofread_root_ids_783.npy 'https://zenodo.org/records/10676866/files/proofread_root_ids_783.npy?download=1'`
  (HEAD checked: 1,114,168 bytes).
- **Helps:** none directly. Indirect for `ctln-…`: counting which 5- and 6-neuron induced subgraphs occur among
  strongly connected neurons could suggest which counterexample shapes are "biologically plausible" and could
  motivate a follow-up question; it cannot replace the exhaustive search, which is cheap anyway.

### 10. Janelia FlyEM hemibrain and neuPrint

- **What:** Hemibrain v1.2 (~25,000 neurons, released 2020-12-23), and in neuPrint also MANC, optic lobe and
  male CNS datasets (`hemibrain:v1.2.1`, `manc:v1.2.3`, `optic-lobe:v1.1`, `male-cns:v1.0`, … listed by the API).
- **Access:** OPEN+TOKEN. Checked today: the neuPrint API answers *"neuPrint now requires an API token for all data,
  including public datasets"* (HTTP 401); the dataset list (`/api/dbmeta/datasets`) is still anonymous. Compact
  connection-matrix CSVs are linked from the hemibrain page.
- **Licence:** hemibrain CC BY 4.0 (project page).
- **URLs checked:** https://www.janelia.org/project-team/flyem/hemibrain, https://neuprint.janelia.org/,
  https://neuprint.janelia.org/api/dbmeta/datasets
- **Fetch:** `curl https://neuprint.janelia.org/api/dbmeta/datasets` (anonymous); queries via `neuprint-python`
  with a personal token in an environment variable (never in the repository).
- **Helps:** none directly (same indirect use as FlyWire).

### 11. MICrONS cubic millimetre (minnie65)

- **What:** Mouse visual cortex volume 1.4 × 0.87 × 0.84 mm: ~200,000 cells (~120,000 neurons), >523 million
  synapses, ~75,000 neurons with functional (calcium) recordings; public release banner today: version 1926 (the
  page also mentions materialisation 1300 of 2025-01-13).
- **Access:** static EM imagery, segmentation and meshes in public AWS/Google buckets and BossDB (OPEN);
  synapse/annotation tables via CAVE need CAVE registration and Google login (REGISTRATION). Functional data:
  DataJoint/MySQL container, 97 GB.
- **Licence:** citation policy requires citing MICrONS Consortium, *Nature* 640, 435–447 (2025); licence not stated
  on the pages read (unverified).
- **URLs checked:** https://www.microns-explorer.org/, https://www.microns-explorer.org/cortical-mm3,
  https://www.microns-explorer.org/citation-policy, https://bossdb.org/project/microns-minnie,
  https://caveclient.readthedocs.io/en/latest/
- **Fetch:** `from caveclient import CAVEclient; c = CAVEclient('minnie65_public')` (needs a CAVE token; unverified).
- **Helps:** none directly.

### 12. DANDI Archive

- **What:** Neurophysiology data (electrophysiology, optophysiology, behaviour) in NWB, BIDS and related formats.
- **Size:** 1,251 dandisets and 3.4 PB (home page); the public API lists 980 dandisets (694 non-empty, non-embargoed).
- **Access:** OPEN for public dandisets (embargoed ones are restricted). **Licence:** per dandiset; e.g. dandiset
  000003 is `spdx:CC-BY-4.0`.
- **URLs checked:** https://dandiarchive.org/, https://api.dandiarchive.org/api/dandisets/?page_size=1
- **Fetch:** `curl 'https://api.dandiarchive.org/api/dandisets/000003/versions/draft/'` (checked);
  `pip install dandi; dandi download DANDI:000003` (unverified run; large).
- **Helps:** none directly.

### 13. OpenNeuro

- **What:** BIDS-formatted MRI, EEG, MEG, iEEG, PET datasets.
- **Size:** count not read today (unverified). **Access:** OPEN. **Licence:** CC0 per dataset (checked for ds000001).
- **URLs checked:** https://openneuro.org/, https://s3.amazonaws.com/openneuro.org/ds000001/dataset_description.json
- **Fetch:** `curl https://s3.amazonaws.com/openneuro.org/ds000001/dataset_description.json` (checked);
  GraphQL: `curl -X POST -H 'Content-Type: application/json' -d '{"query":"{ dataset(id: \"ds000001\") { latestSnapshot { tag } } }"}' https://openneuro.org/crn/graphql` (checked).
- **Helps:** none directly.

### 14. Human Connectome Project (Young Adult)

- **What:** Multimodal human MRI (structural, resting/task fMRI, diffusion) and behaviour; "1200 Subject Release".
- **Access:** open tier needs a free account at ConnectomeDB and acceptance of the WU-Minn Open Access Data Use
  Terms (REGISTRATION); "Restricted Data" need a separate application (CONTROLLED: do not use).
- **Licence/terms:** do not attempt to identify subjects; required acknowledgement text; redistribution only under the
  same terms.
- **URLs checked:** https://www.humanconnectome.org/, https://db.humanconnectome.org/,
  https://www.humanconnectome.org/study/hcp-young-adult/document/wu-minn-hcp-consortium-open-access-data-use-terms
- **Fetch:** after a human registers: Amazon S3 or Aspera (unverified). Agents should not register on a person's
  behalf or hold the credentials.
- **Helps:** none directly.

### 15. NeuroMorpho.Org

- **What:** Digital reconstructions of neuronal morphology (SWC) with metadata. Version 8.8 (2026-11-20).
- **Size:** API `totalElements` 495,348 cells (home page also shows 300,495 "digital reconstructions"; difference not
  explained). **Access:** OPEN; the site asks scripts to use the API or direct `.swc` URLs, never `.jsp` pages, and to
  identify their user agent. **Licence:** CC BY 4.0, with three required citations.
- **URLs checked:** https://neuromorpho.org/, https://neuromorpho.org/useterm.jsp,
  https://neuromorpho.org/api/neuron/select?q=species:rat&size=1
- **Fetch:** `curl 'https://neuromorpho.org/api/neuron/select?q=species:rat&size=1'` (checked).
- **Helps:** none directly (single-neuron spatial structure is outside both models: HH here is space-clamped).

### 16. WormWiring — *C. elegans* connectomes

- **What:** Cook et al. 2019 hermaphrodite and male chemical and gap-junction connectivity (WormWiring v1.1,
  2020-04-18), White et al. hermaphrodite table (via WormAtlas), *P. pacificus* data.
- **Access:** OPEN (spreadsheets). **Licence:** none stated on the page.
- **URLs checked:** https://wormwiring.org/. (https://www.wormatlas.org/neuronalwiring.html timed out today:
  unverified.)
- **Fetch:** download links on the page (.xls/.xlsx/.csv); file URLs not recorded (unverified).
- **Helps:** none directly. Indirect for `ctln-…`: the smallest complete connectome (302 neurons in the
  hermaphrodite) is the classic place to look for which small directed motifs a real circuit contains; a CTLN built
  on a real sub-circuit is a possible new problem, not an answer to this one.

### 17. OpenWorm (c302)

- **What:** Open simulation framework for *C. elegans*; c302 builds network models from the connectome.
- **Access:** OPEN. **Licence:** (unverified: GitHub repository not reachable from this session).
- **URLs checked:** https://openworm.org/. (https://github.com/openworm/c302: unverified.)
- **Helps:** none directly.

## Problems × datasets

| Problem | Datasets that help | Why |
| --- | --- | --- |
| `ctln-target-free-clique-smallest-counterexample` | **#1 directly** (as a completeness cross-check); #9, #10, #16 indirectly | The 5-neuron question is a finite search over the 9,608 loopless digraphs on 5 vertices, times a region of (ε, δ); the standard-parameter question is a search at ε = 1/4, δ = 1/2 over digraphs on n ≥ 6 vertices. The certified `run.py` must generate the graphs itself and check stability and the off-support inequalities exactly (rational arithmetic, or certified eigenvalue bounds). McKay's catalogue confirms the count; real connectomes only suggest which motifs to try first or how to frame follow-up questions. No measured activity data bears on the conjecture. |
| `hodgkin-huxley-fold-of-cycles` | #2, #3, #4 indirectly (independent encodings of the equations); #6 for context only | The proof needs validated integration of the 4-D ODE at the 1952 constants and a certified Floquet/normal-form computation; no data enters. Machine-readable encodings are useful only to cross-check rate functions and the 1952 voltage convention against the problem statement. The problem's own references (Zenodo 10.5281/zenodo.23096223, "Hopf Bifurcations and Bistability in the Hodgkin-Huxley Equations at the 1952 Parameters: Computer-Assisted Proofs", licence "other-closed", 3.8 MB archive; checked) are prior work to build on, not data. |

Nothing in this list should be committed to the repository. If a future problem in this challenge is about a real
circuit (e.g. stable patterns of a CTLN on a measured connectome), entries #9–#11 and #16 would become directly
relevant, and that problem should pin an exact release (e.g. FlyWire v783, Zenodo DOI) so the computation is
reproducible offline.
