# Public data catalogue: physiology and metabolism (blood glucose)

Challenge: [`challenges/physiology-metabolism.json`](../../challenges/physiology-metabolism.json). Problem:
`glucose-insulin-sdm-global-stability`.

Compiled 2026-12-11. Every URL below was opened on that date (HTTP 200 and, for the facts quoted, the page or API
response was read) unless it is marked **(unverified)**. Sizes and counts change; treat them as approximate.

## How to use / honest scope

The problem asks for a **proof** that the basal equilibrium of the two-variable single-delay model (SDM)
G' = b − eG − aGI, I' = d f(G(t−τ)) − cI is globally asymptotically stable at two **fixed** parameter sets (subjects 7
and 27 of Li et al. 2012), or for a stable oscillation below the Hopf delay. The parameters are written in the
problem file; the contract is a Lean proof. Therefore:

- **No dataset can settle the problem.** Glucose traces, metabolic networks and metabolomics say nothing about a
  Lyapunov–Krasovskii functional at given numbers. The one "data" source that matters is the pair of papers the
  fitted parameters come from (entry #1), to check that the numbers in the problem are transcribed correctly.
- Of the 12 entries below, **one is directly relevant** (the source papers, for transcription checks), **two are
  indirectly useful** (BioModels and the Physiome Model Repository, which hold related glucose–insulin models but,
  as checked today, **not** the SDM itself), and **the rest help no problem directly**. Their indirect uses
  (realistic parameter ranges when searching for oscillations, sanity checks of basal values, motivation for new
  problems) are stated per entry.
- Most clinical glucose data are human-subject data. Never download credentialed or controlled data (MIMIC,
  UK Biobank, restricted NHANES files, OhioT1DM without a human's agreement), never store credentials, and never
  commit data files to the repository.

### Access-level legend

| Tag | Meaning |
| --- | --- |
| **OPEN** | Anonymous download or API, no account. |
| **REGISTRATION** | Free account or a request (e.g. by institutional e-mail) plus acceptance of terms. |
| **CONTROLLED** | Credentialing, training, a data use agreement, approval or a fee; human-subject data. Out of scope for agents. |

## Summary table

| # | Dataset | What | Approx. size | Access | Licence / terms | Helps the problem? |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | Source papers: Panunzi–Palumbo–De Gaetano 2007; Li et al. 2012 | SDM, IVGTT fits, subject parameters | 2 papers | OPEN (2007) / publisher (2012) | Article licences | **directly** (transcription check of parameters) |
| 2 | BioModels | Curated SBML models (42 hits for "glucose insulin") | 3,219 models | OPEN | CC0 | indirectly (related models; no SDM found) |
| 3 | Physiome Model Repository | CellML models | ~1,100 exposures | OPEN | CC BY 3.0 (per maintainers; unverified on site) | indirectly |
| 4 | PhysioNet: BIG IDEAs glycemic + wearables | CGM (Dexcom G6) + wristband, 16 people | 4.7 GB zip (34.1 GB unzipped) | OPEN | ODC-BY 1.0 | none directly |
| 5 | PhysioNet: MIMIC-IV | ICU records incl. glucose labs | 364,627 patients | CONTROLLED (credentialed) | PhysioNet Credentialed Health Data License 1.5.0 | none (do not use) |
| 6 | OhioT1DM | CGM, insulin, meals for 12 T1D patients, 8 weeks | 12 subjects | REGISTRATION (institutional e-mail request) | Citation required; encrypted archive | none directly |
| 7 | NHANES | US survey incl. fasting glucose, insulin, OGTT | per-cycle XPT files (GLU_L 129 kB) | OPEN (public-use) / CONTROLLED (limited-access) | US public domain (unverified wording) | none directly |
| 8 | UK Biobank | ~500,000 participants (unverified) | very large | CONTROLLED (application, fee, MTA) | UK Biobank access terms | none (note only) |
| 9 | BiGG Models | Genome-scale metabolic models | 108 (legacy v1.6) / 4,881 (bigg.bio) | OPEN | Free for non-commercial use (legacy site) | none directly |
| 10 | Recon3D (via BiGG) / Virtual Metabolic Human | Human metabolic reconstruction | Recon3D: 10,600 reactions | OPEN | BiGG terms; VMH "for research purposes only" | none directly |
| 11 | HMDB | Human metabolites, concentrations, spectra | HMDB 5.0 (size unverified) | OPEN (non-commercial) | Commercial use needs permission | none directly |
| 12 | MetaboLights | Metabolomics studies | 3,805 public study ids | OPEN | EMBL-EBI terms (per study; unverified) | none directly |

## Per-dataset entries

### 1. Source papers of the model and the fitted parameters — the one directly relevant entry

- **What:** Panunzi S., Palumbo P., De Gaetano A., "A discrete Single Delay Model for the Intra-Venous Glucose
  Tolerance Test", *Theor. Biol. Med. Model.* 2007 (PMC2072949, open access per Europe PMC). Li J., Wang M.,
  De Gaetano A., Palumbo P., Panunzi S., "The range of time delay and the global stability of the equilibrium for an
  IVGTT model", 2012 (PMC4332817, not open access per Europe PMC), which contains the subject parameter sets.
- **Access:** OPEN (2007); the 2012 article via PMC/publisher. NCBI pages answered with a browser check today, so the
  metadata was read through Europe PMC.
- **URLs checked:** https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=PMCID:PMC2072949&format=json&resultType=lite,
  same for PMC4332817. (https://www.ncbi.nlm.nih.gov/pmc/articles/PMC2072949/ and …/PMC4332817/: reCAPTCHA page,
  unverified.)
- **Fetch:** `curl 'https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=PMCID:PMC2072949&format=json&resultType=lite'`;
  open-access full text: `curl https://www.ebi.ac.uk/europepmc/webservices/rest/PMC2072949/fullTextXML` (checked).
- **Helps:** `glucose-insulin-sdm-global-stability` **directly but narrowly**: check every digit of the eight
  parameters per subject against the 2012 table, and the form of f and the delay, before formalising. The problem
  statement in `problems/glucose-insulin-sdm-global-stability.json` is the contract either way.

### 2. BioModels

- **What:** Curated and non-curated kinetic models in SBML. A search for "glucose insulin" returns 42 models today
  (19 manually curated), e.g. BIOMD0000000379 Dalla Man 2007 meal model, BIOMD0000000382 Sturis 1991 ultradian
  oscillation model, BIOMD0000000372 Tolić 2000 insulin–glucose feedback, MODEL1112110004 Silber 2007 IVGTT model,
  MODEL1112110003 "Gaetano2008_DiabetesProgressionModel". **No entry for the Panunzi–Palumbo–De Gaetano SDM was
  found** (searches "Panunzi", "Palumbo", "De Gaetano", "glucose insulin delay").
- **Size:** 3,219 models. **Access:** OPEN. **Licence:** CC0 (BioModels terms of use, found by search; also stated in
  exported model files).
- **URLs checked:** https://www.ebi.ac.uk/biomodels/ (redirects to https://biomodels.org/),
  https://www.ebi.ac.uk/biomodels/search?query=glucose%20insulin&numResults=50&format=json
- **Fetch:** `curl -L 'https://www.ebi.ac.uk/biomodels/search?query=glucose%20insulin&numResults=50&format=json'`
  (checked); one model: `curl -L 'https://biomodels.org/BIOMD0000000382?format=json'` (same pattern checked for
  BIOMD0000000020).
- **Helps:** indirectly. Sturis 1991 and Tolić 2000 are delay/feedback models with sustained ultradian oscillations:
  useful contrast cases and sources of plausible parameter scales if one searches for an oscillation of the SDM.
  An SBML encoding of the SDM could be contributed to BioModels, but that is outside this repository.

### 3. Physiome Model Repository (CellML)

- **What:** CellML models of physiology (cardiac, metabolic, endocrine…); the JSON collection API lists ~1,100
  exposures. Glucose–insulin entries not enumerated today (unverified).
- **Access:** OPEN. **Licence:** CC BY 3.0 Unported per repository maintainers (not found on the site; unverified).
- **URLs checked:** https://models.physiomeproject.org/, https://models.physiomeproject.org/cellml,
  https://models.physiomeproject.org/exposure (JSON with `Accept: application/vnd.physiome.pmr2.json.1`)
- **Fetch:** `curl -H 'Accept: application/vnd.physiome.pmr2.json.1' https://models.physiomeproject.org/exposure`.
- **Helps:** indirectly (related models, as for BioModels).

### 4. PhysioNet — BIG IDEAs Lab Glycemic Variability and Wearable Device Data (v1.1.3)

- **What:** 16 participants (A1C high-normal to prediabetic, ages 35–65), 8–10 days each; Dexcom G6 CGM every 5
  min, Empatica E4 signals, food logs, demographics.
- **Size:** ZIP 4.7 GB, 34.1 GB uncompressed. **Access:** OPEN. **Licence:** Open Data Commons Attribution v1.0.
- **PhysioNet access levels in general (checked):** Open (anyone), Restricted (registered user + DUA), Credentialed
  (credentialing + training + DUA), Contributor Review.
- **URLs checked:** https://physionet.org/, https://physionet.org/about/database/,
  https://physionet.org/content/big-ideas-glycemic-wearable/
- **Fetch:** file index at https://physionet.org/files/big-ideas-glycemic-wearable/1.1.3/ (checked, HTTP 200);
  `wget -r -N -c -np https://physionet.org/files/big-ideas-glycemic-wearable/1.1.3/` mirrors it (large; fetch one
  subject's `Dexcom.csv` only if needed).
- **Helps:** none directly. Indirect: free-living CGM shows meal responses, not IVGTT decays; at most it illustrates
  why "returns to basal" is assumed.

### 5. PhysioNet — MIMIC-IV (v3.1)

- **What:** De-identified EHR of 364,627 patients, 546,028 hospitalisations, 94,458 ICU stays (v3.0 figures).
- **Access:** CONTROLLED: credentialed user, CITI "Data or Specimens Only Research" training, signed DUA.
  **Licence:** PhysioNet Credentialed Health Data License 1.5.0.
- **URLs checked:** https://physionet.org/content/mimiciv/
- **Helps:** none. Listed so that agents know it exists and **do not** try to obtain it.

### 6. OhioT1DM

- **What:** 12 people with type 1 diabetes on pump therapy, ~8 weeks each: CGM every 5 min, finger-sticks, bolus and
  basal insulin, meals with carbohydrate estimates, exercise/sleep/stress, fitness-band data.
- **Access:** REGISTRATION: e-mail from an institutional address with researcher and institution details; an
  encrypted archive link and password are sent (up to a week). Must cite Marling & Bunescu (2020). A human
  researcher has to request it; an agent should not.
- **URLs checked:** https://webpages.charlotte.edu/rbunescu/data/ohiot1dm/OhioT1DM-dataset.html
  (the old http://smarthealth.cs.ohio.edu/OhioT1DM-dataset.html returns 404).
- **Helps:** none directly (type 1 diabetes has essentially no endogenous insulin secretion, so the SDM's secretion
  term does not even apply).

### 7. NHANES (US National Health and Nutrition Examination Survey)

- **What:** Cross-sectional survey with laboratory files including fasting plasma glucose (`GLU_*`), insulin
  (`INS_*`) and, in some cycles, a 2-hour OGTT (`OGTT_*`). Latest cycles listed: 08/2021–08/2023 (data) and 2025–2027
  (documentation only).
- **Size:** small SAS transport files, e.g. `GLU_L.xpt` 129,200 bytes, `INS_L.xpt` 161,280 bytes, `OGTT_H.xpt`
  (2013–14) 281,680 bytes. **Access:** public-use files OPEN; "Limited Access Data" via the NCHS data centre
  (CONTROLLED). **Licence:** US government work; data user agreement page linked (wording unverified).
- **URLs checked:** https://wwwn.cdc.gov/nchs/nhanes/Default.aspx,
  https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/GLU_L.xpt,
  https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/INS_L.xpt,
  https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/GLU_L.htm,
  https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2013/DataFiles/OGTT_H.xpt.
  (https://www.cdc.gov/nchs/nhanes/ returned 403 to scripts.)
- **Fetch:** `curl -O https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/GLU_L.xpt`, read with
  `pandas.read_sas(..., format='xport')`.
- **Helps:** none directly. Indirect: population ranges of fasting glucose and insulin give a sanity check that the
  basal state (G_b, I_b) implied by each subject's parameters is physiologically plausible, and realistic ranges to
  explore if searching for parameters with a stable oscillation below the Hopf delay.

### 8. UK Biobank (note only)

- **What:** Large prospective cohort with biochemistry including glucose and HbA1c (participant count ~500,000 from
  general knowledge; not confirmed today).
- **Access:** CONTROLLED: registration in the Access Management System, approved application, access fee and a
  material transfer agreement. Out of scope for this track.
- **URLs checked:** none opened successfully (https://www.ukbiobank.ac.uk/ returned 403 to scripts; access facts from
  search results of its "Apply for access" and FAQ pages: unverified).
- **Helps:** none.

### 9. BiGG Models

- **What:** Curated genome-scale metabolic network reconstructions (SBML, JSON, MAT). Legacy site: BiGG v1.6.0,
  last updated 2019-10-31, 108 models via API; new site bigg.bio lists 4,881 models with an `/api/v3` API.
- **Access:** OPEN. **Licence:** legacy site: free for educational, research and non-profit use; commercial use
  via UC San Diego licensing. Terms of bigg.bio not stated on the page read (unverified).
- **URLs checked:** http://bigg.ucsd.edu/, http://bigg.ucsd.edu/api/v2/models,
  http://bigg.ucsd.edu/static/models/e_coli_core.json, https://bigg.bio/, https://bigg.bio/api/v3/models
- **Fetch:** `curl http://bigg.ucsd.edu/api/v2/database_version` (checked); `curl https://bigg.bio/api/v3/models`
  (checked).
- **Helps:** none directly. Flux-balance networks are steady-state stoichiometric models, unrelated to a delay ODE.

### 10. Recon3D (via BiGG) and the Virtual Metabolic Human (VMH)

- **What:** Recon3D human metabolic reconstruction: 10,600 reactions (BiGG API), `Recon3D.json` 7.8 MB. VMH hosts the
  ReconX human models, whole-body models Harvey/Harvetta, AGORA2/APOLLO microbial reconstructions, diet and disease
  data, with a REST API and SPARQL endpoint.
- **Access:** OPEN. **Licence:** BiGG terms above; VMH footer "For research purposes only" (no licence stated).
- **URLs checked:** http://bigg.ucsd.edu/api/v2/models/Recon3D, http://bigg.ucsd.edu/static/models/Recon3D.json
  (HEAD), https://www.vmh.life/
- **Fetch:** `curl -O http://bigg.ucsd.edu/static/models/Recon3D.json`.
- **Helps:** none directly. Indirect: whole-body models (Harvey) are the opposite end of the modelling spectrum from
  the two-variable SDM; useful context only.

### 11. HMDB (Human Metabolome Database)

- **What:** HMDB 5.0: human metabolites with concentrations, spectra, pathways; downloadable in several formats.
- **Access:** OPEN for academic/non-commercial use. **Licence:** commercial use or redistribution requires explicit
  permission of the authors and citation (per HMDB pages found by search).
- **URLs checked:** none: https://hmdb.ca/ and https://hmdb.ca/downloads return 403 to scripts and to the fetch tool
  (unverified; facts from search results).
- **Helps:** none directly (normal plasma glucose/insulin concentration ranges, at most).

### 12. MetaboLights

- **What:** EMBL-EBI repository of metabolomics experiments (raw spectra, metadata).
- **Size:** the public web service lists 3,805 study ids today. **Access:** OPEN for public studies.
  **Licence:** EMBL-EBI terms; per-study licence (unverified).
- **URLs checked:** https://www.ebi.ac.uk/metabolights/, https://www.ebi.ac.uk/metabolights/ws/studies
- **Fetch:** `curl https://www.ebi.ac.uk/metabolights/ws/studies` (checked).
- **Helps:** none directly.

## Problems × datasets

| Problem | Datasets that help | Why |
| --- | --- | --- |
| `glucose-insulin-sdm-global-stability` | **#1 directly** (parameter transcription); #2, #3 indirectly; #7 for plausibility ranges; all others none | A Lean proof of global asymptotic stability at fixed parameters (e.g. a Lyapunov–Krasovskii functional with interval-arithmetic inequalities, or a monotone-systems/contraction argument) uses only the eight numbers per subject, the form of f, and τ. No measurement can strengthen or weaken it. Data could matter only for the alternative outcome (a stable oscillation below the Hopf delay): there, realistic parameter ranges (from BioModels relatives, NHANES basal values) say where a search is biologically meaningful, but the proof of an oscillation would still be computational. The SDM itself is not in BioModels as of today. |

If a future problem in this challenge is stated about data (e.g. identifiability of the SDM from a specific public
IVGTT dataset), it should pin an exact open release and never rely on controlled data (MIMIC, UK Biobank, OhioT1DM).
