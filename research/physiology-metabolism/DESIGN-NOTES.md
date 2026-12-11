# Design notes: physiology and metabolism research track

Area id `physiology-metabolism`. Data in [`DATA.md`](DATA.md), questions and papers in
[`KNOWLEDGE.md`](KNOWLEDGE.md). This track complements the exact problem of `challenges/physiology-metabolism.json`
(a proof about the glucose–insulin delay model); it never feeds data into that checker.

## The investigation format here

1. **Question + pre-registration** (`question.md`, committed before replication data are opened): hypothesis,
   primary estimand (e.g. a genetic correlation, a cluster-specific enrichment, a CGM summary statistic), direction,
   threshold, exact variable definitions (NHANES variable names and cycle, CGM metric formulas, GWAS trait and
   build), exclusions, survey-weight use, and the replication dataset named in advance.
2. **Sources** (`sources.json`): URL, release (PhysioNet slug + version, GCST + md5, FinnGen release, NHANES cycle
   letter, GTEx dataset id, ClinicalTrials.gov `dataTimestamp`), SHA-256 of bytes fetched.
3. **Discovery run** (`run.py`, pinned packages, fixed seeds) → `claim.json`.
4. **Independent replication**: different people (another cohort, ancestry, NHANES cycle, CGM study) with the same
   pre-specified code. Same-cohort splits are labelled "internal validation", not replication.
5. **Checker**: sandboxed re-run that reproduces both claims from the recorded checksums.
6. **Critic**: a second agent attacks the result (overlap, confounding by medication, survey design, device effects,
   multiple testing) before human review.

## Ethics specific to this area

- **Human-subjects data.** Only OPEN data are fetched by agents. MIMIC (credentialed), UK Biobank, dbGaP genotypes,
  OhioT1DM and restricted NHANES files are never requested or downloaded by agents; a human decides on REG items
  (FinnGen form, PGC-style terms, OhioT1DM e-mail).
- **Re-identification.** Physiological waveforms (ECG, PPG) are biometric and can identify a person; CGM + meal
  photos + timestamps + demographics (CGMacros) form quasi-identifiers. Never publish per-participant traces, meal
  photos or small cells (report aggregates; suppress cells with fewer than ~10 people); never link datasets at the
  individual level; NHANES public files must not be combined with outside data to single out respondents.
- **Licences.** CGMacros is CC BY-NC-SA 4.0 (derived outputs inherit it); Metabolomics Workbench studies are often
  CC BY-NC-ND (no derivatives: summary statistics are probably fine, redistributed transformed data are not); the
  Shanghai datasets carry no licence in figshare metadata (owner decision before publication).
- **Clinical framing.** No individual risk prediction, no treatment recommendations, no "subtype assignment" of a
  person; results are population-level hypotheses.

## Pitfalls that recur

- Sample overlap between GWAS (UK Biobank and FinnGen are inside many meta-analyses; Sakaue 2021 contains FinnGen).
- Largest T2D GWAS (Mahajan 2022, Suzuki 2024) are not available as open sumstats in the GWAS Catalog; analyses
  using smaller open GWAS must say so and expect weaker power.
- Genome builds (MAGIC GRCh37 vs newer GRCh38 files) and allele harmonisation; strand-ambiguous SNPs.
- NHANES needs design weights, strata and PSUs; fasting subsample weights differ from interview weights.
- Medication (metformin, insulin, GLP-1 RAs) changes glucose, insulin and metabolites; adjust or stratify.
- CGM device and sensor-wear differences; first-day sensor artefacts; time zones; meal logging errors.
- Model-based indices (HOMA-IR, the SDM of the maths problem) carry assumptions; report sensitivity to them.

## Starter investigations (OPEN data only)

| # | Question | Discovery | Independent replication |
| --- | --- | --- | --- |
| 1 | Do T2D loci split into insulin-resistance vs β-cell clusters with the same trait profile when clustering uses open sumstats only? | GCST006867 (Xue 2018 T2D) + MAGIC EUR glycaemic traits (GCST90002232/38) + GIANT BMI (GCST006900) | MVP GCST90479885 (multi-ancestry study; a European-only file is unverified), or FinnGen R12 `T2D` (Xue includes DIAGRAM Finnish cohorts that may be in FinnGen: unverified; state it) |
| 2 | Is the genetic correlation of fasting insulin with T2D similar across ancestries? | MAGIC European sumstats | MAGIC East Asian / African-American sumstats from the same paper (different people) |
| 3 | Is the HOMA-IR distribution by BMI and age stable across survey cycles? | NHANES 2021–23 (`GLU_L`, `INS_L`, `DEMO_L`, weighted) | NHANES 2017–March 2020 pre-pandemic files `P_GLU`, `P_INS`, `P_DEMO` (exist, 2026-12-11; different respondents) |
| 4 | Does a CGM "time above 140 mg/dL after meals" metric separate prediabetes from normoglycaemia better than mean glucose? | CGMacros (healthy vs prediabetes vs T2D) | BIG IDEAs (prediabetic range, Dexcom) and ShanghaiT2DM (T2D) |
| 5 | Do T2D cluster genes show cluster-specific tissue expression (islet-related vs adipose vs liver) in bulk tissue? | GTEx v8 median TPM | GTEx v10 is the same donors largely, so use an independent single-cell atlas (CELLxGENE pancreas/adipose; unverified) |
| 6 | Do trials registered for T2D with a genetically supported target report results more often (proxy for progress)? | ClinicalTrials.gov API v2 snapshot (pinned timestamp) + gene support from open sumstats | later snapshot or a disjoint condition (obesity) as a negative/positive control |
| 7 | Do Recon3D flux-variability predictions of essential reactions in a liver context agree with genetic support for lipid traits? | BiGG Recon3D JSON + GTEx liver expression | pre-specified gene list from an independent GWAS (FinnGen lipid endpoints, unverified names) |

Owner decisions: whether agents may submit FinnGen's form once; whether to allow CC BY-NC-SA / NC-ND sources in
published investigations; whether to ask a human to check DIAGRAM/MAGIC download terms (blocked to scripts today).

## Verification (second agent, 2026-12-12)

Starter #1: Xue 2018 pools DIAGRAM + GERA + UK Biobank (full text); DIAGRAM includes Finnish cohorts that may also be
in FinnGen (unverified), so MVP is offered as a cleaner replication. GIANT BMI (GCST006900) also contains UK Biobank,
which is fine within discovery but rules out any UK Biobank-based replication. #3: NHANES `P_` file names verified.
#4 uses ShanghaiT2DM whose licence is empty in figshare (owner decision stands) and CGMacros (NC-SA; meal photos
must never be published). No starter needs MIMIC, UK Biobank, OhioT1DM or dbGaP data.
