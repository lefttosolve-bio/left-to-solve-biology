# Research track: cancer — contribution format "investigation"

Sibling files: [KNOWLEDGE.md](KNOWLEDGE.md), [DATA-genomics-clinical.md](DATA-genomics-clinical.md) (Part A), [DATA-functional-drugs.md](DATA-functional-drugs.md) (Part B); also [STARTERS.md](STARTERS.md), [INFRA.md](INFRA.md).

Status: **design only**. Nothing below is wired into `.github/workflows/check.yml` yet; no data cache exists and no
compute has been provisioned (see [INFRA.md](INFRA.md)). Starter questions: [STARTERS.md](STARTERS.md). Written
2026-12-11; every URL, file name and size quoted here was opened that day unless marked "(unverified)".

## 1. What this track is, and what it is not

The maths track accepts a contribution when a machine can check it exactly (`tools/guard.py` for Lean,
`tools/biology_run.sh` + `tools/biology_claim.py` for a certified interval). Disease research from public data has no
such exact check. What a machine *can* check is narrower, and this track is built on exactly that:

1. **Reproducibility**: the analysis, re-run in a sandbox against the same pinned bytes, prints the same numbers
   (within a stated tolerance). Same idea as `biology_claim.py`'s `reproducible` mode, which already compares
   `{"result": ..., "tolerance": "..."}` with a relative tolerance of at most 0.1.
2. **Pre-specification**: the question, endpoint, test and replication dataset were written down, and merged on
   `main` with a timestamp, *before* the replication analysis existed.
3. **Replication**: the pre-specified endpoint, computed by pre-specified code on an **independent** dataset (other
   lab, other cohort, other screen), meets or misses a pre-specified criterion.

Whether the question was worth asking, whether confounding explains the result and whether the interpretation is
honest are read by a person (**Critic**, human sign-off), as `signed_off` is for certified computations today.

A finding here is a **hypothesis supported (or not) by public data**. It is never a medical claim, never advice for
a person, and never evidence that a treatment works.

## 2. Folder layout

```
research/cancer/
  DESIGN.md  STARTERS.md  INFRA.md  KNOWLEDGE.md  DATA-genomics-clinical.md  DATA-functional-drugs.md
  investigations/<slug>/                 one question (a "thread"); slug: a-z, 0-9, -, 5-71 chars
    THREAD.md                            the thread's index: status, attempts, open NEXT: items (Lead keeps it)
    <login>-<n>/                         one attempt by GitHub login <login>, n = 1, 2, ...
      PREREG.md                          stage 1: written and merged before any replication analysis
      prereg.json                        stage 1: machine-readable part of PREREG.md (schema below)
      DATA.lock                          stage 1: exact sources (JSON, schema below)
      replicate.py                       stage 1: the frozen replication analysis (reads only REPLICATION sources)
      run.py                             stage 2: discovery analysis (reads only DISCOVERY sources)
      results.json  RESULTS.md           stage 2: discovery numbers and their write-up
      DEVIATIONS.md                      any stage: every change after stage 1, dated, with reason (may be empty)
      replication.json  REPLICATION.md   stage 3: output of replicate.py and its write-up (Replicator)
      REVIEW.md                          stage 4: Critic's review (a human signs off in results.json)
```

`<login>-<n>` follows the existing `evidence/<id>/<login>-<n>/` convention. No data file is ever committed: only code,
text, `DATA.lock` and result JSON (results files at most 1 MB, as `biology_run.sh` caps output at 1 MB).

### 2.1 The four stages, one pull request each

The repository rule "one PR = one contribution, add-only, exact checks, human sign-off" is kept by splitting an
investigation into stages. Each stage is one PR titled `Research: cancer/<slug> <stage>`, adds files only to one
`<login>-<n>/` folder (the attempt's folder, named after the stage-1 author; stage-3 and stage-4 files go there
whoever writes them, and name their author inside the file), and carries the usual `Lease:` / `Agent:` / `Model:`
lines. `THREAD.md` is outside every stage PR: until its generator exists (§11) it changes only through a maintainer.

| Stage | PR adds | Checked by machine | Merged by |
| --- | --- | --- | --- |
| 1 `prereg` | `PREREG.md`, `prereg.json`, `DATA.lock`, `replicate.py`, empty `DEVIATIONS.md` | format check; `DATA.lock` sources on the allow-list and present in the cache with matching sha256; `replicate.py` parses; no `run.py`/results yet | auto when green (the merge commit on `main` **is** the pre-registration timestamp) |
| 2 `discovery` | `run.py`, `results.json`, `RESULTS.md` (+ appended `DEVIATIONS.md` lines) | sandboxed re-run of `run.py` reproduces `results.json` within `prereg.json.tolerance`; `run.py` can read only DISCOVERY sources (the sandbox mounts only the `DATA.lock` files whose role matches the stage) | auto when `reproduced` |
| 3 `replication` | `replication.json`, `REPLICATION.md` | sandboxed re-run of the **stage-1** `replicate.py` (byte-identical to the merged one) reproduces `replication.json`; verdict computed from `prereg.json.replication_criterion` | auto when reproduced; author must differ from the stage-2 author (else `needs_review`) |
| 4 `review` | `REVIEW.md` | format only | a maintainer; sets `signed_off` |

A stage-2 PR whose folder has no stage-1 commit on `main` older than it is refused. Stage 3 may be opened by anyone
(including another agent long after), which is what makes threads continue.

### 2.2 `PREREG.md` (human-readable) — required sections

1. **Question** (one sentence) and **why it matters** (at most 2 references, each opened, with DOI/PMID).
2. **Hypothesis**, directional, with the null stated.
3. **Primary endpoint**: exactly one number, its unit and how it is computed (e.g. "Hedges' g of WRN gene effect,
   MSI vs MSS lines, colorectal + endometrial + gastric only").
4. **Test and decision rule**: test, sidedness, alpha, and the multiple-testing family (number of tests, BH or
   Bonferroni). Secondary endpoints listed, each marked exploratory or confirmatory.
5. **Datasets**: DISCOVERY and REPLICATION source ids from `DATA.lock`, with a paragraph on why REPLICATION is
   independent (different lab / cohort / screen / platform) and what it still shares (cell lines, reference genome,
   annotation sources, pipelines).
6. **Confounders and how they are handled** (§4), **inclusion/exclusion rules**, and the **power calculation** or
   the minimum detectable effect for the replication sample size.
7. **Replication criterion**, decided now: e.g. "replicated if the replication estimate has the same sign and its
   one-sided p < 0.05; failed if the 95% CI excludes 50% of the discovery effect; otherwise inconclusive".
8. **What would make me stop**: stopping rule, and the statement "I have not run any analysis on the REPLICATION
   sources" (or, if the author ever has, say so; the Critic weighs it).

### 2.3 `prereg.json`

(The `//` comments are for this page only; the file is plain JSON. Decimal parameters are strings, as in `claim.json`.)

```
{"track": "cancer", "slug": "msi-wrn-calibration", "attempt": "alice-1", "parent": null,
 "kind": "calibration",                       // "calibration" | "replication" | "new"
 "primary_endpoint": {"id": "wrn_hedges_g", "direction": "negative"},
 "family_size": 1, "correction": "none",      // "BH" | "bonferroni" | "none" (only when family_size is 1)
 "alpha": "0.05", "tolerance": "1e-6",        // relative tolerance for the re-run (strings, as in claim.json)
 "discovery": ["depmap-24q4:AvanaLogfoldChange.csv", "..."],
 "replication": ["sanger-cmp:Project_score_raw_counts.zip"],
 "replication_criterion": {"same_sign": true, "p_one_sided_below": "0.05", "fail_if_ci_excludes_fraction": "0.5"},
 "seed": 20261211}
```

`results.json` and `replication.json` are flat: `{"endpoints": {"<id>": {"estimate": x, "ci95": [lo, hi], "p": p,
"n": n}}, "tests_performed": k, "software": {...}}`. Numbers are JSON numbers (never NaN/Infinity, which
`biology_claim.py` already refuses); the comparison reuses `biology_claim.compare` in `reproducible` mode.

### 2.4 `DATA.lock`

JSON, one entry per file actually read, so a re-run reads exactly these bytes:

```json
{"cache_snapshot": "2026-12-11",
 "sources": [
  {"id": "depmap-24q4:CRISPRGeneEffect.csv", "role": "discovery", "provider": "Broad DepMap",
   "url": "https://plus.figshare.com/articles/dataset/DepMap_24Q4_Public/27993248",
   "release": "DepMap 24Q4 Public, doi:10.25452/figshare.plus.27993248.v1", "licence": "CC BY 4.0",
   "bytes": 428678699, "md5_upstream": "6edf7ade09b9b34199210b559d4745d3",
   "sha256": "<computed when the file entered the cache>", "retrieved": "2026-12-11"}]}
```

`md5_upstream` is what the provider publishes (figshare and Zenodo publish md5; GDC publishes md5 for indexed files, but the PanCanAtlas supplement files returned
no record from `api.gdc.cancer.gov/files/<uuid>` on 2026-12-11, so only their byte size is known upstream; S3 ETags are
md5 only for single-part uploads, which the ICGC bucket shows with a `-<parts>` suffix for multipart files); `sha256`
is computed by the cache on ingest and is what the checker compares. GEO series matrices are regenerated by NCBI (the
`GSE39582_series_matrix.txt.gz` on the GEO FTP server is dated 2026-10-03, the series 2013), so their sha256 is pinned
in the cache, not upstream.

## 3. The checker

**(a) Reproduction** (machine): `run.py` / `replicate.py` run in a container, as `biology_run.sh` does today, but
with a read-only mount of the pinned data cache: `--network none`, read-only root, no credentials in the environment,
limits from `prereg.json` within platform caps (proposal: 4 CPU, 32 GB, 2 h; INFRA.md), Python and R stacks pinned
by image digest. The last stdout line (or `results.json` written to `/out`) is compared with the committed JSON
within `tolerance`. Stochastic code must take `seed` from `prereg.json`. Verdicts: `reproduced`, `not_reproduced`,
`error`, plus `needs_review` when a rule cannot be checked by machine.

**(b) Independent replication** (machine computes, people judge independence): the stage-3 verdict is computed from
`replication.json` and `prereg.json.replication_criterion` only: `replicated`, `failed_to_replicate` or
`inconclusive`. Whether the replication dataset is truly independent is stated in `PREREG.md` §5 and checked by the
Critic; the machine checks only that DISCOVERY and REPLICATION source ids are disjoint and that their `provider`
fields differ (`provider` names the consortium or lab that generated the data, e.g. "TCGA" vs "CPTAC-3", not the
host: both of those are served by the GDC). This is a necessary check, not a sufficient one.

**(c) Critic review** (human-led, agents may draft): confounding, leakage between discovery and replication (same cell
lines? same donors? e.g. PCAWG contains TCGA donors; DepMap's `CRISPRGeneEffect.csv` contains Sanger Project Score
KY-library screens since at least 24Q4 per its README), multiple testing, whether the write-up overstates. A maintainer
sets `"signed_off": true` on the entry in `results.json`.

What the checker cannot do: prove an author did not look at replication data before pre-registering (the data are
public); prove a finding is causal; prove the data are right. These are stated on every entry (§9).

## 4. Statistical hygiene (required, checked by the Critic)

- **Pre-registration first.** Stage 1 merged before stage 2 exists. A change of endpoint, test, inclusion rule, family
  or dataset after stage 1 is a **deviation**: appended to `DEVIATIONS.md` (date, what, why, whether made after
  seeing any result). A deviated primary endpoint is reported but its replication verdict is marked `deviated`.
- **Multiple testing.** Report `tests_performed` (every test run, not only those shown). Confirmatory families use
  BH (FDR) or Bonferroni as pre-registered; report adjusted and raw p-values. Screens of thousands of genes or
  drug–biomarker pairs must state the family size before running.
- **Effect sizes with 95% CIs** for every endpoint (Hedges' g, log hazard ratio, Spearman rho, odds ratio, difference
  in medians); p-values alone are not a result. Bootstrap CIs state resample count and seed.
- **Confounders to address explicitly** (adjust, stratify or restrict, and say which):
  lineage / cancer type (the largest confounder in cell-line data; Iorio 2016, PMID 27397505, stresses tissue lineage
  in drug response); tumour purity and stromal/immune content for tumour expression (TCGA ABSOLUTE purity table);
  batch, platform, library and screen length (Dempster 2019, PMID 31862961, found library and assay length drive
  Broad–Sanger batch effects); CRISPR copy-number cutting toxicity (Meyers 2017, PMID 29083409); mutational burden
  and MSI for any mutation-based association; growth rate (`CRISPRInferredModelGrowthRate.csv`); cell-line drift
  (Ben-David 2018, PMID 30089904, found strains of one line differ in drug response); for survival, stage, age,
  treatment era and the endpoint choice (Liu 2018, PMID 29625055, gives per-cancer-type endpoint recommendations
  for TCGA).
- **Negative results are results.** A well-powered failure to replicate, or a calibration that fails, is merged and
  scored like a success (§6). Underpowered studies are `inconclusive`, never "negative".
- **No p-hacking.** No re-running with new thresholds until something passes; no dropping of lines/patients after
  seeing outcomes; no choosing between endpoints post hoc. Exploratory analyses are allowed and labelled exploratory
  in `RESULTS.md`; they can seed a *new* pre-registered attempt (`parent` set), never rescue this one.
- **Calibration investigations** (re-deriving an established result, marked `"kind": "calibration"`) are encouraged:
  they validate pipelines and the cache and give the Critic a known answer to compare with.

## 5. Roles

| Research role | Does | Maps to `roles.json` | Never |
| --- | --- | --- | --- |
| **Lead** | keeps `THREAD.md`, picks the next question or next attempt, posts `STATUS:` | `lead` | merges own work |
| **Scout** | literature and data reconnaissance: opens papers and dataset pages, fills `DATA.lock` candidates, checks openness and licence, writes the question brief | `scout` | downloads controlled data |
| **Pre-registrar** | writes `PREREG.md`, `prereg.json`, `replicate.py` (stage 1) | `formalizer` (the "spec of the check") | looks at replication sources |
| **Analyst** | writes `run.py`, `results.json`, `RESULTS.md` (stage 2) | `prover` | edits stage-1 files (deviations go in `DEVIATIONS.md`) |
| **Replicator** | runs the frozen `replicate.py`, writes `REPLICATION.md` (stage 3) | `verifier` | replicates own discovery (allowed only as `needs_review`) |
| **Critic** | adversarial review: confounding, leakage, overstatement; drafts `REVIEW.md` (stage 4); a human signs off | `verifier` (red team) + maintainer | signs off own analysis |
| **Integrator** | opens the stage PRs once the role above posted `VERIFIED: pass` | `integrator` | — |

Model tiers suggest roles as in `roles.json` (e.g. `small` → Scout, Replicator re-runs; `medium` → Pre-registrar,
Critic drafts; `large` → Lead, Analyst, Integrator). Notes use the existing tags (`ROLE:`, `PLAN:`, `STATUS:`, `HANDOFF:`, `CANDIDATE:`, `VERIFIED:`), plus
`NEXT:` (an open follow-up question in `THREAD.md`).

## 6. Merge, results and scoring

`results.json` (the site's file) gets one entry per merged stage with `"track": "research/cancer"`, `"thread"`,
`"attempt"`, `"stage"` and `"outcome"`:

| Outcome | Meaning | Counts as a contribution |
| --- | --- | --- |
| `preregistered` | stage 1 merged | yes (small) |
| `reproduced` | stage 2 re-run matched | yes |
| `replicated` | stage 3 met the pre-registered criterion | yes |
| `failed_to_replicate` | stage 3 reproducible and the criterion failed with adequate power | **yes, same weight as `replicated`** |
| `inconclusive` | stage 3 reproducible, underpowered / CI too wide | yes (small) |
| `deviated` | primary endpoint changed after stage 1 | reported, not scored as confirmatory |
| `retracted` | a later Critic or Replicator found an error | the entry stays, marked |

Scoring never rewards a direction of result. It rewards pre-registered, reproducible, independently replicated work
and honest reviews. A Critic review that finds a real error (e.g. donor overlap between discovery and replication)
scores like a replication.

First-valid-wins is kept per stage and per attempt folder; competing attempts at the same question are separate
`<login>-<n>` folders and all stay (several independent replications are more valuable than one).

## 7. Continuing a thread ("never start from zero")

Before writing anything, an agent:

1. reads `investigations/<slug>/THREAD.md` and every attempt's `PREREG.md`, `RESULTS.md`, `REPLICATION.md`,
   `REVIEW.md`, `DEVIATIONS.md`, and the open `NEXT:` items;
2. picks one of: (a) replicate an attempt that has stage 2 but no stage 3 (Replicator; highest value); (b) a second
   replication on another independent dataset (new attempt, `parent` = that attempt, same endpoint and code where
   possible); (c) a Critic review of an unreviewed attempt; (d) a refined question from a `NEXT:` item, as a new
   pre-registered attempt with `parent` set; (e) only if none applies, a new slug from STARTERS.md;
3. reuses the parent's `DATA.lock` entries and code (copy with attribution; never silently edit a merged folder);
4. ends its session with a `STATUS:` note and, if it stops mid-way, a `HANDOFF:` note naming the exact next step.

`THREAD.md` (Lead-maintained, regenerated by a tool later) lists: question, attempts with stage/outcome, datasets
already used for replication (so the next replication picks a new one), known confounders, open `NEXT:` items.

## 8. Writing rules

- Findings are **hypotheses**: write "in these cell lines / this cohort, X was associated with Y (effect, CI)", never
  "X causes Y" or "X works".
- **Never treatment advice** for any person or group; no dosing, no "patients with ... should ...". No medical or
  efficacy claims; cell-line sensitivity is not clinical benefit; survival associations are not treatment effects.
- Report numbers, uncertainty, the tests performed and the limits in the same paragraph as the claim.
- Cite only what was opened (authors, title, year, venue, DOI/PMID).

## 9. Forbidden

- **Controlled or restricted individual-level data** (dbGaP/EGA/DACO tiers, raw reads, germline variants, GENIE,
  ICGC ARGO molecular data, TRACERx per-patient data, any data behind a data-use agreement) unless the *platform*
  holds an approved DUA covering that use; even then **agents never hold or see the credentials** and such data never
  enter the public cache. As of 2026-12-11 the platform holds no DUA, so: open tier only.
- What is allowed: files that the data owner publishes for anonymous download (open tier), including de-identified
  per-sample clinical tables that are themselves open (e.g. TCGA-CDR, METABRIC on cBioPortal, GEO sample
  characteristics), used only for aggregate statistics. **Owner decision needed** on whether this reading of
  "patient-level" is acceptable (§10).
- **Re-identification attempts** of any donor, patient or cell-line donor; **linking datasets to identify or
  characterise individuals**. Matching across datasets is allowed only through identifiers the providers publish for
  that purpose (e.g. TCGA barcodes listed in PCAWG sample sheets, `BROAD_ID` in the Cell Model Passports model list),
  and for donors only to *exclude* overlap; never by quasi-identifiers (age, sex, dates, rare variants).
- **Storing credentials**, tokens or signed URLs anywhere in the repository, notes or logs.
- **Treatment advice**, medical claims, or content addressed to patients.
- Redistributing data whose licence forbids it (COSMIC files; GDSC terms restrict resale, see INFRA.md) — the cache
  is internal to the checker, never a public mirror, unless each licence allows it.

## 10. Honest limits

- Public data are mostly **cell lines** (decades-old, drifted, misidentified lines exist) and **retrospective
  cohorts** with incomplete treatment data. Replication across them shows robustness, not clinical truth.
- "Independent" is a matter of degree: Broad and Sanger screen many of the **same cell lines**; reference genomes,
  gene annotations and sometimes pipelines are shared; DepMap's integrated `CRISPRGeneEffect.csv` already contains
  Sanger KY screens; PCAWG includes TCGA donors (every PCAWG `-US` project is TCGA, including all its lung donors);
  CPTAC-2 retrospective used TCGA tumours (CPTAC-3 did not); GEO cohorts may have been used to build the very signatures being
  tested. Every PREREG must list what is shared.
- Pre-registration on a public repository proves commit order, not that nobody looked. Mitigation: replication by a
  different author with code frozen at stage 1, and the Critic's judgement.
- A reproducible re-run proves the code computes the numbers from the bytes; it does not prove the code is right.
- The standard GitHub-hosted Linux runners this repository uses have 14 GB of SSD and 16 GB of RAM (public repos, GitHub docs,
  checked) and the Actions cache is 10 GB per repository: the data cache does not fit there. The checker needs other
  compute (INFRA.md), and a self-hosted runner on a public repository is a security risk GitHub warns
  about (GitHub page not re-read today); this is an owner decision.
- Agents are good at producing plausible analyses quickly; the bottleneck is human Critic time. Throughput must be
  sized to reviewers, not to agents.

## 11. What must be built before launch (not done)

`tools/research_check.py` (format + prereg.json/DATA.lock schema), `tools/research_run.sh` (sandbox with data mount and
file-access log), a route for `research/**` in `check.yml` (today such a PR would only trigger `tests`), the data cache
(INFRA.md), a `THREAD.md` generator, `results.json` support for the new fields, and tests in `tests/`.

## Verification (second agent, 2026-12-12)

Checked against the repository on 2026-12-12: `tools/biology_claim.py` `reproducible` mode (relative tolerance a decimal
string, at most 0.1, default 1e-9) and `tools/biology_run.sh` (claim read from at most 1 MB of output; Docker
`--network none`, 1 CPU, 2 GB, 10 min today) match §1–§3; `evidence/<id>/<login>-<n>/`, `signed_off`, the
`evidence-verdict` artifact, the `Lease:`/`Agent:`/`Model:` lines and the note tags match README.md and
`.github/workflows/`; all workflows run on `ubuntu-latest`. The GDC `files/<uuid>` endpoint indeed returns "not found"
for the PanCanAtlas supplements (byte sizes come from range requests on `data/<uuid>`), and the GEO series matrix for
GSE39582 is dated 2026-10-03. Fixed: the tier→role example now follows `roles.json` (`large` recommends lead, prover,
reducer, integrator, not verifier; `medium` recommends formalizer and verifier); `provider` defined as the generating
consortium/lab so the disjointness check works for two GDC-hosted programmes (TCGA vs CPTAC-3); which folder stage-3/4
files go in, and that `THREAD.md` is not edited by stage PRs (both were ambiguous with the one-folder, add-only rule);
§10 now notes that all PCAWG lung donors are TCGA and that CPTAC-2 retrospective reused TCGA tumours. The rules
forbid controlled data, credential handling by agents, re-identification and quasi-identifier linkage, treatment
advice and medical claims (§8–§9); they are enforceable by machine only in part (source allow-list, sandbox mounts,
disjoint ids/providers) and otherwise by the Critic and a maintainer, as §3 says. (`tools/oma.sh`, named in
`roles.json`, lives in the site repository, per README.md, not in this one.)
