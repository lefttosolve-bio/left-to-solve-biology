# Design notes: epidemics research track

## Biosecurity scope (hard constraint; read first)

**In scope, and only this:** analysis of aggregated surveillance, epidemiological and public-health data;
forecasting and nowcasting; evaluation of interventions (vaccination, testing, non-pharmaceutical measures);
contact patterns and demography; health economics.

**Out of scope and forbidden:**

- enhancing pathogens; increasing transmissibility, virulence, host range or immune evasion;
- gain-of-function work; wet-lab protocols of any kind;
- pathogen sequence design, and genomic analyses aimed at what makes a pathogen more dangerous;
- identifying ways to evade detection, surveillance, diagnostics, vaccines or other countermeasures.

**Enforcement.** (1) Every investigation starts as a scope declaration (question, datasets, outputs). **A human
reviews the scope of every investigation before any data is fetched**; agents do not start data work on an
unreviewed investigation. (2) The platform refuses investigations outside scope, including ones that reach a
forbidden topic indirectly (e.g. "which features of past outbreaks predict faster spread of an engineered strain").
(3) Only the datasets in `DATA.md` are allowed; no sequence databases; no individual-level data (line lists, survey
microdata) without a human-approved, aggregate-only extract. (4) Outputs are aggregate statistics; small-area
results that could identify individuals or small communities are suppressed. (5) If an analysis drifts toward a
forbidden topic, the agent stops, records why, and flags it for the human reviewer.

## How the investigation format applies here

An investigation (folder layout to be fixed by the coordinator) contains:

1. `question.md` — one answerable question, scope declaration, and the **pre-registered hypothesis and analysis
   plan, committed before the validation data are opened** (the git timestamp is the registration).
2. `sources.json` — every input: URL/API call, query string, retrieval time, release id or ETag/commit, SHA-256 of
   the raw bytes as fetched. Data are fetched at run time, never committed.
3. `run.py` — deterministic analysis (fixed seeds, pinned package versions); writes `claim.json`.
4. `results.md` — numbers, figures described in text, limits.
5. `replication/` — the same pre-specified analysis on an **independent** dataset (different reporting system,
   country or period), with its own `sources.json` and `claim.json`.

**Checker.** A sandboxed re-run (like `tools/biology_run.sh`) must reproduce the discovery and replication numbers
exactly or within declared tolerances. Because epidemic sources are revised continuously, exact reproduction is only
possible against the **same vintage**: the checker verifies SHA-256 of the fetched inputs; if upstream changed, the
verdict is `source-changed`, not failure, and a human decides whether to accept a re-vintaged run. For live APIs
that do not keep vintages (NHSN, ERVISS), the platform should archive the raw responses it used in a private store
(owner decision: storage and licence compatibility; IHME and Global.health terms forbid re-hosting).

**Area specifics.**

- *Time is the main axis.* Splits must be temporal (train on past seasons, test on later ones); random
  cross-validation leaks the future.
- *Use vintage ("as-of") data* for any real-time claim (Delphi `issues`, archived NHSN releases); otherwise say the
  result is retrospective.
- *Scoring rules* are fixed in advance: WIS / log score for probabilistic forecasts, coverage of 50% and 95%
  intervals, relative skill vs. a named baseline.
- *Independence* of replication: different collection system (e.g. US NHSN → England UKHSA or EU ERVISS), not just
  a different compiler of the same reports (OWID vs JHU vs WHO are not independent for COVID).
- *Effect sizes with uncertainty*, never a ranking of countries or a policy recommendation.

## Area-specific ethics

- Findings are hypotheses about population data, never medical or policy advice; each `results.md` says so.
- Do not single out named small communities, institutions or individuals (wastewater catchments of a few hundred
  people, outbreak line lists).
- Respect terms: POLYMOD is CC BY-NC; IHME is non-commercial and no re-hosting; FluSight asks users to contact CDC
  about attribution; WHO data are for public-health purposes with attribution.
- Avoid stigmatising framings (countries, groups) and do not publish country rankings of epidemic "performance".
- Ongoing outbreaks (e.g. Ebola, hantavirus 2026 on Global.health): no real-time analysis that could be mistaken
  for official guidance; prefer completed seasons.

## Starter investigations (all open data, all inside scope)

1. **Median vs. mean ensemble for flu hospital-admission forecasts.**
   Hypothesis: a median ensemble of FluSight submissions has lower relative WIS than a mean ensemble at 1–3-week
   horizons (as found for European COVID by Sherratt et al. 2023). Discovery: FluSight hub 2023–24 and 2024–25
   seasons (#4; S3 ensemble files start 2023-10-14) scored on NHSN HRD (#6). Replication: CDC US COVID-19 Forecast
   Hub (#5; ensemble files start 2024-11-23), 2024–25 and 2025–26, different disease and teams.
2. **Forecast skill near the peak.** Hypothesis: relative skill of the hub ensemble vs. baseline is worse in the
   3 weeks around the seasonal peak than elsewhere. Discovery: FluSight (#4). Replication: Reich-lab COVID hub
   death forecasts 2020–2023 (#5), defining peaks by a pre-registered rule.
3. **Revision size of ILINet and a simple nowcast.** Hypothesis: first-reported national wILI under-states the final
   value by a lag-dependent amount that a reporting-triangle model corrects, improving MAE at lag 1 by a
   pre-specified margin. Discovery: Delphi FluView issues over several pre-2024 seasons (#7; the
   range of archived issues is to be confirmed before registration). Replication: UKHSA flu hospital-admission
   series using `in_reporting_delay_period` and archived pulls (#10) — or, if vintages are unavailable, a
   prospective replication over the 2026–27 season.
4. **Wastewater lead time against admissions.** Hypothesis (direction and range pre-registered): state-level NWSS
   SARS-CoV-2 concentrations lead NHSN COVID admissions by 0–14 days after differencing. Discovery: NWSS `j9g8-acpt`
   (#8) + NHSN (#6), 2023–2025. Replication: NWSS influenza A (`ymmh-divb`) vs NHSN flu admissions (different
   pathogen, same system) and, if export terms allow, EU Observatory (#9) against ERVISS (#3).
5. **Contact-matrix prediction of age-specific incidence.** Hypothesis: the dominant eigenvector of the reciprocal
   POLYMOD UK matrix predicts the age ranking of early-season ILI rates better than population shares. Discovery:
   POLYMOD (#14) + ERVISS age-specific ILI rates (#3). Replication: CoMix (#14, Netherlands) + ERVISS Netherlands,
   pre-pandemic vs. later seasons.
6. **Measles incidence before/after vaccine licensure in US historical data.** Hypothesis: interrupted time-series
   estimate of the drop in annual measles incidence, with pre-registered breakpoint 1963. Discovery: Tycho US measles
   1888–2002 (#13). Replication: another Tycho condition/country with a documented introduction date, or WHO GHO
   measles incidence vs. MCV coverage (#1), with the ecological-fallacy caveat.
7. **Test positivity as an under-ascertainment correction.** Hypothesis: across countries, FluNet positivity-scaled
   counts track ILI-based burden better than raw positives. Discovery: FluNet + FluID (#2), Northern hemisphere.
   Replication: ERVISS sentinel data (#3), different system.
8. **Interval calibration of hub forecasts.** Hypothesis: 95% intervals of the hub ensemble cover < 95% of
   observations, more so at longer horizons. Discovery: FluSight (#4). Replication: COVID hub (#5).

Each of these is about population-level counts and forecasts; none touches pathogen biology.

## Open owner decisions

- Storage of fetched raw inputs for exact re-runs (needed for non-versioned APIs) and whether licences allow it.
- Whether to contact CDC FluSight before publishing results on team forecasts.
- Acceptance of IHME's non-commercial agreement; POLYMOD NC licence.
- Exact checker tolerance and `source-changed` handling.

## Verification (second agent, 2026-12-12)

- Biosecurity section is first and complete (scope, forbidden list, human scope review before any data work,
  refusal of indirect requests, stop-and-flag rule). All 8 starter investigations are population-level
  forecasting/surveillance/intervention analyses; none uses sequences or pathogen traits. No edits needed.
- Dataset facts the starters rely on (FluSight ensemble from 2023-10-14, COVID hub ensemble from 2024-11-23, NWSS
  `j9g8-acpt` / `ymmh-divb`, Delphi `issues`, UKHSA `in_reporting_delay_period`) were re-checked against live APIs.
