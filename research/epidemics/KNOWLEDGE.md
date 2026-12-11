# Research knowledge: epidemics

Open questions where analysis of public, aggregated data can help. Papers were checked today (2026-12-11) against
Crossref and PubMed; each takeaway paraphrases the abstract (or, for a Matters Arising without abstract, the opening
text). Dataset numbers refer to [`DATA.md`](DATA.md). Scope: surveillance, forecasting, intervention evaluation,
public health only (see the biosecurity section of `DATA.md` / `DESIGN-NOTES.md`).

## Q1. How accurate are short-term epidemic forecasts, and when do ensembles help?

Collaborative hubs collect probabilistic forecasts in a common format, so skill can be measured honestly against a
baseline. Open: where ensembles fail (near peaks, after reporting changes), how to weight models, how skill decays
with horizon for flu hospital admissions (a target only used since 2022–23).

- Cramer EY et al. (295 authors), "Evaluation of individual and ensemble probabilistic forecasts of COVID-19
  mortality in the United States", PNAS 2022, https://doi.org/10.1073/pnas.2113561119, PMID 35394862. Two-thirds of
  models beat a naive baseline; probabilistic error at 20 weeks was 3–5× that at 1 week.
- Reich NG et al., "A collaborative multiyear, multimodel assessment of seasonal influenza forecasting in the United
  States", PNAS 2019, https://doi.org/10.1073/pnas.1812594116, PMID 30647115. Over half of models beat the historical
  baseline for 1–3-week ILI and peak targets; reporting delays were strongly negatively associated with accuracy in
  some regions.
- Sherratt K et al., "Predictive performance of multi-model ensemble forecasts of COVID-19 across European nations",
  eLife 2023, https://doi.org/10.7554/eLife.81916, PMID 37083521. The ensemble beat 83% of case and 91% of death
  forecasts on relative WIS across 32 countries; a median ensemble was the most influential, best choice over the mean.
- Bracher J, Ray EL, Gneiting T, Reich NG, "Evaluating epidemic forecasts in an interval format", PLoS Comput Biol
  2021, https://doi.org/10.1371/journal.pcbi.1008618, PMID 33577550. Defines the weighted interval score (a proper
  score approximating CRPS) with a decomposition into sharpness and over/under-prediction.

**Datasets:** #4 FluSight (D), #5 COVID hubs (D/R), #6 NHSN truth, #7 Delphi for as-of truth.
**Pitfalls:** scoring against revised truth flatters models that saw revised data; missing submissions are not
random (teams skip hard weeks) — compare on common weeks/locations only; WIS scales with incidence, so pool on a
relative or log scale.

## Q2. Nowcasting: correcting the most recent weeks for reporting delays

The last weeks of any surveillance series are incomplete and get revised. Open: robust methods when the delay
distribution itself changes, calibration of nowcast intervals, and how much ensemble nowcasts help.

- Höhle M, an der Heiden M, "Bayesian nowcasting during the STEC O104:H4 outbreak in Germany, 2011", Biometrics 2014,
  https://doi.org/10.1111/biom.12194, PMID 24930473. The delay distribution changed with interventions; a
  hierarchical model (discrete-time survival for delays + spline epidemic curve) handled it.
- McGough SF, Johansson MA, Lipsitch M, Menzies NA, "Nowcasting by Bayesian Smoothing...", PLoS Comput Biol 2020,
  https://doi.org/10.1371/journal.pcbi.1007735, PMID 32251464. Adding temporal dependence between case counts
  improves nowcasts markedly when the delay distribution is time-varying (R package NobBS).
- Wolffram D et al., "Collaborative nowcasting of COVID-19 hospitalization incidences in Germany", PLoS Comput Biol
  2023, https://doi.org/10.1371/journal.pcbi.1011394, PMID 37566642. Teams underestimated very long delays (slight
  downward bias), intervals were too narrow, and a mean ensemble was best for the most recent days.

**Datasets:** #7 Delphi FluView `issues`/`lag` (full revision triangles, D), #6 NHSN preliminary vs official
releases (snapshots must be archived by the platform), #10 UKHSA `in_reporting_delay_period` (R).
**Pitfalls:** you can only evaluate a nowcast with vintage data that existed at the time; holidays shift delays;
definitional changes look like delay changes.

## Q3. Contact patterns and age structure

Age-specific contact matrices parameterise most transmission models. Open: how stable contact matrices are across
countries and time (pre/during/post-pandemic), and how well survey matrices predict age patterns of observed
incidence.

- Mossong J et al., "Social Contacts and Mixing Patterns Relevant to the Spread of Infectious Diseases", PLoS Med
  2008, https://doi.org/10.1371/journal.pmed.0050074, PMID 18366252. First large-scale contact survey (POLYMOD);
  predicts 5–19-year-olds suffer the highest incidence early in a new close-contact epidemic.
- Wallinga J, Teunis P, Kretzschmar M, "Using Data on Social Contacts to Estimate Age-specific Transmission
  Parameters for Respiratory-spread Infectious Agents", Am J Epidemiol 2006, https://doi.org/10.1093/aje/kwj317,
  PMID 16968863. Contact-survey-based parameters captured observed mumps and pandemic-influenza age patterns better.
- Prem K, Cook AR, Jit M, "Projecting social contact matrices in 152 countries using contact surveys and demographic
  data", PLoS Comput Biol 2017, https://doi.org/10.1371/journal.pcbi.1005697, PMID 28898249. Projected matrices show
  more intergenerational household contact in Asian settings; workplace contacts least assortative.

**Datasets:** #14 POLYMOD (D, CC BY-NC) and CoMix (R), age-specific incidence from #3 ERVISS / #2 FluID.
**Pitfalls:** diaries undercount brief contacts; reciprocity must be enforced (N_i m_ij = N_j m_ji); projected
matrices (Prem) are model outputs, not independent data.

## Q4. Evaluating intervention effects from observational data

Most evidence on non-pharmaceutical interventions is observational and confounded (simultaneous policies,
voluntary behaviour change). Open: which designs give credible estimates and how sensitive published effects are.

- Flaxman S et al., "Estimating the effects of non-pharmaceutical interventions on COVID-19 in Europe", Nature 2020,
  https://doi.org/10.1038/s41586-020-2405-7, PMID 32512579. Concluded interventions, lockdown in particular, drove
  R_t below 1 in 11 countries.
- Soltesz K et al., "The effect of interventions on COVID-19", Nature 2020 (Matters Arising),
  https://doi.org/10.1038/s41586-020-3025-y, PMID 33361787. Simulations with the original code suggest the individual
  effectiveness of each NPI cannot be reliably quantified from those data.
- Brauner JM et al., "Inferring the effectiveness of government interventions against COVID-19", Science 2021,
  https://doi.org/10.1126/science.abd9338, PMID 33323424. Closing schools/universities, limiting gatherings to ≤10 and
  closing face-to-face businesses each reduced transmission considerably; stay-at-home orders added comparatively little.
- Haber NA et al., "Problems with evidence assessment in COVID-19 health policy impact evaluation: a systematic
  review of study design and evidence strength", BMJ Open 2022, https://doi.org/10.1136/bmjopen-2021-053820,
  PMID 35017250. Only 4 of 36 reviewed policy-impact studies passed key design checks for causal inference.

**Datasets:** #13 Tycho (vaccine introductions, long pre/post series), #3 / #2 (multi-country), #15 mobility as
covariate, OxCGRT-type policy trackers (not verified today, not listed).
**Pitfalls:** non-identifiability with near-simultaneous policies (the Flaxman/Soltesz exchange); ecological
fallacy; regression to the mean (policies adopted at peaks); test-volume changes masquerading as effects.

## Q5. Is wastewater a leading indicator, and by how much?

- Peccia J et al., "Measurement of SARS-CoV-2 RNA in wastewater tracks community infection dynamics", Nat Biotechnol
  2020, https://doi.org/10.1038/s41587-020-0684-z, PMID 32948856. Sludge RNA led positive tests by collection date by
  0–2 days, hospital admissions by 1–4 days, and test results by report date by 6–8 days.
- Olesen SW, Imakaev M, Duvallet C, "Making waves: Defining the lead time of wastewater-based epidemiology for
  COVID-19", Water Res 2021, https://doi.org/10.1016/j.watres.2021.117433, PMID 34304074. There is no single lead time;
  it depends on the application (early warning, prevalence estimate, burst alert) and on health-system factors.
- Kirby AE et al., "Using Wastewater Surveillance Data to Support the COVID-19 Response — United States, 2020–2021",
  MMWR 2021, https://doi.org/10.15585/mmwr.mm7036a2, PMID 34499630. Wastewater surveillance is not affected by
  access to care or clinical testing capacity; it needs public-health capacity for analysis and interpretation.

**Datasets:** #8 NWSS (D), #6 NHSN admissions, #9 EU observatory or #10 UKHSA (R).
**Pitfalls:** lead time depends on the clinical comparator's own delays (report date vs. collection date);
cross-correlation on trending series is spurious without differencing; site method changes.

## Q6. Under-ascertainment: how many infections or deaths are missed?

- Li R et al., "Substantial undocumented infection facilitates the rapid dissemination of novel coronavirus
  (SARS-CoV-2)", Science 2020, https://doi.org/10.1126/science.abb3221, PMID 32179701. Estimated 86% of infections
  undocumented before 23 January 2020 travel restrictions in China.
- Wu SL et al., "Substantial underestimation of SARS-CoV-2 infection in the United States", Nat Commun 2020,
  https://doi.org/10.1038/s41467-020-18272-4, PMID 32908126. Infections 3–20× confirmed cases to 18 April 2020; 86% of
  the gap due to incomplete testing.
- Msemburi W et al., "The WHO estimates of excess mortality associated with the COVID-19 pandemic", Nature 2023
  (online 2022-12-14; print issue 2023), https://doi.org/10.1038/s41586-022-05522-2, PMID 36517599. 14.83 million excess deaths in 2020–2021,
  2.74× the 5.42 million reported COVID-19 deaths.
- Gostic KM et al., "Practical considerations for measuring the effective reproductive number, Rt", PLoS Comput
  Biol 2020, https://doi.org/10.1371/journal.pcbi.1008409, PMID 33301457. Naive delay handling (e.g. subtracting
  sampled delays) biases R_t; generation-interval specification and infection-time reconstruction are key challenges.

**Datasets:** #11 OWID excess mortality / #1 GHO, #12 JHU (R), #2 FluNet positivity, #8 wastewater vs cases.
**Pitfalls:** ascertainment changes over time (testing policy), so ratios are not constants; excess-mortality
baselines are model choices; ranking countries is hazardous (Msemburi et al. say so explicitly).

## Q7 (supporting). Long-run vaccination impact from historical surveillance

Tycho's century-long weekly counts (#13) and DHS/WHO coverage (#18, #1) support pre/post vaccine-introduction
comparisons. No paper was re-verified today for this question; treat it as a candidate needing a literature check
before an investigation is opened.

## Cross-cutting pitfalls

- **Reporting artefacts:** day-of-week and holiday effects, backlogs dumped on one day, case-definition changes,
  laboratory capacity limits, hospital reporting mandates switching on/off (NHSN).
- **Ecological fallacy:** country- or state-level associations (policy vs. growth rate) do not identify individual
  effects.
- **Non-independence of "replications":** OWID, JHU and WHO COVID series share upstream sources; NHSN is the truth
  for both US hubs. A replication must differ in collection system, place or period.
- **Revision:** always store the vintage used (download time + checksum); latest-data analyses of real-time
  questions are biased.

## Verification (second agent, 2026-12-12)

- All 23 papers re-checked: every DOI resolves on Crossref with matching title, first author, venue and year; every
  PMID's PubMed record carries the same DOI. Takeaways re-read against PubMed abstracts (numbers such as 3–5×, 83%/91%,
  86%, 3–20×, 14.83 M / 2.74×, Peccia lead times, 4 of 36 studies all confirmed).
- Fixed: Msemburi et al. year is 2023 (print issue; online 2022-12-14), not "2022 (Crossref issue date)".
- Scope check: questions are forecasting, nowcasting, contacts, intervention evaluation, wastewater as an indicator
  and under-ascertainment; nothing on pathogen biology. No change needed.
