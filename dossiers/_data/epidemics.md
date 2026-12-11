# Public data catalogue: epidemics

Challenge: [`challenges/epidemics.json`](../../challenges/epidemics.json). Catalogue compiled and links checked on
2026-12-11.

## How to use / honest scope

The ten problems of this challenge are exact statements about idealised models: the contact process on Z^2, the
NIMFA SIS equations on graphs, global stability of SAIRS and Ross–Macdonald ODEs, Hopf cyclicity of SIRS models,
combinatorial group testing, the firefighter game on the hexagonal grid, household and multitype final-size
equations. **No surveillance dataset can prove or refute any of them**: they hold or fail for every parameter
value the problem covers, whatever real outbreaks do.

What the data below can do, honestly:

- **motivate parameter ranges** (prevalence, waning-immunity periods, household sizes, mosquito-to-human ratios), so
  that a partial result can say which region of parameter space it covers;
- **give sanity examples**: an empirical contact matrix made reciprocal is an exact instance of the detailed-balance
  condition in `multitype-final-size-detailed-balance-k3`; long weekly series show the recurrent oscillations that
  motivate the SIRS limit-cycle problems;
- **nothing more**: fitting a model to data says nothing about the theorem.

Rules for agents: never request, download or mirror controlled or individual-level data (GISAID sequences, line
lists beyond what is openly published); never store credentials; put no data files in this repository (links and
at most tiny inline examples). Several hosts (cdc.gov, github.com via this sandbox) refuse scripted clients; use the
documented APIs.

### Access-level legend

| Code | Meaning |
| --- | --- |
| **OPEN** | Anonymous download or API. |
| **REG** | Free, needs an account or click-through terms. |
| **RESTR** | Registration plus terms that forbid redistribution (e.g. GISAID). |
| **CTRL** | Approval by a committee; agents must not apply. |

"Checked" = opened on 2026-12-11 and answered as described; "(unverified)" = not confirmed today.

## Summary table

| # | Dataset | Contents | Size (approx.) | Access | Licence / terms | Helps a problem directly? |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | WHO Global Health Observatory (GHO) | Country indicators incl. malaria, measles, TB, vaccination | Thousands of indicators | OPEN (OData API) | WHO terms (CC BY-NC-SA 3.0 IGO typical, unverified) | No |
| 2 | WHO COVID-19 dashboard data | Daily/weekly cases & deaths by country | 27 MB CSV, updated 2026-12-10 | OPEN | WHO terms (unverified) | No |
| 3 | WHO FluNet / influenza surveillance outputs | Lab-confirmed influenza by country and week | Since 1995 (unverified) | OPEN | WHO terms (unverified) | No |
| 4 | Our World in Data (catalog + API) | Curated country time series (COVID, vaccination, mortality...) | COVID compact CSV 197 MB | OPEN | CC BY 4.0 (OWID policy, unverified today) | No |
| 5 | ECDC (Surveillance Atlas, ERVISS, open data) | EU/EEA notifiable diseases, respiratory virus surveillance | ~50 diseases (unverified) | OPEN | CC BY 4.0 (checked) | No |
| 6 | CDC FluView (+ Delphi Epidata mirror) | US ILINet / virology weekly | Weekly since 1997 | OPEN | US public data; CDC data use terms | No |
| 7 | CDC WONDER | US mortality, natality, NNDSS tables | Large query system | OPEN (POST API) | CDC data use restrictions | No |
| 8 | data.cdc.gov (Socrata) | NNDSS weekly tables, COVID, vaccination | Thousands of tables | OPEN | US public domain mostly (unverified per table) | No |
| 9 | CMU Delphi Epidata API | Aggregated US signals incl. FluView, COVIDcast | Many signals | OPEN | Per-source licences | No |
| 10 | JHU CSSE COVID-19 repository | Global daily COVID cases/deaths 2020–2023 | ~GB repo | OPEN, **archived 2023-03-10** | CC BY 4.0 | No |
| 11 | Project Tycho | Digitised US weekly notifiable disease counts since 1888 + global COVID | 50 diseases (Level 2) | REG (unverified) | ODbL 1.0 per data.gov record (unverified) | No |
| 12 | GISAID | Influenza / SARS-CoV-2 / other sequences + metadata | >17M SARS-CoV-2 genomes (unverified) | RESTR | No redistribution; acknowledge labs | No |
| 13 | Nextstrain (open data) | Curated open-sequence metadata + phylogenies | ncov open metadata 954 MB (.zst) | OPEN | Code AGPL/MIT; data per source | No |
| 14 | Social contact surveys (POLYMOD, CoMix...) | Age-stratified contact diaries, household size | 30+ surveys (unverified) | OPEN | Per-dataset (mostly CC BY on Zenodo) | Indirect: exact instances of detailed balance |
| 15 | Global.health | Anonymised outbreak line lists (COVID, mpox, Marburg, Ebola, hantavirus...) | ~1M+ COVID cases historically | OPEN (some REG) | Global.health terms of use (licence unverified) | No |

## Per-dataset entries

### 1. WHO Global Health Observatory (GHO)

- **Contains:** country/year indicators: malaria incidence and deaths, vaccination coverage (e.g. MCV2), TB, HIV.
- **Size:** thousands of indicators (unverified count).
- **Access:** OPEN; OData API.
- **Licence/terms:** WHO copyright and terms (commonly CC BY-NC-SA 3.0 IGO; unverified today).
- **URL:** https://www.who.int/data/gho (checked); API root https://ghoapi.azureedge.net/api/ (checked).
- **Fetch:**
  ```bash
  curl "https://ghoapi.azureedge.net/api/Indicator?\$filter=contains(IndicatorName,'measles')&\$top=2"
  # then: curl 'https://ghoapi.azureedge.net/api/MCV2'  (one indicator's values)
  ```
  Example answer (2026-12-11): `{"IndicatorCode":"MCV2","IndicatorName":"Measles-containing-vaccine second-dose (MCV2) immunization coverage ..."}`.
- **Helps:** none directly. Indirect: malaria incidence ranges motivate realistic R_0 > 1 regimes for
  `ross-macdonald-waning-immunity-global-stability`; vaccination coverage puts the vaccine-induced threshold of
  `household-herd-immunity-hd-exceeds-hc` in context.

### 2. WHO COVID-19 dashboard data

- **Contains:** WHO-reported COVID-19 cases and deaths by country.
- **Size:** `WHO-COVID-19-global-daily-data.csv`, 27,465,007 bytes, last modified 2026-12-10 (checked by HEAD).
- **Access:** OPEN.
- **Licence/terms:** WHO terms (unverified).
- **URL:** https://data.who.int/dashboards/covid19/data (checked).
- **Fetch:** `curl -O https://srhdpeuwpubsa.blob.core.windows.net/whdh/COVID/WHO-COVID-19-global-daily-data.csv` (do not commit).
- **Helps:** none directly. Indirect: SAIRS-type models with asymptomatic spreaders were motivated by COVID-19;
  growth rates give plausible parameter scales only.

### 3. WHO FluNet / Global Influenza Programme outputs

- **Contains:** weekly laboratory-confirmed influenza by country and subtype.
- **Access:** OPEN.
- **URL:** https://www.who.int/teams/global-influenza-programme/surveillance-and-monitoring/influenza-surveillance-outputs (checked).
- **Fetch:** download from the FluNet pages (direct CSV endpoints unverified).
- **Helps:** none directly. Indirect: recurrent seasonal waves are the empirical phenomenon behind limit-cycle
  questions for SIRS models (but real seasonality is forced, unlike the autonomous models in the problems).

### 4. Our World in Data (OWID)

- **Contains:** curated country time series on COVID-19, vaccination, excess mortality, and many other topics.
- **Size:** `compact.csv` for COVID: 196,656,290 bytes, last modified 2026-12-10 (checked by HEAD).
- **Access:** OPEN.
- **Licence/terms:** OWID publishes its own data and charts under CC BY 4.0 (OWID policy; not re-checked today);
  third-party source data keep their licences.
- **Note:** the old GitHub repository `owid/covid-19-data` is **archived** (read-only since 2026-03-24; data last
  updated 2024-08-19); current data come from the ETL catalog (checked via fetch).
- **URL:** https://ourworldindata.org/ (checked); API docs https://docs.owid.io/projects/etl/api/ (checked).
- **Fetch:** `curl -O https://catalog.ourworldindata.org/garden/covid/latest/compact/compact.csv` (197 MB; do not commit).
- **Helps:** none directly. Indirect: vaccination coverage and attack rates as sanity scales.

### 5. European Centre for Disease Prevention and Control (ECDC)

- **Contains:** Surveillance Atlas of Infectious Diseases (EU/EEA notifiable diseases by country/year/age/sex),
  ERVISS (European respiratory virus surveillance summary), COVID-19 open data files.
- **Access:** OPEN.
- **Licence/terms:** "Unless otherwise stated, information and documents made publicly available on ECDC web pages
  ... are licenced in accordance with the CC BY 4.0 licence" (checked).
- **URL:** https://www.ecdc.europa.eu/en/data-dashboards-and-databases (checked); Atlas
  https://atlas.ecdc.europa.eu/public/ (checked; export via the Atlas UI); https://erviss.org/ (checked);
  https://opendata.ecdc.europa.eu/covid19/ (checked).
- **Fetch:** Atlas export is UI-driven; ERVISS publishes CSVs on GitHub (unverified path).
- **Helps:** none directly.

### 6. CDC FluView (ILINet, virology)

- **Contains:** weekly influenza-like illness percentages and virology by US region.
- **Access:** OPEN. `www.cdc.gov` answered HTTP 403 to scripted clients today; the interactive portal
  https://gis.cdc.gov/grasp/fluview/fluportaldashboard.html answered 200 (checked).
- **Licence/terms:** US government data; CDC data use terms.
- **Fetch (mirror via Delphi, checked):**
  ```bash
  curl 'https://api.delphi.cmu.edu/epidata/fluview/?regions=nat&epiweeks=202401'
  ```
  Example answer: `"epiweek":202401,"num_ili":143950,"num_patients":2497365,"wili":5.71536`.
- **Helps:** none directly. Indirect: seasonal oscillation as motivation for SIRS limit-cycle problems.

### 7. CDC WONDER

- **Contains:** US mortality (cause of death), natality, and other public-health query systems.
- **Access:** OPEN; web service is an HTTP POST with one form field `request_xml` (per CDC API help, via search).
  `wonder.cdc.gov` answered 403 to this sandbox today (unverified directly).
- **Licence/terms:** subject to CDC WONDER data use restrictions (small-cell suppression, no re-identification).
- **URL:** https://wonder.cdc.gov/wonder/help/WONDER-API.html (unverified: 403 today).
- **Helps:** none.

### 8. data.cdc.gov (Socrata open data)

- **Contains:** NNDSS weekly tables, COVID-19 and vaccination datasets.
- **Access:** OPEN; Socrata SODA API `https://data.cdc.gov/resource/<dataset-id>.json?$limit=5` (pattern; specific
  ids unverified).
- **URL:** https://data.cdc.gov/ (checked).
- **Helps:** none.

### 9. CMU Delphi Epidata API

- **Contains:** aggregated US surveillance signals (FluView mirror, COVIDcast, Google symptoms, ...).
- **Access:** OPEN (API key optional for higher rate limits).
- **Licence/terms:** per source (unverified).
- **URL:** https://delphi.cmu.edu/epidata/ (checked); `https://api.delphi.cmu.edu/epidata/covidcast_meta/` (checked).
- **Helps:** none.

### 10. Johns Hopkins CSSE COVID-19 Data Repository (retired)

- **Contains:** global daily cases/deaths time series, January 2020 to March 2023.
- **Access:** OPEN; **archived 2023-03-10**, read-only (checked via fetch); JHU points users to WHO and CDC.
- **Licence/terms:** CC BY 4.0, attribution "COVID-19 Data Repository by the Center for Systems Science and
  Engineering (CSSE) at Johns Hopkins University" (checked via fetch).
- **URL:** https://github.com/CSSEGISandData/COVID-19 (checked via fetch; raw files under `csse_covid_19_data/`).
- **Helps:** none.

### 11. Project Tycho

- **Contains:** all US weekly notifiable-disease reports since 1888 (Level 1: 8 diseases, peer-reviewed; Level 2:
  50 diseases) and pre-compiled COVID-19 datasets for 237 countries, each with a DOI.
- **Access:** historically free registration; **www.tycho.pitt.edu returned 503 / timed out today** (unverified).
- **Licence/terms:** data.gov harvest records list ODbL 1.0 (via search; unverified directly).
- **URL:** https://www.tycho.pitt.edu/ (not reachable today).
- **Helps:** none directly. Indirect: the long measles/pertussis series are classic examples of recurrent epidemics,
  motivation only for `sirs-nonmonotone-saturated-incidence-four-limit-cycles` and
  `sirs-power-incidence-hopf-cyclicity-six`.

### 12. GISAID

- **Contains:** influenza (EpiFlu), SARS-CoV-2 (EpiCoV), RSV, mpox and other sequences with metadata.
- **Access:** RESTR — individual registration, identity check and acceptance of the Database Access Agreement.
- **Licence/terms (restrictive):** no use "in connection with any other database ... including ... enabling others
  to access or use the Data through a separate portal"; publications must acknowledge the originating and submitting
  laboratories (https://gisaid.org/terms-of-use/, checked). **Agents must never mirror GISAID data or put any of it
  in this repository.**
- **URL:** https://gisaid.org/ (checked).
- **Helps:** none.

### 13. Nextstrain (open data)

- **Contains:** curated metadata and phylogenies built from open (INSDC) sequences; GISAID-based builds show
  metadata only.
- **Size:** `https://data.nextstrain.org/files/ncov/open/metadata.tsv.zst`: 954,245,868 bytes, last modified
  2026-12-05 (checked by HEAD).
- **Access:** OPEN. Sequence data are not offered for download where sources restrict sharing (docs, checked).
- **Licence/terms:** code AGPL-3.0 or MIT; screenshots CC BY 4.0 with attribution; data per original source.
- **URL:** https://nextstrain.org/ (checked); https://docs.nextstrain.org/en/latest/guides/share/download-data.html (checked).
- **Fetch:** `curl -O https://data.nextstrain.org/files/ncov/open/metadata.tsv.zst` (~1 GB; never commit).
- **Helps:** none.

### 14. Social contact surveys: POLYMOD, CoMix and others (socialcontactdata.org, Zenodo, socialmixr)

- **Contains:** diary-based contact surveys (participants, contacts by age and setting, household size); POLYMOD
  (8 European countries, 2005–2006) ships with the R package `socialmixr`.
- **Access:** OPEN.
- **Licence/terms:** per dataset ("datasets remain the property of their owners and are distributed under their
  specified licences"; cite publication and DOI) (socialcontactdata.org, checked via fetch; the site timed out to
  curl today).
- **URL:** https://socialcontactdata.org/ (checked via fetch); Zenodo community
  https://zenodo.org/communities/social_contact_data (checked); CRAN https://cran.r-project.org/package=socialmixr (checked).
- **Fetch:**
  ```r
  install.packages("socialmixr"); library(socialmixr); data(polymod)
  m <- contact_matrix(polymod, countries = "United Kingdom", age.limits = c(0, 20, 60), symmetric = TRUE)
  ```
  `symmetric = TRUE` enforces reciprocity N_i m_ij = N_j m_ji.
- **Helps:** indirect only. A reciprocal 3-group matrix satisfies exactly the detailed-balance condition
  π_i m_ij = π_j m_ji of `multitype-final-size-detailed-balance-k3`, so it is a realistic *test instance* for
  numerically exploring where the final size is maximised; a numerical exploration is not a proof of Conjecture 3.1.
  Household-size columns give realistic n for `household-herd-immunity-hd-exceeds-hc` (the problem is for every
  n ≥ 4).

### 15. Global.health

- **Contains:** anonymised, curated case line lists for outbreaks: COVID-19 (Jan 2020–Dec 2023), mpox (2022,
  2024), Marburg, Ebola (incl. 2026 DRC/Uganda), hantavirus 2026, avian influenza US 2024–2025 (home page, checked).
- **Access:** OPEN for published outbreak datasets (some historical COVID data required sign-in; unverified).
- **Licence/terms:** Global.health Terms of Use (exact licence unverified today).
- **URL:** https://global.health/ (checked).
- **Helps:** none.

## Problems × datasets

| Problem id | Relevant datasets | Why (one line) |
| --- | --- | --- |
| `contact-process-z2-critical-rate-lower-bound` | none | A rigorous bound on λ_c for an interacting particle system on Z^2; no data bears on it. |
| `nimfa-sis-decay-complete-graph-bound` | none | An inequality for an ODE on every graph at threshold. |
| `sairs-global-stability-conjecture` | #2, #4 (indirect) | COVID-era asymptomatic transmission motivates SAIRS; data gives parameter scales, not global stability. |
| `group-testing-hu-hwang-wang-cutoff` | #6, #9 (indirect) | Real test positivity is usually far below the d/n ≥ 1/3 regime of the conjecture, which shows the regime's rarity, nothing more. |
| `hexagonal-grid-firefighter-one-per-turn` | none | A combinatorial game on an infinite lattice. |
| `household-herd-immunity-hd-exceeds-hc` | #14 (indirect) | Household-size data gives realistic n; the claim is for every n ≥ 4 and every parameter. |
| `multitype-final-size-detailed-balance-k3` | #14 (indirect test instances) | Reciprocal contact matrices are exact instances of detailed balance for numerical exploration. |
| `ross-macdonald-waning-immunity-global-stability` | #1 (indirect) | Malaria indicators motivate R_0 > 1 regimes; global stability is a Lyapunov-type proof. |
| `sirs-nonmonotone-saturated-incidence-four-limit-cycles` | #11, #3, #6 (motivation only) | Recurrent epidemics motivate limit cycles; the order of a weak focus is algebra. |
| `sirs-power-incidence-hopf-cyclicity-six` | #11, #3, #6 (motivation only) | As above; focus values V_1..V_5 are computed symbolically, not from data. |

No dataset in this file can count as evidence for a `certified` or `lean` contribution.
