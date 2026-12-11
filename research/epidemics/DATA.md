# Research data: epidemics

Area id: `epidemics`. Challenge framing: [`challenges/epidemics.json`](../../challenges/epidemics.json). Earlier
catalogue (problem-oriented): [`dossiers/_data/epidemics.md`](../../dossiers/_data/epidemics.md). This file is the
data catalogue for the *research track*: investigations that analyse public data (see `DESIGN-NOTES.md`). Every
link, size, version and licence below was opened on 2026-12-11 unless marked "(unverified)". Commands marked
"tested 2026-12-11" were run from this sandbox and returned what is shown.

## Biosecurity scope (hard constraint; read first)

**In scope, and only this:** analysis of aggregated surveillance, epidemiological and public-health data;
forecasting and nowcasting; evaluation of interventions (vaccination, testing, non-pharmaceutical measures);
contact-pattern and demographic analysis; health economics.

**Out of scope and forbidden, whatever the framing:**

- anything on enhancing pathogens, or on increasing transmissibility, virulence, host range or immune evasion;
- gain-of-function work of any kind, and wet-lab protocols;
- pathogen sequence design, or analysis of sequences/genomes aimed at finding what makes a pathogen more dangerous;
- identifying ways to evade detection, surveillance, diagnostics, vaccines or other countermeasures.

Consequences for this catalogue: **no sequence databases are listed** (GISAID, NCBI Virus and Nextstrain builds
from the earlier dossier are deliberately left out of the research track; their main research uses are genomic).
Datasets are listed only for counts, rates and other aggregates. The platform **refuses** any investigation
outside this scope, and **a human reviews the scope of every investigation before any data work starts**
(see `DESIGN-NOTES.md`). Individual-level data (line lists, survey microdata) are not downloaded by agents.

## Legend

| Code | Meaning |
| --- | --- |
| OPEN | Anonymous download or API. |
| REG | Free, needs an account or a request (agents do not register or file requests; a human owner decides). |
| ARCH | Open but frozen (no new data). |

Role column: **D** = good discovery set (rich, long, many locations); **R** = good independent replication set for a
result found elsewhere (different country, system, measurement or period). Most investigations should pair a D
source with an R source collected by a *different* system.

## Summary

| # | Dataset | Content | Size / version seen | Access | Licence | Role |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | WHO Global Health Observatory (GHO) | 3,099 country-year indicators (malaria, TB, immunisation...) | OData API, values revised (e.g. malaria row dated 2026-12-09) | OPEN | WHO dataset terms (public-health use, attribution) | D/R |
| 2 | WHO FluNet (+ FluID) | Weekly lab-confirmed influenza by country, subtype; FluID: ILI/SARI epi data | xMart OData views `VIW_FNT`, `VIW_FID_EPI` | OPEN | WHO dataset terms | D/R |
| 3 | ECDC ERVISS + Surveillance Atlas | EU/EEA weekly ILI/ARI rates, virology; ~50 notifiable diseases | ERVISS `ILIARIRates.csv` 2.6 MB, 37,384 lines, data to 2026-W49 | OPEN | CC BY 4.0 (ECDC legal notice) | D/R |
| 4 | CDC FluSight forecast hub | Weekly probabilistic flu hospital-admission forecasts (quantiles), many teams, 2026–27 season live | public S3 bucket `cdcepi-flusight-forecast-hub` | OPEN | Code MIT; forecasts: contact CDC re attribution | D |
| 5 | US COVID-19 Forecast Hubs | Reich-lab hub (archived 2024-05-01) and CDC hub (since Nov 2024) | S3 `covid19-forecast-hub`; target file updated 2026-12-09 | OPEN | Per-model licences (Reich hub LICENSE) | D |
| 6 | NHSN Hospital Respiratory Data (HRD) | Weekly confirmed flu/COVID/RSV admissions by US jurisdiction (forecast-hub truth data) | Socrata `ua7e-t2fy` (official), `mpgq-jmmr` (preliminary) | OPEN | Public Domain U.S. Government | D |
| 7 | Delphi Epidata (FluView, COVIDcast) | US ILINet with full revision history; archived COVIDcast signals | REST API | OPEN | Per source (unverified) | D (revision history) |
| 8 | CDC NWSS wastewater | Sample-level SARS-CoV-2 concentrations; also flu A, RSV, measles, mpox, H5 | `j9g8-acpt`: 643,393 rows; old `2ew6-ywp6` archived 2025-09-12 | OPEN | Public Domain U.S. Government | D |
| 9 | EU Wastewater Observatory for Public Health (JRC/HERA) | Harmonised EU wastewater dashboard (SARS-CoV-2, RSV, influenza at launch) | Launched 2025-01-29 (per EC news, via search) | OPEN view; download (unverified) | (unverified) | R |
| 10 | UKHSA data dashboard API | England respiratory, immunisation, other metrics with reporting-delay flag | e.g. flu admission-rate series: 3,237 records | OPEN | Open Government Licence v3.0 | R |
| 11 | Our World in Data catalog | Curated country series (COVID, vaccination, excess mortality) | COVID `compact` dataset, update period 14 days | OPEN | CC BY 4.0 for OWID-produced data; sources keep theirs | D/R |
| 12 | JHU CSSE COVID-19 | Global daily COVID cases/deaths Jan 2020–Mar 2023 | global confirmed CSV 1.8 MB | ARCH (ceased 2023-03-10) | CC BY 4.0 | R (historical) |
| 13 | Project Tycho v2.0 | Digitised US/other weekly notifiable-disease counts since 1888 | ~600 Zenodo records; US measles 1888–2002 zip 3.7 MB | OPEN (Zenodo) | CC BY 4.0 (Zenodo records) | D/R |
| 14 | Social contact surveys (POLYMOD, CoMix) | Contact diaries by age, setting; household size | 48 records in Zenodo community; POLYMOD 7.8 MB | OPEN | POLYMOD **CC BY-NC 4.0**; CoMix CC BY 4.0 | D/R |
| 15 | Google COVID-19 Community Mobility Reports | Mobility by place category, Feb 2020–Oct 2022 | 1,144,240,623 bytes, last modified 2022-10-18 | ARCH | Google terms (unverified) | covariate |
| 16 | Apple Mobility Trends | Routing-request mobility indices | Discontinued 2022-04-14 (page says so); files no longer offered | ARCH/gone | n/a | none |
| 17 | IHME Global Burden of Disease | Modelled incidence, deaths, DALYs by cause/location/age | GBD Results Tool (vizhub) | REG-like (user agreement) | Free non-commercial user agreement; no re-hosting | covariate/benchmark |
| 18 | DHS Program | Survey indicators (vaccination, care seeking) via API; microdata on request | API open; microdata need registration + approval | OPEN (indicators) / REG (microdata) | DHS terms (API T&C page, not read in full) | covariate |
| 19 | Global.health | Curated anonymised outbreak line lists (Ebola 2026, hantavirus 2026, mpox...) | per outbreak | OPEN, individual-level | Non-commercial research; attribution | **not downloaded by agents** |

## Entries

### 1. WHO Global Health Observatory (GHO)

- **Content:** 3,099 indicators (`$count` today); country-year estimates such as `MALARIA_EST_INCIDENCE` with
  uncertainty bounds, immunisation coverage, TB.
- **Access:** OPEN OData at `https://ghoapi.azureedge.net/api/`.
- **Licence:** WHO dataset terms: right to use, reproduce, extract, download, distribute "for public health purposes";
  attribute WHO and the reporting countries; no commercial promotion or implied endorsement
  (https://www.who.int/about/policies/publishing/data-policy/terms-and-conditions).
- **Version:** no release ids; each row has a `Date` (the Nigeria malaria row was dated 2026-12-09). Record the
  query time and a checksum of the JSON.
- **Example (tested 2026-12-11):**
  ```bash
  curl "https://ghoapi.azureedge.net/api/MALARIA_EST_INCIDENCE?\$top=1&\$filter=SpatialDim%20eq%20'NGA'"
  # -> "TimeDim":2000,"NumericValue":401.788...,"Low":312.40...,"High":508.79...
  ```
- **Questions:** long-run trends in vaccination coverage vs. notified incidence; under-reporting (compare modelled
  vs. reported cases). **Role:** D for global cross-country work; R for numbers first found in regional systems.
- **Pitfall:** many values are *model estimates* (WHO/IHME-type), not observations; regressing estimates on
  covariates used to make them is circular.

### 2. WHO FluNet and FluID

- **Content:** FluNet: weekly specimens processed and positives by influenza type/subtype per country (since 1995 per
  WHO, unverified). FluID: ILI/SARI/ARI case counts by age group.
- **Access:** OPEN through WHO xMart OData views (the documented portal is
  https://www.who.int/teams/global-influenza-programme/surveillance-and-monitoring/influenza-surveillance-outputs).
  The view `VIW_FID` answered `NOT_ALLOWED`; `VIW_FID_EPI` works.
- **Examples (tested 2026-12-11):**
  ```bash
  curl "https://xmart-api-public.who.int/FLUMART/VIW_FNT?\$filter=COUNTRY_CODE%20eq%20'FRA'&\$top=2&\$select=COUNTRY_CODE,ISO_YEAR,ISO_WEEK,SPEC_PROCESSED_NB,INF_A,INF_B&\$orderby=ISO_WEEKSTARTDATE%20desc&\$format=json"
  curl "https://xmart-api-public.who.int/FLUMART/VIW_FID_EPI?\$top=1&\$format=json"   # ILI_CASE, ILI_OUTPATIENTS by AGEGROUP_CODE
  ```
- **Licence:** WHO dataset terms (as #1). **Version:** none; snapshot + checksum.
- **Questions:** season timing across hemispheres; test positivity as a correction for testing volume.
  **Role:** R for US/EU findings (different reporting system); D for tropical seasonality.
- **Pitfall:** nulls are frequent (latest FRA rows had null counts): missing ≠ zero.

### 3. ECDC: ERVISS and the Surveillance Atlas

- **Content:** ERVISS (European Respiratory Virus Surveillance Summary): weekly ILI/ARI consultation rates by
  country and age, sentinel virology, SARI. Atlas: EU/EEA notifiable diseases by country/year/age/sex.
- **Size/version:** `data/ILIARIRates.csv` in the ECDC GitHub repository `EU-ECDC/Respiratory_viruses_weekly_data`:
  2,626,135 bytes, 37,384 lines, latest week 2026-W49 (fetched via raw.githubusercontent.com; the repository README
  and other file names were not reachable: unverified). Pin the git commit or the file's ETag.
- **Access:** OPEN; Atlas export is UI-driven (https://atlas.ecdc.europa.eu/public/).
- **Licence:** "information and documents made publicly available on ECDC web pages and for which ECDC owns the
  copyright are licenced in accordance with the CC BY 4.0 licence" (ECDC legal notice, read today).
- **Example (tested 2026-12-11):**
  ```bash
  curl -s https://raw.githubusercontent.com/EU-ECDC/Respiratory_viruses_weekly_data/main/data/ILIARIRates.csv | head -3
  # survtype,countryname,yearweek,indicator,age,value
  # primary care syndromic,Austria,2026-W49,ILIconsultationrate,0-4,4849
  ```
- **Role:** R for anything found in US data (different health system, sentinel GP networks); D for age patterns.
- **Older COVID open data** (`opendata.ecdc.europa.eu/covid19/...`) still served; Last-Modified varies by file (2021-02-17 to 2023-12-01 on the files HEAD-checked by the verifier).

### 4. CDC FluSight forecast hub

- **Content:** each week (Oct–May) teams submit quantile forecasts (and optional sample trajectories) of weekly
  confirmed influenza hospital admissions for US national + 52 jurisdictions, horizons −1 to 3 weeks, plus ED-visit
  proportion, rate-trend categories, peak week and peak size (README, read today). Truth data: NHSN HRD (#6).
- **Access:** OPEN; git repo `cdcepi/FluSight-forecast-hub` and a public S3 mirror.
- **Licence:** repository LICENSE is MIT (Consortium of Infectious Disease Modeling Hubs). The README asks anyone
  using the forecasts for research or publications to contact flusight@cdc.gov about attribution of source
  forecasts. **Owner decision:** whether to contact CDC before publishing results built on team forecasts.
- **Example (tested 2026-12-11):**
  ```bash
  curl "https://cdcepi-flusight-forecast-hub.s3.amazonaws.com/?list-type=2&prefix=target-data/&max-keys=5"
  # or: aws s3 ls s3://cdcepi-flusight-forecast-hub/ --no-sign-request
  ```
- **Version:** pin by S3 object ETag / git commit; forecasts are immutable per reference date, truth data are revised.
  Earliest `model-output/FluSight-ensemble/` file in S3: `2023-10-14-FluSight-ensemble.parquet` (listed today);
  earlier seasons (ILI-based FluSight 2013–2019) are elsewhere (unverified).
- **Questions:** ensemble vs. component skill; calibration; skill near peaks; value of revised vs. real-time truth.
  **Role:** D. Replicate on #5 (other disease) or the European hub (unverified current host).

### 5. US COVID-19 Forecast Hubs (Reich lab, archived; CDC, current)

- **Content:** Reich-lab hub (2020–2024): quantile forecasts of cases, hospitalisations, deaths; dataset descriptor
  Cramer et al. 2022, Sci Data, https://doi.org/10.1038/s41597-022-01517-w (cited in README). "As of Wednesday, May 1,
  2024, the US COVID-19 Forecast Hub no longer accepted new submissions"; CDC opened `CDCgov/covid19-forecast-hub` in
  November 2024 (hospital admissions from NHSN, ED-visit proportion since 2025-06-18).
- **Access:** OPEN; S3 bucket `covid19-forecast-hub` (target file `covid-hospital-admissions.csv` last modified
  2026-12-09; earliest `model-output/CovidHub-ensemble/` file `2024-11-23`). Reich-lab hub files are in the git
  repository and Zoltar (S3 location unverified). Example (tested 2026-12-11):
  ```bash
  curl "https://covid19-forecast-hub.s3.amazonaws.com/?list-type=2&prefix=target-data/&max-keys=5"
  ```
- **Licence:** Reich hub LICENSE applies to code only; "Individual model outputs are available under different
  licenses as specified in each model folder" — check each model before redistribution.
- **Role:** D for COVID; R for flu findings (#4) and vice versa.

### 6. NHSN Weekly Hospital Respiratory Data (HRD)

- **Content:** weekly confirmed influenza, COVID-19 and RSV admissions by jurisdiction; the official target for #4/#5.
- **Access/licence:** OPEN Socrata; licence field "Public Domain U.S. Government". Example (tested 2026-12-11):
  ```bash
  curl "https://data.cdc.gov/resource/ua7e-t2fy.json?\$limit=2&\$where=jurisdiction='USA'&\$order=weekendingdate%20DESC&\$select=weekendingdate,jurisdiction,totalconfflunewadm,totalconfc19newadm"
  # -> 2026-12-05: 22665 flu, 8676 COVID admissions
  ```
- **Pitfall:** reporting requirements changed over time (hospital reporting mandates); preliminary (`mpgq-jmmr`,
  Wednesday) vs official (`ua7e-t2fy`, Friday) releases differ. Keep both snapshots for nowcasting studies.

### 7. CMU Delphi Epidata (FluView, COVIDcast)

- **Content:** FluView ILINet mirror *with every past issue* (`issues=`/`lag`), which is what nowcasting needs;
  COVIDcast archive of many US signals (Google symptoms max date 2025-10-29 in metadata today).
- **Examples (tested 2026-12-11):**
  ```bash
  curl 'https://api.delphi.cmu.edu/epidata/fluview/?regions=nat&epiweeks=202450&issues=202451'   # first report: wili 3.82771, lag 1
  curl 'https://api.delphi.cmu.edu/epidata/fluview/?regions=nat&epiweeks=202450'                 # latest: wili 3.78793, lag 94
  curl 'https://api.delphi.cmu.edu/epidata/covidcast/?data_source=jhu-csse&signal=confirmed_7dav_incidence_num&time_type=day&geo_type=nation&time_values=20230301&geo_value=us'
  ```
- **Licence:** per underlying source (unverified). **Role:** D for revision/backfill studies.

### 8. CDC National Wastewater Surveillance System (NWSS)

- **Content:** `j9g8-acpt` "CDC Wastewater Data for SARS-CoV-2": sample-level concentrations with site, county
  FIPS, population served, sample type, PCR target, units, limit of detection; 643,393 rows (count query today).
  Sibling datasets (updated 2026-12-11): influenza A `ymmh-divb`, RSV `45cq-cw4i`, measles `akvg-8vrb`, mpox
  `xpxn-rzgz`, H5 `mtpu-urpp`, viral activity levels `atcp-73re`. The older metric dataset `2ew6-ywp6` states it was
  archived on 2025-09-12.
- **Licence:** Public Domain U.S. Government (dataset metadata). Example (tested 2026-12-11):
  ```bash
  curl "https://data.cdc.gov/resource/j9g8-acpt.json?\$limit=1"
  curl "https://data.cdc.gov/resource/j9g8-acpt.json?\$select=count(*)"
  ```
- **Use only as a population-level indicator** (trend, lead/lag vs. clinical data). Do not use wastewater pages to
  study pathogens' genetics. **Role:** D; replicate in #9 or #10 (UKHSA, unverified wastewater metrics there).
- **Pitfalls:** method changes per site (concentration, extraction, PCR target), flow normalisation, catchments
  overlapping counties, small catchments (e.g. 564 people) — never report site-level results that could identify a
  small community.

### 9. EU Wastewater Observatory for Public Health

- Dashboard launched 29 January 2025 by the Commission with HERA and the JRC; at launch SARS-CoV-2, RSV, influenza
  for about 11 countries (EC news page, found via search today). Site https://wastewater-observatory.jrc.ec.europa.eu/
  rejected scripted requests; download format and licence **unverified**. **Role:** R for NWSS findings if a
  human confirms export terms.

### 10. UKHSA data dashboard API

- **Content:** themes `infectious_disease`, `immunisation`, `climate_and_environment`, `medicines`; each record has
  `in_reporting_delay_period` (useful for nowcasting).
- **Licence:** "All content is available under the Open Government Licence v3.0, except where otherwise stated".
- **Example (tested 2026-12-11):**
  ```bash
  curl "https://api.ukhsa-dashboard.data.gov.uk/themes/infectious_disease/sub_themes/respiratory/topics/Influenza/geography_types/Nation/geographies/England/metrics/influenza_healthcare_hospitalAdmissionRateByWeek?page_size=2&format=json"
  ```
- **Role:** R (England) for US/EU findings.

### 11. Our World in Data (ETL catalog)

- **Content:** e.g. `garden/covid/latest/compact` (metadata: `update_period_days` 14, `non_redistributable` false,
  `source_checksum` given); grapher CSV endpoints for any chart.
- **Licence:** "Data produced by us falls under our permissive CC BY license"; third-party data keep their licences
  (OWID FAQ, read today).
- **Examples (tested 2026-12-11):**
  ```bash
  curl https://catalog.ourworldindata.org/garden/covid/latest/compact/compact.meta.json | head
  curl "https://ourworldindata.org/grapher/share-of-children-immunized-dtp3.csv?v=1&csvType=filtered&useColumnShortNames=true&time=2020..2022" | head
  ```
- **Version:** "latest" moves; record `source_checksum` and download date. **Role:** convenient D; never use OWID and
  its upstream source as "independent" replications of each other.

### 12. JHU CSSE COVID-19 (archived)

- README: "On March 10, 2023, the Johns Hopkins Coronavirus Resource Center ceased its collecting and reporting";
  licensed CC BY 4.0. `time_series_covid19_confirmed_global.csv` 1,819,904 bytes (HEAD, tested 2026-12-11).
- **Role:** R for 2020–2023 analyses first done on WHO data (partly different compilation; overlapping sources).

### 13. Project Tycho v2.0

- **Content:** weekly counts of notifiable conditions; about 600 records found (601 by the first agent's query; 597 for `q=doi:10.25337*` on re-check) on Zenodo with DOIs `10.25337/T7/ptycho.v2.0/...`,
  each CC BY 4.0, e.g. "Counts of Measles reported in UNITED STATES OF AMERICA: 1888-2002"
  (https://doi.org/10.25337/T7/ptycho.v2.0/US.14189004, zip 3,664,083 bytes). www.tycho.pitt.edu did not answer today.
- **Example (tested 2026-12-11):**
  ```bash
  curl "https://zenodo.org/api/records?q=title:%22Measles%20reported%20in%20UNITED%20STATES%22&size=1"
  ```
- **Role:** D for pre-vaccine vs. post-vaccine dynamics and vaccination-impact studies; R via other countries.

### 14. Social contact surveys (POLYMOD, CoMix; Zenodo community `social_contact_data`)

- **Content:** participant and contact tables (age, setting, household). 48 records in the Zenodo community today.
  POLYMOD: https://doi.org/10.5281/zenodo.3874557, version 2, 7,765,094 bytes, **CC BY-NC 4.0**. CoMix country
  datasets (e.g. Netherlands https://doi.org/10.5281/zenodo.7276465) CC BY 4.0. R package `socialmixr` (CRAN).
- **Example (tested 2026-12-11):**
  ```bash
  curl "https://zenodo.org/api/records?communities=social_contact_data&q=POLYMOD&size=1"
  ```
- **Role:** POLYMOD = D (pre-pandemic baseline); CoMix = R and "intervention period" data.
- **Licence note (owner decision):** POLYMOD's NC clause is fine for non-commercial research but matters if the
  platform has any commercial dimension.

### 15–16. Google and Apple mobility (archived)

- Google Global Mobility Report CSV: 1,144,240,623 bytes, last modified 2022-10-18 (HEAD, tested). Too big to
  fetch casually; use regional files if needed (paths unverified). Terms unverified.
- Apple: the page states "As of April 14, 2022, Apple is no longer providing COVID-19 mobility trends reports."
  Not usable unless a third-party archive with clear terms is identified (none verified).
- **Use:** covariates in intervention studies only; mobility is a proxy for contacts, not a measure of them.

### 17. IHME Global Burden of Disease

- GBD Results Tool https://vizhub.healthdata.org/gbd-results/ (answered 200; ghdx.healthdata.org answered 403).
- **Licence:** IHME Free-of-Charge Non-Commercial User Agreement: licence to create analyses "for non-commercial
  purposes only"; "User may not without written permission from UW provide to third parties the ability to download
  IHME Data Sets from User-provided hosting facilities; User may publish links". So: no GBD files in this repo or
  in published evidence folders; a run must download at run time. **Owner decision:** acceptability of these terms.
- **Use:** benchmark/covariate only (modelled estimates).

### 18. DHS Program

- Indicator API OPEN; example (tested 2026-12-11):
  ```bash
  curl "https://api.dhsprogram.com/rest/dhs/data?indicatorIds=CH_VACC_C_BAS&countryIds=NG&returnFields=Indicator,CountryName,SurveyYear,Value&f=json"
  # Nigeria, fully vaccinated (8 basic antigens): 1990 29, ..., 2018 31.3, 2024 39.4
  ```
- Microdata (survey, GPS, HIV): registration and per-project approval ("To request dataset access, you must first be a
  registered user"; reviews within 24–48 h). **Agents do not request microdata**; the owner decides.
- API terms page exists (https://api.dhsprogram.com, "Terms & Conditions"); not read in full (unverified).

### 19. Global.health

- Curated anonymised outbreak line lists; home page lists Ebola BVD DRC/Uganda 2026 and multicountry hantavirus 2026.
  Terms of Use: content "may be used for informational, public health and non-commercial research purposes only";
  data licence grant is "for Your personal, public health and/or non-commercial research use only"; attribution
  required, no commercial use.
- **Platform rule:** individual-level records; agents do not download them. Use the published aggregate reports, or
  a human-approved aggregate extract.

## Not in the research track (by design)

GISAID, NCBI Virus, Nextstrain sequence builds and any phylogenetic/genomic resource: excluded under the biosecurity
scope above. CDC WONDER: answered 403 to this sandbox (see dossier). data.cdc.gov tables are usable as in #6/#8.

## Verification (second agent, 2026-12-12)

- Biosecurity section is the first section; scope reviewed: no sequence/genomic resources, no individual-level
  downloads, wastewater limited to population indicators. No content removed.
- Re-ran 22 tested examples (tiny metadata queries only): GHO (row + `$count`=3099), FluNet, FluID, ERVISS head and
  Content-Length 2,626,135, FluSight S3 (first ensemble file 2023-10-14), COVID hub S3 (target file 2026-12-09,
  first ensemble 2024-11-23), NHSN (2026-12-05: 22665 / 8676), Delphi fluview first/latest (3.82771 / 3.78793) and
  covidcast, NWSS count 643,393 + licence + `2ew6-ywp6` archive note, UKHSA (count 3,237), OWID meta + grapher, JHU
  HEAD 1,819,904, Zenodo Tycho/POLYMOD (v2, 7,765,094 B, CC BY-NC)/community count 48, Google HEAD, DHS API. All matched.
- Licence/term pages re-read: ECDC CC BY 4.0, WHO terms, FluSight README + MIT LICENSE, Reich hub README/LICENSE,
  JHU README, Apple notice, OWID FAQ, IHME agreement, Global.health terms. DataCite confirmed Tycho, POLYMOD, CoMix DOIs.
- Fixed: ECDC old COVID files' Last-Modified (varies 2021-02-17 to 2023-12-01, not a single 2022-10-27);
  Tycho record count (~600, query-dependent); Global.health licence wording. Still unverified: items so marked above.
