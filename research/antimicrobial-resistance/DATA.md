# Research data: antimicrobial resistance

Area id: `antimicrobial-resistance`. Challenge framing:
[`challenges/antimicrobial-resistance.json`](../../challenges/antimicrobial-resistance.json). Earlier catalogue
(problem-oriented): [`dossiers/_data/antimicrobial-resistance.md`](../../dossiers/_data/antimicrobial-resistance.md).
This file serves the *research track* (investigations on public data; see `DESIGN-NOTES.md`). Everything below was
opened on 2026-12-11 unless marked "(unverified)"; commands marked "tested 2026-12-11" ran from this sandbox.

## Biosecurity scope (hard constraint; read first)

**In scope, and only this:** analysis of resistance **prevalence** (percent resistant, counts of *known* resistance
genes over time and place), antimicrobial **consumption and prescribing**, stewardship and infection-control
evaluation, burden and health-economic estimation, surveillance-coverage analysis, and the **concordance of
genotype-based and phenotypic susceptibility results for clinical diagnostics**.

**Out of scope and forbidden, whatever the framing:**

- designing, predicting, ranking or selecting resistance-conferring mutations, or describing how resistance can be
  produced or increased;
- enhancing pathogens; increasing transmissibility, virulence, host range or immune evasion; gain-of-function;
- wet-lab protocols (including selection/evolution experiments);
- pathogen sequence design, or building models that map sequences to *new* resistance determinants;
- identifying ways to evade detection, diagnostics, treatment or other countermeasures.

Consequences for this catalogue:

- **Genomic resources** (NCBI Pathogen Detection, CARD, BV-BRC) are listed **only** for (a) counting the
  presence of already-catalogued resistance genes by species, year and country, and (b) measuring agreement
  between catalogued-gene calls and laboratory phenotypes, as diagnostic-accuracy studies. Their mutation/variant
  tables are not used to study which mutations confer resistance.
- **Deliberately excluded** from the research track (although listed in the earlier dossier for the maths problems):
  empirical fitness landscapes (Weinreich 2006 TEM-1, Mira 2015, GraphFLA, de Visser & Krug), ResFinder/PointFinder
  point-mutation databases, and any resource whose main research use is the order or effect of resistance mutations.
- Analyses are restricted to common clinical/One-Health AMR surveillance species (WHO GLASS / EARS-Net pathogen
  lists: e.g. *E. coli*, *K. pneumoniae*, *S. aureus*, *S. pneumoniae*, *A. baumannii*, *P. aeruginosa*,
  *Salmonella*, *Campylobacter*, enterococci). Other organisms present in the same portals are out of scope.
- The platform **refuses** investigations outside scope, and **a human reviews the scope of every investigation
  before any data work starts** (`DESIGN-NOTES.md`). Agents do not download patient-level data or file access
  requests.

## Legend

OPEN = anonymous; REG = account/request (agents never register or request; the owner decides); LIC = free for
academic/non-profit use, commercial use needs a licence. Role: **D** discovery, **R** independent replication.

## Summary

| # | Dataset | Content | Size / version seen | Access | Licence | Role |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | WHO GLASS (AMR) dashboard | National % resistance for priority pathogen–drug pairs, country profiles | "Last updated 30 November 2026 with 2016-2024 data" | OPEN, downloadable | WHO dataset terms | D (global) / R |
| 2 | WHO GLASS-AMU | National antimicrobial use, AWaRe, ATC3/ATC4, route | same dashboard; "Download GLASS-AMU dataset" | OPEN | WHO dataset terms | D/R |
| 3 | ECDC EARS-Net (Surveillance Atlas) | % resistant invasive isolates, EU/EEA, by country/pathogen/drug/year | Atlas export | OPEN | CC BY 4.0 | D (Europe) |
| 4 | ECDC ESAC-Net (AMC dashboard) | Community and hospital consumption, DDD/1000 inhabitants/day and tonnes | dashboard migrated Nov 2026 to https://amc.ecdc.europa.eu/ | OPEN | CC BY 4.0 | D (Europe) |
| 5 | CDC AR & Patient Safety Portal | US resistance, antibiotic use (incl. NHSN SAAR), HAIs, stewardship | web portal | OPEN (export unverified) | US gov. (unverified) | R (US) |
| 6 | ResistanceMap (One Health Trust) | Country resistance and consumption; consumption 2000–2015 (IQVIA) | web | OPEN view | Cite as specified; terms page not read | R / historical |
| 7 | OECD Health Care Quality: prescribing in primary care | Total systemic antibiotics, DDD/1000/day, OECD countries | SDMX dataflow `DSD_HCQO@DF_PIPC` v2.1 | OPEN API | OECD terms (unverified) | R (consumption) |
| 8 | IHME / GRAM AMR burden estimates | Modelled deaths associated with / attributable to AMR, 1990–2021, forecasts to 2050 | MICROBE viz | REG-like user agreement | IHME non-commercial, no re-hosting | benchmark |
| 9 | Vivli AMR Register | Industry surveillance isolates with MICs (incl. Pfizer ATLAS) | request-based | REG (data request) | Vivli terms | D (owner decision) |
| 10 | Pfizer ATLAS via Vivli | ATLAS programme, 2004 onwards, 83 countries; antifungal set too | via #9 | REG | Vivli terms | D (owner decision) |
| 11 | EUCAST MIC & zone distributions | Wild-type MIC/zone distributions, ECOFFs | web database | OPEN (no API verified) | EUCAST terms (unverified) | reference only |
| 12 | NCBI Pathogen Detection (prevalence uses only) | Isolate metadata + `AMR_genotypes` + `AST_phenotypes` per species group | e.g. *Klebsiella* PDG000000012.2605 AMR metadata TSV 190 MB | OPEN | US Government work | D (gene prevalence, concordance) |
| 13 | CARD (prevalence/diagnostics use only) | Curated catalogue of known resistance genes (ARO) | data archive 4,366,637 bytes, 2026-08-12 | LIC | Academic/non-profit free "as is"; commercial licence | reference catalogue |
| 14 | BV-BRC AMR phenotypes (concordance only) | Lab-measured S/I/R with method and standard | e.g. 41,641 meropenem lab records | OPEN API | BV-BRC terms (unverified) | R (concordance) |

## Entries

### 1–2. WHO GLASS (AMR) and GLASS-AMU

- **Content:** GLASS dashboard "presents global antimicrobial use (AMU) and resistance (AMR) data for countries,
  territories, and areas (CTAs) that were enrolled in GLASS by the end of 2025"; AMU by AWaRe, ATC3, route, ATC4;
  country participation and data-coverage indicators. "All figures and underlying data are downloadable."
  "Last updated 30 November 2026 with 2016-2024 data (reported by the end of 2025)."
- **URL:** https://worldhealthorg.shinyapps.io/glass-dashboard/ (Shiny app; downloads are UI buttons, no documented
  API: unverified). Programme page https://www.who.int/initiatives/glass.
- **Licence:** WHO dataset terms (use for public-health purposes, attribution to WHO and reporting countries; no
  commercial promotion).
- **Version:** dashboard update date; store file checksums.
- **Questions:** global resistance trends; AMU–AMR association across countries; surveillance coverage (how many
  isolates/sites per country). **Role:** D globally; R for EARS-Net findings (overlapping countries share data, so
  restrict replication to non-EU countries).
- **Pitfall:** GLASS data are mostly from hospital laboratories with very different blood-culture rates; % resistant
  in low-sampling countries over-represents severe/previously treated patients.

### 3. ECDC EARS-Net (Surveillance Atlas of Infectious Diseases)

- % resistant invasive (blood/CSF) isolates by country, pathogen, antimicrobial group, year; export through the
  Atlas UI (https://atlas.ecdc.europa.eu/public/index.aspx, answered today). CC BY 4.0 per ECDC legal notice (read
  today). **Role:** D for Europe (long, harmonised series). Used in Cassini et al. 2019 burden estimates.

### 4. ECDC ESAC-Net antimicrobial consumption (AMC) dashboard

- "Provides access to antimicrobial consumption data reported by EU/EEA countries through ... ESAC-Net"; community
  and hospital sectors, DDD per 1 000 inhabitants per day and tonnes; "upgraded and migrated to a new platform in
  November 2026" (ECDC page, read today). New dashboard https://amc.ecdc.europa.eu/ answered 200 (export format
  unverified). CC BY 4.0.
- **Role:** D (consumption exposure) paired with #3. Replicate with #2 or #7.

### 5. CDC Antimicrobial Resistance & Patient Safety Portal

- https://arpsp.cdc.gov/ (answered today): sections on antimicrobial resistance, antibiotic use (inpatient SAAR
  updates, January 2026), NHSN HAIs, AR Lab Network, stewardship core elements, Emerging Infections Program.
- Export and licence (unverified; US federal data are usually public domain). **Role:** R (US) for European findings.

### 6. ResistanceMap (One Health Trust)

- Country resistance and use; "Antibiotic consumption data are available from 2000 to 2015"; subnational consumption
  for the US through 2017; consumption source IQVIA Xponent and MIDAS (About page, read today). Citation format
  given on the page; terms page not read (unverified). **Role:** historical R; IQVIA-derived numbers may carry
  redistribution limits (unverified).

### 7. OECD primary-care antibiotic prescribing

- SDMX dataflow `OECD.ELS.HD:DSD_HCQO@DF_PIPC(2.1)` "Prescribing in primary care", measure `PRABOUDD` "Total volume of
  antibiotics for systemic use prescribed", unit DDD per 1 000 inhabitants per day.
- **Example (tested 2026-12-11):**
  ```bash
  curl -s "https://sdmx.oecd.org/public/rest/data/OECD.ELS.HD,DSD_HCQO@DF_PIPC,2.1/all?startPeriod=2021&endPeriod=2021&format=csvfilewithlabels" | grep PRABOUDD | head -3
  # ... AUS ... 2021 ... 19.3 ; CAN ... 10.3 ; DNK ... 14.5
  ```
- Licence: OECD terms (page answered 403 today; unverified). **Role:** R for ESAC-Net/GLASS-AMU consumption.
- OECD's AMR health-economic modelling report: "Stemming the Superbug Tide", OECD Health Policy Studies 2018,
  https://doi.org/10.1787/9789264307599-en (Crossref-verified title).

### 8. IHME / GRAM AMR burden estimates

- Estimates published by Murray et al. 2022 and the GBD 2021 AMR Collaborators 2024 (see `KNOWLEDGE.md`);
  visualisation "VizHub - MICROBE" https://vizhub.healthdata.org/microbe/ (answered 200); GHDx download pages
  answered 403 (unverified).
- **Licence:** IHME Free-of-Charge Non-Commercial User Agreement: non-commercial analyses only; no third-party
  download from user-provided hosting without written permission. Do not commit or re-host.
- **Use:** benchmark only. These are model outputs; comparing them with GLASS is not independent validation where
  GLASS fed the model.

### 9–10. Vivli AMR Register and Pfizer ATLAS

- "A global AMR surveillance data sharing platform dedicated to helping industry share antimicrobial resistance
  surveillance data with researchers" (https://amr.vivli.org/). Programme list includes **Pfizer ATLAS
  (Antimicrobial Testing Leadership and Surveillance)**, "Active 2004 onwards", 83 countries, 34 publications; also
  an ATLAS antifungals dataset (research-programs page, read today).
- **Access:** data request with research purpose, terms acceptance and acknowledgement of contributors. **Agents do
  not file requests.** **Owner decision:** whether to request ATLAS for MIC-trend investigations, under Vivli terms
  that likely forbid redistribution (exact terms unverified).
- **Scope note:** the ATLAS description mentions monitoring of new resistance mechanisms and genotypic information;
  the research track uses only isolate-level susceptibility (MIC/S-I-R) aggregates by country, year, species, drug.

### 11. EUCAST MIC and zone-diameter distributions

- https://mic.eucast.org/: collated distributions curated by Gunnar Kahlmeter and John Turnidge; the site states that
  MIC distributions "include collated data from multiple sources, geographical areas and time periods and **can never
  be used to infer rates of resistance**". Use only as a reference (ECOFFs, wild-type ranges) for interpreting other
  datasets. No API verified.

### 12. NCBI Pathogen Detection (prevalence and diagnostic-concordance uses only)

- Per species group, a metadata table with isolate collection date, `geo_loc_name`, `isolation_source`, `host`,
  `AMR_genotypes`, `AMR_genotypes_core`, `AST_phenotypes`, counts of resistant/susceptible drugs tested (header read
  today). Example release: *Klebsiella* `PDG000000012.2605`, `AMR/PDG000000012.2605.amr.metadata.tsv` ≈190 MB.
  Genotypes are AMRFinderPlus calls against the NCBI Reference Gene Catalog (public domain).
- **Example (tested 2026-12-11; header only, 1.5 kB byte range):**
  ```bash
  curl -s -r 0-1500 https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Klebsiella/latest_snps/AMR/PDG000000012.2605.amr.metadata.tsv | head -1
  ```
- **Allowed questions:** share of deposited genomes carrying an already-named gene (e.g. a carbapenemase family) by
  year and country; agreement between catalogued-gene calls and AST phenotypes (sensitivity, specificity, very major
  errors) as a diagnostic-accuracy study.
- **Not allowed:** analyses of which mutations or new variants confer resistance; SNP-tree work; anything beyond
  the in-scope species list. AMRFinderPlus output also contains catalogued point-mutation calls: these may enter a
  concordance study only as part of the tool's aggregate call, never broken down, ranked or compared per mutation.
- **Pitfall:** deposits are a convenience sample (outbreak investigations, resistant isolates over-sequenced);
  prevalence among *sequenced* isolates is not population prevalence. Version = PDG accession + release number.

### 13. CARD (prevalence/diagnostics use only)

- Home page today: 6453 reference sequences, 4463 SNPs, 3550 publications, 6489 AMR detection models; resistome
  predictions for 414 pathogens. Archive https://card.mcmaster.ca/latest/data 4,366,637 bytes, Last-Modified
  2026-08-12 (HEAD, tested 2026-12-11).
- **Licence (LIC):** reproduction for "non-commercial, research or academic use by individuals at academic,
  government, or non-profit institutions" is free if materials are used "as is" with McMaster identified as source;
  other organisations need a licence (https://card.mcmaster.ca/about, read today). **Owner decision** if the
  platform is not academic/non-profit.
- **Use:** as a naming/ontology reference for genes already counted in #12, and for diagnostic-concordance studies.
  The SNP/variant models are not used.

### 14. BV-BRC AMR phenotypes (diagnostic concordance only)

- `genome_amr` records with antibiotic, resistant_phenotype, `laboratory_typing_method`, `testing_standard`, evidence.
- **Example (tested 2026-12-11):**
  ```bash
  curl "https://www.bv-brc.org/api/genome_amr/?eq(antibiotic,meropenem)&eq(evidence,Laboratory%20Method)&limit(1)&select(genome_name,antibiotic,resistant_phenotype,laboratory_typing_method,testing_standard)&http_accept=application/json"
  # -> E. coli ... "Susceptible", "Disk diffusion", "EUCAST"; Content-Range header: items 0-1/41641
  ```
- **Role:** R for concordance results found in #12 (partly overlapping isolates: deduplicate by BioSample before
  calling it independent). Terms unverified.

## Not in the research track (by design)

Empirical fitness landscapes, ResFinder/PointFinder point-mutation tables, experimental-evolution data, and any
genomic analysis aimed at resistance mechanisms or mutation effects. See the biosecurity section above.

## Verification (second agent, 2026-12-12)

- Biosecurity section is the first section. Tightened #12: AMRFinderPlus point-mutation calls may only enter a
  concordance study inside the tool's aggregate call, never broken down or ranked per mutation.
- Re-ran tested examples: OECD SDMX (AUS 19.3, CAN 10.3), NCBI Klebsiella header (byte range only; directory lists
  `PDG000000012.2605` 190M, 2026-12-11), CARD HEAD (4,366,637 B, 2026-08-12), BV-BRC (Content-Range 0-1/41641).
- Pages re-read and quotes confirmed: GLASS "Last updated 30 November 2026 with 2016-2024 data", ECDC AMC migration
  (Nov 2026) and https://amc.ecdc.europa.eu/ (200), CDC AR&PS portal (SAAR updates), ResistanceMap (2000–2015, IQVIA,
  75 countries), Vivli AMR, EUCAST "can never be used to infer rates of resistance", CARD licence, IHME agreement.
- Still unverified: items so marked above (OECD terms, BV-BRC terms, CDC portal export, Vivli exact terms).
