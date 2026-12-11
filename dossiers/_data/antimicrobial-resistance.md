# Public data catalogue: antimicrobial resistance

Challenge: [`challenges/antimicrobial-resistance.json`](../../challenges/antimicrobial-resistance.json). Catalogue
compiled and links checked on 2026-12-11.

## How to use / honest scope

This challenge has two problems: the worst-case expected length of the Random-Edge adaptive walk on acyclic unique
sink orientations of the n-cube (semismooth fitness landscapes, no reciprocal sign epistasis), and the critical
γ-values for the mode of discretised Lea–Coulson (Luria–Delbrück) mutant-number laws. Both are asymptotic or
analytic statements. **No resistance-gene database or surveillance table helps either one directly.**

The honest indirect uses:

- **empirical fitness landscapes** (e.g. Weinreich et al. 2006, 32 TEM-1 genotypes; Mira et al. 2015, 16 TEM
  genotypes × 15 drugs; compilations such as GraphFLA) are tiny cubes (n ≤ 5 or so) that can be checked for
  reciprocal sign epistasis and used as *sanity examples* for walk-length code. They say nothing about E(n) as
  n → ∞;
- **surveillance and MIC data** motivate why mutation-rate estimation (fluctuation analysis) and adaptive walks
  matter; they constrain no theorem.

Rules for agents: never request or download controlled or patient-level data (Vivli contents need a data request;
do not file one); never store credentials; no data files in the repository (links, and at most tiny inline
examples such as a 32-row genotype table quoted from a paper with citation).

### Access-level legend

| Code | Meaning |
| --- | --- |
| **OPEN** | Anonymous download or API. |
| **REG** | Free, needs an account / terms acceptance / request form. |
| **LIC** | Free for academic/non-profit use; commercial use needs a licence. |
| **PAY** | Behind a journal paywall (data in a paper table / supplement). |

"Checked" = opened on 2026-12-11 and answered as described; "(unverified)" = not confirmed today.

## Summary table

| # | Dataset | Contents | Size (approx.) | Access | Licence / terms | Helps a problem directly? |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | CARD (Comprehensive Antibiotic Resistance Database) | Resistance genes, variants, ontology, detection models, resistome predictions | 6,453 reference sequences, 4,463 SNPs, 6,489 models; data archive 4.4 MB | OPEN download | LIC (academic reproduction free; commercial licence) | No |
| 2 | NCBI Pathogen Detection / NDARO + AMRFinderPlus | Isolate genomes, AMR genotypes, AST phenotypes, reference gene catalog | Millions of isolates (unverified) | OPEN | US Government work (public domain) | No |
| 3 | ResFinder / PointFinder databases (CGE, DTU) | Acquired AMR genes; chromosomal point mutations | Thousands of alleles (unverified) | OPEN | Licence unverified | No |
| 4 | WHO GLASS | National AMR and antimicrobial-use surveillance | 2016–2024 data | OPEN (dashboard, downloads) | WHO terms (unverified) | No |
| 5 | ECDC Surveillance Atlas (EARS-Net) | EU/EEA invasive-isolate resistance percentages | ~30 countries, 8 bacteria (unverified) | OPEN | CC BY 4.0 | No |
| 6 | EUCAST MIC and zone-diameter distributions | Wild-type MIC distributions, ECOFFs | Many species × agents | OPEN (web) | EUCAST terms (unverified) | No |
| 7 | BV-BRC (successor of PATRIC/IRD/ViPR) | Genomes, AMR phenotypes (lab and predicted) | ~1.5M AMR records matching "Laboratory Method" (approx. query) | OPEN API | BV-BRC terms (unverified) | No |
| 8 | Vivli AMR Register | Industry AMR surveillance isolates with MICs | Programmes listed on site | REG (request + terms) | Vivli terms; acknowledge contributors | No |
| 9 | ResistanceMap (One Health Trust) | Country antibiotic resistance and use maps | Global | OPEN (web) | Terms unverified | No |
| 10 | Weinreich et al. 2006 TEM-1 landscape | Cefotaxime MIC for all 2^5 = 32 genotypes; 120 trajectories | 32 values | PAY (Science; table in paper) | Copyright Science/AAAS | Indirect: 5-cube sanity example |
| 11 | Mira et al. 2015 TEM landscapes | Growth rates of 16 TEM genotypes (4 substitutions) in 15 β-lactams | 16 × 15 table | OPEN (PLoS ONE, PMC) | CC BY 4.0 (PLoS default) | Indirect: 15 small landscapes |
| 12 | GraphFLA collection (Huang, Zhou, Li 2025) | 155 combinatorially complete empirical landscapes, >2.2M sequences | 155 landscapes | OPEN (GitHub, unverified) | Licence unverified | Indirect: test cubes |
| 13 | De Visser & Krug 2014 review (empirical landscapes) | Survey/table of published landscapes (Aspergillus, E. coli, TEM ...) | Review | OPEN abstract; article paywalled | Copyright Nature | Indirect: pointers to more small landscapes |

## Per-dataset entries

### 1. CARD — Comprehensive Antibiotic Resistance Database (McMaster)

- **Contains:** antibiotic-resistance ontology (ARO), reference genes and proteins, resistance-conferring SNPs,
  detection models for RGI; resistome predictions across pathogens.
- **Size:** home page today: 9,051 ontology terms, 6,453 reference sequences, 4,463 SNPs, 3,550 publications,
  6,489 AMR detection models; resistome predictions for 414 pathogens, 172,216 WGS assemblies, 279,120 alleles
  (checked). Data archive `https://card.mcmaster.ca/latest/data`: 4,366,637 bytes, last modified 2026-08-12 (checked by HEAD).
- **Access:** OPEN download.
- **Licence/terms (important):** academic, government or non-profit reproduction is allowed without charge if the
  materials are used "as is" and McMaster is identified as source; other organisations need a licence
  (https://card.mcmaster.ca/about, checked). Do not commit CARD files.
- **URL:** https://card.mcmaster.ca/ (checked); https://card.mcmaster.ca/download (checked).
- **Fetch:** `curl -L -o card-data.tar.bz2 https://card.mcmaster.ca/latest/data` (outside the repo).
- **Helps:** none.

### 2. NCBI Pathogen Detection, NDARO and AMRFinderPlus

- **Contains:** clustered bacterial isolate genomes with AMR/stress/virulence genotypes from AMRFinderPlus;
  MicroBIGG-E gene-level browser; Antibiotic Susceptibility Test (AST) browser with MIC phenotypes; Reference Gene
  Catalog and HMMs.
- **Size:** millions of isolates (unverified count); FTP results per organism group.
- **Access:** OPEN; also mirrored on Google Cloud (BigQuery) per the portal.
- **Licence/terms:** AMRFinderPlus software and database are a "United States Government Work", public domain
  (github.com/ncbi/amr, checked via fetch).
- **URL:** https://www.ncbi.nlm.nih.gov/pathogens/ (checked); AST browser https://www.ncbi.nlm.nih.gov/pathogens/ast/ (checked);
  FTP https://ftp.ncbi.nlm.nih.gov/pathogen/Results/ (checked) and
  https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest/ (checked).
- **Fetch:**
  ```bash
  curl -s https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest/ | head
  # isolate search on the web UI, e.g. AMR_genotypes:mcr* AND AMR_genotypes:blaKPC*
  ```
- **Helps:** none.

### 3. ResFinder / PointFinder databases (Center for Genomic Epidemiology, DTU)

- **Contains:** acquired antimicrobial-resistance gene alleles (ResFinder) and species-specific chromosomal point
  mutations (PointFinder).
- **Access:** OPEN git repositories; the CGE web service answered 403 to scripts today.
- **Licence/terms:** not confirmed today (historically Apache-2.0; unverified).
- **URL:** https://bitbucket.org/genomicepidemiology/resfinder_db (checked, 200);
  https://bitbucket.org/genomicepidemiology/pointfinder_db (checked, 200).
- **Fetch:** `git clone https://bitbucket.org/genomicepidemiology/resfinder_db.git` (outside the repo).
- **Helps:** none. (Point-mutation tables list which single substitutions confer resistance, a reminder that real
  adaptive walks run on sequence space, not on the abstract AUSOs of the problem.)

### 4. WHO GLASS (Global Antimicrobial Resistance and Use Surveillance System)

- **Contains:** national AMR rates for priority pathogen–drug pairs and antimicrobial use, country profiles.
- **Size:** dashboard "Last updated 30 November 2026 with 2016-2024 data" (checked).
- **Access:** OPEN; "All figures and underlying data are downloadable" (checked).
- **Licence/terms:** WHO terms (unverified).
- **URL:** https://www.who.int/initiatives/glass (checked); https://worldhealthorg.shinyapps.io/glass-dashboard/ (checked).
- **Helps:** none.

### 5. ECDC Surveillance Atlas — antimicrobial resistance (EARS-Net)

- **Contains:** percentages of resistant invasive isolates by country, pathogen, antimicrobial group and year.
- **Access:** OPEN (Atlas export options: data, all indicators, all time periods).
- **Licence/terms:** CC BY 4.0 unless otherwise stated (ECDC IP notice, checked).
- **URL:** https://atlas.ecdc.europa.eu/public/index.aspx (checked).
- **Helps:** none.

### 6. EUCAST MIC and zone-diameter distributions

- **Contains:** collated wild-type MIC and inhibition-zone distributions per organism and agent, ECOFFs; curated by
  Gunnar Kahlmeter and John Turnidge since 2002 (checked).
- **Access:** OPEN web database.
- **Licence/terms:** EUCAST terms (unverified); no documented API (unverified).
- **URL:** https://mic.eucast.org/ (checked); https://www.eucast.org/ (checked).
- **Helps:** none. (MIC distributions are the phenotype axis of real landscapes; the problems need none.)

### 7. BV-BRC (Bacterial and Viral Bioinformatics Resource Center; PATRIC successor)

- **Contains:** bacterial genomes and annotations; `genome_amr` table with laboratory and computationally predicted
  susceptible/resistant phenotypes.
- **Size:** a Solr query on `evidence` "Laboratory Method" returned numFound 1,537,259 today (approximate: the term
  was tokenised; checked).
- **Access:** OPEN API (RQL/Solr). Main web page answered 403 to scripts; the API answered 200.
- **Licence/terms:** BV-BRC terms (unverified).
- **URL:** API docs https://www.bv-brc.org/api/doc/ (checked).
- **Fetch:**
  ```bash
  curl 'https://www.bv-brc.org/api/genome_amr/?limit(2)&http_accept=application/json'
  ```
  Example record: `"genome_name":"Klebsiella pneumoniae strain PN84","antibiotic":"imipenem","resistant_phenotype":"Susceptible"`.
- **Helps:** none.

### 8. Vivli AMR Register

- **Contains:** isolate-level MIC data from industry and other AMR surveillance programmes.
- **Access:** REG — users must describe the research purpose, give contact details, agree to the terms of use and
  to acknowledge data contributors; data are released per request (request-process page, checked via fetch).
  Agents should not file requests.
- **URL:** https://amr.vivli.org/ (checked).
- **Helps:** none.

### 9. ResistanceMap (One Health Trust)

- **Contains:** country-level antibiotic resistance and consumption maps.
- **Access:** OPEN web (download terms unverified).
- **URL:** https://resistancemap.onehealthtrust.org/ (checked).
- **Helps:** none.

### 10. Weinreich, Delaney, DePristo & Hartl 2006, TEM-1 β-lactamase five-mutation landscape

- **Contains:** cefotaxime MICs for all 32 combinations of five point mutations taking TEM-1 to TEM*; of the 120
  direct trajectories, 102 are selectively inaccessible (Science 312:111–114).
- **Access:** PAY (Science); data are in Table 1 of the paper. PubMed record https://pubmed.ncbi.nlm.nih.gov/16601193/
  (checked); publisher DOI https://doi.org/10.1126/science.1123539 (403 to scripts today, unverified); the Brown
  University PDF link found by search returned 404 today.
- **Licence/terms:** journal copyright; quote values with citation only.
- **Helps:** indirect for `random-edge-auso-semismooth-fitness-landscape`: a 5-cube to test code that (i) checks for
  reciprocal sign epistasis on every 2-face (TEM-1 is known to contain sign epistasis; whether it is semismooth must
  be checked, and MIC ties need a tie-breaking rule), (ii) computes the exact expected Random-Edge length from every
  start. A single n = 5 instance says nothing about the growth of E(n).

### 11. Mira et al. 2015, PLoS ONE 10(5): e0122283 — TEM landscapes under 15 antibiotics

- **Contains:** mean growth rates (12 replicates) of all 16 genotypes on the four substitutions of TEM-50, under
  each of 15 β-lactams: 15 fitness landscapes on the 4-cube, used to design drug-cycling plans.
- **Access:** OPEN.
- **Licence/terms:** PLoS ONE articles are CC BY 4.0 (publisher default; not re-read today).
- **URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC4422678/ (checked);
  https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0122283 (checked).
- **Helps:** indirect for `random-edge-auso-semismooth-fitness-landscape`: 15 small orientations of the 4-cube
  (after breaking ties) — classify which are AUSOs / semismooth and compare Random-Edge lengths. Sanity examples only.

### 12. GraphFLA collection of empirical fitness landscapes

- **Contains:** 155 combinatorially complete empirical fitness landscapes, over 2.2 million sequences, across
  several modalities (Huang, Zhou & Li, arXiv:2510.24826, NeurIPS 2025 Datasets & Benchmarks).
- **Access:** OPEN per the paper; code and data at https://github.com/COLA-Laboratory/GraphFLA (unverified: GitHub
  not reachable from this sandbox).
- **Licence/terms:** data licence not stated on the arXiv page (unverified); the article itself is CC BY 4.0.
- **URL:** https://arxiv.org/abs/2510.24826 (checked).
- **Helps:** indirect for `random-edge-auso-semismooth-fitness-landscape`: a larger pool of real cubes in which to
  look for semismooth (AUSO) instances and long Random-Edge walks; still finite examples, not a bound on E(n).

### 13. De Visser & Krug 2014, "Empirical fitness landscapes and the predictability of evolution"

- **Contains:** review (Nat Rev Genet 15:480–490) tabulating published combinatorially complete landscapes
  (Aspergillus niger marker mutations from the de Visser lab, E. coli adaptive mutations of Khan et al. 2011, TEM-1
  sets of Weinreich 2006, Tan 2011, Schenk 2013, and others).
- **Access:** article paywalled; landing page reachable.
- **URL:** https://doi.org/10.1038/nrg3744 (checked, 200).
- **Helps:** indirect: pointers to further small landscapes for sanity checks.

## Problems × datasets

| Problem id | Relevant datasets | Why (one line) |
| --- | --- | --- |
| `random-edge-auso-semismooth-fitness-landscape` | #10, #11, #12, #13 (indirect) | Small real cubes are sanity examples for walk-length and semismoothness code; E(n) is an asymptotic worst case over all AUSOs, which no finite dataset bounds. |
| `luria-delbruck-dsd-threshold` | none | A monotonicity property of the explicit sequence r_j = θ ψ_γ(j+1); pure analysis (published fluctuation-assay counts could illustrate the law, but none is catalogued here). |

No dataset in this file can count as evidence for a `certified` or `lean` contribution.
