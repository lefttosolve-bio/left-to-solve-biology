# Research knowledge: antimicrobial resistance

Open questions where analysis of public, aggregated data helps. Papers checked today (2026-12-11) against Crossref
and PubMed; takeaways paraphrase the abstracts. Dataset numbers refer to [`DATA.md`](DATA.md). Scope: prevalence,
consumption, stewardship, burden, economics, surveillance coverage, diagnostic concordance only — never resistance
mechanisms or mutations (see the biosecurity section of `DATA.md`).

## Q1. How large is the burden of AMR, and how robust are the estimates?

Global estimates rest on modelling with sparse data in many regions. Open: sensitivity of "attributable" vs
"associated" deaths to counterfactual choices; agreement between independent regional estimates and global models.

- Antimicrobial Resistance Collaborators (first author Murray CJL), "Global burden of bacterial antimicrobial
  resistance in 2019: a systematic analysis", Lancet 2022, https://doi.org/10.1016/S0140-6736(21)02724-0,
  PMID 35065702. 4.95 million deaths associated with and 1.27 million attributable to bacterial AMR in 2019; six
  pathogens dominated; serious data gaps in low-income settings.
- GBD 2021 Antimicrobial Resistance Collaborators (first author Naghavi M), "Global burden of bacterial
  antimicrobial resistance 1990–2021: a systematic analysis with forecasts to 2050", Lancet 2024,
  https://doi.org/10.1016/S0140-6736(24)01867-1, PMID 39299261. 4.71 million associated and 1.14 million attributable
  deaths in 2021; AMR deaths fell >50% in under-5s and rose >80% in people aged 70+ since 1990; MRSA rose most.
- Cassini A et al., "Attributable deaths and disability-adjusted life-years caused by infections with
  antibiotic-resistant bacteria in the EU and the European Economic Area in 2015: a population-level modelling analysis", Lancet Infect Dis 2019,
  https://doi.org/10.1016/S1473-3099(18)30605-4, PMID 30409683. From EARS-Net data: ~671,689 infections, 33,110
  attributable deaths and 874,541 DALYs in 2015; burden highest in infants and ≥65, and in Italy and Greece.

**Datasets:** #8 IHME/GRAM (benchmark), #3 EARS-Net, #1 GLASS.
**Pitfalls:** model outputs are not data; comparing a model with its own inputs is circular; "associated" vs
"attributable" differ by a factor ~4.

## Q2. Does antibiotic consumption explain resistance across places and time?

- Goossens H et al., "Outpatient antibiotic use in Europe and association with resistance: a cross-national
  database study", Lancet 2005, https://doi.org/10.1016/S0140-6736(05)17907-0, PMID 15708101. Primary-care use ranged
  from 32.2 (France) to 10.0 (Netherlands) DDD/1000/day; higher resistance in higher-consuming countries.
- Bell BG et al., "A systematic review and meta-analysis of the effects of antibiotic consumption on antibiotic
  resistance", BMC Infect Dis 2014, https://doi.org/10.1186/1471-2334-14-13, PMID 24405683. Consumption is associated
  with resistance at individual and community/country levels; stronger link in southern Europe.
- Collignon P et al., "Anthropological and socioeconomic factors contributing to global antimicrobial resistance: a
  univariate and multivariable analysis", Lancet Planet Health 2018, https://doi.org/10.1016/S2542-5196(18)30186-4,
  PMID 30177008. In multivariable analysis of 73 countries, infrastructure and governance, not consumption, were
  associated with resistance indices — "contagion" argued as dominant.
- Olesen SW et al., "The distribution of antibiotic use and its association with antibiotic resistance", eLife 2018,
  https://doi.org/10.7554/eLife.39435, PMID 30560781. Across US states and 72 pathogen–drug pairs, extensive
  (broadly distributed) use was more strongly associated with resistance than intensive repeated use.

**Datasets:** #4 ESAC-Net + #3 EARS-Net (D, Europe); #2 GLASS-AMU + #1 GLASS (R, global); #7 OECD (R consumption).
**Pitfalls:** ecological fallacy (country associations ≠ patient risk); lags (resistance responds over years);
confounding by sanitation, income, governance (Collignon); outpatient vs hospital sectors; DDD is a volume, not a
number of patients; resistance measured on invasive isolates only.

## Q3. What do stewardship programmes achieve, and how should they be evaluated?

- Baur D et al., "Effect of antibiotic stewardship on the incidence of infection and colonisation with
  antibiotic-resistant bacteria and Clostridium difficile infection: a systematic review and meta-analysis", Lancet
  Infect Dis 2017, https://doi.org/10.1016/S1473-3099(17)30325-0, PMID 28629876. 32 studies: reductions of 51% (MDR
  Gram-negatives), 48% (ESBL), 37% (MRSA), 32% (C. difficile); larger with infection control, especially hand hygiene.
- Davey P et al., "Interventions to improve antibiotic prescribing practices for hospital inpatients", Cochrane
  Database Syst Rev 2017, https://doi.org/10.1002/14651858.CD003543.pub4, PMID 28178770. 221 studies; policy-compliant
  treatment rose from 43% to 58% and treatment duration fell by 1.95 days, safely.

**Datasets:** #5 CDC portal (inpatient SAAR, stewardship core elements), #4 ESAC-Net hospital sector, national
programme dates as interventions (to be sourced per investigation).
**Pitfalls:** before–after designs without controls; secular trends; regression to the mean when programmes start
in high-use hospitals; publication bias in single-centre studies.

## Q4. Where are the surveillance gaps, especially in low- and middle-income countries?

- Seale AC et al., "Supporting surveillance capacity for antimicrobial resistance: Laboratory capacity strengthening
  for drug resistant infections in low and middle income countries", Wellcome Open Res 2017,
  https://doi.org/10.12688/wellcomeopenres.12523.1, PMID 29181453. Where health systems are weaker, capacity may
  allow only 1–2 sentinel sites; prioritising core functions such as automated blood culture reduces cost per site.
- Hopkins J et al., "Prospective characterisation of drug-resistant bloodstream infections in Africa and Asia
  (ACORN2): a surveillance network assessment", Lancet Microbe 2026 (PubMed date),
  https://doi.org/10.1016/j.lanmic.2025.101228, PMID 41380701. Linked clinical–laboratory AMR data are collectable in
  LMICs; in-hospital mortality was 13.1% with target-organism bloodstream infection vs 6.2% with negative cultures.
- Hendriksen RS et al., "Global monitoring of antimicrobial resistance based on metagenomics analyses of urban
  sewage", Nat Commun 2019, https://doi.org/10.1038/s41467-019-08853-3, PMID 30850636. Sewage from 79 sites in 60
  countries showed regional differences in known-gene abundance, mostly explained by socio-economic/health factors
  rather than antimicrobial use; proposed as ethically acceptable population-level surveillance.
- Klein EY et al., "Global increase and geographic convergence in antibiotic consumption between 2000 and 2015",
  PNAS 2018, https://doi.org/10.1073/pnas.1717295115, PMID 29581252. LMIC consumption is converging toward HIC rates;
  2030 projections up to 200% above the 42 billion DDDs of 2015 without policy change.

**Datasets:** #1–2 GLASS (participation and coverage fields), #6 ResistanceMap (historical), #12 NCBI deposits by
country (as a measure of *sequencing* coverage, not prevalence).
**Pitfalls:** absence of data ≠ absence of resistance; few sites per country; blood-culture use differs by orders of
magnitude, which inflates % resistant where only severe cases are cultured.

## Q5. How well do genotype-based calls agree with phenotypic susceptibility (clinical diagnostics)?

Framed strictly as diagnostic accuracy of *existing* catalogues and tools against laboratory phenotypes.

- Feldgarden M et al., "Validating the AMRFinder Tool and Resistance Gene Database by Using Antimicrobial Resistance
  Genotype-Phenotype Correlations in a Collection of Isolates", Antimicrob Agents Chemother 2019,
  https://doi.org/10.1128/AAC.00483-19, PMID 31427293. On 6,242 NARMS isolates (mostly Salmonella), 98.4% of 87,679
  susceptibility tests were consistent with predictions; 8.8% of gene symbols differed from a 2017 ResFinder.
- Ellington MJ et al., "The role of whole genome sequencing in antimicrobial susceptibility testing of bacteria:
  report from the EUCAST Subcommittee", Clin Microbiol Infect 2017, https://doi.org/10.1016/j.cmi.2016.11.012,
  PMID 27890457. For most species there was insufficient evidence to guide clinical decisions with WGS-inferred AST;
  cost, speed and dependence on prior culture were the main limits.

**Datasets:** #12 NCBI (`AMR_genotypes` vs `AST_phenotypes`, D), #14 BV-BRC (R, deduplicated), #11 EUCAST as
breakpoint/ECOFF reference.
**Pitfalls:** breakpoint changes over time (CLSI vs EUCAST, revisions) reclassify phenotypes; isolates are not a
random sample; overlap between NCBI and BV-BRC; report very major / major error rates per drug, not one pooled number.
**Scope guard:** report agreement of *catalogued* calls only; discordant isolates are counted, not mined for new
determinants.

## Q6. What is the economic burden of AMR, and why do estimates disagree?

- Naylor NR et al., "Estimating the burden of antimicrobial resistance: a systematic literature review", Antimicrob
  Resist Infect Control 2018, https://doi.org/10.1186/s13756-018-0336-y, PMID 29713465. 214 studies, 64% single-centre;
  economic burden ranged from $21,832 per case to over $3 trillion GDP loss; variability driven by method and
  perspective.
- OECD, "Stemming the Superbug Tide: Just A Few Dollars More", OECD Health Policy Studies 2018,
  https://doi.org/10.1787/9789264307599-en (title verified via Crossref; content not re-read today — cite only after
  reading).

**Datasets:** #8 burden estimates, #7 OECD, #3 EARS-Net incidence.
**Pitfalls:** attributable cost vs. cost of infection; counterfactual (susceptible infection vs no infection);
currency/year adjustment; double counting with burden models.

## Cross-cutting pitfalls

- **Reporting artefacts:** laboratory-based surveillance changes with testing practice, breakpoints (EUCAST/CLSI
  revisions), automated-system rules, de-duplication (first isolate per patient), and country enrolment in GLASS.
- **Ecological fallacy:** country/state associations between use and resistance do not establish patient-level effects.
- **Selection:** sequenced genomes and industry surveillance (ATLAS) are not population samples.
- **Non-independence:** GLASS includes EU countries also in EARS-Net; IHME used surveillance inputs; NCBI and BV-BRC
  share genomes.

## Verification (second agent, 2026-12-12)

- All 17 papers + the OECD report re-checked: DOIs resolve on Crossref with matching title, first author, venue,
  year; PMIDs (incl. 35065702, 27890457) carry the same DOIs on PubMed. Takeaways re-read against abstracts
  (4.95/1.27 M, 4.71/1.14 M, Cassini 671,689 / 33,110 / 874,541, Collignon consumption n.s. in multivariable model,
  Baur 51/48/37/32%, Davey 43→58%, ACORN2 13.1% vs 6.2%, Feldgarden 6,242 isolates / 98.4% / 8.8%) — all consistent.
- Scope check: Q5 is diagnostic accuracy of existing catalogues only; no mechanism or mutation content. No change.
