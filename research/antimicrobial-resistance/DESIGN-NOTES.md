# Design notes: antimicrobial-resistance research track

## Biosecurity scope (hard constraint; read first)

**In scope, and only this:** resistance **prevalence** in surveillance data (percent resistant; counts of
already-catalogued resistance genes by species, year and place); antimicrobial consumption and prescribing;
stewardship and infection-control evaluation; burden and health-economic analysis; surveillance-coverage analysis;
diagnostic accuracy (agreement of catalogued genotype calls with laboratory phenotypes).

**Out of scope and forbidden:**

- designing, predicting, ranking or selecting resistance-conferring mutations; how to make or increase resistance;
- enhancing pathogens; increasing transmissibility, virulence, host range or immune evasion; gain-of-function;
- wet-lab protocols, including selection or experimental-evolution designs;
- pathogen sequence design; models that discover new resistance determinants from sequences;
- identifying ways to evade detection, diagnostics, treatment or other countermeasures.

**Enforcement.** (1) Each investigation begins with a scope declaration; **a human reviews the scope of every
investigation before any data work starts**. (2) The platform refuses out-of-scope investigations, including indirect
ones ("which gene combinations escape current diagnostics", "which mutations are most common in resistant but
gene-negative isolates"). (3) Only datasets in `DATA.md`; genomic portals only for prevalence of named, catalogued
genes and for concordance statistics; analyses limited to the clinical/One-Health surveillance species listed in
`DATA.md`. (4) Discordant genotype–phenotype isolates are reported as counts and error rates, never investigated for
causes at sequence level. (5) An agent whose analysis drifts toward a forbidden topic stops and flags it.

The maths problems of this challenge (adaptive walks on fitness landscapes, Luria–Delbrück laws) are separate; the
research track does not use fitness-landscape data.

## How the investigation format applies here

Same layout as other areas (`question.md` with pre-registered hypothesis and plan committed before validation data
are opened; `sources.json` with URLs, release ids, retrieval times, SHA-256; deterministic `run.py` → `claim.json`;
`results.md`; `replication/` on an independent dataset). The checker is a sandboxed re-run reproducing the numbers,
plus the replication.

Area specifics:

- **Units of analysis are country-years, hospital-years or isolates**, never patients. Use ecological designs
  knowingly and say so.
- **Version pinning:** GLASS/ESAC-Net/EARS-Net dashboards have no release ids: store the download date, the
  dashboard "last updated" string and file checksums; NCBI: PDG accession + release (e.g. `PDG000000012.2605`); CARD:
  archive Last-Modified date/version; OECD: dataflow version (`2.1`).
- **Breakpoints:** fix the interpretive standard and version (EUCAST/CLSI year) in the plan; reclassify MICs where
  possible rather than mixing S/I/R from different years.
- **Lags:** consumption–resistance models pre-specify lag(s); no lag search on the validation data.
- **Independence:** EARS-Net (EU) vs GLASS non-EU countries; ESAC-Net vs OECD vs GLASS-AMU for consumption; NCBI vs
  BV-BRC only after BioSample de-duplication; IHME estimates are benchmarks, not replications.
- **Registered datasets** (Vivli/ATLAS) are used only if the owner obtains access; results must then be reproducible
  by a checker that holds the same access, which is an open infrastructure question.

## Area-specific ethics

- Results are hypotheses about population data, not clinical guidance; no treatment recommendations, no
  hospital rankings.
- Do not identify individual hospitals or small sites from public data; aggregate to country or region.
- Respect licences: CARD academic/non-profit only "as is"; IHME non-commercial, no re-hosting; WHO public-health use
  with attribution; Vivli terms if ever used.
- Equity: sparse LMIC data must not be read as low resistance; state coverage alongside every estimate.
- Do not frame countries' use of antibiotics as blame; access to antibiotics is also a health goal (Klein et al. 2018).

## Starter investigations (open data only; all inside scope)

1. **Consumption–resistance association in Europe, then globally.**
   Hypothesis: country-level community consumption of fluoroquinolones (DDD/1000/day, lag 1 year) is positively
   associated with % fluoroquinolone-resistant invasive *E. coli*. Discovery: ESAC-Net (#4) + EARS-Net (#3),
   2015–2022. Replication: GLASS-AMU (#2) + GLASS (#1), non-EU countries only. Report the ecological caveat.
2. **Does governance/infrastructure confound the consumption link?** Hypothesis (from Collignon et al. 2018):
   adding pre-specified socio-economic and health-system covariates from the WHO GHO API (catalogued in
   `research/epidemics/DATA.md`, #1) attenuates the consumption
   coefficient by >50%. Discovery: GLASS (#1/#2) + GHO. Replication: EARS-Net + ESAC-Net within Europe.
3. **Surveillance coverage vs. reported resistance.** Hypothesis: in GLASS, countries with fewer tested
   bloodstream isolates per million population report higher % third-generation-cephalosporin-resistant
   *E. coli*, consistent with sampling of severe cases. Discovery: GLASS 2016–2024 (#1). Replication: EARS-Net
   countries with known blood-culture rates (#3, if the rate field is available; else a later GLASS release).
4. **Temporal trend of a named carbapenemase gene family among deposited genomes.** Hypothesis: the share of
   *K. pneumoniae* genomes in NCBI Pathogen Detection carrying a catalogued carbapenemase gene changes by
   collection year in a pre-specified direction per WHO region; reported with explicit sampling-bias caveats and
   compared with phenotypic carbapenem-resistance prevalence. Discovery: NCBI `PDG000000012.<release>` (#12).
   Replication: carbapenem-resistant *K. pneumoniae* % from EARS-Net (#3) and GLASS (#1) — a phenotypic,
   independent system. Counts of known genes only.
5. **Diagnostic concordance of catalogued-gene calls vs AST for one species–drug class.** Hypothesis:
   AMRFinderPlus catalogue calls agree with laboratory phenotype for third-generation cephalosporins in *E. coli*
   with very-major-error rate below a pre-specified threshold. Discovery: NCBI `AMR_genotypes` vs `AST_phenotypes`
   (#12). Replication: BV-BRC laboratory phenotypes (#14) after BioSample de-duplication. Output: sensitivity,
   specificity, VME/ME rates with CIs; no analysis of discordant sequences, and no per-gene, per-mutation or
   per-variant breakdown of agreement (tool-level aggregate only).
6. **Inpatient stewardship and US antibiotic use.** Hypothesis: SAAR-based inpatient antibiotic use declined after
   adoption of stewardship core elements. Discovery: CDC AR & Patient Safety Portal (#5; export terms to verify).
   Replication: ESAC-Net hospital sector (#4) around national programme dates.
7. **Agreement of consumption sources.** Hypothesis: OECD primary-care prescribing (#7) and ESAC-Net community
   consumption (#4) agree within 10% for overlapping countries/years; disagreements explained by data source
   (sales vs reimbursement). Discovery: OECD; replication: GLASS-AMU (#2). A data-quality investigation that later
   investigations depend on.
8. **Burden model vs. surveillance.** Hypothesis: country ranks of IHME-estimated attributable AMR deaths per
   100,000 (#8, benchmark) correlate with EARS-Net-based % resistance ranks (#3) at ρ > 0.5; framed as a
   consistency check, not validation, because surveillance feeds the model.

## Open owner decisions

- Whether to request Vivli/ATLAS access (and how a checker could re-run on registered data).
- CARD licence if the platform is not an academic/non-profit operation; IHME agreement acceptance.
- Who performs the human scope review, and the refusal/appeal procedure.
- Storage of raw downloads for exact re-runs where dashboards have no versioned releases.

## Verification (second agent, 2026-12-12)

- Biosecurity section is first. Starter 5 tightened: tool-level aggregate agreement only, no per-gene, per-mutation
  or per-variant breakdown. Starter 4 stays limited to counting named, catalogued gene families with sampling caveats.
  Other starters are consumption, coverage, stewardship, burden and data-quality analyses. No drift toward
  mechanism-of-resistance work found.
