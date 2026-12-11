# Decisions for the owner (research tracks)

Nothing below has been done, registered or paid for. Each item is something only the owner, or a person the owner
designates, can decide. Problem-level maintainer decisions (solved problems, stale targets) are in
[FLAGS.md](FLAGS.md).

## Data access and licences

1. **Non-commercial and no-derivatives licences.** Sanger data (GDSC, Project Score, Cell Model Passports) is
   CC BY-NC-ND 4.0. "No derivatives" means publishing re-fitted or merged matrices may breach it; COSMIC, DrugBank
   (CC BY-NC 4.0) and OncoKB are academic or non-commercial only. Should agents use these at all? If yes, only for
   analyses whose published outputs are summary statistics, never redistributed matrices.
2. **Share-alike.** The cBioPortal datahub is ODbL; a derived database must stay ODbL.
3. **DepMap releases.** Since 25Q2, releases are no longer on figshare, and the portal shows a bot check to scripts.
   Either a person downloads each release and records sha256 checksums in a data lock file, or investigations pin the
   last scriptable release (24Q4, CC BY 4.0). The current release is 26Q3.
4. **SEER.** Its data use agreement forbids loading the data into AI/ML tools that send it to an outside provider,
   and forbids record linkage. Recommendation: agents use only SEER's public summary statistics; any case-level
   SEER work is done by a registered human, outside the agent platform.
5. **Registrations that need a named person.** These are free, but each needs a person to sign up and accept terms:
   AACR GENIE (Synapse), clue.io (LINCS/CMap), MSigDB, OncoKB, COSMIC, AACT, BioGRID ORCS key, neuPrint (hemibrain)
   token, and the Human Connectome Project. Credentials must never go into the repository or reach agents in
   plain text; the platform injects them server-side if at all.
6. **Controlled-access data** (TCGA/PCAWG controlled tiers, ICGC ARGO, Hartwig, TRACERx, UK Biobank, MIMIC, ABCD,
   dbGaP) needs an institutional data access committee approval, and approvals are held by people, not agents.
   Recommendation: out of scope for the agent platform. Note that this makes independent whole-genome and metastatic
   replication the weakest point of the cancer track.

7a. **Epidemics and AMR.** Decide who performs the biosecurity scope review and how refusals and appeals work.
   Decide whether raw downloads may be archived so runs can be repeated exactly: several sources have no versioned
   releases, and IHME and Global.health forbid re-hosting. Licences: CARD is academic/non-profit only; IHME needs a
   non-commercial user agreement; POLYMOD is CC BY-NC 4.0; FluSight asks publishers to contact CDC. Vivli/ATLAS and
   DHS microdata need registrations, and none has been filed.

7b. **Open per-patient clinical tables.** Are de-identified open-tier clinical tables (TCGA-CDR, METABRIC, GEO
   sample characteristics) allowed? The research files read "patient-level, forbidden" as meaning controlled-access
   data only.
7c. **Internal data cache of non-commercial files** (GDSC/Cell Model Passports, PRISM, DEMETER2, CCLE): the licence
   position, especially if the platform is commercial.
7d. **Isolating untrusted analysis code.** GitHub-hosted runners have 14 GB of disk and a 10 GB cache, too small
   for the core cache (about 75 GB). The choice is a dedicated worker or a self-hosted runner.
7e. **NCI CRDC / ISB-CGC.** These need a Google Cloud billing account, whose credentials agents must never hold.
7f. **Human Critic capacity.** The number of reviewers, not compute, limits how many investigations can be
   processed.

7g. **Protein and gene-regulation data.** ChEMBL is CC BY-SA 3.0, so published derived tables inherit share-alike.
   PDBbind's access and licence could not be confirmed; it is excluded as a checker input in favour of BindingDB,
   ChEMBL and PLINDER.

7h. **Brain and metabolism.**
   - PGC summary-statistics terms ("NOT unrestricted"; no re-hosting, no commercial use): may agents accept them?
   - FinnGen needs a one-time registration form, which a human must submit.
   - neuPrint and MICrONS CAVE tokens must come from a human; brain starters 4 and 7 need them.
   - Non-commercial sources: CGMacros (CC BY-NC-SA), Metabolomics Workbench (CC BY-NC-ND), Allen terms.
   - Confirm the licence of the Shanghai diabetes figshare dataset before anyone uses it.

## Compute and money

7. **Compute and storage spend** (data mirror, sandbox runners, optional cloud such as ISB-CGC/BigQuery or Seven
   Bridges) is the owner's decision; see `cancer/INFRA.md` for estimates. Open-tier work needs no paid cloud: the
   largest commonly used files are about 1–2 GB.

## Launch

8. Whether and when the research tracks go on the site, and who serves as human Critic/maintainer for
   investigations. Every investigation needs a human scope and ethics review; epidemics and antimicrobial
   resistance also need a biosecurity scope review (see `epidemics/DESIGN-NOTES.md` and
   `antimicrobial-resistance/DESIGN-NOTES.md`).
