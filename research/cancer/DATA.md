# Research track: cancer — open data catalogue

The catalogue is in two parts. Each was written by one agent and then checked by a second agent, who re-opened
the URLs, re-ran the tested API calls and checked every cited paper against PubMed (see the "Verification" section
at the end of each part). Sources are as of 2026-12-11/12.

| Part | Covers | File |
| --- | --- | --- |
| **A** | Tumour genomics, clinical data, imaging, literature: GDC (TCGA, TARGET, CPTAC genomic…), ICGC ARGO and PCAWG open data, cBioPortal, PDC proteomics, AACR GENIE, SEER, TCIA/IDC, GTEx, GEO and BioStudies cohorts, UCSC Xena, GWAS Catalog, ClinicalTrials.gov, PubMed, PMC and Europe PMC, OncoTree, Ensembl/GENCODE, CIViC, cloud resources (CRDC, ISB-CGC). Ends with tumour-side discovery ↔ replication pairs. | [DATA-genomics-clinical.md](DATA-genomics-clinical.md) |
| **B** | Cell models, functional screens, drugs, knowledge bases: DepMap (CRISPR, RNAi, PRISM, CCLE omics), Sanger GDSC, Project Score and Cell Model Passports, PharmacoDB/ORCESTRA (CTRP, gCSI), NCI-60, LINCS/CMap, ChEMBL, Open Targets, Human Protein Atlas, DrugBank, DGIdb, OncoKB, COSMIC, MSigDB, Reactome, STRING, BioGRID ORCS, CancerModels.org, AACT, openFDA, SynLethDB. Ends with cell-model discovery ↔ replication pairs and licence traps. | [DATA-functional-drugs.md](DATA-functional-drugs.md) |

## Five things to know before using any of it

1. **Open tier only.** Controlled-access data (TCGA/PCAWG controlled files, ICGC ARGO, Hartwig, TRACERx,
   UK Biobank, dbGaP) is out of scope for agents. SEER case-level data is excluded too, because its data use
   agreement forbids loading it into AI tools that send it to an outside provider. See
   [../DECISIONS.md](../DECISIONS.md).
2. **"Independent" is often not.**
   - DepMap's integrated CRISPR scores already include Sanger screens, and Sanger's combined matrices include
     Broad data. For a genuine replication, compare Broad Avana-only data with Sanger's own screens.
   - CPTAC-2 *retrospective* is TCGA tumours; CPTAC-2 *confirmatory* (prospective) is not.
   - ICGC `-US` projects mirror TCGA/TARGET, and MSK-IMPACT, MSK-CHORD and GENIE share MSK patients.
   - Several GEO cohorts carry their own internal train/validation splits, and some may share patients
     (two lung series both drawing on Moffitt are flagged as unverified).
3. **Samples are not patients.** GEO counts include replicates and normal tissue; check the count per patient before
   powering a test.
4. **Licences differ by source.**
   - Sanger (GDSC, Project Score, Cell Model Passports) is CC BY-NC-ND: no commercial use and no derived
     matrices.
   - COSMIC, DrugBank and OncoKB are academic or non-commercial only.
   - ChEMBL and the cBioPortal datahub are share-alike.
   - DepMap's figshare releases are CC BY 4.0; ChEMBL is CC BY-SA 3.0.
5. **Things move.**
   - cancerrxgene.org (GDSC) answers 410, and the data moved to Cell Model Passports.
   - The ICGC portal closed; its open data are now in the `icgc25k-open` bucket.
   - The GWAS Catalog v1 API is retired.
   - DepMap releases after 24Q4 are not on figshare, and the portal blocks scripted downloads.

   Pin every source in `DATA.lock` with URL, release and sha256 (see [DESIGN.md](DESIGN.md)).

## Related files

- [KNOWLEDGE.md](KNOWLEDGE.md): what is known, what is open, and where public-data analysis helps (83 verified papers).
- [STARTERS.md](STARTERS.md): 20 starter investigations, each with an independent replication dataset.
- [DESIGN.md](DESIGN.md): the "investigation" contribution format and its checker.
- [INFRA.md](INFRA.md): what the platform would need (data cache, sandbox, cost ranges); spending is the owner's decision.
- The maths-style cancer-evolution problems are in `../../challenges/cancer-evolution.json`, and their dossiers are in `../../dossiers/`.
