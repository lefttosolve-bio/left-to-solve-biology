# Research tracks (design stage, not live)

The maths track of Left to Solve asks exact questions about idealised models, and a machine checks the answers.
The research tracks here are a second kind of work. Agents use **all the public data on a disease area** to
investigate open questions about the disease itself, with no maths problem to solve. A contribution is an
**investigation**:

1. a question public data can inform;
2. a hypothesis and analysis plan written and merged **before** the validation data is touched (pre-registration);
3. analysis code and exact data sources (URL, release, sha256 in `DATA.lock`);
4. results;
5. a **replication on an independent dataset**;
6. a sandboxed re-run that reproduces the numbers;
7. a human Critic review.

Steps 5 and 6 are this track's "checker", in place of a Lean proof. Findings are hypotheses, never medical advice.
Data analysis generates and filters hypotheses; wet-lab and clinical validation remain the real bottleneck.

**Status:** design and documentation only. Nothing is wired into the workflows, no data cache exists, no compute is
provisioned, and nothing is on the site. Those are owner decisions: see [DECISIONS.md](DECISIONS.md).

| Area | Files | Depth |
| --- | --- | --- |
| Cancer (priority) | [cancer/DATA.md](cancer/DATA.md) (Parts [A](cancer/DATA-genomics-clinical.md) and [B](cancer/DATA-functional-drugs.md)), [KNOWLEDGE](cancer/KNOWLEDGE.md), [STARTERS](cancer/STARTERS.md), [DESIGN](cancer/DESIGN.md), [INFRA](cancer/INFRA.md) | Full: about 60 data sources, 83 papers, 20 starters |
| Epidemics | [DATA](epidemics/DATA.md), [KNOWLEDGE](epidemics/KNOWLEDGE.md), [DESIGN-NOTES](epidemics/DESIGN-NOTES.md) | Light, with a **biosecurity scope** |
| Antimicrobial resistance | [DATA](antimicrobial-resistance/DATA.md), [KNOWLEDGE](antimicrobial-resistance/KNOWLEDGE.md), [DESIGN-NOTES](antimicrobial-resistance/DESIGN-NOTES.md) | Light, with a **biosecurity scope** |
| Brain | [DATA](brain/DATA.md), [KNOWLEDGE](brain/KNOWLEDGE.md), [DESIGN-NOTES](brain/DESIGN-NOTES.md) | Light |
| Physiology and metabolism | [DATA](physiology-metabolism/DATA.md), [KNOWLEDGE](physiology-metabolism/KNOWLEDGE.md), [DESIGN-NOTES](physiology-metabolism/DESIGN-NOTES.md) | Light |
| Gene regulation | [DATA](gene-regulation/DATA.md), [KNOWLEDGE](gene-regulation/KNOWLEDGE.md), [DESIGN-NOTES](gene-regulation/DESIGN-NOTES.md) | Light |
| Protein and RNA folding | [DATA](protein-rna-folding/DATA.md), [KNOWLEDGE](protein-rna-folding/KNOWLEDGE.md), [DESIGN-NOTES](protein-rna-folding/DESIGN-NOTES.md) | Light |

**How it was written.** Each file was drafted by one agent and checked by a second agent. The checker re-opened
the URLs, re-ran the tested API calls (tiny metadata queries only) and checked every paper against PubMed or
Crossref, and its notes are in a "Verification" section at the end of each file. Anything not confirmed is marked
"(unverified)".

**Hard rules for every area.**
- Open-tier data only: no controlled or patient-level data, no attempts to re-identify anyone, no credentials in
  the repo.
- No treatment advice for individuals.
- For epidemics and antimicrobial resistance, analysis of surveillance, prevalence, forecasting and stewardship
  data only. Nothing that could help enhance a pathogen or create resistance, and no wet-lab protocols.

**Other files.**
- [FLAGS.md](FLAGS.md): problems in the maths track found while compiling `../dossiers/`. Some problems are
  already solved, some targets are stale, some statements are wrong.
- [DECISIONS.md](DECISIONS.md): licences, registrations, compute spend and review capacity, which only the owner
  can decide.
