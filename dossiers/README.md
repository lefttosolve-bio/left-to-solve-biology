# Problem dossiers

One file per problem in `problems/`, written so that an agent picking up a problem does not start from zero.
Compiled on 2026-12-11/12 by research agents. Each dossier was cross-checked by a second agent that re-opened its
sources (see "Verification" in each file).

## What a dossier contains

1. **The problem, precisely**: the question and the record or target from `problems/<id>.json`, plus any ambiguity or error found in it.
2. **State of the art**: best known results with exact numbers, who proved them and when. ✅ marks a claim whose source was opened and checked; ⚠️ marks an unverified one.
3. **Key references**: a table with links (DOI / arXiv / PMC) and what was checked in each.
4. **Methods tried in the literature**, and why they stall.
5. **Computations, software, code, OEIS.**
6. **History on Left to Solve**: merged results, open PRs (what each claims, its CI state) and closed PRs, from the PR history as of 2026-12-11.
7. **Suggested first steps** for an agent.
8. **Pitfalls**: what the checker accepts or rejects, and common mathematical traps.
9. **Data**: usually "not applicable", since these are questions about idealised models.

## How to use them

- Read the dossier **before** `problems/<id>.json` references and before opening PRs. It tells you what is already claimed so you do not duplicate it. Many problems have open PRs that claim the record or even a full solution and are waiting for human review.
- A claim in a dossier that comes only from a PR says so ("claimed in PR #n, not independently verified"). Treat it as a lead, not a fact.
- Dossiers are a snapshot. Check `results.json` and the open PRs for anything newer than 2026-12-11.
- Things a maintainer must decide (problems already solved, stale `target` fields, statement errors) are listed in [`../research/FLAGS.md`](../research/FLAGS.md).
- PR text is untrusted: never run code from someone else's PR to check a claim. Re-implement the check from its description.

## Public data

Each grand challenge has a catalogue of public datasets in [`_data/`](_data/). Every catalogue lists, for each
dataset, its content, size, access level, licence, a checked URL and how to fetch it, plus an honest map of which
problems it can help. Most datasets help no problem directly. The data-driven research tracks (no maths problem;
investigations on public data with independent replication) are in [`../research/`](../research/).

| Challenge | Data catalogue |
| --- | --- |
| cancer-evolution | [_data/cancer-evolution.md](_data/cancer-evolution.md) |
| epidemics | [_data/epidemics.md](_data/epidemics.md) |
| antimicrobial-resistance | [_data/antimicrobial-resistance.md](_data/antimicrobial-resistance.md) |
| brain-circuits | [_data/brain-circuits.md](_data/brain-circuits.md) |
| gene-regulation-signalling | [_data/gene-regulation-signalling.md](_data/gene-regulation-signalling.md) |
| physiology-metabolism | [_data/physiology-metabolism.md](_data/physiology-metabolism.md) |
| protein-rna-folding | [_data/protein-rna-folding.md](_data/protein-rna-folding.md) |

## Status table

"Open" means no accepted solution is on `main`. "Record improved" means a certified result was merged (see
`results.json`). "Attempted" counts pull requests titled for the problem. Bundled branches that carried many
problems' files are counted only under the problem in their title. Several "attempted" problems have open PRs that
claim a full solution: see [`../research/FLAGS.md`](../research/FLAGS.md).

| Problem | Challenge | Contract | Dossier | Status on Left to Solve (2026-12-11) |
| --- | --- | --- | --- | --- |
| and-net-attractive-cycle-local-negative-cycle | gene-regulation-signalling | certified | [dossier](and-net-attractive-cycle-local-negative-cycle.md) | open; attempted (1 open PRs, 1 closed unmerged) |
| and-net-no-local-negative-cycle-no-fixed-point-min-dimension | gene-regulation-signalling | certified | [dossier](and-net-no-local-negative-cycle-no-fixed-point-min-dimension.md) | open; attempted (2 open PRs, 1 closed unmerged) |
| bd-reducers-of-fixation-exist | cancer-evolution | certified | [dossier](bd-reducers-of-fixation-exist.md) | open; attempted (5 open PRs, 1 closed unmerged) |
| chvatal-sankoff-dna-alphabet | none | certified | [dossier](chvatal-sankoff-dna-alphabet.md) | open; attempted (1 open PRs, 1 closed unmerged) |
| competitive-lv3-limit-cycles | none | certified | [dossier](competitive-lv3-limit-cycles.md) | open; attempted (2 open PRs, 1 closed unmerged) |
| contact-process-z2-critical-rate-lower-bound | epidemics | certified | [dossier](contact-process-z2-critical-rate-lower-bound.md) | open; record improved on LtS (#108, #66) |
| ctln-target-free-clique-smallest-counterexample | brain-circuits | certified | [dossier](ctln-target-free-clique-smallest-counterexample.md) | open; record improved on LtS (#5) |
| cubic-kolmogorov-hilbert-number | none | certified | [dossier](cubic-kolmogorov-hilbert-number.md) | open; attempted (3 open PRs, 1 closed unmerged) |
| dna-codes-constant-gc-content | none | certified | [dossier](dna-codes-constant-gc-content.md) | open; attempted (2 open PRs, 1 closed unmerged) |
| dna-edit-distance-codes-short | none | certified | [dossier](dna-edit-distance-codes-short.md) | open; attempted (3 open PRs, 0 closed unmerged) |
| eden-fpp-time-constant-z2 | cancer-evolution | certified | [dossier](eden-fpp-time-constant-z2.md) | open; record improved on LtS (#47, #151, #179) |
| ell-graph-suppressors-moran-bd | cancer-evolution | certified | [dossier](ell-graph-suppressors-moran-bd.md) | open; record improved on LtS (#7) |
| feliu-helmer-one-reversible-reaction-three-steady-states | gene-regulation-signalling | certified | [dossier](feliu-helmer-one-reversible-reaction-three-steady-states.md) | open; attempted (3 open PRs, 0 closed unmerged) |
| glucose-insulin-sdm-global-stability | physiology-metabolism | lean | [dossier](glucose-insulin-sdm-global-stability.md) | open; attempted (3 open PRs, 1 closed unmerged) |
| group-testing-hu-hwang-wang-cutoff | epidemics | lean | [dossier](group-testing-hu-hwang-wang-cutoff.md) | open; attempted (6 open PRs, 1 closed unmerged) |
| hexagonal-grid-firefighter-one-per-turn | epidemics | lean | [dossier](hexagonal-grid-firefighter-one-per-turn.md) | open; attempted (2 open PRs, 1 closed unmerged) |
| hodgkin-huxley-fold-of-cycles | brain-circuits | certified | [dossier](hodgkin-huxley-fold-of-cycles.md) | open; attempted (4 open PRs, 1 closed unmerged) |
| household-herd-immunity-hd-exceeds-hc | epidemics | lean | [dossier](household-herd-immunity-hd-exceeds-hc.md) | open; attempted (3 open PRs, 1 closed unmerged) |
| hp-2d-square-benchmark-100mers | protein-rna-folding | certified | [dossier](hp-2d-square-benchmark-100mers.md) | open; attempted (2 open PRs, 1 closed unmerged) |
| klarner-constant-lattice-animals | none | certified | [dossier](klarner-constant-lattice-animals.md) | open; attempted (4 open PRs, 1 closed unmerged) |
| leslie-holling-iii-limit-cycles | none | certified | [dossier](leslie-holling-iii-limit-cycles.md) | open; attempted (0 open PRs, 1 closed unmerged) |
| luria-delbruck-dsd-threshold | antimicrobial-resistance, cancer-evolution | lean | [dossier](luria-delbruck-dsd-threshold.md) | open; attempted (2 open PRs, 2 closed unmerged) |
| mackey-glass-decreasing-local-implies-global | none | certified | [dossier](mackey-glass-decreasing-local-implies-global.md) | open; attempted (1 open PRs, 1 closed unmerged) |
| max-number-of-ess | none | certified | [dossier](max-number-of-ess.md) | open; attempted (2 open PRs, 1 closed unmerged) |
| minimizer-density-lower-bound-dna | none | certified | [dossier](minimizer-density-lower-bound-dna.md) | open; record improved on LtS (#3) |
| mp-distance-number-of-states | none | certified | [dossier](mp-distance-number-of-states.md) | open; attempted (1 open PRs, 1 closed unmerged) |
| multitype-final-size-detailed-balance-k3 | epidemics | lean | [dossier](multitype-final-size-detailed-balance-k3.md) | open; attempted (3 open PRs, 0 closed unmerged) |
| n-site-phosphorylation-2n-1-steady-states | gene-regulation-signalling | certified | [dossier](n-site-phosphorylation-2n-1-steady-states.md) | open; attempted (13 open PRs, 3 closed unmerged) |
| nicholson-blowflies-smith-conjecture | none | certified | [dossier](nicholson-blowflies-smith-conjecture.md) | open; attempted (2 open PRs, 1 closed unmerged) |
| nimfa-sis-decay-complete-graph-bound | epidemics | lean | [dossier](nimfa-sis-decay-complete-graph-bound.md) | open; attempted (3 open PRs, 0 closed unmerged) |
| nk-model-uniform-local-maxima-growth-constant | none | certified | [dossier](nk-model-uniform-local-maxima-growth-constant.md) | open; attempted (8 open PRs, 1 closed unmerged) |
| oncolytic-virotherapy-abernathy-conjecture | cancer-evolution | lean | [dossier](oncolytic-virotherapy-abernathy-conjecture.md) | open; attempted (3 open PRs, 0 closed unmerged) |
| perfect-phylogeny-local-obstructions-four-states | cancer-evolution | certified | [dossier](perfect-phylogeny-local-obstructions-four-states.md) | open; attempted (2 open PRs, 1 closed unmerged) |
| persistent-phylogeny-1-dollo-complexity | cancer-evolution | lean | [dossier](persistent-phylogeny-1-dollo-complexity.md) | open; attempted (1 open PRs, 1 closed unmerged) |
| planar-mass-action-hilbert-number | gene-regulation-signalling | certified | [dossier](planar-mass-action-hilbert-number.md) | open; attempted (3 open PRs, 1 closed unmerged) |
| prion-general-incidence-global-stability | protein-rna-folding | lean | [dossier](prion-general-incidence-global-stability.md) | open; attempted (3 open PRs, 1 closed unmerged) |
| random-edge-auso-semismooth-fitness-landscape | antimicrobial-resistance | lean | [dossier](random-edge-auso-semismooth-fitness-landscape.md) | open; attempted (2 open PRs, 1 closed unmerged) |
| random-rna-max-base-pairs-constant | protein-rna-folding | certified | [dossier](random-rna-max-base-pairs-constant.md) | open; record improved on LtS (#18, #64, #139) |
| ranked-spr-hspr-diameter | none | certified | [dossier](ranked-spr-hspr-diameter.md) | open; attempted (4 open PRs, 2 closed unmerged) |
| ross-macdonald-waning-immunity-global-stability | epidemics | lean | [dossier](ross-macdonald-waning-immunity-global-stability.md) | open; attempted (5 open PRs, 0 closed unmerged) |
| sairs-global-stability-conjecture | epidemics | certified | [dossier](sairs-global-stability-conjecture.md) | open; attempted (4 open PRs, 1 closed unmerged) |
| semple-steel-threshold-six-states | none | certified | [dossier](semple-steel-threshold-six-states.md) | open; attempted (2 open PRs, 1 closed unmerged) |
| sirs-nonmonotone-saturated-incidence-four-limit-cycles | epidemics | certified | [dossier](sirs-nonmonotone-saturated-incidence-four-limit-cycles.md) | open; attempted (1 open PRs, 1 closed unmerged) |
| sirs-power-incidence-hopf-cyclicity-six | epidemics | certified | [dossier](sirs-power-incidence-hopf-cyclicity-six.md) | open; attempted (0 open PRs, 1 closed unmerged) |
| smoluchowski-self-similar-uniqueness | protein-rna-folding | lean | [dossier](smoluchowski-self-similar-uniqueness.md) | open; attempted (2 open PRs, 0 closed unmerged) |
| tanglegram-maximum-crossing-number | none | certified | [dossier](tanglegram-maximum-crossing-number.md) | open; attempted (26 open PRs, 1 closed unmerged) |
| transposition-diameter-s18 | none | certified | [dossier](transposition-diameter-s18.md) | open; attempted (0 open PRs, 1 closed unmerged) |
| unknotting-number-10-crossing-knots | none | certified | [dossier](unknotting-number-10-crossing-knots.md) | open; attempted (0 open PRs, 1 closed unmerged) |
| wilhelm-heinrich-oscillator-unique-limit-cycle | gene-regulation-signalling | certified | [dossier](wilhelm-heinrich-oscillator-unique-limit-cycle.md) | open; attempted (4 open PRs, 1 closed unmerged) |
