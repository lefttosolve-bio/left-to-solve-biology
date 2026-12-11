# Flags for the owner (compiled 2026-12-11/12)

These are problems found while compiling the per-problem dossiers in `dossiers/` and the research-track material in
`research/`. Nothing in `problems/`, `challenges/`, tools or workflows was changed: each item is a decision for a
maintainer. "Checked" means a coordinator or research agent re-did the computation or opened the source; PR claims
not re-checked are marked as such. Details and sources are in the dossier named in each item.

## A. Already solved, or a target that cannot be met

| Problem | Finding | Evidence | Action suggested |
| --- | --- | --- | --- |
| `hp-2d-square-benchmark-100mers` | **S85 is solved: −53 is optimal**, so "S85 with E ≤ −54" is impossible. | S85 has 59 H residues and 49 consecutive H–H bonds. By Harary–Harborth, 59 lattice points have at most 2·59 − ⌈2√59⌉ = 102 neighbouring pairs, so contacts ≤ 102 − 49 = 53 (recomputed by the coordinator), and a 53-contact fold exists (PR #14's fold re-checked). Open PRs #14 and #199 give the same argument. | Drop the S85 target or mark it settled. The same bound is not tight for S100a (≤ 56) or S100b (≤ 58). |
| `household-herd-immunity-hd-exceeds-hc` | Possibly solved on LtS. | Open PR #187: a statement plus a 1,285-line Lean proof of Ball–Critcher–Neal–Sirl Conj. 4.12; CI `check` is green. The statement was read and looks faithful; the proof was not rebuilt here. | Review the statement. |
| `multitype-final-size-detailed-balance-k3` | Possibly solved on LtS; **the original statement is false when every r_i ≤ 1** (then τ ≡ 0). | Open PR #111 has a corrected statement and a proof the kernel accepted (CI log). The competing statement PRs #49 and #82 are unprovable as written. | Correct the problem statement (supercritical case), then review #111. |
| `glucose-insulin-sdm-global-stability` | Possibly solved on LtS. | Open PR #120: a 2,915-line Lean proof, CI kernel-accepted, proving the statement of open PR #40, which looks faithful. | Review and merge statement #40; #120 can then merge. |
| `group-testing-hu-hwang-wang-cutoff` | The main target is claimed. | Open PR #163: Lean proof for n ≤ (133/50)·d for all d (CI check passed), bundling the unreviewed statement from #77. Notes #92 and #202 disagree on the uniform constant. | Review. |
| `mackey-glass-decreasing-local-implies-global` | The whole instance is claimed analytically. | Open PR #93; its numerical inequalities were re-checked on a grid, but the analytic prose is unreviewed. | Expert review. |
| `dna-edit-distance-codes-short` | E₄(6,4) = 30 is claimed. | Open note PR #237 (computer proof of ≤ 30); Yeung's 30-word code was re-checked as valid. | Review and re-run independently. |
| `ross-macdonald-waning-immunity-global-stability` | The δ = 0 sub-target is settled on paper. | Open PR #220 (Li–Muldowney argument; its key inequality was checked numerically on 200,000 samples). The δ > 0 case stays open. | Review. |
| `ctln-target-free-clique-smallest-counterexample` | Part (b) is answered yes. | PR #54's 9-vertex witness was checked in exact arithmetic. Merged PR #5 (n_min = 6) looks sound. One interval slot currently serves both parts (a) and (b). | Decide what the record slot means. |

| `max-number-of-ess` | **An open PR beats the published record.** | Open PR #53: a 28×28 "rook" matrix with ≥ 80,640 ESSs, so γ ≥ 80640^{1/28} ≈ 1.49704 against the published 15120^{1/24} ≈ 1.49330 (Bomze–Schachinger–Ullrich, MOR 2018). The count was re-checked in exact arithmetic by the dossier agent: 16 symmetry classes plus 300 random supports. PR #183's U₂₃ ≥ 9,252 was also confirmed. | Review and merge. |
| `nk-model-uniform-local-maxima-growth-constant` | All three sub-targets are claimed by open PRs. | K=1 uniform: #22/#24/#178/#226. K=2: #34/#37/#216. Gaussian K=1: #29. Independent float checks agree. **The verify_note is wrong**: Rayleigh-quotient certificates are invalid for K=2 (the kernel is not symmetric); only Collatz–Wielandt bounds work. | Fix the verify_note; review. |

| `bd-reducers-of-fixation-exist` | **The existence question (rational weights allowed) looks answered** by an open PR. | Open PR #17: a weighted K4 (cross-edge weights 3, 25, 15). Φ0 − Φ_G = 6r³(r−1)²(1+7r²)/[(1+r²)B(r)], with B having positive coefficients, was re-checked exactly at 58 rational points (more than the degree bound needs). Allen et al. 2020 (PLoS Comput Biol) list this as an open question. More witnesses are in #164, #188, #224 and #225. The unweighted case stays open. | Review; consider re-scoping to unweighted graphs. |
| `perfect-phylogeny-local-obstructions-four-states` | The r = 6, 7 records in the file are superseded. | Open PR #113: an infinite family of minimally incompatible 6-state character sets, so f(6) and f(7) do not exist. The family was rebuilt and checked exhaustively for m = 3..8 and 10. The r = 4 question in the title stays open. | Review; update the file. |
| `ell-graph-suppressors-moran-bd` | Possibly solved; **the file's record is stale** (it still says N_max = 10, but merged PR #7 gives 24). | Open PR #97: Lean proof for all orders, `check` success; its statement was read and looks faithful, the proof was not audited. PR #162 gives a Python certificate for all orders (cubic barrier). No `target` field. | Update the record; review #97. |
| `luria-delbruck-dsd-threshold` | A proof is claimed. | Statement PR #4 (check success, looks faithful) and proof PR #6. Note: Pakes truncates the last term, so the claim concerns the infinite ψ sequence. | Review. |
| `oncolytic-virotherapy-abernathy-conjecture` | Partial results only. | PR #212 covers part (a) at N = 7 in Lean; note PR #219 covers N ∈ [7.415, δ_V) and existence of the Hopf threshold. | — |

| `feliu-helmer-one-reversible-reaction-three-steady-states` | **Probably solved outside the literature**, and the file misstates what is open. | T. Correia, Zenodo preprint doi:10.5281/zenodo.24996497 (2026-12-09), AI-assisted and unreviewed, proves Conj. 4.1 for all n; the dossier agent and the second verifier re-derived the 2-page proof and found no gap. Versions 2.0/2.1 (Zenodo records 25010412, 25021451) claim a full Lean 4 formalization in GitHub `Toolbloxindex/solved-problems`; not checked, since GitHub was unreachable from the sandbox. Feliu–Helmer Prop. 4.4 already covers same-sign exponents, so only mixed-sign pairs were open. PR #62 re-proves a known case; PR #182 misreads Prop. 4.6. | Expert review of the preprint; correct `why_open`. |
| `and-net-attractive-cycle-local-negative-cycle` | **Answered "no" by an open PR.** | PR #56: a 12-dimensional and-net with a 24-state attractive cycle, re-checked independently (rules re-typed from the README, not running PR code). None of its 4096 local graphs has a negative cycle. | Review and merge. |
| `n-site-phosphorylation-2n-1-steady-states` | The n = 5 target is reached in open PRs. | #65, #94, #101, closed #205. #94 re-checked: 9 nondegenerate positive steady states (80-digit arithmetic, not intervals). Other PRs claim n = 6..14 and #102 claims a Lean proof for all n. | Review. |
| `planar-mass-action-hilbert-number` | The target of 4 is claimed. | #99 (5 cycles, trimolecular), #229 (4), #109 (9, weakly reversible). Not verified. #99 and #229 prove existence near a degenerate point, not explicit rates. | Rule on existence vs explicit rates; review. |

| `mp-distance-number-of-states` | **The conjecture may already be proved** (twice, both unreviewed). | Open note PR #112 proves s ≤ d_MP + 1 in a short argument; it was read step by step with no gap found and tested on 3,000 random instances. Zenodo preprint doi:10.5281/zenodo.24871189 (He, 2026-12-05) claims the same (landing page only). If true, the certified route, which accepts only counterexamples, can never succeed. | Expert review; re-scope. |
| `semple-steel-threshold-six-states` | n₆ = 19 may be settled. | Open PR #117 covers 19–902 leaves, combined with Li–Long's n₆ ≤ 902 (arXiv:2606.06905). Above 24 leaves it relies on a written argument. (The file's "Conjecture 7.1" is correct, as confirmed by the second agent.) | Review. |
| `ranked-spr-hspr-diameter` | **The statement is wrong for RSPR, and the HSPR formula is claimed refuted.** | The source (Bull. Math. Biol. 86:24) states ⌊3(n−2)/2⌋ for HSPR only. Independent BFS gives RSPR diameter 2 at n = 4 and 5 at n = 6, below the formula, so "same questions for RSPR" is ill-posed. Open PRs claim HSPR diameter 11 at n = 9 (formula: 10), via closed #39 and open #57 (reproduced by a reviewer on the PR), which would refute the conjecture. | Fix the RSPR part; review #57. |
| `tanglegram-maximum-crossing-number` | The published record is beaten in open PRs; the claim format is ambiguous. | γ(16) ≥ 48 against the published 44; the witnesses in #25 and #59 were re-checked. `claim.json` cannot say which n a claim is about. PRs #110 and #15 write to the same folder (`theopavlove-3`). | Define the claim format per n; review. |

## B. Stale `target` fields (the checker would accept non-improvements)

| Problem | Target now | Current record | Source |
| --- | --- | --- | --- |
| `contact-process-z2-critical-rate-lower-bound` | lower > 0.362 | 0.389 (merged PR #108) | results.json. Open PR #198 (0.363) would pass. |
| `random-rna-max-base-pairs-constant` | lower > 0.30, upper < 0.49 | [0.33575, 0.4231] (merged #139, #64) | results.json |
| `eden-fpp-time-constant-z2` | the 2002 bounds (0.30 / 0.503) | [0.328402, 0.4785] (merged #179, #47); none signed off | Open PR #195 (0.300175) would pass. |
| `chvatal-sankoff-dna-alphabet` | lower > 0.625620068 | 0.629155079 (Parmar, posted 2026-12-08, not refereed) | teorth/optimizationproblems `constants/31b.md`. The statement's "Davis–Ivanisvili–Tao" should read teorth/optimizationproblems. |

Many certified problems have **no `target` at all**, so every run ends `needs_review` (exit 3). Examples: the HP
benchmarks, the GC-content codes, edit-distance codes, minimizer, TD(18), and the five dynamical-systems problems.

## C. Statements or records that need care

- `sairs-global-stability-conjecture`: the raw 8-D parameter-volume metric is not invariant under rescaling time (multiplying all rates by k multiplies the volume by k^8). PR #201 gets about 750 of its ≈756 volume from β_A ∈ [12, 36]. Normalise (e.g. δ_I = 1) before ranking PRs.
- `competitive-lv3-limit-cycles` and `cubic-kolmogorov-hilbert-number`: every attempt certifies an algebraic system with a Krawczyk enclosure, not the explicit rational coefficients the verify_note asks for. Decide whether existence by openness counts. Two unrefereed Nov-2026 preprints already claim 9 cycles in class 27 (arXiv 2611.29524, 2611.41209), against a refereed record of 4.
- `nimfa-sis-decay-complete-graph-bound`: open statement PR #76 is vacuous (it assumes the derivative exists at every real t, but the solution blows up backward in time).
- `sirs-nonmonotone-saturated-incidence-four-limit-cycles`: PR #75 claims an upper bound of 3, which would settle the problem negatively; it needs an audit (float64 charts). The file says about 5 free parameters; there are 4 after the Hopf condition.
- `smoluchowski-self-similar-uniqueness`: the two statement PRs (#42, #90) differ in strength; #90 adds an existence claim.
- Attributions: in `hp-2d-square-benchmark-100mers`, S85 comes from König & Dandekar 1999 / Liang & Wong 2001, not Unger–Moult. In `prion-general-incidence-global-stability`, the model is Greer, van den Driessche, Wang & Webb 2007. In `glucose-insulin-sdm-global-stability`, the equations are Li et al. 2012 model (1), not TBMM 2007. In `hexagonal-grid-firefighter-one-per-turn`, Messinger 2004 is a Master's thesis, not a PhD.
- `persistent-phylogeny-1-dollo-complexity`: the why_open says fixed-k k-Dollo (k ≥ 2) is NP-complete. Bonizzoni et al. say so, citing Goldberg et al. 1996, but El-Kebir (SPhyR) says hardness for k ≥ 1 is open. The attribution is contested.
- `minimizer-density-lower-bound-dna`: merged PR #3 was re-verified as sound. Open PRs give valid optimal schemes for nearly every listed σ = 4 case, so the progress list is almost exhausted.

## D. Infrastructure

- `.github/workflows/check.yml` evidence step: under GitHub's default `bash -e`, `biology_run.sh ...; RC=$?` aborts on exit 3. A `needs_review` run therefore shows as a red check and writes no verdict (confirmed in PR #60's job log). Per the parent session, a fix is waiting on branch `fix/check-rc`.
