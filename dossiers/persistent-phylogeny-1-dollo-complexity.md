# Complexity of the 1-Dollo (persistent) phylogeny problem

- **id**: `persistent-phylogeny-1-dollo-complexity` · **challenge**: cancer-evolution · **contract**: lean
- **Left to Solve status (2026-12-11)**: open. One statement-only PR (#69, check success), not reviewed. No proof attempts apart from a withdrawn placeholder.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

**Input:** a binary matrix B ∈ {0,1}^{m×n}, with cells or clones as rows and mutations as columns.

**Question:** is there a rooted tree whose leaves are the rows of B such that each character is gained exactly once and lost at most once (the 1-Dollo, or persistent perfect phylogeny, model)? Is this decision problem in P, or is it NP-complete?

**Contract (lean):** either
- (i) a Lean formalisation of a polynomial-time algorithm with a soundness and completeness proof and an explicit polynomial step bound, or
- (ii) a Lean-checked polynomial reduction from a known NP-complete problem.

**Notes on the statement.**
- The problem file says "for fixed k ≥ 2 the k-Dollo problem is NP-complete". Bonizzoni et al. [R3] state this, citing Goldberg, Goldberg, Phillips, Sweedyk and Warnow, Discrete Appl. Math. 71 (1996), "Minimizing phylogenetic number…".
- El-Kebir's SPhyR paper [R1] says instead that "the hardness for k ≥ 1 remains an open question", and does not call k ≥ 2 NP-complete. Feng & El-Kebir [R2] say only that ∞-Dollo and tree-size-constrained Dollo are NP-hard.
- The k ≥ 2 attribution is therefore contested between sources. It is not needed for k = 1, but the problem's `why_open` should be read with care.
- The problem file does not say what state the root has. PR #69 formalises the root as the all-zeros vector, the usual convention. A Lean statement must pin this down, together with whether rows may sit at internal vertices.
- Confidence that the problem is open is rated "low" in the problem file. That is fair, because of the unrefereed polynomial-time claim in [R3] (see §2).

## 2. State of the art (verified)

- ✅ [R1] M. El-Kebir, "SPhyR: tumor phylogeny estimation from single-cell sequencing data under loss and error", Bioinformatics 34(17):i671–i679 (2018), doi:10.1093/bioinformatics/bty589.
  - It uses the k-Dollo model.
  - It states that "the hardness for k≥1 remains an open question" and, in the Discussion, "the hardness of the k-DP problem, where k≥1, remains open".
  - It cites Bonizzoni et al. (2017, TCS 658:60–73) for a polynomial algorithm for a *restricted* variant of k = 1.
  - It proves that k-DPFC (with false-negative errors) is NP-hard even for k = 0.
- ✅ [R2] D. W. Feng and M. El-Kebir, "Dolphyin: a combinatorial algorithm for identifying 1-Dollo phylogenies in cancer", Algorithms Mol. Biol. 21:11 (2026), doi:10.1186/s13015-026-00303-2 (PMC13471185). Earlier version: WABI 2025, LIPIcs 344, 9:1–9:23.
  - It proves that 1-Dollo *linear* phylogeny (1DLP) is equivalent to the consecutive-ones property, and Corollary 1 gives "1DLP is solvable in O(mn) time".
  - It states "the complexity of the general 1-Dollo problem remains an open question".
  - It cites Bonizzoni et al. 2012 (TCS 454:51–63): an algorithm polynomial in the number of taxa and exponential in the number of characters.
  - Some error-tolerant extensions are NP-hard.
- ✅ [R3] P. Bonizzoni, G. Della Vedova, M. Soto Gomez and G. Trucco, "On Computing the Dollo-1 phylogeny in polynomial time", arXiv:1611.01017 (v1 3 Nov 2016; v2 16 Jun 2025).
  - The abstract claims "a polynomial-time algorithm for the Persistent Phylogeny problem". No explicit exponent is given in the text I read: "each iteration costs polynomial time".
  - No journal reference is listed. I found no published refutation.
  - The introduction states Dollo-k NP-completeness for fixed k ≥ 2, citing Goldberg et al. 1996.
- ✅ [R4] The same authors, "On recognizing graphs representing Persistent Perfect Phylogenies", arXiv:2507.18281 (Jul 2025). The abstract gives a polynomial algorithm for "maximal" instances (no character's species set contained in another's). Search results list a journal version as Natural Computing, doi:10.1007/s11047-025-10039-4, with the same title. Volume and pages, 24(3):781–795 (2025), confirmed via Crossref by the second agent.
- **Net:** in the refereed literature the general problem is open, and R2 (June 2026) says so explicitly. R3's claimed solution is unrefereed and unrefuted.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | M. El-Kebir | SPhyR: tumor phylogeny estimation from single-cell sequencing data under loss and error | 2018 | Bioinformatics 34(17):i671–i679 | https://pmc.ncbi.nlm.nih.gov/articles/PMC6153375 | "hardness for k ≥ 1 remains open"; k-DPFC NP-hard for k = 0 |
| R2 | D. W. Feng, M. El-Kebir | Dolphyin: a combinatorial algorithm for identifying 1-Dollo phylogenies in cancer | 2026 | Algorithms Mol. Biol. 21:11 | https://pmc.ncbi.nlm.nih.gov/articles/PMC13471185/ | 1DLP ⇔ C1P, O(mn); general complexity open; citations of Bonizzoni 2012/2017 |
| R3 | P. Bonizzoni, G. Della Vedova, M. Soto Gomez, G. Trucco | On computing the Dollo-1 phylogeny in polynomial time | 2016/2025 | arXiv:1611.01017v2 | https://arxiv.org/abs/1611.01017 | abstract claim; versions; k ≥ 2 NP-complete via ref [20] = Goldberg et al. 1996 |
| R4 | same authors | On recognizing graphs representing persistent perfect phylogenies | 2025 | arXiv:2507.18281; Natural Computing (doi:10.1007/s11047-025-10039-4) | https://arxiv.org/abs/2507.18281 | abstract: polynomial for maximal graphs; journal 24(3):781–795 via Crossref |
| R5 | L. A. Goldberg, P. W. Goldberg, C. A. Phillips, E. Sweedyk, T. Warnow | Minimizing phylogenetic number to find good evolutionary trees | 1996 | Discrete Appl. Math. 71:111–136 | doi:10.1016/S0166-218X(96)00060-1 (cited as [20] in R3 and as ref. 16 of R2 with this DOI) | ⚠️ citation only; body not opened |

## 4. Methods tried in the literature, and why they stall

- **Graph-theoretic (red–black graph) approach** of Bonizzoni et al. (2012, 2017, R3, R4).
  - The species–character bipartite graph is reduced by realising characters (black edges) and later losing them (red edges).
  - A persistent phylogeny exists iff a "successful reduction" exists.
  - This gives polynomial algorithms for restricted classes (R4: maximal graphs; 2017: a restricted variant). R3 extends it to all instances using "skeleton graphs".
  - The difficulty is proving that the greedy or ordered choices never get stuck. R3's proof is long and has not passed refereeing.
- **ILP / constraint approaches** (SPhyR [R1]) and **combinatorial decomposition** (Dolphyin [R2]). These work in practice but are exponential in the worst case.
- **Linear case** [R2]: 1-Dollo restricted to a path tree is exactly the consecutive-ones property (Booth–Lueker PQ-trees). The general case decomposes into linear pieces, but the gluing is where complexity hides.
- **Hardness side:** k ≥ 2 reductions (per R3, from Goldberg et al.) do not obviously specialise to k = 1. No NP-hardness gadget for k = 1 is known.

## 5. Computations, software, code, OEIS

- ✅ SPhyR: https://github.com/elkebir-group/SPhyR (C++11, BSD-3; k-Dollo tools `kDP` and `kDPFC`; repository opened).
- Dolphyin code: R2 gives https://github.com/elkebir-group/Dolphyin (C++11; commit fbf400f, tag v1.0.0 used in the paper), per R2's full text read by the second agent; the repository itself was not opened.
- For experiments in the sandbox, use a brute-force 1-Dollo decision procedure for small m, n (enumerate rooted trees on ≤ 7 leaves with gain/loss edge labels) to test candidate algorithms or gadgets. Compare with a C1P test for linear instances.
- No OEIS entry is relevant.

## 6. History on Left to Solve

**Merged:** none; no reviewed statement on `main`.

**Open PRs**
- **#69** (mt211211): `Statements/persistent-phylogeny-1-dollo-complexity.lean`. CI: route success, check success (compiles, single `sorry`). Per its description:
  - instances are row lists encoded over `Option Bool` with separators;
  - a 1-Dollo phylogeny is a rooted parent-pointer tree with an all-zeros root, each character gained on exactly one edge and lost on at most one, and leaf states equal to the rows;
  - P, NP and NP-complete are defined via Mathlib's `Turing.TM2ComputableInPolyTime`, with poly-time verifiers and many-one reductions;
  - the statement is `InP ∨ NPComplete`;
  - sanity examples were compiled.

  I did not read the file. A maintainer must check the encoding and the NP definition carefully, because a wrong NP definition could make the disjunction trivially true or false.

**Closed, unmerged**
- #140 (ewre324): a placeholder (README + claim.json under `evidence/`, which is the wrong contract for a Lean problem). Withdrawn by its author.

**No conflicts.** No PR claims a solution.

## 7. Suggested first steps for an agent

1. Read R3 (arXiv v2, about 1.2 MB, long) and R2's §§ on decomposition. Decide whether to **audit R3**, by finding a counterexample to some lemma using brute force on small matrices, or to seek hardness.
2. Build a small exact oracle in Python:
   - 1-Dollo feasibility by exhaustive search over rooted trees and gain/loss placements for m ≤ 7, n ≤ 6;
   - run it against an implementation of R3's algorithm (or of R4's restricted case) on all small matrices.

   Any disagreement is a concrete, publishable finding.
3. Lean route (ii) is only plausible if a hardness gadget for k = 1 exists. Route (i) is research-scale: formalising R3's algorithm with a complexity bound in Mathlib's TM2 model is a very large project. A realistic intermediate is to formalise the C1P equivalence for linear 1-Dollo phylogenies (R2's theorem) as a lemma library.
4. Wait for a maintainer decision on the #69 statement before writing proofs against it.

## 8. Pitfalls

- "Polynomial time" in Lean/Mathlib means `Turing.TM2ComputableInPolyTime` over a fixed encoding. Proving a bound there for a nontrivial graph algorithm is extremely laborious. Agree on the statement first.
- Variants abound: rooted vs unrooted; root state all-zeros or arbitrary; rows only at leaves vs anywhere; "lost at most once" vs "exactly once"; with or without errors. Hardness or algorithms for a variant do not transfer automatically. The problem fixes: gain exactly once, loss at most once, leaves = rows.
- Do not cite "k-Dollo NP-complete for fixed k ≥ 2" without checking Goldberg et al. 1996 yourself. R1 explicitly treats the hardness of k-DP for k ≥ 1 as open.
- R3 is unrefereed. Neither "solved" nor "refuted" is established.

## 9. Data

Not applicable as evidence: the complexity question is purely combinatorial, and no dataset can settle it. Real single-cell or multi-region mutation matrices can serve only as benchmark inputs for testing an algorithm; see `dossiers/_data/cancer-evolution.md`.

## Verification (second agent, 2026-12-12)
- References re-opened: 5 of 5 confirmed (R5 by metadata only).
  - R1 via Crossref and its PMC text: the "remains an open question" and "remains open" quotes, and that k-DPFC is NP-hard for k = 0.
  - R2 via Crossref (AMB 21:11, 8 Jun 2026) and its Europe PMC full text: Corollary 1 O(mn), "complexity of the general 1-Dollo problem remains an open question", WABI 2025 version doi:10.4230/LIPIcs.WABI.2025.9.
  - R3 and R4 via the arXiv API and the R3 v2 PDF: k ≥ 2 NP-complete citing [20], "each iteration costs polynomial time".
  - R4 journal: Crossref gives Natural Computing 24(3):781–795.
  - R5: DOI from R2's bibliography.
- Corrections: R4's volume and pages are now confirmed; the Dolphyin repo URL is taken from R2; R5's DOI is added.
- Numeric claims: not applicable. PRs #69 and #140 match the digest (#69 check success).
- Remaining unverified: the Goldberg et al. 1996 content (the k ≥ 2 hardness); the correctness of R3.
