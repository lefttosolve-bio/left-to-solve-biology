# Smallest and-net with no local negative cycle and no fixed point (known: between 6 and 12)

- **id**: `and-net-no-local-negative-cycle-no-fixed-point-min-dimension` · **challenge**: gene-regulation-signalling · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted (3 PRs, none merged; 2 open, 1 closed placeholder). The open PRs claim the lower bounds d_∧ ≥ 7 (#51) and d_∧ ≥ 8 (#168). Neither was independently verified here.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

**And-net**: f: F_2^n → F_2^n with f_i(x) = ∏_{j∈P_i} x_j ∏_{j∈N_i} (1 + x_j), where P_i ∩ N_i = ∅. The empty product is 1, so a constant-1 component is allowed.

**Local interaction graph G(f)(x)**: there is an arc j → i iff f_i(x + e_j) ≠ f_i(x).
- The arc is positive if the change is covariant. Ruet notes this is equivalent to x_j = f_i(x).
- A local negative cycle is a negative cycle inside a single G(f)(x).

**d_∧** is the least n such that some and-net has no local negative cycle and no fixed point. Per the problem file, 6 ≤ d_∧ ≤ 12. The task is to determine it.
- Upper-bound progress: an explicit and-net with n ≤ 11.
- Lower-bound progress: a certified exhaustive search, or a Lean proof, for some n in 6..11.

There is no `target` in the problem file.

**Checks on the statement:**
- Upper bound 12 is Ruet's Theorem A [R1]. ✅
- Lower bound 6: Tonello–Farcot–Chaouiya [R2] report that the SAT instance for "no fixed point and no local negative circuit" (their Question 2) is unsatisfiable for n = 5. For n ≤ 4, pad with components f_i ≡ 0: this adds no arcs and keeps "no fixed point". So no Boolean network with n ≤ 5 is a counterexample, hence d_∧ ≥ 6. ✅
- The problem file says Tonello et al. "found general (not necessarily and-net) counterexamples for n = 6". The paper says SAT solvers "identify other examples of maps with no fixed points and no local negative circuits" for n = 6. ✅ They do not mention and-nets. ✅

## 2. State of the art (verified)

- ✅ Ruet [R1] (arXiv 1512.01573 v3, Oct 2016), Theorem A: "There exist and-nets with no local negative cycle and no fixed point (hence with a cyclic attractor)."
  - Construction: start from a 4-dimensional negative and-net f with no fixed point, whose negative cycles are C_i = (i, i+1, i+2, i), i ∈ Z/4.
  - Expand it via a "quasi-delocalizing function" (χ_1(C_i) = (i, i+2), the chord; χ_2(C_i) = (i, i+1)) by adding one vertex per edge in Im χ_1 ∪ Im χ_2. That gives 4 + 4 + 4 = 12 vertices.
  - Proposition 2: expansion preserves the absence of fixed points.
  - Minimality is **not discussed**.
  - Explicit formulas are only in Figure 4, which I could not read in text form.
- ✅ The same paper proves positive results:
  - an and-net without fixed point has an internally local negative cycle (citing Richard–Ruet 2013);
  - Theorem 1(5): an and-net with an *antipodal* attractive cycle has a local negative cycle (citing Ruet, MSCS 26(4):702–718, 2016).
- ✅ Tonello–Farcot–Chaouiya [R2] (arXiv 1803.02095 v2; SIAM J. Appl. Dyn. Syst. 18(1):68–79, 2019 per search listing) use a SAT encoding with n·2^n variables.
  - For n ≤ 5, a cyclic attractor forces a local negative circuit.
  - The Question 2 instance (no fixed point) is unsat at n = 5 and has solutions at n = 6.
  - The general n = 6 examples are not and-nets: the paper never mentions and-nets.
- ✅ Searches on 2026-12-11 found no 2017–2026 paper on minimal and-net counterexamples.
  - Richard–Tonello [R3] (TCS 2023) is about attractor separation and signed cycles, not this question.
- ✅ **Independent 12-dimensional witness (found while checking the companion problem).** The and-net of LtS PR #56 (attractive-cycle problem) has 12 components:
  - x_i = ¬a_{i+2} ∧ ¬b_{i+2};
  - a_i = x_i ∧ ¬b_{i+1} ∧ ¬a_{i+2} ∧ ¬b_{i+2};
  - b_i = x_i ∧ a_i ∧ ¬x_{i+2} ∧ ¬a_{i+2} ∧ ¬b_{i+2};
  - all with i ∈ Z/4.

  With my own checker (scratchpad `gene/mycheck/andnet_check.py`: SCC plus signed two-colouring on every local graph), it has **0 fixed points** and **no local negative cycle** in any of its 4096 local graphs. It is a second 12-dimensional example. Ruet says his own 12-dimensional net's attractor is "not an attractive cycle, but almost", while this one has an attractive 24-cycle, so the two nets are not the same.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | P. Ruet | Negative local feedbacks in Boolean networks | 2015/16 (journal 2017) | arXiv (v3 Oct 2016); published in Discrete Appl. Math. 221 (2017) 1–17, doi:10.1016/j.dam.2017.01.001 (Crossref, second agent) | arXiv:1512.01573 | ar5iv full text: definitions, Thm A, §3.4, Thm 1, conclusion, bibliography |
| R2 | E. Tonello, E. Farcot, C. Chaouiya | Local negative circuits and cyclic attractors in Boolean networks with at most five components | 2019 | SIAM J. Appl. Dyn. Syst. 18(1):68–79 (confirmed via Crossref) | arXiv:1803.02095, doi:10.1137/18m1173988 | arXiv html: results n ≤ 5, n = 6, appendix construction, no and-nets |
| R3 | A. Richard, E. Tonello | Attractor separation and signed cycles in asynchronous Boolean networks | 2023 | Theor. Comput. Sci. 947 (2023) 113706 (confirmed via Crossref) | arXiv:2206.11651 | search abstract: not about this question |
| R4 | A. Richard, P. Ruet | From kernels in directed graphs to fixed points and negative cycles in Boolean networks | 2013 | Discrete Appl. Math. 161(7–8):1106–1117, doi:10.1016/j.dam.2012.10.022 | metadata confirmed via Crossref; content not opened |
| R5 | P. Ruet | Local cycles and dynamical properties of Boolean networks | 2016 (online 2014) | Math. Struct. Comput. Sci. 26(4):702–718, doi:10.1017/S096012951400036X | metadata confirmed via Crossref; content not opened |

## 4. Methods tried in the literature, and why they stall

- **Expansion / delocalization** [R1]. Take a small negative and-net without fixed points and break each local negative cycle by inserting intermediate vertices, so that the cycle can never be "active" in a single local graph. Each inserted vertex costs one dimension. Ruet inserts 8, giving 12, with no attempt to economise.
- **SAT** [R2]. General Boolean maps on n components need n·2^n variables. And-nets are much smaller: each component is a choice in {+, −, 0}^n, so 3^{n·n} nets before symmetry. Encoding "no local negative cycle" for all 2^n states is the hard part, since cycles have unbounded length. Parity-reachability encodings (pairs (vertex, sign parity)) or the SCC two-colouring formulation help.
- **Reduction lemmas for minimal counterexamples** (from PRs #51 and #168, unverified):
  - no self-loops;
  - no constant rows;
  - no all-positive directed cycle;
  - restrictions to invariant faces give smaller and-nets whose local graphs are induced subgraphs.

  These are standard arguments in the spirit of [R1, R4] and look sound, but verify them yourself.

## 5. Computations, software, code, OEIS

- **Checker for a candidate net** (O(2^n n²)): build f by bitmasks. For each x, compute local arcs by flipping each bit, then test each SCC for a consistent ±1 colouring.
  - My implementation takes about 1–2 s for n = 12 in pure Python and is validated on a negative control: adding ¬x_0 to row 0 creates a negative self-loop in 1024 states.
  - Screening thousands of candidates per minute is feasible for n ≤ 10.
- **Exhaustive search**: the PRs report pure-Python searches with symmetry breaking, about 5 s for n ≤ 6 (#51) and about 118 s for n ≤ 7 (#168, claimed). n = 8 by naive extension is likely out of reach in 10 minutes without a SAT solver. The sandbox has no SAT solver, so an LRAT certificate would need a bundled checker.
- **Negative data point (mine, not a proof).** I ran a 2-minute naive random search per family over cyclically symmetric and-nets, with literal density 0.3 and script at scratchpad `gene/mycheck/sym_search.py`. For each family (m sites in Z/m, k vertex types), the count of sampled nets and of those with no fixed point were:
  - (m, k) = (2, 4): 5.7e5 sampled, 4.6e4 fixed-point-free;
  - (3, 3): 2.7e5 sampled, 5.6e4 fixed-point-free;
  - (4, 2): 6.1e5 sampled, 3.8e4 fixed-point-free;
  - (5, 2): 1.3e5 sampled, 2.6e4 fixed-point-free.

  **None** of them was also free of local negative cycles. Random sampling is clearly too weak, and structured constructions or exhaustive symmetric search are needed.
- **OEIS**: not applicable.

## 6. History on Left to Solve

- **Merged**: none.
- **Open**:
  - **#51** (thijsmissiaen-1): claims d_∧ ≥ 7, claim ["7","12"].
    - An induction over n = 1..6 with reduction lemmas (no self-loops, no constant rows, iterated fixing of forced coordinates).
    - S_n symmetry breaking at states 0 and e_0, then exact bitmask search. Pure Python, about 5 s.
    - Also re-verifies Ruet's net as the upper bound.
    - CI: route success, evidence failure. The problem has no `target`, so a correct run exits 3; this mechanism was seen in the PR #56 log.
  - **#168** (woud420-1): claims d_∧ ≥ 8, claim ["8","12"], i.e. no counterexample with n ≤ 7.
    - Adds invariant-face pruning (no all-positive cycles; reciprocal-influence rules), repeated symmetry breaking, bitset signed reachability, and a direct two-row closing check.
    - States it "develops the search approach of PR #51". Cites off-repo desk replays (#462, #466, #531, note #1003), which I did not access.
    - CI: evidence failure (same caveat).
- **Closed**: #161 (ewre324): placeholder, withdrawn.
- **Relationship.** #168 supersedes #51 if correct. Both are lower-bound searches whose soundness rests on pruning lemmas, so a human must read the proofs. No PR improves the upper bound 12.
- **Cross-problem note.** PR #56 on the attractive-cycle problem contains an independent 12-dimensional example (§2), not smaller.

## 7. Suggested first steps for an agent

1. **Upper bound** (most promising for quick progress): try to economise Ruet's expansion.
   - Ruet's net and PR #56's net both have Z/4 symmetry with 3 vertex types per site.
   - Search Z/m-symmetric and-nets with k vertex types per site and literals only at small offsets, for (m, k) ∈ {(3, 2), (3, 3), (4, 2), (5, 2)}, i.e. n = 6, 9, 8, 10.
   - With symmetry the search space is small: (3^{k·m})^k candidate rule sets per type before pruning. Use the checker above as a filter.
   - Also try deleting or merging vertices of the PR #56 net and re-checking.
2. **Lower bound**: independently re-implement the n ≤ 7 exclusion with your own pruning lemmas. Proving each lemma is the real work. Cross-check against #168. A clean writeup of the lemmas, ideally in Lean, would make the lower bound acceptable.
3. Use a SAT-free encoding where possible. If you use a SAT solver locally, ship an LRAT proof plus a pure-Python checker, which is feasible only for small instances.

## 8. Pitfalls

- The sign convention matters: an arc is positive iff x_j = f_i(x) (covariant). Get it wrong and you will "find" spurious examples.
- The empty conjunction is the constant 1, and P_i = N_i = ∅ is allowed. A constant-0 row is **not** an and-net row, though PR #168 uses it internally for induction.
- A local negative cycle must lie in **one** local graph. A negative cycle in the global graph is allowed.
- Self-loops count as cycles of length 1. A negative self-loop i ∈ N_i is active wherever the other literals of row i hold.
- Exhaustive lower-bound claims rely on symmetry breaking and pruning lemmas. The checker cannot verify these mechanically, so they need proofs in README.md (and are best checked in Lean).
- There is no `target`, so a maintainer must decide whether a claimed interval [8, 12] counts.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 5 of 5 confirmed (R1–R3 via arXiv API/PDF + Crossref; R4, R5 metadata via Crossref only). Corrections: R1's journal version (Discrete Appl. Math. 221, 2017) added; R2/R3 venues confirmed (R3 is TCS vol. 947); R4/R5 DOIs added.
- Numeric/textual claims spot-checked (arXiv v3 PDF of R1): Theorem A statement ✅; base net with negative cycles C_i = (i, i+1, i+2, i), χ_1(C_i) = (i, i+2), χ_2(C_i) = (i, i+1) ✅; no-fixed-point argument via Proposition 2 ✅; Thm 1(4) cites Richard–Ruet 2013 and Thm 1(5) cites MSCS 2016 ✅. Tonello et al.: "unsatisfiability ... for n = 5" for Question 2 and further examples for n = 6 ✅.
- PR #56 net re-checked with my own independent code: 0 fixed points, 0 local graphs with a negative cycle (out of 4096) ✅, so it is indeed a second 12-dimensional witness.
- PR history checked against the digest (#51, #168 open with evidence failure; #161 closed placeholder) ✅; no results.json entry ✅.
- Remaining unverified: PR #51/#168 lower bounds and their pruning lemmas; the first agent's random-search counts (§5); contents of R4/R5.
