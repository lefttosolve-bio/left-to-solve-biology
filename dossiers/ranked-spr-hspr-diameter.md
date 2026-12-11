# Diameter of the ranked SPR (HSPR) graph on ranked phylogenetic trees

- **id**: `ranked-spr-hspr-diameter` · **challenge**: none · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted (6 PRs: 4 open, 2 closed; none merged). Open PRs claim **the formula
  $\lfloor 3(n-2)/2\rfloor$ is false for HSPR from $n=9$**: $\Delta_{HSPR}(9)=11$ and $\Delta_{HSPR}(10)=13$
  (PR #57). They also claim exact RSPR diameters 9, 11, 12, 14 for $n=8,9,10,11$ (PRs #125, #131, #232). None of
  these is independently verified here.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

A ranked tree on $n$ leaves is a rooted binary tree with leaves $1..n$ at rank 0 and internal vertices with
distinct ranks $1..n-1$, increasing towards the root. There are $n!(n-1)!/2^{n-1}$ of them: 1,587,600 for $n=8$
and 57,153,600 for $n=9$. Both counts are arithmetic I checked.

**HSPR move** (Collienne–Whidden–Gavryushkin):
1. Take the internal vertex $v$ of rank $i$ and one of its child edges.
2. Prune that subtree and suppress $v$.
3. Regraft through a new vertex of rank $i$ on an edge that spans rank $i$, i.e. an edge whose lower end has
   rank $<i$ and upper end rank $>i$.

**RSPR** adds *rank moves*: swap the ranks of two internal vertices with consecutive ranks that are not joined by an edge.

$\Delta(n)$ is the diameter of the HSPR graph. Per the problem file: $\lceil n/2\rceil\le\Delta(n)\le 2(n-2)$,
and $\Delta(n)=\lfloor3(n-2)/2\rfloor$ for $n\le7$.

**Question:** does the formula hold for all $n$? The certified targets are exact $\Delta(8)$ (formula 9) and
$\Delta(9)$ (formula 10), or any pair at distance $>\lfloor 3(n-2)/2\rfloor$. The same questions are asked for RSPR.
The json has **no `target` field**, so every claim needs maintainer review.

**Notes on the statement.**
- The "formula for $n\le7$" is stated in the paper **for HSPR only** ("the diameter of HSPR follows the formula
  ⌊3/2(n−2)⌋ for n≤7"). It does **not hold for RSPR at small $n$**. My own BFS (§5) gives
  $\Delta_{RSPR}(4)=2<3$ and $\Delta_{RSPR}(6)=5<6$. "Same questions for RSPR" should therefore not be read as
  "RSPR follows the same formula".
- The open PRs claim that the conjecture's first target already fails at $n=9$ for HSPR.

## 2. State of the art (verified)

- ✅ **Upper bound** (Corollary 2 of [R1]): the HSPR and RSPR diameters are $\le 2(n-2)$.
- ✅ **Lower bound** (Theorem 6 of [R1]): there are trees with $d_{HSPR}\ge\lceil n/2\rceil$, and the bound carries
  over to RSPR. Lemma 1: if $x$ leaves have parents of different ranks in $T$ and $R$, then $d_{HSPR}\ge\lceil x/2\rceil$.
  For RSPR the visible text gives $\ge\lceil (n-1)/2\rceil$ (Lemma 6).
- ✅ Computations in [R1] and its code [R2] show the HSPR diameter "follows the formula ⌊3/2(n−2)⌋ for n≤7". The
  Discussion says "whether this is true for any n remains an open question" and that the exact HSPR and RSPR
  diameters are "still to be determined". The complexity of computing HSPR/RSPR distances is open as well.
- ✅ Shortest-path normal forms in [R1]:
  - Theorem 2 characterises an HSPR move as an exchange of three edges.
  - Theorem 8: some shortest HSPR path has non-decreasing move ranks.
  - Theorem 10: some shortest RSPR path does all rank moves first, then only HSPR moves.

  The PRs below use these to prune their searches.
- ✅ The README of [R2] warns that computations beyond 7 leaves may exceed a laptop's memory, because the code
  builds the full distance matrix (Seidel's algorithm).
- ✅ Context: for ranked NNI (RNNI), shortest paths can be computed in $O(n^2)$ (FindPath) [R3].
- ✅ A web search on 2026-12-11 found no later paper on HSPR/RSPR diameters.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | L. Collienne, C. Whidden, A. Gavryushkin | Ranked Subtree Prune and Regraft | 2024 | Bull. Math. Biol. 86(3), art. 24, doi:10.1007/s11538-023-01244-2 | https://pmc.ncbi.nlm.nih.gov/articles/PMC10830682/ | move definitions, Cor. 2, Thm 6, Lemma 1, Thms 2/8/10, formula sentence, Discussion |
| R2 | L. Collienne | rankedSPR (code) | 2023 | GitHub, fork of bioDS/rankedSPR | https://github.com/lenacoll/rankedSPR | README: `get_diameter(num_leaves)` via Seidel; memory warning beyond 7 leaves |
| R3 | L. Collienne, A. Gavryushkin | Computing nearest neighbour interchange distances between ranked phylogenetic trees | 2021 | J. Math. Biol. 82(1):8, doi:10.1007/s00285-021-01567-5 | https://pmc.ncbi.nlm.nih.gov/articles/PMC7835203 | FindPath $O(n^2)$, cluster property |

## 4. Methods tried in the literature, and why they stall

- **All-pairs distance matrix** (Seidel's algorithm, [R2]): memory grows as $N^2$ with $N\approx 56{,}700$ at
  $n=7$, which is impossible at $n=8$.
- **Approximation path algorithm** (the Theorem 4 proof in [R1], `rankedspr_path_bottom_up_hspr` in [R2]): it does
  not always return shortest paths, so it gives upper bounds only.
- **What works (from the LtS PRs):**
  - BFS from one representative per ranked shape modulo leaf relabelling (272 shapes at $n=8$).
  - For lower bounds, meet-in-the-middle with *disjoint balls* of radius $r_1,r_2$ around the two trees in a
    quotient that fixes the source. This proves $d>r_1+r_2$.
  - For upper bounds, the *cherry-alignment recursion* $\Delta(n)\le\Delta(n-1)+2$: align the rank-1 cherries in at
    most 2 moves, contract the shared cherry, lift a path.
  - For RSPR, enumerate target rankings within a rank-swap budget (Theorem 10), then run an ordered HSPR search (Theorem 8).
- **Why it stalls:** state spaces grow like $n!(n-1)!/2^{n-1}$, which is $\approx 2.6\times10^{9}$ at $n=10$. Exact
  diameters beyond $n\approx 10$–$11$ need structural upper bounds better than $+2$ per leaf.

## 5. Computations, software, code, OEIS

- [R2]: Python/C code with an exact HSPR diameter for $n\le7$.
- **Independent check made for this dossier**
  (`/tmp/claude-0/s/667030975305/scratchpad/phylo/calc/hspr.py`, my own move generator on ranked cluster sequences):

  | $n$ | trees | $\Delta_{HSPR}$ | $\Delta_{RSPR}$ | formula |
  |---|---|---|---|---|
  | 3 | 3 | 1 | 1 | 1 |
  | 4 | 18 | 3 | 2 | 3 |
  | 5 | 180 | 4 | 4 | 4 |
  | 6 | 2700 | 6 | 5 | 6 |

  HSPR agrees with the formula for $n\le6$, as the paper says; RSPR does not. My $n=7$ run timed out because
  canonicalisation by brute-force permutation is too slow.
- Claimed on LtS (not independently verified by me):

  | $n$ | formula | $\Delta_{HSPR}$ claimed | $\Delta_{RSPR}$ claimed |
  |---|---|---|---|
  | 7 | 7 | 7 (control) | 7 (control, #125) |
  | 8 | 9 | **9** (#31, regenerated in #39/#57) | **9** (#125) |
  | 9 | 10 | **11** (#39, regenerated in #57) | **11** (#125) |
  | 10 | 12 | **13** (#57) | **12** (#131) |
  | 11 | 13 | **[14,15]** (#232) | **14** (#232) |
  | 12 | 15 | $\ge 15$ (comment on #232) | **[15,16]** (comment on #232) |

- OEIS: not consulted (no entry needed).

## 6. History on Left to Solve

**Merged results:** none.

**HSPR line (jaykobdetar):**
- **#31** (closed): $\Delta_{HSPR}(8)=9$ via BFS from 272 shape representatives; a cluster-based generator matched
  all 66,679,200 directed moves. Closure reason not visible; it was superseded by #39 and #57, which regenerate it.
- **#39** (closed): $\Delta_{HSPR}(9)=11$, refuting the formula (10). Disjoint radius-5 balls plus an explicit
  11-move path; the upper bound is cherry alignment plus $\Delta(8)$. Closure reason not visible; superseded by #57.
- **#57** (open; route success, **evidence failure**): $\Delta_{HSPR}(10)=13$. The verifier regenerates 8 and 9.
  Disjoint radius-6 balls in the quotient (4,542,710 and 6,923,205 vertices); the upper bound is $11+2$.
  - Replay took 145 s and about 1.15 GiB.
  - mnewlin independently reproduced it and wrote a separate HSPR generator that agreed on all 59,601 labelled
    trees with 3–7 leaves and on the 10-leaf witnesses.

**RSPR line (t-choudhury):**
- **#125** (open; evidence failure): $\Delta_{RSPR}(8)=9$ and $\Delta_{RSPR}(9)=11$. Independently reproduced by
  mnewlin (balls of 3,069,992 and 3,154,840 vertices).
- **#131** (open note; evidence success): $\Delta_{RSPR}(10)=12$. Disjoint balls of radii 6 and 5 (6,120,004 and
  2,021,310 vertices). The upper bound comes from cherry contraction plus explicit 11-move paths for two
  exceptional pair classes. Reproduced by mnewlin.

**#232** (TheBeems, open, no checks yet): $\Delta_{RSPR}(11)=14$ and $\Delta_{HSPR}(11)\in\{14,15\}$.
- There are two labelled pairs; the second has exact distance 14 in both metrics.
- Shorter RSPR paths are excluded by enumerating the 893 target rankings within budget, using Theorems 8 and 10.
- mnewlin's comment reproduces this and adds a 12-leaf pair at exact HSPR = RSPR distance 15 (with a Python
  certificate in the comment), so $\Delta_{RSPR}(12)\in[15,16]$.

**Consistency.**
- The numbers are mutually consistent: RSPR $\le$ HSPR at each $n$, and each step is $\le+2$.
- No two PRs claim different values for the same $(n,\text{metric})$.
- The failing `evidence` checks seem to be the CI errexit-on-exit-3 issue (the json has no target), not failed
  reproductions; jeremyfo's comments on other PRs explain this. Not independently confirmed.
- Duplication: #31 → #39 → #57 is one cumulative line.

## 7. Suggested first steps for an agent

1. **Verify #57** in the sandbox: re-run its `run.py` (about 145 s, 1.15 GiB) and independently cross-check the
   move generator. For example, extend `calc/hspr.py` with a faster canonicalisation and check $n\le7$ against
   the formula, then the 8-leaf value 9.
2. Since HSPR(9) and HSPR(10) are claimed, the next open items are:
   - exact $\Delta_{HSPR}(11)$: the claimed upper bound 15 against the witness at 14. Needs either a radius-7 ball
     pair or a better upper-bound argument than cherry alignment.
   - exact $\Delta_{RSPR}(12)\in[15,16]$.
3. Formulate a new conjecture from the claimed data. HSPR: 1,3,4,6,7,9,11,13 for $n=3..10$, increments
   2,1,2,1,2,2,2. Is $\Delta_{HSPR}(n)=2n-7$ for $n\ge 8$? That is $9,11,13$ at $n=8,9,10$ and predicts 15 at
   $n=11$. Note that $2(n-2)$ is the known upper bound, so $2n-7$ would be within 3 of it. Proving a lower bound of
   the form $2n-c$ via Lemma 1-type counting would be a real advance.
4. Lean is unrealistic here; stick to certified finite computations and clearly separated human-review notes.

## 8. Pitfalls

- No `target` in the json, so every claim is "needs review"; the hosted check may also show red for workflow reasons.
- `claim.json` carries only an interval, so the README must say which $n$ and which metric (HSPR or RSPR) the
  interval refers to.
- Quotient searches (fix the source, identify cherry swaps) must preserve distances. PR authors justify this via
  automorphisms that fix the source; check the argument, not only the code.
- Rank moves are allowed only between consecutive ranks **not joined by an edge**. HSPR regrafting onto the edge
  that just absorbed the suppressed vertex is a no-op.
- Memory: 57 million vertices at $n=9$ fit at 1 byte each, but naive Python dicts will not. Use NumPy arrays and
  perfect hashing of ranked trees.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 3 of 3 confirmed. R1: Crossref (Bull. Math. Biol. 86(3), art. 24, 2024) and the Europe PMC full text (Theorem 2, Theorem 4 (connectedness, whose proof gives the path algorithm), Corollary 2 bound 2(n−2), Theorem 6 ⌈n/2⌉, Lemma 1, Lemma 6 ⌈(n−1)/2⌉, Theorems 8 and 10, and the Discussion sentence on ⌊3(n−2)/2⌋ for n ≤ 7 being open in general). R2: GitHub README (Seidel, `get_diameter`, the memory warning beyond 7 leaves; the README calls the path algorithm "proof of Theorem 1", the published numbering is Theorem 4). R3: Crossref (J. Math. Biol. 82, art. 8, 2021) and Europe PMC abstract. No corrections.
- Numeric claims spot-checked: tree counts n!(n−1)!/2^{n−1} = 1,587,600 (n = 8), 57,153,600 (n = 9) and ≈ 2.57·10⁹ (n = 10); ball sizes and the 893 rankings (#57, #125, #131, #232) against the PR digest; the CI states (#57 and #125 evidence failure, #131 evidence success).
- Remaining unverified: the dossier author's BFS table (n ≤ 6); all the LtS diameter claims (n ≥ 8).
