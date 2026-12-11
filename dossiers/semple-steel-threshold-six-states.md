# Threshold for defining binary trees with the minimum number of r-state characters (is n_6 = 19?)

- **id**: `semple-steel-threshold-six-states` · **challenge**: none · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted (2 genuine open PRs, none merged).
  - PR #50 certifies $19\le n\le24$ by explicit per-shape witnesses.
  - **PR #117 claims $19\le n\le 902$.** Combined with Li–Long's upper bound $n_6\le902$, this would give
    **$n_6=19$**, i.e. Li–Long's conjecture for $r=6$. Neither claim is independently verified here.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

**Definitions.**
- A character is a partition of $X$.
- A set $C$ of characters *defines* a phylogenetic $X$-tree $T$ if $T$ is the unique phylogenetic $X$-tree on
  which all of $C$ is convex. Uniqueness is among all phylogenetic $X$-trees, including non-binary ones.
- Semple–Steel: a binary $T$ on $n$ leaves needs at least $\lceil (n-3)/(r-1)\rceil$ characters with at most $r$ states.
- $d_r(n)$ is the maximum, over binary trees on $n$ leaves, of the minimum size of a defining set of $r$-state characters.
- $n_r$ is the least $N$ with $d_r(n)=\lceil (n-3)/(r-1)\rceil$ for all $n\ge N$.

**Known (per the problem file, verified below):** $n_4=13$, $n_5=16$, and
$3r+1\le n_r\le\lceil 64(r-1)\log_2(r+1)\rceil+3$ for $r\ge4$, so $19\le n_6\le 902$.
The conjecture (Li–Long) is $n_r=3r+1$ for all $r\ge4$.

**Certified progress.**
- (a) A counterexample: some $r\ge6$, $n\ge3r+1$, and a binary tree with no defining set of size
  $\lceil (n-3)/(r-1)\rceil$. The checker must exclude *all* convex covers, not just edge-cut characters, and needs
  SAT/UNSAT-style certificates.
- (b) For $r=6$, explicit optimal defining sets for every binary shape with $19\le n\le N$. The quantity is the
  largest certified $N$.
- A full proof of $n_6=19$ needs Lean.

The json has **no `target`**, so every claim needs maintainer review.

**Notes on the statement.**
- The problem file calls the conjecture "Conjecture 7.1". This matches the arXiv PDF of 2606.06905 (v1), which
  numbers it Conjecture 7.1, with Problems 7.2–7.3 and Theorem 1.1. (Correction by the second agent: an earlier
  version of this dossier said the problem file's numbering was wrong. The arXiv HTML rendering apparently numbers
  the same items 12, 13, 14 and 1.)
- Because $n_6\le 902$ is already proved, the problem file's goal (b) "largest $N$" becomes a **complete answer**
  for $r=6$ once $N\ge 902$ is certified: $n_6=19$ then follows from the published upper bound.

## 2. State of the art (verified)

- ✅ Semple–Steel lower bound $\lceil (n-3)/(r-1)\rceil$, cited as C. Semple and M. Steel, "Tree reconstruction
  from multi-state characters", Adv. Appl. Math. 28(2) (2002) 169–184, doi:10.1006/aama.2001.0772. The second
  agent confirmed the metadata via Crossref. I saw this citation in [R1] and [R2]; I did not open the paper itself.
- ✅ Bordewich–Semple [R3], SIAM J. Discrete Math. 29(2) (2015) 835–853, doi:10.1137/130924469. The bound is sharp
  for large $n$. For $r=4$, $\lceil (n-3)/3\rceil$ characters suffice when $n\ge13$, and at $n=12$ some tree is not
  defined by 3 characters, so $n_4=13$. I have these details from the search-result summary and from [R1]/[R2],
  which both credit $n_4=13$ to [R3]; the paper itself was paywalled or blocked.
- ✅ Huber–Moulton–Steel [R4], SIAM J. Discrete Math. 18(4) (2005) 835–843: four characters, with unbounded state
  counts, suffice to convexly define any phylogenetic tree, and three are not enough in general.
- ✅ The finer characterisation is due to Huber, Linz, Moulton and Semple, "Phylogenetic trees defined by at most
  three characters", cited as [13] in [R2] and [6] in [R1]. It says that three characters suffice iff there is no
  internal "snowflake", and two suffice iff there is no internal 3-star. (Correction by the second agent: an earlier
  version attributed this to [R4]. The HLMS paper itself was not opened.)
- ✅ Long–Wang [R2], arXiv:2508.15533 (21 Aug 2025):
  - $n_3=8$; a 7-leaf tree containing a 3-star is not defined by two 3-state characters.
  - For $r=5$, a 15-leaf counterexample and sufficiency for $n\ge16$, so $n_5=16$.
  - Methods: the Semple–Steel chordal-completion criterion, Buneman splits, and manual case analysis.
- ✅ Li–Long [R1], arXiv:2606.06905 (5 Jun 2026, v1), Theorem 1 (Theorem 1.1 in the PDF): $3r+1\le n_r\le\lceil64(r-1)\log_2(r+1)\rceil+3$
  for all $r\ge4$.
  - Upper bound: a linked edge-quartet certificate whose conflict graph has maximum degree
    $\le 16\lceil\log_2(m+2)\rceil+4$ ($m=n-3$ internal edges). Equitable colouring into $\lceil m/(r-1)\rceil$
    classes then gives edge-cut characters.
  - Lower bound: a snowflake obstruction (12-leaf snowflake plus extra leaves) at $n=3r$, where
    $\lceil(3r-3)/(r-1)\rceil=3$ but 3 characters cannot define the tree.
  - Conjecture 12 (PDF: 7.1): $n_r=3r+1$ for all $r\ge4$.
  - Problems 13 and 14 (PDF: 7.2, 7.3): does a bounded-degree linked certificate exist, and is there a constant-$C$ partition
    result? Either would give $n_r=O(r)$.
  - For $r=6$: $64\cdot5\cdot\log_2 7=898.3$, so the bound is $899+3=902$.
- ✅ No published exact value of $n_6$ was found. A search on 2026-12-11 turned up nothing later than [R1].

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | P. Li, Y. Long | An Explicit $O(r\log r)$ Threshold for Attaining the Semple–Steel Bound with $r$-State Characters | 2026 | arXiv:2606.06905 (v1, 5 Jun 2026) | https://arxiv.org/abs/2606.06905 | abstract; HTML: def. of $n_r$, Thm 1, Conj. 12, Problems 13–14, packing via edge-cut characters, reference list |
| R2 | Y. Long, T. Wang | Defining a phylogenetic tree with the minimum number of small-state characters | 2025 | arXiv:2508.15533 (v1) | https://arxiv.org/abs/2508.15533 | abstract and HTML: $n_3=8$, $n_5=16$ (counterexample at 15), methods |
| R3 | M. Bordewich, C. Semple | Defining a phylogenetic tree with the minimum number of r-state characters | 2015 | SIAM J. Discrete Math. 29(2) 835–853, doi:10.1137/130924469 | https://epubs.siam.org/doi/10.1137/130924469 | bibliographic data confirmed via Crossref (second agent); ⚠️ $n_4=13$ from [R1]/[R2] only |
| R4 | K. T. Huber, V. Moulton, M. Steel | Four characters suffice to convexly define a phylogenetic tree | 2005 | SIAM J. Discrete Math. 18(4) 835–843 | doi:10.1137/S0895480102416696 | bibliographic data confirmed via Crossref (second agent); ⚠️ content not opened |
| R5 | OEIS | A000672: Number of 3-valent trees (= boron trees or binary trees) with n nodes | – | OEIS | https://oeis.org/A000672 | terms 0..30; Kelk's comment linking to unrooted binary shapes |

## 4. Methods tried in the literature, and why they stall

- **Chordal criterion** (Semple–Steel): $C$ defines $T$ iff $C$ is convex on $T$, distinguishes every internal
  edge, and its partition intersection graph has a unique minimal restricted chordal completion. This is exact but
  costly to search over.
- **Explicit constructions per $r$** ([R3] for $r=4$, [R2] for $r=3,5$): hand case analysis by the length of the
  longest internal path. This gets harder as $r$ grows.
- **Quartet certificates plus equitable colouring** [R1]: general in $r$, but the log factor in the conflict-graph
  degree bound forces $n\gtrsim 64(r-1)\log_2(r+1)$. Removing the log (Problem 13) would give $O(r)$, but not the
  exact $3r+1$.
- **Edge-cut characters only.** Every construction above uses characters obtained by deleting $\le r-1$ internal
  edges, i.e. a colouring of the internal edges with adjacent edges in different colours. That is enough for
  *upper* bounds (constructions). For a counterexample you must also exclude non-edge-cut convex characters (see the
  problem file's verify note).

## 5. Computations, software, code, OEIS

- The number of unrooted binary shapes with $n$ leaves is A000672$(n-2)$ [R5]: 5098, 11020, 23846, 52233, 114796,
  254371 for $n=19..24$. They sum to **461,364**, matching PR #50's count (my arithmetic from the OEIS terms).
- Uniqueness test used in PRs #50 and #117:
  1. A partition is convex on a binary tree iff no edge separates two of its blocks at once.
  2. Count the binary trees compatible with all characters by a memoised recursion over admissible clusters,
     capped at 2.
  3. Unresolved trees are excluded because any non-binary compatible tree has $\ge2$ compatible binary refinements.

  The reasoning in these steps looks right to me (not formally checked).
- No public code from the literature was found.

## 6. History on Left to Solve

- **Merged results:** none.
- **Open PR #50** (jaykobdetar, 2026-12-10; route success, **evidence failure**, probably the no-target exit-3 CI
  issue; reason not confirmed).
  - Claims $[24,24]$: every binary shape with 19–24 leaves (461,364 shapes) has a defining set of
    $\lceil (n-3)/5\rceil$ six-state edge-cut characters.
  - The verifier decodes the stored colourings and checks convexity, size, and uniqueness by an exact capped
    display count.
  - Shapes were cross-checked against a separate enumerator, and for 19–21 against NetworkX.
  - Local replay took 409 s on one core.
- **Open PR #117** (sobrien032, 2026-12-11; route success, evidence failure) claims $[902,902]$:
  - Sizes 19–399 are certified class by class from checked branch summaries, i.e. an inductive "restoration"
    proof whose hypotheses the program checks per branch class.
  - Sizes 400–902 use a swap construction with the degree bound $n-3>5+9\Delta$; the stated values are
    $\Delta\le41$ at 400 and $\le52$ at 902.
  - Default run 26 s, 146 MB.
  - The README states the consequence $n_6=19$ via [R1].
  - The README says a coordinator checked all 461,364 shapes for 19–24 directly, plus 461 sampled shapes at 61
    sizes from 25 to 902.
  - **Caveat:** above 24 leaves, definability is not tested shape by shape; it follows from a written combinatorial
    argument (forced-quartet leaf insertion). This argument is the crux and needs human review.
  - If correct, PR #117 **supersedes PR #50** and settles $n_6$.
- **Closed PR #180** (ewre324): a placeholder, withdrawn by the author. The author's other cumulative-branch PRs
  #136–#181 also touch this folder; they are not separate attempts.
- **Conflicts:** none. #50 and #117 agree on 19–24, and #117 extends the range. No counterexample has been claimed.

## 7. Suggested first steps for an agent

1. **Referee PR #117's restoration argument** (README §"Why the witnesses define the tree"):
   - Check the forced-quartet insertion lemma: if $x,a$ are in one state and $b,c$ in another, convexity forces
     $xa|bc$.
   - Check that the induction over branch classes really covers every shape. The centroid decomposition must
     enumerate each unrooted shape exactly once, and the "missing colour" bookkeeping must be right.
   - Then re-run `run.py` and the `--shape N RANK` spot checks with an independent uniqueness counter (the
     capped-count recursion is easy to rewrite from scratch).
2. Independently re-verify PR #50 for $n=19..21$ in the sandbox: about 190k shapes, feasible in Python within 10
   minutes if the uniqueness counter is efficient.
3. If #117 holds, the natural next problem is $r=7$: $n_7\ge22$, upper bound
   $\lceil 64\cdot6\cdot3\rceil+3=1155$ (my arithmetic, $\log_2 8=3$). Generalise #117's code to colour counts
   $r-1$, or attack Li–Long Problem 13 (bounded-degree linked certificates), which would give $n_r=O(r)$.
4. A Lean proof of $n_6=19$ is the stated final goal. It is realistic only for the per-shape lemma (convexity and
   forced quartets), not for the 902-size computation.

## 8. Pitfalls

- Definability means uniqueness among **all** phylogenetic $X$-trees, including non-binary ones. A capped count of
  binary displays is enough only together with the refinement argument.
- For a *counterexample*, excluding edge-cut characters is not enough: characters with singleton states and any
  convex cover must be ruled out (problem verify note). This is why counterexamples need SAT/UNSAT certificates.
- Adjacent internal edges cannot be distinguished by one character, so edge colourings must be proper on the line
  graph of the internal tree.
- The 1 MB output limit of the sandbox means witness archives must be regenerated on demand, not printed.
- `claim.json` is a bare interval: say clearly that $[N,N]$ is the endpoint of the verified range, not the value of $n_6$.
- No `target` in the json, so every claim is "needs review".

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 5 of 5 confirmed. R1 and R2: arXiv API and PDFs. R3 and R4: Crossref. R5: OEIS JSON.
  - R1 PDF: Theorem 1.1 bounds; the conflict-degree bound 16⌈log₂(m+2)⌉+4; the snowflake lower bound; Conjecture 7.1; Problems 7.2–7.3.
  - R2 PDF: n₃ = 8 with the 7-leaf 3-star counterexample; the 15-leaf counterexample for r = 5.
- Corrections:
  - (1) The problem file's "Conjecture 7.1" is the PDF numbering. The dossier wrongly called it a misnumbering; fixed.
  - (2) The snowflake / 3-star characterisation is by Huber–Linz–Moulton–Semple, not by Huber–Moulton–Steel [R4]; fixed.
  - (3) Crossref metadata added for R3, R4 and Semple–Steel 2002.
- Numeric claims spot-checked:
  - 64·5·log₂7 = 898.3, so the bound is 902.
  - A000672 terms for n = 19..24 are 5098, 11020, 23846, 52233, 114796 and 254371. They sum to 461,364, which matches PR #50.
  - PR #50 and PR #117 both show evidence failure and route success in the PR digest. #117's PR body has no technical summary, so the Δ ≤ 41 / 52 values come only from its README (not re-checked).
- Remaining unverified: the Bordewich–Semple and Huber–Linz–Moulton–Semple content; the correctness of PR #117's restoration argument.
