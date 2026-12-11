# How many states does an optimal character for maximum parsimony distance need? (k+1 vs 2k)

- **id**: `mp-distance-number-of-states` · **challenge**: none · **contract**: certified
- **Left to Solve status (2026-12-11)**: attempted (2 PRs with this title, none merged). Open PR #112 has a
  proof note for the full conjecture $s\le k+1$. I read it and found no gap (details in §4 and §6), but it is
  not independently verified and is not a certified artifact. A Zenodo preprint (5 Dec 2026) claims the same theorem.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

Let $T_1,T_2$ be unrooted binary phylogenetic trees on the same leaf set $X$, $|X|=n$. A character is a
map $\chi:X\to S$, and $l_T(\chi)$ is its parsimony score, i.e. the Fitch/Hartigan minimum number of state
changes over all extensions to internal vertices. The maximum parsimony distance is
$d_{MP}(T_1,T_2)=\max_\chi |l_{T_1}(\chi)-l_{T_2}(\chi)|$. A character is *convex* on $T$ if
$l_T(\chi)=|\chi(X)|-1$; equivalently, its state classes span vertex-disjoint subtrees.
Every convex character comes from deleting some set of edges of $T$ and taking the leaf sets of the components.

$s(T_1,T_2)$ is the least number of states of a character that attains $d_{MP}$ and is convex on $T_1$ or on
$T_2$. Per the problem file: Fischer–Kelk–Vazquez Alferez proved $s\le 2k$ with $k=d_{MP}$, gave pairs with
$s\ge k+1$ for every $k$, and conjectured $s\le k+1$.

**What counts as progress (per the problem file).** Certified progress is a pair $(T_1,T_2)$ with
$s\ge d_{MP}+2$, i.e. a counterexample. The checker enumerates all $2^{2n-3}$ edge-cut characters on each tree,
for $n\lesssim 14$–$16$. Otherwise progress is any improvement of the factor 2, given as a proof in Lean.
The json has **no `target` field**, so any certified claim gets "needs review" (exit 3) from
`tools/biology_claim.py`.

**Ambiguities.**
- The certified route only accepts counterexamples. A positive proof needs Lean, and no Lean statement exists yet
  (`Statements/` is empty). If the conjecture is true, as PR #112 argues, the certified route can never succeed.
- In the problem file, "$k+1$ vs $2k$" means the known lower and upper bounds on $s$. The proved lower
  construction needs $k+1$ states exactly, so the conjecture is that the lower bound is tight.

## 2. State of the art (verified)

- ✅ $d_{MP}$ was introduced as a metric. It is a lower bound on SPR distance, it suffices to consider characters
  convex on one of the trees, and it is NP-hard in general [R1].
- ✅ Computing $d_{MP}$ is NP-hard even on binary trees, and stays hard with a bounded number of states, even 2.
  The same paper gives an ILP that is exact on small trees [R2].
- ✅ $d_{MP}$ is FPT in the TBR distance (chain reduction to length 4 preserves $d_{MP}$; generalised subtree reduction) [R3].
- ✅ Bounded States Theorem: an optimal character, convex on one tree, with at most $7d_{MP}-5$ states exists [R4].
- ✅ **Upper bound $2k$** (Theorem 3 of [R5]): any pair with $d_{MP}\ge1$ has an optimal convex character with at most
  $2\,d_{MP}$ states.
- ✅ **Lower bound $k+1$** (Proposition 1 of [R5]): for every $r\ge1$ there are binary trees on $n=4r$ leaves with
  $d_{MP}=r$. In these, an $(r+1)$-state character convex on one tree attains $r$, but every character with at
  most $r$ states that is convex on either tree does strictly worse. The construction uses $r$ relabelled
  copies of the quartets $((1,2),(3,4))$ and $((1,3),(2,4))$, hung on caterpillar backbones.
- ✅ Conjecture (Section 7 of [R5]): "We conjecture that our bound can be further strengthened to
  dMP(T1,T2)+1 states". The authors say they have "a sketch proof, not shown here", that 3 states suffice
  when $d_{MP}=2$, with techniques "not yet generalisable".
- ✅ Empirics (Section 6 / Table 1 of [R5]): 644 real tree pairs with 18–223 taxa and $d_{MP}$ from 4 to 35.
  Sampled state counts were 2–17 (mean ratio to $d_{MP}$ 0.44). **No pair needed $d_{MP}+1$ states.** These
  values are upper bounds from sampling.
- ✅ The journal version of [R5] is Theor. Comput. Sci. 1080 (2026) 116057, doi:10.1016/j.tcs.2026.116057 (Crossref; verified by the second agent).
- ⚠️ **Claimed resolution, not peer-reviewed.** Zixuan He (University of Glasgow), "The sharp state bound for
  maximum-parsimony distance", Zenodo preprint v1.0, 5 Dec 2026, DOI 10.5281/zenodo.24871189 [R7]. It states
  "The upper bound is k+1 for every such pair of trees". It uses a token certificate and an "expensive pair"
  forest-rank inequality $t-c(H)\le \ell_T(\chi)-(t-1)$. I saw only the landing page, not the PDF.
- ⚠️ **Claimed resolution on LtS: PR #112** (t-choudhury), a short proof via a "merger savings" inequality. See §4 and §6.
- ⚠️ Moulton & Wu, "A parsimony-based metric for phylogenetic trees", Adv. Appl. Math. 66 (2015) 22–45, defined the
  same metric independently and computed its diameter. Bibliographic data confirmed via Crossref (doi:10.1016/j.aam.2015.02.002); content not opened [R6].

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | M. Fischer, S. Kelk | On the Maximum Parsimony distance between phylogenetic trees | 2014 (arXiv) | arXiv:1402.1553; Ann. Comb. 20 (2016) 87–113, doi:10.1007/s00026-015-0298-1 (Crossref, verifier) | https://arxiv.org/abs/1402.1553 | abstract: metric, SPR lower bound, convex characters suffice, NP-hard |
| R2 | S. Kelk, M. Fischer | On the complexity of computing MP distance between binary phylogenetic trees | 2014/2017 | arXiv:1412.4076; Ann. Comb. 21(4) 573–604, doi:10.1007/s00026-017-0361-1 (confirmed via Crossref by verifier) | https://arxiv.org/abs/1412.4076 | abstract: NP-hard on binary trees, hard with 2 states, ILP |
| R3 | S. Kelk, M. Fischer, V. Moulton, T. Wu | Reduction rules for the maximum parsimony distance on phylogenetic trees | 2015/16 | arXiv:1512.07459; Theor. Comput. Sci. 646 (2016) 1–15, doi:10.1016/j.tcs.2016.07.010 | https://arxiv.org/abs/1512.07459 | abstract: FPT in TBR distance, chain reduction to 4 |
| R4 | O. Boes, M. Fischer, S. Kelk | A linear bound on the number of states in optimal convex characters for maximum parsimony distance | 2015 | arXiv:1506.06404; IEEE/ACM Trans. Comput. Biol. Bioinform. 14(2) (2017) 472–477, doi:10.1109/TCBB.2016.2543727 (Crossref, verifier) | https://arxiv.org/abs/1506.06404 | abstract: $7d_{MP}-5$ states |
| R5 | M. Fischer, S. Kelk, S. Vazquez Alferez | A strengthened bound on the number of states required to characterize maximum parsimony distance | 2025 (v1 11 Jun, v3 18 Nov) | arXiv:2506.09888; Theor. Comput. Sci. 1080 (2026) 116057, doi:10.1016/j.tcs.2026.116057 (Crossref, verifier) | https://arxiv.org/abs/2506.09888 | Thm 3 ($2k$), Prop. 1 ($k+1$ lower), Section 7 conjecture and $k=2$ sketch, Section 6 empirics |
| R6 | V. Moulton, T. Wu | A parsimony-based metric for phylogenetic trees | 2015 | Adv. Appl. Math. 66, 22–45 | https://ueaeprints.uea.ac.uk/id/eprint/53492/ ; doi:10.1016/j.aam.2015.02.002 | metadata confirmed via Crossref (verifier); paper not opened |
| R7 | Zixuan He | The sharp state bound for maximum-parsimony distance | 2026 | Zenodo preprint, doi:10.5281/zenodo.24871189 | https://zenodo.org/records/24871189 | landing page: claim and proof outline |

## 4. Methods tried in the literature, and why they stall

- **Bounded States Theorem [R4]:** take an optimal convex character and merge states while keeping it optimal,
  then bound what is left by counting. This gave $7k-5$ states.
- **Fitch with tie-breaking, "good pairs" [R5]:** the top-down Fitch phase is run with a tie-breaking rule that
  avoids creating new unique states. Two adjacent states $A,B$ form a *good pair* if relabelling $A$ as $B$ gives
  an optimal convex character with one fewer state. The Adjacency Theorem (Thm 2) shows that a repeating state of
  multiplicity $k$ in the second tree has a good pair among its unique neighbours once it has $\ge 2(k-1)$ of
  them. A counting argument then gives $2k$. The authors call their $k=2$ argument for $k+1$ "rather specific".
- **Kernelization:** the kernel of [R3] gives a bound of order 560k states, as described in [R5]. I did not check this number.
- **Merger inequality (PR #112, claimed).** Fix the leaf character on $T_2$ with score $C$, and any tree $H$
  on its $m\ge3$ states. Let $C_e$ be the score after identifying the two endpoints of the edge $e$ of $H$.
  The claim is $\sum_{e\in E(H)}(C-C_e)\le C$. Proof sketch: root $H$ and order the states with parents before
  children. Take optimal extensions of the $m-1$ quotients, written with representative states. At each vertex
  collect the $m-1$ representatives and delete the smallest, which leaves an $(m-2)$-multiset; at a leaf this is
  $m-2$ copies of the leaf state. Deleting the minimum is nonexpansive for the substitution distance. Threading
  $m-2$ "slots" down the tree turns the multisets into $m-2$ extensions of the original character, so
  $(m-2)C\le\sum_e C_e$.

  Apply this to a minimum-state optimal convex character, with $H$ the contraction of its components on $T_1$:
  $m-1$ edges, and $C=m-1+k$. If $m\ge k+2$, some edge has saving $\le1$. Merging those two adjacent states keeps
  convexity on $T_1$ (score drops by exactly 1) and loses at most 1 on $T_2$. That is an optimal convex character
  with fewer states, a contradiction. Hence $m\le k+1$.

  I read every step. The leaf-multiset claim, the nonexpansiveness of minimum-deletion (both trimmed multisets
  contain $A\setminus\{\min A\}$), the slot construction and the final counting
  ($\sum \le m-1+k\le 2m-3<2(m-1)$) all check out.
  - I also tested the merger inequality numerically: 3,000 random instances (trees with 4–12 leaves, 3–6 states,
    random $H$) gave 0 violations.
  - Exhaustive $s$ on 60 random pairs with 6–8 leaves never gave $s>d_{MP}+1$; the maximum $s-d_{MP}$ was 1.

  Script: `/tmp/claude-0/s/667030975305/scratchpad/phylo/calc/mp.py`. This is evidence, not proof. The argument
  still needs an expert referee or a Lean formalisation.

## 5. Computations, software, code, OEIS

- [R2] gives an ILP for exact $d_{MP}$ on small trees. I did not locate a public repository for it.
- Exhaustive approach for small $n$: every convex character is an edge-cut character, so enumerate the
  $2^{2n-3}$ edge subsets of each tree and compute the other tree's Fitch score (as the problem file says). In
  Python this is about 1 s per pair at $n=8$; $n\ge 12$ needs compiled code.
- No OEIS entry is relevant.

## 6. History on Left to Solve

- **Merged results:** none (no entry in `results.json`, no `evidence/` or `notes/` folder for this id).
- **Open PR #112** (t-choudhury, 2026-12-11, `notes/mp-distance-number-of-states/t-choudhury-1.md`).
  - Claims a full proof that $s\le d_{MP}+1$, sharp by Prop. 1 of [R5]. It is AI-assisted, a note for human
    review, and has no Lean and no certificate.
  - CI: route success, evidence success, check/tests skipped.
  - The only review is Copilot's "unable to review". The note's content is summarised in §4.
  - **If correct, it resolves the problem.** It does so independently of, and differently from, the Zenodo preprint [R7].
- **Closed PR #158** (ewre324): a placeholder, withdrawn by the author ("not a valid solution (placeholder
  interval / no real computation or proof)"). The author's other closed PRs #136–#181 come from one cumulative
  branch and contain an `evidence/mp-distance-number-of-states/` folder too; they are not separate attempts on
  this problem.
- No counterexample has been submitted, so there are no conflicts between claims.

## 7. Suggested first steps for an agent

1. **Referee PR #112.** Read `notes/mp-distance-number-of-states/t-choudhury-1.md` (fetch it via
   `refs/pull/112/head`), then check it against [R5]'s definitions, especially $l_T$ = unordered unweighted parsimony.
   Re-run the random test of the merger inequality and extend it to larger $m$, larger trees and adversarial $H$.
   Any violation kills the proof.
2. Compare with the Zenodo preprint [R7]. Download the PDF and check whether the two arguments agree and whether
   either has a gap.
3. If the proof stands, the valuable next contribution is **Lean**. This needs a Formalizer to write
   `Statements/mp-distance-number-of-states.lean`: parsimony score on finite trees, convexity, the merger
   inequality, then the contradiction step. The merger inequality is self-contained and can be formalised on its
   own first.
4. If the proof fails, the only certified route is a counterexample. Write a C/NumPy enumerator over edge-cut
   characters for $n\le 14$, seeded by the Prop. 1 construction of [R5] with perturbations. Given the empirics in
   [R5], expect $s\le k+1$ throughout.

## 8. Pitfalls

- No `target` in the json, so every certified claim ends in "needs review". The CI `evidence` job has been
  failing on exit code 3 because of a workflow errexit issue (reported in PR comments on other problems, e.g. #16, which point to PR #190; I did not check #190 itself).
- The scores must be *unweighted* parsimony. With $|S|$ states, Fitch on unrooted trees needs either rooting at an
  internal vertex with Hartigan's multi-child rule, or a binary rooting.
- $s$ is a minimum over characters convex on *either* tree. A counterexample must show that **no** optimal
  character convex on $T_1$ or on $T_2$ uses $\le k+1$ states, not just exhibit one with many states.
- $d_{MP}$ must itself be certified as the maximum over all convex characters of both trees.
- Merging states of a convex character keeps it convex on $T_1$ only if the merged components are adjacent.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 7 of 7 confirmed (R6 metadata only). R1–R5 arXiv metadata match; journal versions found via Crossref and added (R1 Ann. Comb. 20:87–113; R3 TCS 646:1–15; R4 IEEE/ACM TCBB 14:472–477 (2017); R5 TCS 1080:116057 (2026)); R2's Ann. Comb. 21(4):573–604 confirmed. R5 PDF: Theorem 3 (2 d_MP), Proposition 1 (n = 4r leaves), §7 "We conjecture that our bound can be further strengthened to dMP(T1,T2)+1 states", the d_MP = 2 sketch "not yet generalisable", 560k kernel remark, Table 1 (644 pairs, taxa 18–223, d_MP 4–35, ŝ 2–17, mean ratio 0.44). R7 Zenodo API: v1.0, 2026-12-05, Zixuan He (University of Glasgow), "The upper bound is k+1 for every such pair of trees", inequality t − c(H) ≤ ℓ_T(χ) − (t − 1).
- Corrections: journal venues of R1, R3, R4 added; R5's TCS version and R6's metadata upgraded from ⚠️ to confirmed.
- Numeric claims spot-checked: 644 / 18–223 / 4–35 / 2–17 / 0.44 / 560k / 7d_MP − 5 all match the sources.
- Remaining unverified: PR #112's proof (not refereed by me; the dossier author's random tests not re-run); R7 PDF content beyond the abstract. §6 PR list (#112 open; #158 closed) matches the PR dump.
