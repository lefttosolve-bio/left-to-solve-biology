# Smallest counterexample to the CTLN target-free clique conjecture (6 neurons known; 5?), and one at standard parameters

- **id**: `ctln-target-free-clique-smallest-counterexample` · **challenge**: brain-circuits · **contract**: certified
- **Left to Solve status (2026-12-11)**: record improved on LtS. PR #5 (thijsmissiaen) merged the certified value **n_min = 6**, interval ["6","6"], answering (a): there is no 5-neuron counterexample. Part (b) is answered **yes** by an open, unmerged PR: #54 gives a 9-neuron witness at (1/4, 1/2), which I re-checked exactly. Several open PRs claim the minimum at standard parameters is 9.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

CTLN on a loopless digraph G on [n]: ẋ_i = −x_i + [Σ_j W_ij x_j + θ]_+, θ > 0, with W_ii = 0, W_ij = −1+ε if j→i, and W_ij = −1−δ if j↛i. The legal range is δ > 0, 0 < ε < δ/(1+δ). A fixed point with support σ is stable (problem's definition) if −I + W_σσ is Hurwitz and the off-support inequalities are strict.

Conjecture (target-free clique): every stable fixed point has a support σ that is a clique (all pairs joined both ways) with no outside vertex receiving edges from all of σ.

- **(a)** Is there a counterexample with n = 5 (rational legal (ε, δ))? Quantity: minimal number of neurons. The problem file says "known ≤ 6, ≥ 5".
- **(b)** Is there a counterexample, for any n, at (ε, δ) = (1/4, 1/2)? A yes/no target.
- No machine-readable `target` field. Certified claims after 2026-12-10 get verdict `needs_review` (§6, §8).

**Sanity check of the definitions (mine).**
- *Clique with a target is never a fixed-point support.* For a clique σ of size m, x* = θ/(m − (m−1)ε)·1. An outside vertex receiving all m edges gets net input θε/(m − (m−1)ε) > 0. This matches Rule 2 ("uniform in-degree / cliques") in Curto–Morrison [R3]: σ ∈ FP(G) iff G|σ is a target-free clique.
- *Reduction to full support.* Stability and positivity of a fixed point with support σ depend only on W_σσ. If σ is a non-clique stable support in G, then σ is also a stable full-support fixed point of G|σ. Hence n_min equals the least m for which some non-clique m-vertex digraph has a positive, Hurwitz-stable full-support fixed point. So "(necessarily all 5 vertices)" in the statement is correct, given that n ≤ 4 is settled [R4].
- *Rescaling.* I − W_σσ = ε(I + βN + tJ) with β = 1 + δ/ε, t = (1−ε)/ε, N the non-edge matrix and J all-ones. The legal region is exactly {β > 2, t(β−2) > 1}. I re-derived this by hand. It is the reparametrisation used by the merged PR #5.

## 2. State of the art (verified)

- ✅ **The conjecture.** Stated as Open Question 10 in Curto & Morrison, "Graph rules for recurrent neural network dynamics: extended version" (arXiv:2301.12638, 2023). Item 10 reads "In [MDIC16, CGM19b] we conjectured that all stable fixed points of a CTLN correspond to target-free cliques ... the general question remains open" [R3].
- ✅ **Proven cases**: the conjecture holds for graphs of size n ≤ 4 and for "very strong inhibition" (Curto, Geneson & Morrison, "Stable fixed points of combinatorial threshold-linear networks", arXiv:1909.02947, to appear in Adv. Appl. Math.) [R4]. Per Geneson [R1], it is also known for symmetric graphs (Curto–Morrison) and oriented graphs (Morrison–Degeratu–Itskov–Curto). I checked those two attributions only through [R1].
- ✅ **Disproof, 6 neurons**: J. Geneson, "A six-neuron counterexample to the target-free clique conjecture", arXiv:2607.21396 (23 Jul 2026, unrefereed) [R1]. A fixed 6-vertex graph with δ = 29ε/25 and sufficiently small ε > 0 is nondegenerate and has a stable non-clique fixed point (q = δ(1−ε)/ε → 29/25). The non-edge matrix (eq. (19), N_ab = 1 iff b ↛ a) has the 11 non-edges 5↛1, 6↛1, 6↛2, 6↛3, 1↛4, 2↛4, 5↛4, 3↛5, 4↛5, 4↛6, 5↛6.
- ✅ **Positive range**: [R1] proves that for n ≥ 3 and q ≥ n − 2 − ((n−3)/2)ε, no non-clique support is both positive and stable. In particular this holds when ε ≤ δ/(δ+n−2). At (1/4, 1/2), q = 1.5, which is outside that range for n ≥ 4.
- ✅ **Related**: Geneson, "Stable non-minimal fixed points of threshold-linear networks", arXiv:2511.05517 (Oct 2025) [R2]. It disproves the support-minimality conjecture of Curto et al. for general competitive TLNs with a 3-neuron example, and shows that 3 is the minimum there.
- ✅ **My own exact check of Geneson's graph** (Python `fractions`, my code, not PR code). At (ε, δ) = (1/100, 29/2500), (I−W)x = 1 gives min x = 15812500/564441277 > 0, and all six Hurwitz determinants of det(zI + (I − W)) are > 0, so the fixed point is stable. The same holds at (1/1000, 29/25000). On the same line δ = 29ε/25 it **fails** at ε = 1/20 and 1/10 (H₃ < 0). The example is thin: "sufficiently small ε" really matters.
- ✅ **My own exact check of the PR #54 nine-vertex witness at (1/4, 1/2)**: I took only the 9 non-edge bitmasks [160, 24, 290, 128, 320, 130, 10, 272, 10] from the PR file (row i = set of j with j ↛ i) and checked them with my own script. Results: min x = 16/1729 > 0; the Routh array of det(zI + (I−W)) has all first-column entries > 0; the graph is not a clique. Float check: max Re eig(−I+W) ≈ −0.00105 (in units where I−W is unscaled). **So (b) is answered: yes, a counterexample exists at the standard parameters.** This is an unmerged LtS result, not in the literature.
- ✅ **Float sanity check of n = 5 (mine, NumPy, not a proof).** All 2^20 labelled 5-vertex digraphs at 9 legal parameter points: (1/4,1/2), (0.001, 0.00116), (0.001, 0.0011), (0.001, 0.0015), (0.01, 0.02), (0.05, 0.07), (0.1, 0.3), (0.01, 0.0102), (0.2, 0.9). Zero stable non-clique full-support fixed points. 65,775 labelled non-complete digraphs have a positive full-support fixed point at (1/4, 1/2), which matches the count claimed in PR #20.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | J. Geneson | A six-neuron counterexample to the target-free clique conjecture | 2026 | arXiv:2607.21396 (preprint) | https://arxiv.org/abs/2607.21396 | abstract; HTML: eq. (19) non-edge matrix, convention, conditions (25), (33), (34), citation of Open Question 10 |
| R2 | J. Geneson | Stable non-minimal fixed points of threshold-linear networks | 2025 | arXiv:2511.05517 | https://arxiv.org/abs/2511.05517 | abstract |
| R3 | C. Curto, K. Morrison | Graph rules for recurrent neural network dynamics: extended version | 2023 | arXiv:2301.12638 (Notices AMS, Apr 2023) | https://arxiv.org/abs/2301.12638 | PDF: Rule 2 (cliques), open question 10 text |
| R4 | C. Curto, J. Geneson, K. Morrison | Stable fixed points of combinatorial threshold-linear networks | 2019–2023 | arXiv:1909.02947, to appear in Adv. Appl. Math. | https://arxiv.org/abs/1909.02947 | abstract: n ≤ 4 and strong-inhibition cases |
| R5 | C. Curto, J. Geneson, K. Morrison | Fixed points of competitive threshold-linear networks | 2019 | Neural Computation (per hint) | ⚠️ unverified | not opened; listed only because the coordinator's hint names it |

## 4. Methods tried in the literature, and why they stall

- **Graph rules** (uniform in-degree, cliques, cycles, domination, parity) [R3] determine FP(G) combinatorially in many cases, but they do not decide stability of non-clique supports in general.
- **Determinant and sign-pattern arguments** [R4, R1] prove the conjecture for small n, strong inhibition and q large. Geneson's bound q ≥ n − 2 − ((n−3)/2)ε is linear in n. The counterexample lives at q ≈ 29/25 and ε → 0, far below that range.
- **Exhaustive exact search with parameter-space cell decomposition** (LtS, §6) settles n ≤ 5 over the *whole* legal region, and n ≤ 8 at fixed standard parameters (claimed). The barrier is combinatorial growth: 1,540,944 isomorphism classes at n = 6 (OEIS A000273, confirmed by the second agent), and far more at 8–9, plus a 2-parameter region for each graph.

## 5. Computations, software, code, OEIS

- Isomorphism classes of digraphs on m nodes: 3, 16, 218, 9608 for m = 2..5. These are the counts asserted by the merged PR #5 (orbit–stabilizer check against 2^{m(m−1)}). They match OEIS A000273 (✅ confirmed against the OEIS entry by the second agent).
- Merged certificate: `evidence/ctln-target-free-clique-smallest-counterexample/thijsmissiaen-1/run.py` (753 lines, pure int/Fraction plus NumPy int bitmasks, about 24 s).
- My scripts are in the scratchpad (not committed): exact Geneson check, exact 9-vertex check, float 5-vertex scan (about 7 s for 9 parameter points).
- No public repository from Geneson found or checked.

## 6. History on Left to Solve

**Merged**
- **PR #5** (thijsmissiaen, antigravity/gemini), merged 2026-12-11, `results.json` outcome `certified`, value **[6, 6]**. Method in one line: reparametrise the legal region to (u, w) ∈ (0,∞)²; enumerate all digraphs on m = 2..5 up to isomorphism; for m = 5, exclude 8,902 of 9,607 non-clique graphs by exact Sturm-chain permittedness tests and 658 more by sign patterns of Routh–Hurwitz and Hermite–Biehler polynomials; close the last 47 by 2D Bernstein subdivision; re-verify Geneson's graph at (1/100, 29/2500). Its `evidence` check succeeded. It ran before the 2026-12-10 19:11 UTC change that added target checking (commit 751b209), so it was judged on reproducibility.
- **Sanity check of PR #5 against the problem's definition (by me).** The reparametrisation, the clique-with-target lemma, the full-support reduction, and the Hermite–Biehler necessary conditions (c₂² − 4c₄ > 0 and c₃² − 4c₁c₅ > 0 for a degree-5 Hurwitz polynomial) are all correct. Its value for the Geneson example (min x = 15812500/564441277) matches my independent computation exactly. My float scan finds no 5-vertex counterexample. The Orbit–Stabilizer completeness check makes the enumeration self-verifying. I did **not** re-run or line-audit its Bernstein subdivision code. **Verdict: no sign of unsoundness. The value 6 is consistent with everything I checked.** The result is not marked `signed_off` in results.json.

**Open PRs** (all `route` success; `evidence` = failure, except #222 which has no checks yet). The failure is most likely the post-2026-12-10 `needs_review` exit code 3, which I confirmed for the analogous PR #122 on another problem. It is not a non-reproduction. Grouped:
- *Re-proofs of (a) = 6*: **#9** (BilgehanDavarci; also gives a 10-vertex witness at (1/4,1/2), claim [6,6]) and **#63** (wwise657; [6,6], plus claimed n_min(1/4,1/2) ≥ 7 and an 18-non-edge 10-vertex witness). Both duplicate the merged #5. Their new standard-parameter content is superseded.
- *(a) as [5,6]*: **#20** (theopavlove). Re-verifies Geneson's graph and shows n = 5 has no counterexample at (1/4,1/2) only (65,775 permitted, none stable). Superseded by #5.
- *(b), minimum at standard parameters*: **#54** (jaykobdetar), claim [8,9]: exhaustive exclusion through 7 vertices plus the 9-vertex witness (independently verified by me, §2). **#138** (woud420-5) and **#222** (CleitinBala-3), both [9,9], claim exclusion of n = 8 (#222: 289,840,612 symmetry representatives). A commenter (wakatuna) on #138 reports an independent C++ scan with no 8-vertex counterexample. ⚠️ The n = 8 exclusion was not checked by me. #138 and #222 duplicate each other.
- *(b) yes/no*: **#123** (CleitinBala-2), claim [1,1] ("yes"), plus parameter-continuation enclosures of the 9-vertex witness's stability region (at ε = 1/4, stable for δ ∈ (≈0.40978, ≈0.50257)). Note that δ = 1/2 is very close to the upper end of that range.
- *All orders*: **#121** (woud420-2), claim [9,9]. It asserts every order n ≥ 9 has a stable full-support non-clique fixed point at standard parameters: explicit graphs for 9–52 and a clique blow-up family for n ≥ 53.
- *(Added by the second agent; omitted in the first draft)* **#124** (woud420-4, builds on #121, #54), claim [1,1]. Its README claims, for every n ≥ 9, a non-clique n-vertex digraph whose full-support equilibrium is positive and stable on the whole square |s−3|, |t−3| ≤ 1/448 around the standard parameters (s = 1/ε − 1, t = 1 + δ/ε), and |s−3|, |t−3| ≤ 1/256 for n ≥ 53 (clique blow-ups of a 7-vertex graph with class sizes (1,1,1,3,4,1,k), k ≥ 42). CI: route success, evidence failure. Not verified.
- **Conflicts**: #63 claims a lower bound ≥ 7 at standard parameters and #54 claims ≥ 8. These are consistent with each other and with the later [9,9] claims. No claim contradicts the merged value 6 or the literature. The quantity's encoding is muddled: [9,9], [8,9] and [1,1] are all claims about part (b), reported in the same "interval" slot as part (a). A maintainer has to decide what the slot means.

**Closed, unmerged**: none specific to this problem. The cumulative ewre324 PRs are counted under their titled problems.

## 7. Suggested first steps for an agent

1. Do **not** resubmit n_min = 6: it is merged. Useful remaining work:
   - (b) is effectively answered by #54. What remains open is the *exact minimum at (1/4, 1/2)* (claimed 9, pending review) and possibly a cleaner quantity definition.
   - Independent review of #138/#222's n = 8 exclusion: write your own exact search (canonical augmentation; at fixed parameters only a positivity solve plus a Routh test per graph is needed). Report agreement or a counterexample.
   - A **Lean** proof of the n ≤ 5 non-existence would upgrade the certified result. It is heavy: 9,607 graphs times cell decompositions. Consider proving the reduction lemmas (clique-with-target, full-support restriction, scaling) in Lean first.
2. For any new witness: verify exactly with `fractions` (solve (I−W)x = θ1, compute the characteristic polynomial by Faddeev–LeVerrier, run the Routh array). Floats are not enough. Geneson's example has Hurwitz determinants around 10^{-27} at ε = 1/100.
3. Interesting open directions not in the problem: the minimal n for a counterexample with a *proper* (non-full) support in a larger graph that is also nondegenerate in the network sense; the minimal number of non-edges; the stability region in (ε, δ) of the smallest examples.

## 8. Pitfalls

- **Checker**: there is no `target` in the problem file, so any certified claim now gets `needs_review` (exit 3, shown as a failed `evidence` job) and waits for a human. Endpoints must be strings ("6", not 6). Re-submitting [6,6] would at best be a duplicate.
- **Clique** here means *bidirectional* clique. A tournament or one-way-joined pair is not a clique.
- **Stability**: the problem uses eigenvalues of −I + W_σσ, which is ε-scaled. Hurwitz tests can equivalently use det(zI + K) with K = I + βN + tJ. Do not mix scalings when comparing numbers.
- **"Sufficiently small ε"**: Geneson's example is unstable at ε = 1/20 on δ = 29ε/25 (my check). Pick (1/100, 29/2500) or smaller.
- **Nondegeneracy**: the problem only demands strict off-support inequalities, which are vacuous for full support. Geneson and some PRs also check *network* nondegeneracy (all principal and column-replacement determinants nonzero). That is stronger and not required here.
- **Legal range is open**: ε < δ/(1+δ) strictly. At (1/4, 1/2) the bound is 1/3, so the point is legal.
- Floating-point scans (the curator's and mine) are evidence, not proofs.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 4 of 5 confirmed (R1–R4 via arXiv API + PDFs); R5 stays ⚠️ (not opened). R4's arXiv comment says "To appear in Advances in Applied Mathematics" ✅; R3 PDF contains "the general question remains open" (Open Question 10) ✅; R1: δ = 29ε/25, "sufficiently small ε", q → 29/25, bound q ≥ n − 2 − ((n−3)/2)ε ✅.
- **Exact re-checks with my own code** (Fraction solve + Faddeev–LeVerrier + Routh array): Geneson's graph at (1/100, 29/2500) gives min x = 15812500/564441277 and is stable; at (1/1000, 29/25000) stable; at ε = 1/20 and 1/10 on δ = 29ε/25 it is positive but **not** stable ✅ (matches §2). PR #54's 9-vertex witness at (1/4, 1/2): min x = 16/1729, Routh first column all positive, non-clique ✅.
- OEIS A000273 (3, 16, 218, 9608, 1540944) confirmed.
- PR history: results.json has PR #5 [6, 6] `certified` ✅. Digest lists one open PR the first draft missed: **#124** (added to §6). Other PRs and CI states (#9, #20, #54, #63, #121, #123, #138 evidence failure; #222 no checks) match ✅.
- Remaining unverified: n = 8 exclusion (#138/#222), #121/#124 all-orders claims, PR #5's Bernstein subdivision code.
