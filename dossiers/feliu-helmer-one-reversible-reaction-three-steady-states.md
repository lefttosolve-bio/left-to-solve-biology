# Fully open networks with one reversible non-flow reaction: at most three positive steady states? (Feliu–Helmer Conjecture 4.1)

- **id**: `feliu-helmer-one-reversible-reaction-three-steady-states` · **challenge**: gene-regulation-signalling · **contract**: certified (a Lean proof is also accepted for the full statement)
- **Left to Solve status (2026-12-11)**: attempted (3 PRs, none merged). A Zenodo preprint dated 2026-12-09 claims a full proof of the conjecture. I checked its two-page argument line by line and found no gap (see §2). The problem is probably solved, pending human review.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

**Network (30)** of Feliu–Helmer. The species are X_1..X_n, with exponent vectors a, b ∈ Z_{≥0}^n and a_i ≠ b_i for every i.
- Reversible reaction: a·X ⇌ b·X, with rate ℓ1 forward and ℓ2 backward.
- Flow reactions: X_i ⇌ 0, with outflow c_i and inflow κ_i.

Positive steady states solve (b_i − a_i)(ℓ1 x^a − ℓ2 x^b) − c_i x_i + κ_i = 0 for i = 1..n, with x > 0.

The conjecture (FH Conjecture 4.1, verbatim): "we conjecture that the maximum possible number of positive steady states of the reaction network (30) is three."

What counts on Left to Solve:
- **Disproof**: a certified instance with at least 4 positive steady states, each isolated in a box.
- **Proof**: Lean. A Lean statement has been proposed in PR #239.
- **Partial progress**: the bound for an infinite explicit subfamily, or for all n = 2 pairs with entries ≤ M.

The problem file has **no machine-readable `target`**.

Notes on the statement:
- The problem says Proposition 4.6 "shows the count can only exceed three when max(a_−, b_+ + b_− − a_+) ≥ 2". As a logical consequence this is right, since the bound is that maximum + 2. But Prop. 4.6 also assumes a_+ > 0. The paper then takes the minimum with the symmetric bound: min(max(a_−, b_+ + b_− − a_+), max(b_+, a_+ + a_− − b_−)) + 2.
- The paper also **already proves the bound 3** in case (i) (Prop. 4.4: a_+ > 1 and a_− = 0, or symmetrically b_− > 1 and b_+ = 0). Joshi's characterisation gives monostationarity when neither a_+ > 1 nor b_− > 1.
- So the only open cases were the **mixed-sign** case (ii): (a_+ > 1 and a_− > 0) or (b_− > 1 and b_+ > 0), with both Gale bounds ≥ 4.
- Here a_± and b_± are sums of a_i, b_i over the indices with sgn(b_i − a_i) = ±1. This is FH eq. (32).

## 2. State of the art (verified)

- ✅ Feliu–Helmer [R1] (arXiv 1807.02991 v2; Bull. Math. Biol. 2019, doi 10.1007/s11538-018-00555-z). Read in the arXiv PDF:
  - Theorem 3.6(i): for the **irreversible** version, "There are at most three solutions if a+>1, and exactly one otherwise".
  - Prop. 4.4, reversible case (i), a_+ > 1 and a_− = 0: at most three positive solutions, and three are attained.
  - Prop. 4.5 gives finer conditions when a_i < b_i for all i.
  - Prop. 4.6: number of roots ≤ max(a_−, b_+ + b_− − a_+) + 2 (needs a_+ > 0). By symmetry, network (30) has at most min(…, …) + 2 positive non-degenerate steady states.
  - A CAD found the maximum to be 3 for these (a; b) pairs: n=2: [2,1;3,0], [2,2;4,0], [2,2;4,1], [2,2;5,1], [2,2;6,1], [2,3;3,2], [3,1;4,0]; n=3: [2,1,1;3,0,0], [2,3,1;3,2,0].
  - Remark 4.7: for n = 4, a = [2,3,3,6], b = [1,2,4,7], Prop. 4.6 gives ≤ 7.
  - Conjecture 4.1 (p. 19): maximum three.
- ✅ Joshi [R2] (arXiv 1207.6018) characterises when a fully open network with one non-flow reaction (reversible or irreversible) is multistationary, by an arithmetic condition on the stoichiometric coefficients. FH cite it as: ≥ 2 positive solutions for some rates **iff** a_+ > 1 or b_− > 1.
- ✅ **Claimed full proof, unrefereed**: T. Correia [R3], "At most three positive steady states in fully open mass-action networks with one reversible reaction". Zenodo, 2026-12-09, v1.0, DOI 10.5281/zenodo.24996497. The author states the proof was developed with OpenAI Codex, AI-reviewed, and (in v1.0) that human review and Lean verification are pending.
  - *Second agent:* newer versions exist, v2.0 (record 25010412) and v2.1 (record 25021451), both dated 2026-12-09. v2.0's description claims "a complete, zero-sorry Lean 4 formalization (1,510 library lines across 4 files plus a 132-line audit script, standard axioms only)" in GitHub `Toolbloxindex/solved-problems` (`research/feliu-helmer-fewnomial-crnt-three/verify/lean4`); v2.1 is an editorial revision (acknowledgements) with "all mathematical results, proofs, and verification artifacts unchanged". ⚠️ The Lean files were not reachable from this session (GitHub blocked) and are **not verified**.
  - **I read the whole argument.**
    - Put x_i(t) = r_i + s_i t, with r_i = κ_i/c_i, s_i = d_i/c_i and t the net flux.
    - Positive steady states are in bijection with roots of t = A(t)(1 − w(t)) on the interval I where all x_i > 0. Here A = ℓ1 x^a and w = (ℓ2/ℓ1)∏ x_i^{d_i}, so w'/w = Σ d_i²/(c_i x_i) > 0.
    - Without loss of generality w(0) < 1, after swapping a, b. Then every root lies in J = {t > 0, w < 1}.
    - On J, set H = log(A(1 − w)/t). Then tH' = U − 1 − V with U'' = −2Σ a_i r_i s_i²/x_i³ ≤ 0.
    - Every factor x_i^{d_i} has nonnegative first, second and third derivatives, so w', w'', w''' ≥ 0. Hence h = w'/(1−w) has h' > 0 and h'' ≥ 0, and V = t·h gives V'' = 2h' + t h'' > 0.
    - So tH' is strictly concave and has ≤ 2 zeros. H' has ≤ 2 zeros on J (t > 0), and by Rolle H has ≤ 3 zeros.
    - Sharpness: 2X ⇌ 3X with 0 ⇌ X at rates (6, 1, 6, 11) gives ẋ = −(x−1)(x−2)(x−3).
  - I re-derived each displayed identity and inequality and found no gap. The argument also covers degenerate steady states.
  - **Numerical stress test (mine)**: 4000 random instances with n ≤ 3, exponents ≤ 4 and mixed signs, using sign changes of the flux equation on I. At most 3 roots were ever found.
  - **Status**: very likely a valid proof of Conjecture 4.1. It is not peer-reviewed. A Lean formalization is *claimed* in Zenodo v2.0/v2.1 (unverified, see above); none is on LtS.
- ✅ Yao–Sadeghimanesh–England (arXiv 2407.01760, cited by the problem) is about positive-feedback criteria and an ML predictor for multistationarity. Its abstract does not touch steady-state counts for this family.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | E. Feliu, M. Helmer | Multistationarity and bistability for fewnomial chemical reaction networks | 2018/19 | Bull. Math. Biol. 81:1089–1121 | arXiv:1807.02991, doi:10.1007/s11538-018-00555-z | full PDF: network (30), eqs (31)-(32), Thm 3.6, Props 4.4–4.6, CAD table, Conj. 4.1, Rem. 4.7 |
| R2 | B. Joshi | Complete characterization by multistationarity of fully open networks with one non-flow reaction | 2013 | Appl. Math. Comput. 219(12):6931–6945, doi:10.1016/j.amc.2013.01.027 (Crossref-confirmed) | arXiv:1207.6018 | abstract |
| R3 | T. Correia | At most three positive steady states in fully open mass-action networks with one reversible reaction | 2026 | Zenodo preprint v1.0 (unrefereed); later versions 2.0/2.1 (records 25010412, 25021451) | doi:10.5281/zenodo.24996497 | full PDF (4 pp.), proof checked line by line |
| R4 | S. Yao, A. Sadeghimanesh, M. England | Understanding multistationarity of fully open reaction networks | 2024/25 | arXiv; Bull. Math. Biol. 87(12) (2025), doi:10.1007/s11538-025-01537-8 | arXiv:2407.01760 | abstract only: not about counts |

## 4. Methods tried in the literature, and why they stall

- **Gale duality / fewnomial reduction** [R1]. The n equations reduce to one univariate function g̃1(y1) on an interval (0, k_−).
  - Case (i), all signs equal: Descartes' rule on a Runge-type function sequence gives sign pattern +,−,+,−, hence ≤ 3.
  - Mixed signs: the same technique only gives Ω + 2 sign changes, with Ω = max(a_−, b_+ + b_− − a_+). This is why the bound stalled at 4, 5, ….
- **CAD** [R1]: only for a handful of small (a, b), since it is doubly exponential.
- **Correia's fix** [R3]: work in the flux variable t, and use log-concavity of a scaled function instead of sign counting. The key point is that every factor x_i^{d_i}, for either sign of d_i, has nonnegative derivatives up to order 3 on the relevant interval, which makes V convex. This kills the mixed-sign difficulty uniformly in n.

## 5. Computations, software, code, OEIS

- **My classification** of n = 2 ordered pairs with a_i ≠ b_i, using only the paper's theorems (Joshi ≤ 1; Prop. 4.4 case (i); Prop. 4.6 with the min of the two symmetric bounds):
  - Entries ≤ 3: 144 pairs. 92 are monostationary, 30 are case (i), 4 are settled by Prop. 4.6, and 18 remained open with Gale bound 4 or 5. Example: (2,3)→(3,2), which is in the FH CAD list.
  - Entries ≤ 4: 400 pairs, of which 94 remained open.
  - Script: scratchpad `gene/mycheck/` (inline). This is what PR #182's "41 more" should be compared with.
- **Stress test** of the ≤ 3 bound: scratchpad `gene/mycheck/fh_stress.py`.
- **Correia replay archive**: Zenodo files `feliu-helmer-fewnomial-crnt-three-replay.tar.gz`, plus the GitHub repo Toolbloxindex/solved-problems, which I did not open. The proof itself needs no computation.
- **OEIS**: not applicable.

## 6. History on Left to Solve

- **Merged**: none.
- **Open PRs**:
  - **#62** (theopavlove-1). Claims max = 3 for the family a = (0,2), b = (1,3) via a Descartes count, plus an instance with exactly 3 at rates (12, 6, 14, 8, 3, 1). CI: route success, evidence failure, others skipped.
    - **Already covered by the paper.** d = (1,1) is all-positive, so a_− = 0 and a_+ = 2 > 1. This is case (i), so Prop. 4.4 already gives ≤ 3.
    - The README's "Gale bound 4 does not decide" ignores Prop. 4.4, so the result is not new.
  - **#182** (Zjjj10-1, builds on #62). Claims ≤ 3 for every n = 2 pair with entries ≤ 3 (144 pairs) via Descartes certificates and one concavity argument. CI: evidence failure.
    - Its README reads Prop. 4.6 as "max(0, Σb − Σa) + 2". That is not the paper's formula: b_+ + b_− − a_+ = Σb − a_+, and the formula also involves a_−. So its accounting ("102 settled by Prop. 4.6") does not match mine (§5).
    - Claimed in PR #182, not independently verified.
  - **#239** (darbybailey). Proposes `Statements/feliu-helmer-one-reversible-reaction-three-steady-states.lean`: every finite set of distinct positive solutions has cardinality ≤ 3. The author says a Lean proof is ready for a follow-up PR (claimed, not verified). No CI checks are recorded.
    - The statement shape looks faithful. It quantifies over n, a, b with a_i ≠ b_i and positive κ, c, l, r. Note that `T : Finset` avoids assuming finiteness.
- **CI note.** The problem has no `target`, so every certified claim exits 3, which shows as an evidence "failure" (seen in the PR #56 log for another problem, same mechanism).
- **Closed**: none.
- **Duplication / conflict**: #62 duplicates Prop. 4.4. If Correia's proof [R3] is accepted, all partial-progress PRs become moot.

## 7. Suggested first steps for an agent

1. Read Correia's 2-page proof [R3] and check it yourself; it is short. Points to scrutinise:
   - the bijection t ↔ x(t) when some d_i = 0. The problem excludes d_i = 0, which helps.
   - the reduction to w(0) < 1 by swapping a ↔ b.
   - that J is an interval.
   - the sign of x_i^{d_i}'s third derivative for d_i < 0.
2. The most valuable LtS contribution is a **Lean formalisation** of that proof against a reviewed statement (PR #239's, or a maintainer's).
   - Mathlib has Rolle (`exists_deriv_eq_zero`), strict concavity and `StrictConcaveOn` results. A concave function with three zeros is the key lemma. You need: "a strictly concave function on an interval has ≤ 2 zeros", and "f with k+1 zeros ⇒ f' has k zeros".
   - Expect real work on derivatives of products of real powers (zpow) with signs.
3. Credit Correia's preprint explicitly in any LtS submission.
4. Do **not** search for 4-steady-state counterexamples. The proof, plus my stress test, makes that futile.

## 8. Pitfalls

- Count only steady states with all x_i > 0. In the flux variable these are the roots on I ∩ J, not all real roots.
- The paper's a_±, b_± are **sign-class sums** (eq. 32), not totals. Several PRs mis-simplify them.
- Prop. 4.4 already settles case (i). Claims about the families a < b or a > b coordinatewise are not new.
- No `target` in the JSON means a maintainer decides. A Lean proof route needs a reviewed `Statements/` file first, and PR #239 proposes one.
- The proof covers degenerate (non-simple) steady states as well. A counterexample would need 4 *distinct* ones, which the proof excludes.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 4 of 4 confirmed (R1 arXiv v2 PDF + Crossref: Bull. Math. Biol. 81(4):1089–1121; R2 arXiv + Crossref; R3 Zenodo API + v1.0 PDF; R4 arXiv API + Crossref). Corrections: R2 venue confirmed with DOI; R4 title/venue filled in; R3 has newer versions 2.0/2.1 that **claim a zero-sorry Lean 4 formalization** (not verified; repository unreachable here) — the dossier said "not in Lean", now qualified.
- Numeric/textual claims spot-checked in R1: Conjecture 4.1 wording ✅; Thm 3.6(i) "at most three solutions if a+ > 1, and exactly one otherwise" ✅; Prop. 4.4 (a+ > 1, a− = 0) ✅; Prop. 4.6 bound max(a−, b+ + b− − a+) + 2 with a+ > 0, and the symmetric min(...) + 2 ✅; CAD table (n = 2: [2,1;3,0], [2,2;4,0], [2,2;4,1], [2,2;5,1], [2,2;6,1], [2,3;3,2], [3,1;4,0]; n = 3: [2,1,1;3,0,0], [2,3,1;3,2,0]) ✅; Remark 4.7 example a = [2,3,3,6], b = [1,2,4,7] gives 7 ✅.
- R3 proof re-read: flux reduction, w'/w = Σ d_i²/(q_i x_i) > 0, reduction to w(0) < 1, U'' ≤ 0, nonnegative derivatives of x_i^{d_i} up to order 3 for both signs of d_i, V'' = 2h' + t h'' > 0, Rolle ⇒ ≤ 3 roots; sharpness example 6x² − x³ + 6 − 11x = −(x−1)(x−2)(x−3) re-expanded ✅. I also find no gap.
- PR history: digest shows #62, #182 (route ✔ / evidence ✘) and #239 (no checks) ✅; no results.json entry ✅.
- Remaining unverified: the claimed Lean formalization of R3; PR #182's 144-pair accounting; PR #239's statement file.
