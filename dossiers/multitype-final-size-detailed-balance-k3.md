# Interior maximisers of the multitype SIR final size under detailed balance (Bizzotto–Ball–Britton Conjecture 3.1, k = 3)

- **id**: `multitype-final-size-detailed-balance-k3` · **challenge**: `epidemics` · **contract**: lean
- **Left to Solve status (2026-12-11)**: attempted (3 open PRs, none merged). PR #111 contains a statement plus a **zero-sorry proof that CI's `check` job compiled and accepted**: "kernel accepted; proves Statements/... exactly". The statement still needs human review, so this is likely solved pending review.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

**Setting.** There are types j = 1..k with fractions π_j > 0 and a mean-contact matrix M ≥ 0 with row sums r. Detailed balance says π_i m_ij = π_j m_ji.

**Final size.** The final sizes τ solve 1 − τ_j = exp(−Σ_i π_i τ_i m_ij/π_j) (largest solution) [R1, eq. (3)]. Under detailed balance this becomes 1 − τ_j = exp(−Σ_i τ_i m_ji) [R1, eq. (12)], i.e. 1 − τ = exp(−Mτ). The overall final size is τ̄ = Σ π_j τ_j.

**Theorem 3.5 of [R1] (verified):**
- min_i π_i t_{r_i} ≤ τ̄ ≤ τ*.
- τ* = 0 if all r_i ≤ 1.
- Otherwise τ* = Σ_i π_i [1 − λ*/(1+λ* r_i)]_+, where λ* > 0 is the unique positive root of eq. (11):

      Σ π_i [log((1+λ r_i)/λ)]_+ = Σ r_i π_i [1 − λ/(1+λ r_i)]_+.

- The bounds are sharp for general M, not necessarily under detailed balance.

**Theorem 3.7 of [R1] (verified).** Write f_i = 1/(1−τ_i) − r_i. Suppose some M ∈ M^DB_{π,r}, some A and some c > 0 satisfy:
- (i) τ_i > 0 and f_i = c for i ∈ A;
- (ii) τ_i = 0 and c + r_i ≤ 1 for i ∉ A.

Then τ̄ attains τ*.

**Conjecture 3.1 of [R1] (verified wording).** Let M^DB_{π,r}(A) be the set of M ∈ M^DB_{π,r} with m_ij = 0 "for all i, j ∉ A". Suppose M = argmax τ̄ over M^DB_{π,r} belongs to the interior of M^DB_{π,r}(A) for some A. Then (i) and (ii) of Thm 3.7 hold, and τ̄ attains the bound of Thm 3.5. The paper says the conjecture "holds when k = 2 ... and a similar argument shows that it holds when k > 2 and A has cardinality 2".

**LtS target.** The case k = 3, |A| = 3. Then M^DB(A) is the full admissible set, a 3-dimensional polytope in the 6 entries of the symmetric matrix S_ij = π_i m_ij with 3 row-sum constraints. Its interior means all entries are strictly positive.

**Ambiguity / apparent error.** If all r_i ≤ 1, then for every admissible M the spectral radius of M is at most max r_i ≤ 1 (M ≥ 0 with row sums r). Hence τ ≡ 0 for every M: every admissible M is a maximiser, including interior ones, and conclusion (i) (τ_i > 0) fails.
- So the conjecture as literally stated needs the supercritical assumption ∃ i, r_i > 1. Alternatively, "M = argmax" can be read as requiring a unique maximiser, which fails in the subcritical case.
- The problem file's statement inherits this gap.
- PR #111 points it out, and its Lean statement splits the two regimes.
- Statement PRs #49 and #82 omit the split. As far as I can see from their text, they are **false as written** in the subcritical regime. Example: π_i = 1/3, r_i = 1/2, M_ij = 1/6, as noted in #111.

## 2. State of the art (verified)

- ✅ [R1] solves k = 2 completely (Thm 3.6, monotonicity in the single free parameter θ). The summary table at the start of Section 3 lists "k > 2 open" for τ̄ under detailed balance with known row sums. Conjecture 3.1 is "based on numerical evidence"; the paper gives no explicit maximiser for k ≥ 3.
- ✅ arXiv listing (checked 2026-12-11): only v1 (27 Feb 2026) and v2 (9 Mar 2026). No later version and no published resolution found by web search.
- Claimed in PR #111 (not independently verified beyond CI): a complete Lean proof for k = 3, |A| = 3 with the supercritical/subcritical split. CI log: statement "ACCEPTED - the statement compiles ... it still needs a human review of the translation"; proof "ACCEPTED - kernel accepted; proves Statements/multitype-final-size-detailed-balance-k3.lean exactly; axioms within propext, Classical.choice, Quot.sound".

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | A. Bizzotto, F. Ball, T. Britton | Bounds on R0 and final epidemic size when the next-generation matrix M is only partially known | 2026 | arXiv preprint (v2, 9 Mar 2026) | arXiv:2602.23885 | Downloaded v2 PDF. Read eqs (3), (11), (12), Thms 3.5, 3.6, 3.7, Conjecture 3.1, the table of open cases, and the free-parameter count k(k−1)/2. |

No other source was needed or found.

## 4. Methods tried in the literature, and why they stall

- k = 2: one free parameter θ. [R1] differentiates the implicit final-size equations ((30)–(33) in the proof) and analyses the sign of τ̄'(θ).
- k > 2: there are k(k−1)/2 free parameters, and [R1] gives only the sufficient Thm 3.7 and the conjecture. The natural route for an interior maximiser is first-order (KKT/Lagrange) conditions.
  - Differentiate 1 − τ = exp(−Mτ) implicitly along admissible directions. These are symmetric perturbations H of S = diag(π)M with zero row sums, spanned for k = 3 by "edge" moves on the pairs (a, b).
  - Then show that stationarity forces f_i to be constant.
- PR #111 does exactly this:
  - Knaster–Tarski for the greatest fixed point.
  - A positive-definite Jacobian K, via a quadratic identity.
  - A perturbation along each edge direction H^(ab), giving (w_a − w_b)(τ_a − τ_b) = 0 with Kw = π, from which it derives the common c.
  - λ = 1/c solves eq. (11), and uniqueness of λ comes from strict antitonicity.
- The problem file itself says this "may turn out to be easy".

## 5. Computations, software, code, OEIS

- No published code. A quick numerical sanity check is easy in the sandbox:
  1. Parametrise S for k = 3 by its 3 off-diagonal entries.
  2. Compute τ by monotone iteration from τ = 1.
  3. Maximise τ̄ by grid search or Nelder–Mead.
  4. Compare with τ* from eq. (11), solved by bisection in λ.
- No OEIS relevance.

## 6. History on Left to Solve

- **Merged**: none.
- **Open PRs**:
  - **#49** (dreadloop): Lean statement only. CI: check success, route success. Omits supercriticality, so it appears false for all r_i ≤ 1 (see §1). Interiority is encoded as ∀ i j, 0 < M i j.
  - **#82** (gabriellignelli): Lean statement only. CI: check success. Interiority is encoded as an ε-ball of constraint-preserving perturbations. Same supercriticality omission.
  - **#111** (brightburrow, "Builds-on: #49, #82"): corrected statement plus a 1094-line proof. CI: check success (compiled and audited, both files ACCEPTED), route success.
    - The conclusion in the supercritical case is ∀ i, 0 < τ_i; ∃ c > 0 with 1/(1−τ_i) − r_i = c; ∃! λ > 0 solving eq. (11); and τ̄ = Σ π_i max(1 − λ/(1+λr_i), 0).
    - It also proves ∃! τ (the greatest fixed point) for every admissible M.
- **Closed**: none.
- **Conflicts**: #49 and #82 conflict with #111 on the statement. #111 states a counterexample to their literal form. Only one statement can be adopted, and #111's looks like the faithful and provable one. A reviewer should still check:
  - (a) that ∀ i j, 0 < M i j is the intended "interior" (it is the relative interior of the polytope when that polytope is 3-dimensional);
  - (b) that `TauStarEq` matches eq. (11) with [·]_+ written as max(·, 0) (it does, by my reading of both);
  - (c) that the maximiser hypothesis quantifies over all admissible M′ with their greatest fixed points (it does).

## 7. Suggested first steps for an agent

1. Do not start a new proof. Review PR #111's statement against the text of [R1] (§1 above) and report any translation issue. If it is accepted, the problem is solved for k = 3, |A| = 3.
2. Natural follow-ups, if the maintainers want them as new problems:
   - k = 3 with |A| = 2 (the paper says this follows "by a similar argument");
   - general k with |A| = k (the PR #111 argument looks dimension-independent: K positive definite and edge directions);
   - the existence question: for which (π, r) is the maximiser interior at all? (The conjecture is conditional.)
3. A numerical check that interior maximisers exist for some (π, r) with k = 3 would show the theorem is not vacuous. This is cheap with NumPy.

## 8. Pitfalls

- The subcritical case (all r_i ≤ 1) makes the literal conjecture false; see §1.
- "Largest solution" of the final-size equation: τ = 0 is always a solution. The relevant one is the maximal fixed point, which is not necessarily unique in degenerate reducible cases. Interiority (all m_ij > 0) makes M irreducible.
- A Lean proof is only checked against the statement in the same PR. Statements need human sign-off before a proof counts.
- [x]_+ inside eq. (11): types with r_i small enough are inactive (τ_i = 0). For |A| = 3 all are active, and this must be derived rather than assumed.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 1 of 1 confirmed (arXiv:2602.23885: title, authors Bizzotto–Ball–Britton, v1 27 Feb 2026 / v2 9 Mar 2026). In the PDF I re-read eqs (3), (11), (12), Thm 3.5, Thm 3.7, Conjecture 3.1 (verbatim), the "k > 2 open" entries of the summary table, and the sentence that the conjecture holds for k = 2 and, by a similar argument, for |A| = 2. Corrections: none.
- Numeric claims spot-checked: the free-parameter count k(k−1)/2; the subcritical argument (all r_i ≤ 1 ⇒ ρ(M) ≤ 1 ⇒ τ ≡ 0, so conclusion (i) fails). The example π_i = 1/3, r_i = 1/2, M_ij = 1/6 matches PR #111's text.
- §6 checked against results.json (no entry) and the PR digest: #49, #82 and #111 are open, all with check success. #82's text confirms the ε-ball interiority encoding.
- Remaining unverified: the CI log wording quoted for #111 (only the check status is visible in the digest), and the Lean proof itself.
