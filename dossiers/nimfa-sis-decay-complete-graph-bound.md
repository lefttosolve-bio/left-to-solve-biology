# Network SIS epidemics (NIMFA): is the complete graph at threshold the slowest possible decay, y(t) ≤ 1/(1+t)?

- **id**: `nimfa-sis-decay-complete-graph-bound` · **challenge**: epidemics · **contract**: lean
- **Left to Solve status (2026-12-11)**: open. There are 3 PRs and none is merged: two competing Lean statements (#19, #76) and one proof (#30) of a special case.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

NIMFA (N-Intertwined Mean-Field Approximation) on a graph G with adjacency matrix A, curing rate 1 and effective infection rate τ:

  v_i' = −v_i + τ(1 − v_i) Σ_j a_ij v_j,   y(t) = (1/N) Σ_i v_i(t),   τ_c = 1/λ₁(A).

Conjecture 1 of Persoons–Sensi–Prasse–Van Mieghem [R1]: for every G, every τ ≤ τ_c(G) and every V(0),
  y(t; G, τ, V(0)) ≤ y(t; G, τ_c(G), u) ≤ y(t; K_N, τ_c(K_N), u) = 1/(1+t),
where u is the all-ones initial state.

- The first inequality follows from monotonicity of the cooperative system.
- **The content is the second inequality:** at its own threshold, from u, every graph satisfies y(t) ≤ 1/(1+t).

**What counts:**
- a Lean proof for all graphs;
- a certified counterexample (explicit G, rational τ ≤ 1/λ₁ certified exactly, a validated enclosure at a rational t₀);
- partial progress: Lean proofs for named non-regular classes (stars, paths, K_{a,b}) or for all graphs with N ≤ 4.

**Remarks.**
- For k-regular G at threshold, y = 1/(1+t) exactly (Lemma 8 of [R1]). So the conjecture only has content for non-regular graphs.
- Disconnected graphs: τ_c is set by the component with the largest λ₁, so other components are strictly subcritical. [R1] notes that the bound transfers to disconnected graphs.
- The contract is `lean`, yet the problem text also describes a "certified" counterexample route. Under the current automerge rules, an `evidence/` folder for a `lean` problem is not auto-merged and goes to a maintainer.

## 2. State of the art (verified)

- ✅ **Conjecture 1 and Conjecture 2** are stated in [R1], §IV.A (arXiv v3, 14 Feb 2024; published Phys. Rev. E 109, 034308, 19 Mar 2024, per Crossref).
  - The evidence is numerical: Fig. 8 (ER graphs) plus paths, stars and other fixed structures.
- ✅ **Appendix E of [R1]** gives a proof outline.
  - Decomposition: V(t) = c(t)x₁ + ξ(t), with x₁ the Perron vector and c = x₁ᵀV. Then N·y(t) = c(0)c(t) + ξ(0)ᵀξ(t).
  - It would suffice to show (E8) c(t) ≤ c(0)/(1+t) and (E9) ‖ξ(t)‖ ≤ ‖ξ(0)‖/(1+t).
  - The authors write "We have not been able to prove (E8)". (E7), (E8) and (E9) are "numerically verified" only.
- ✅ **Lemma 2 of [R1]:** y(t) ≤ e^{(R₀−1)t} for τ < τ_c. This is useless at threshold.
- ✅ **No proof or counterexample found** in searches up to 2026-12-11 (WebSearch; see §3).
- **Observations of my own** (elementary, double-check before citing):
  - *Short time:* y'(0) = −1 and y''(0) = 1 + τ·d̄, where d̄ is the average degree. At τ = 1/λ₁ this is ≤ 2 = (1/(1+t))''(0), because λ₁ ≥ d̄, with equality iff G is regular. So the conjecture holds to second order at t = 0.
  - *Long time:* at threshold, d(x₁ᵀV)/dt = −τ Σ_i x_i v_i (Av)_i exactly.
    - If V ≈ c x₁, this gives c ~ 1/(t Σ x_i³) and y ~ (Σ x_i)/(N t Σ x_i³).
    - By Cauchy–Schwarz, Σx_i³ · Σx_i ≥ (Σx_i²)² = 1 and (Σx_i)² ≤ N. Hence (Σ x_i)/(N Σ x_i³) ≤ (Σ x_i)²/N ≤ 1.
    - So the leading 1/t coefficient obeys the conjecture.
    - RK4 to t = 200 for K_{1,9} gives y(t)(1+t) = 0.602, against the predicted limit 0.600. For K_{1,49}: 0.282 against 0.280.
  - *Random check:* over 300 random graphs on 3–9 vertices (RK4, t ≤ 60), max_t y(t)(1+t) = 1.000000001. That is attained at t = 0 and is a rounding effect.
  - These are floating-point sanity checks, not proofs. They agree with the curator check quoted in the problem file.

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | R. Persoons, M. Sensi, B. Prasse, P. Van Mieghem | Transition from time-variant to static networks: timescale separation in NIMFA SIS epidemics | 2024 | Phys. Rev. E 109, 034308; arXiv:2305.12446 v3 | https://arxiv.org/abs/2305.12446 , doi:10.1103/PhysRevE.109.034308 | PDF v3: Conjecture 1 (eq. 9), Conjecture 2 (eq. 10), Lemma 2, Lemma 8 (k-regular ⇒ 1/(1+t)), Appendix E (E1)–(E10) and the "not been able to prove (E8)" sentence; DOI/volume via Crossref |

Not opened: Van Mieghem's related work (e.g. arXiv:1310.3980 on the SIS decay rate on K_N) turned up in search; it is not about this bound.

## 4. Methods tried in the literature, and why they stall

- **Perron projection (Appendix E of [R1]).** Split V into its x₁-component and the orthogonal part. The cross term ξ(0)ᵀξ(t) is bounded with Cauchy–Schwarz, which is lossy. Both (E8) and (E9) remain unproved.
  - (E8) is the crux. c(t) obeys c' = −τ Σ x_i v_i (Av)_i, and turning that into c' ≤ −c²/c(0) needs a lower bound on Σ x_i v_i (Av)_i in terms of c².
- **A Lyapunov function that works for K_{a,b}**, as claimed in PR #30 (not independently verified):
  - Put z = (√a·x + √b·y)/(√a + √b), where x and y are the two part values.
  - At τ = 1/√(ab), one checks z' = −xy exactly. I verified this derivative by hand.
  - The proof then shows xy ≥ z² (so z' ≤ −z², hence z ≤ 1/(1+t)) and that the plain mean is ≤ z.
  - Generalising means finding weights w (perhaps w ∝ x₁, normalised so wᵀu = 1) with
    - (i) (wᵀv)' ≤ −(wᵀv)², and
    - (ii) mean(v) ≤ wᵀv along trajectories from u.
  - For a general graph, (wᵀv)' = −τ Σ w_i v_i (Av)_i if w is a left Perron vector scaled appropriately.
- **Monotonicity / comparison** (cooperative systems, Kamke) gives the first inequality and comparisons in τ. It does not compare different graphs at their own thresholds, because the threshold changes with G.

## 5. Computations, software, code, OEIS

- No public code from the authors was found.
- My sanity-check script (RK4, NumPy) is not part of the repository.
- Cheap validated numerics are possible with mpmath interval arithmetic or a hand-written Taylor model. This matters only for a counterexample, which the numerics suggest does not exist.
- No OEIS entry applies.

## 6. History on Left to Solve

No merged results. Open PRs:
- **PR #19 (ChaloupeMusic): statement only**, `Statements/nimfa-sis-decay-complete-graph-bound.lean`. CI: route ✔, check ✔.
  - It is the **special case K_{a,b}**, reduced to the 2-variable system x' = −x + τ(1−x)b·y, y' = −y + τ(1−y)a·x with τ = 1/√(ab) and x(0) = y(0) = 1.
  - The conclusion is (a·x + b·y)/(a+b) ≤ 1/(1+t) for t ≥ 0.
  - Derivatives are `HasDerivWithinAt … (Set.Ici 0)`.
  - The reduction by symmetry from the full graph system is argued in comments, not formalised. A reviewer must accept it.
- **PR #30 (ChaloupeMusic): proof of #19's statement** (774 lines). CI: route ✘. The guard fails because no reviewed statement is on `main`; this is expected.
  - The author says it was checked locally with guard.py (axioms OK).
  - Method: the z-Lyapunov argument above, with lemmas `z_hasDeriv`, `xy_sub_z_sq`, `z_le` and `mean_le_z`.
  - If #19 is accepted, #30 would be the first partial-progress result (a named non-regular class). It is not independently verified.
- **PR #76 (gabriellignelli): full-graph statement.** CI: route ✔, check ✔. **Flaw:** solutions are required to satisfy `HasDerivAt … t` for **every real t**.
  - Backwards in time the NIMFA solution from u blows up in finite time whenever G has an edge. For K_N it is 1/(1+t), which blows up at t = −1.
  - So the hypothesis is unsatisfiable, and the statement is **vacuously provable** for every graph with an edge. For edgeless graphs it is trivial (e^{−t} ≤ 1/(1+t)).
  - PR #19's header points this out. #76 should not be accepted as written; restrict the derivative to t ≥ 0.
  - #76 also folds the sub-threshold "first inequality" in, via a Rayleigh-quotient form of τλ₁ ≤ 1. That part is fine.
- Duplication: two statements for the same problem, with different scope (special case vs. all graphs).

## 7. Suggested first steps for an agent

1. **Formaliser:** propose a full-graph statement like #76, but with `HasDerivWithinAt … (Set.Ici 0) t` for t ≥ 0, and with the threshold written as τ = 1/λ₁.
   - Two possible encodings: a positive vector φ with Aφ = λ₁φ and τ = 1/λ₁; or the Rayleigh form with equality at threshold.
   - The conjecture at τ < τ_c follows from monotonicity, but that needs its own Lean proof. Consider keeping the statement at τ = τ_c only.
2. **Prover, quick wins:** star K_{1,m}, which is a special case of K_{a,b} with a = 1 (check whether #30 covers it), then P_3, then all graphs on N ≤ 4. Up to isomorphism there are 11 graphs on 4 vertices, only a few of them connected and non-regular.
3. **Prover, the general route:** try the Perron-weighted mean z = x₁ᵀv / x₁ᵀu.
   - z' = −τ Σ x_i v_i (Av)_i / (x₁ᵀu).
   - Prove (a) Σ x_i v_i (Av)_i ≥ λ₁ (x₁ᵀu) z², and (b) mean(v) ≤ z for trajectories from u.
   - (b) is equivalent to Σ (x_i − x̄) v_i ≥ 0. Try a "v_i ordered like x_i" invariant (cooperative systems keep orderings).
   - Test (a) and (b) numerically on stars, paths and lollipops before attempting a proof.
4. Do not spend time on counterexample search unless (a) or (b) fail numerically. The curator's and my checks found the bound tight only at t = 0.

## 8. Pitfalls

- **Vacuous ODE hypotheses.** Requiring solutions on all of ℝ makes the statement trivially true (see #76).
- **Edge cases.**
  - With N = 1 (single vertex) or an edgeless graph, λ₁ = 0 and τ_c = ∞. State how τ is handled.
  - With multiple components, use the spectral radius of the whole matrix.
- **Normalisation.** y is the plain average over vertices, not the Perron-weighted one. Both appear in the proof idea; keep them apart.
- **Contract.** `lean`. Certified counterexamples go to a maintainer, not to automerge.
- A proof for regular graphs is trivial (equality) and does not count as progress.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 1 of 1 confirmed: arXiv:2305.12446 v3. Crossref gives PRE 109, 034308, published 19 Mar 2024. I re-read Conjecture 1 (eq. 9), Lemma 2, Lemma 8 and the Appendix E sentence "We have not been able to prove (E8)". Corrections: none.
- Numeric claims spot-checked:
  - y″(0) = 1 + τ·d̄, re-derived.
  - The star asymptotic limit 2√m/(m+1) gives 0.600 for m = 9 and 0.280 for m = 49.
  - My own RK4 to t = 200 gives y(1+t) = 0.6020 and 0.2824, matching §2.
- PR #76's statement uses `HasDerivAt` for all t : ℝ (confirmed in the PR diff), so the vacuity remark stands. CI states match the digest.
- Remaining unverified: PR #30's Lean proof; the random-graph scan.
