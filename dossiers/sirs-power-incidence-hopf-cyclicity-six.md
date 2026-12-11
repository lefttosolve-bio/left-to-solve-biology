# Is 5 the maximal Hopf cyclicity of the SIRS model with incidence kI^pS/(1+αI^q) (strict case, Yu–Tang–Zeng Conjecture 5.9)?

- **id**: `sirs-power-incidence-hopf-cyclicity-six` · **challenge**: `epidemics` · **contract**: certified (counterexample direction; nonexistence would need a proof)
- **Left to Solve status (2026-12-11)**: open. The only PR titled for this problem is #136 (ewre324), closed and withdrawn by its author as a placeholder. The other ewre324 PRs touching this folder (#137–#181) come from one cumulative branch and belong to other problems.
- **Dossier compiled**: 2026-12-11; sources checked on that date.

## 1. The problem, precisely

The model is (3) of [R1]:

    S' = Λ − dS − kI^pS/(1+αI^q) + δR
    I' = kI^pS/(1+αI^q) − (d+μ)I
    R' = μI − (d+δ)R

with Λ, d, μ, δ > 0, k > 0, p > 0, α ≥ 0, q ≥ 0, p and q real. This is the Liu–Levin–Iwasa incidence [R1, ref 14].

**Reductions in [R1]:**
- The plane S+I+R = Λ/d is invariant and attracting, which gives the planar system (4) in (I, R).
- Scaling (6) gives (7), with 6 parameters (p, q, s, X̃ (equilibrium), B_H, r).
- At a Hopf point, the focus values are written in 5 parameters (a, m, n, g, D) with m = p and n = q (reparametrisation (30), with (29): m = 1+a+ξ, n = ξ+η).

**Admissibility** (eq. (32) of [R1]). Both cases require m > 1, n > 0, g > 0, D > 0. The Hopf region splits into two cases:
- **Case (A)**: max{m−1−n, (m−1)(g+1)/(1+D+g), g(g+1)/(1+D+g)} < a < min{m−1, g(g+1)/(1+D)}.
- **Case (B)**: max{m−1−n, g(g+1)/(1+D+g)} < a < min{m−1, g(g+1)/(1+D), (m−1)(g+1)/(1+D+g)}.

"Strict" means all inequalities are strict (an interior point).

**Record.** A strict Case (A) weak focus of order 5 (V_1..V_4 = 0, V_5 ≠ 0, full-rank unfolding) gives 5 small limit cycles (Prop. 5.7 / Thm 1.1 of [R1]).

**Conjecture 5.9 of [R1], verbatim:** "There is no strict admissible generalized-Hopf point satisfying V1 = V2 = V3 = V4 = V5 = 0." The text before it adds: "the computation above concerns strict Case (A); Case (B) remains open."
- Small inconsistency: the conjecture text says "strict admissible" without naming Case (A), while the surrounding evidence is only for Case (A). The problem file's reading (Case (A), with Case (B) separately open) matches the surrounding text.

**LtS task.** Exhibit a certified strict Case (A) point with V_1 = … = V_5 = 0, V_6 ≠ 0 and a nonsingular 5×5 Jacobian (giving 6 cycles), or prove the conjecture.

**Dimension count (important).** There are 5 free parameters (a, m, n, g, D) and 5 equations V_1..V_5 = 0. Real solutions are therefore expected to be isolated points. Conjecture 5.9 asserts that none of them lies in the open Case (A) region. A counterexample is a codimension-0 search over finitely many candidate points (not a curve). A nonexistence proof needs a real-algebraic exclusion over all branches.

## 2. State of the art (verified)

- ✅ [R1] (arXiv:2609.38874v1, 30 Sep 2026) rigorously proves strict-interior nondegenerate weak foci of orders 3, 4 and 5 (Sections 5.3–5.5).
  - **C5** sits at a = 321/11764 on a rational slice, with a 3D Krawczyk box of radius 1e-38 in (ξ, η, g); D is recovered from V_1 = 0.
  - C5 is located near a ≈ 0.02729, ξ ≈ 2.23e-5, η ≈ 3.2849, which is very close to the boundary ξ = 0.
  - Scaled parameters at C5: p ≈ 1.0273089427, q ≈ 3.2848749860, s ≈ 61.7832417793, X̃ ≈ 0.0065866579, B_H ≈ 6.7904e-6, r ≈ 62.2836378231. Appendix A gives them to 1000 digits.
  - The conclusion states codim(BT) ≤ 2 and codim(Hopf) ≥ 5.
- ✅ [R1] Section 5.6, evidence for Conjecture 5.9:
  - Eliminate D via V_1 = 0, then form F23a = Res_g(V̂_2, V̂_3), F24a = Res_g(V̂_2, V̂_4), F25a = Res_g(V̂_2, V̂_5).
  - Exact gcd computations (87) show the regular projected system has no common hypersurface component. This "does not exclude isolated or lower-dimensional real intersections".
  - Continuing the codim-5 component through C5 found no zero of Φ = F25a before leaving strict Case (A).
  - A scan of 30 log-spaced slices a ∈ [1e-5, 1e2] found 171 positive projected roots of F23a = F24a = 0, none satisfying the necessary inequalities (88).
  - The authors stress that this is "not a complete real-algebraic nonexistence proof".
- ✅ [R1] Section 5.4.2: Case (B) codim-4 candidates satisfy the structural bounds m > 2a+2, n > a+1, g > a+1, and a large-exponent Case (B) branch was found near (a, ξ, η) ≈ (27.818, 61.2225, 1.64151). Case (B) of the codim-6 question is untouched.
- ✅ Background (from [R1]'s introduction):
  - Hu, Bi, Ma, Ruan (DCDS-B 15, 2011): no limit cycles when 0 < p ≤ 1.
  - Cui & Zhao (JDE 384 (2024) 252–278): BT codim ≤ 2, Hopf codimension left open.
  - Earlier special cases, e.g. p = q = 2: codim-2 degenerate Hopf.
- ⚠️ Not found: any paper after Sep 2026 on this conjecture. Search on 2026-12-11; arXiv lists only v1 of [R1].

## 3. Key references

| tag | authors | title | year | venue | link | what I checked |
|---|---|---|---|---|---|---|
| R1 | P. Yu, W. Tang, Y. Zeng | A codimension-5 Hopf bifurcation yielding 5 limit cycles in a SIRS epidemic model with nonlinear incidence rate | 2026 | arXiv preprint | arXiv:2609.38874 | Downloaded v1 PDF. Read the abstract, Thm 1.1, scaling (6)–(9), (29)–(33), (35)–(40), Prop. 5.7, Section 5.5.5, Section 5.6 including Conjecture 5.9 verbatim, Conclusion, Appendix A, and refs [4], [8], [14], [15], [16]. |
| R2 | W. Cui, Y. Zhao | Saddle-node bifurcation and Bogdanov–Takens bifurcation of a SIRS epidemic model with nonlinear incidence rate | 2024 | J. Differ. Equ. 384, 252–278 | doi:10.1016/j.jde.2023.11.030 | bibliographic data confirmed via Crossref (second agent); ⚠️ content only as cited in R1 |
| R3 | W.-M. Liu, S. A. Levin, Y. Iwasa | Influence of nonlinear incidence rates upon the behavior of SIRS epidemiological models | 1986 | J. Math. Biol. 23(2) 187–204 | doi:10.1007/BF00276956 | bibliographic data confirmed via Crossref (second agent); ⚠️ content only as cited in R1 |
| R4 | Z. Hu, P. Bi, W. Ma, S. Ruan | Bifurcations of an SIRS epidemic model with nonlinear incidence rate | 2011 | DCDS-B 15(1) 93–112 | doi:10.3934/dcdsb.2011.15.93 | bibliographic data confirmed via Crossref (second agent); ⚠️ content only as cited in R1 |

## 4. Methods tried in the literature, and why they stall

- **Focus values.** [R1] computes v_1..v_6 with the Maple normal-form programs of Yu (refs [19], [23] in R1) at up to 1000 digits. The numerators V_k are "lengthy and are omitted" in the paper; only V_1 = N_D − W·D is printed, with N_D, W given in (37). An agent must recompute V_2..V_6. Non-integer exponents enter via the expansions of (1+x_1)^m and (1+x_1)^{n+1}, so the coefficients are polynomials in m, n (binomial series), and the polynomial structure is preserved.
- **Elimination.**
  - D is eliminated exactly from V_1. Then g-resultants project to (a, ξ, η).
  - Full elimination to one variable "produces prohibitively large intermediate expressions".
  - This is the bottleneck for a nonexistence proof and the reason Conjecture 5.9 is open.
- **Certification of a point.** Krawczyk on a rational slice plus interval admissibility. For codim 6 there would be no free slice parameter: a full 5D Krawczyk in (a, ξ, η, g, D) (or 4D after eliminating D) is needed.

## 5. Computations, software, code, OEIS

- No public code from [R1] (Maple procedures of Yu et al. are not released). The C5 parameters are in Appendix A to 1000 digits; use them to validate any home-made focus-value code: v_1..v_4 ≈ 0 and v_5 ≠ 0.
- Sandbox feasibility.
  - Computing V_1..V_6 symbolically in 5 parameters is heavy in pure Python; there is no CAS in the sandbox (no sympy).
  - A practical route is numeric-symbolic: for given numerical parameters, compute focus values with mpmath at high precision by the standard recursive algorithm on the planar system. Then solve V_1..V_5 = 0 by Newton/homotopy from many starts and test admissibility. Certify with interval Newton using automatic differentiation through the focus-value recursion (mpmath.iv).
- No OEIS relevance.

## 6. History on Left to Solve

- **Merged**: none.
- **Open**: none.
- **Closed**: #136 (ewre324), withdrawn by its author ("a placeholder submission, not a genuine verified solution"). Later ewre324 PRs (#137–#181) also contain files under this problem's evidence folder because they come from one cumulative branch. Per the coordinator, they are not attempts on this problem.
- No conflicts.

## 7. Suggested first steps for an agent

1. Implement a high-precision focus-value calculator (mpmath, 50–100 digits) for system (34) of [R1] (the shifted, Jordan-form version), or directly for the scaled system (7) at a Hopf point. Validate on C5 (Appendix A) and on the codim-3/codim-4 points of Sections 5.3–5.4.
2. Counterexample search in strict Case (A):
   - solve V_1 = … = V_5 = 0 numerically from many starting points in (a, ξ, η, g) with D = N_D/W;
   - reject points violating A_1, A_2, A_3 > 0 (eq. (39));
   - pay attention to the near-boundary region ξ → 0, where C5 lives, and to large/small a outside [1e-5, 1e2], which [R1]'s scan did not cover.
3. If a candidate appears, certify it: a 4D Krawczyk on (ξ, η, g, a) after eliminating D, interval enclosures of A_1..A_3 > 0, |V_6| > 0, and a nonsingular Jacobian. Write run.py so it re-evaluates closed-form focus values in mpmath.iv within the 10-minute budget.
4. Case (B) is separately open and untouched for codim 6. A Case (B) codim-6 point would not answer Conjecture 5.9 as stated in the problem, but would be a new result worth a note.

## 8. Pitfalls

- "Strict admissible" means open inequalities. Points on the boundary (e.g. ξ = 0, A_3 = 0) do not count. [R1] shows codim-3 branches running to an asymptotic boundary where the minimum is "an infimum rather than a finite strict point".
- Resultant projections create spurious roots ("projection artifacts"). Always lift back and check the original V_k.
- Focus values are defined up to positive factors. [R1]'s prefactors in (35) are nonzero only in the strict Hopf regions.
- The certified contract needs an exact interval output. There is no `target` field, so the checker will at best report `needs_review`, and a human decides.
- p ≤ 1 gives no limit cycles (Hu et al.), so do not search there.

## 9. Data

Not applicable: this is a question about an idealised model; no dataset bears on it.

## Verification (second agent, 2026-12-12)
- References re-opened: 4 of 4 confirmed. R1: arXiv API (v1 only, 30 Sep 2026) and PDF. R2–R4: Crossref metadata, now in the table.
  - R1 PDF confirms Proposition 5.7 at a = 321/11764 and the Krawczyk box of radius 10⁻³⁸.
  - It confirms the numerical location a ≈ 0.0272866, ξ ≈ 2.23054·10⁻⁵, η ≈ 3.28485.
  - It confirms the scaled values p ≈ 1.0273089427, q ≈ 3.2848749860, s ≈ 61.7832417793, X̃ ≈ 0.0065866579, B_H ≈ 6.7904·10⁻⁶, r ≈ 62.2836378231, and the 171 projected roots over 30 slices with a ∈ [10⁻⁵, 10²].
  - It confirms the Case (B) branch near (27.8179, 61.2225, 1.64151), the bounds m > 2a+2, n > a+1, g > a+1, "Case (B) remains open", Conjecture 5.9 verbatim, and codim(BT) ≤ 2, codim(Hopf) ≥ 5.
- Corrections: none to content; DOIs added for R2–R4.
- Numeric claims spot-checked: all those listed above.
- Remaining unverified: the R2–R4 content.
