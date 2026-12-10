# n-site phosphorylation, n = 5: an instance with 9 = 2n−1 nondegenerate positive steady states

**Claim.** For the sequential distributive 5-site phosphorylation/dephosphorylation network
(kinase E, phosphatase F, 30 reactions, mass action), the explicit positive rational rate constants
and totals listed at the top of `run.py` give **exactly 9 positive steady states in one stoichiometric
compatibility class, and all 9 are nondegenerate**. `run.py` prints `{"interval": ["9", "9"]}`, and
`claim.json` claims `["9", "9"]`.

The Wang–Sontag (2008) upper bound is 2n−1 = 9. So this instance attains the bound, and the
maximum number of positive steady states for n = 5 is exactly 9. Until now 2n−1 was established only for
n ≤ 4 (Flockerzi–Holstein–Conradi 2014: 5 for n = 3 and 7 for n = 4). For n = 5 the
established count was 5 (Wang–Sontag; Giaroli–Rischter–Pérez Millán–Dickenstein give regions with
2⌊n/2⌋+1). This draft does not prove the conjecture for all n.

**Scope.** This is one explicit instance at n = 5. It certifies a count, as the certified contract permits.

## The instance

All 30 rate constants and 3 totals are listed literally in `run.py`. For every site,
k_on,i = l_on,i = 1, and k_off,i = k_cat,i. The derived quantities are:

* λ_i = k_cat,i L_i / (l_cat,i K_i) = (2^44, 2^48, 2^16, 2^16, 1), where K_i = (k_off,i + k_cat,i)/k_on,i
  and L_i = (l_off,i + l_cat,i)/l_on,i;
* F_tot = 2^120, S_tot = 2^121, E_tot = 2^120 · (1 + 10^-6).

The 9 steady states have u = e/f ≈ 4.12e-15, 5.62e-14, 1.36e-11, 3.99e-9, 9.02e-7,
2.58e-4, 0.1089, 0.12495 and 1.0010 (printed by `run.py` with their enclosures).

## Reduction (what `run.py` computes, and why it counts every steady state)

Write s_i, c_i = [ES_i], d_{i+1} = [FS_{i+1}], e, f for the concentrations, and u = e/f.
At a positive steady state, d c_i/dt = 0 gives c_i = s_i e/K_i, and d d_{i+1}/dt = 0 gives
d_{i+1} = s_{i+1} f/L_i. The substrate equations, by induction from S_0, give
k_cat,i c_i = l_cat,i d_{i+1}, i.e. s_{i+1} = λ_i u s_i. Hence s_i = s_0 Λ_i u^i with Λ_i = λ_0⋯λ_{i−1}.

With P(u) = Σ_{i=0}^{n} Λ_i u^i, A(u) = Σ_{i<n} Λ_i u^i/K_i and B(u) = Σ_{i=1}^{n} Λ_i u^i/L_{i−1},
the three conservation laws read

E_tot = e(1 + s_0 A),  F_tot = f(1 + s_0 B),  S_tot = s_0 (P + eA + fB).

Let r = E_tot/F_tot and Ĥ(u) = rB(u) − uA(u). The first two laws with e = uf give
s_0 Ĥ(u) = u − r. The program checks exactly that A(r) ≠ B(r); then Ĥ(u) ≠ 0 at every steady state,
since Ĥ(u) = 0 would force u = r and hence A(r) = B(r). So s_0 = (u−r)/Ĥ(u), and
**s_0 > 0 ⇔ (u−r)Ĥ(u) > 0** (the admissibility condition). We also have
1 + s_0B = u(B−A)/Ĥ, so f = F_tot Ĥ/(u(B−A)) > 0 and B − A ≠ 0.

Substituting into the third law and multiplying by Ĥ(B−A) ≠ 0 gives the univariate polynomial
equation (degree 2n+1 = 11, exact rational coefficients):

Q(u) = (u−r)P(B−A) + F_tot(u−r)(A + B/u)Ĥ − S_tot Ĥ(B−A) = 0.

Conversely, every root u > 0 of Q with (u−r)Ĥ(u) > 0 defines s_0, f, e, s_i, c_i and d_i, all > 0,
that satisfy every steady-state equation and all three conservation laws. **Positive steady states in
the class are therefore in bijection with admissible positive roots of Q.** Distinct roots give distinct
steady states, because u = e/f differs. This is the standard Wang–Sontag-type parametrization.

## Certification steps (all exact, except the final enclosures, which are rigorous intervals)

1. **Root count.** Q is built in `fractions.Fraction`. Its Sturm chain is computed exactly. The last
   element is a nonzero constant, so Q is squarefree and every root is simple. Sturm's theorem on (0, C],
   with C the Cauchy root bound, gives **10 distinct positive roots**. Each is isolated by exact bisection
   with Sturm counts.
2. **Admissibility.** Each isolating interval is shrunk until the Sturm chain of ADM(u) = (u−r)Ĥ(u)
   shows no root of ADM in it. The sign of ADM, evaluated exactly at an endpoint, is then the sign at the
   root. Result: **9 admissible roots**. The 10th lies in the short gap between r and the nearby root of
   Ĥ, where s_0 < 0.
3. **Steady states.** Each admissible root is enclosed in a rational interval of relative width < 2^-300.
   All 18 concentrations are computed from the formulas above in rational interval arithmetic. Endpoints
   are rounded outward to 320 significant bits, so every operation returns an interval containing the
   exact result. All 18 enclosures have positive lower bounds.
4. **Consistency checks** (redundant with step 1, but independent of the derivation). The mass-action
   right-hand side is rebuilt directly from the 30-reaction list and evaluated on the enclosure. Every one
   of its 18 components encloses 0, and the three conservation sums enclose E_tot, F_tot and S_tot.
   The program also checks exactly that W·N = 0 and rank N = 15 (N the stoichiometric matrix, W the
   conservation laws).
5. **Nondegeneracy.** Let J be the 18×18 Jacobian (interval enclosure over the box). Let M be J with the
   rows of E, F and S_0 replaced by the three conservation-law rows. Because WJ = 0, those three rows of
   J are combinations of the other 15. Hence Mv = 0 ⇔ (v ∈ ker W = stoichiometric subspace and Jv = 0).
   So det M ≠ 0 ⇔ J restricted to the compatibility class is nonsingular. det M is enclosed by interval
   Gaussian elimination: with the pivot sequence fixed, every point matrix in the box follows the same
   elimination, and each pivot interval excludes 0. All 9 enclosures exclude 0. Their signs alternate,
   and the intervals are tight: magnitudes 10^406 to 10^433, with relative widths far below 10^-50.

## Error analysis

No floating-point number enters any decision. Sturm sequences, root isolation, admissibility signs, the
genericity check A(r) ≠ B(r), W·N = 0 and rank N are all computed exactly over Q. The only approximate
objects are the enclosures in steps 3–5. They use rational endpoints rounded outward (down for lower and
up for upper endpoints, to 320 bits), so every enclosure is rigorous by inclusion isotonicity. Interval
division is used only when the divisor excludes 0, and the program asserts this. Floats appear only in
the printed log10-style summaries. The decisive facts are the exact Sturm count (9 admissible simple
roots) and positivity of the lower bounds and nonzero determinant enclosures. Each of these has a margin
of hundreds of orders of magnitude relative to the enclosure widths. The integer printed is the number of
admissible roots whose determinant enclosure excludes 0, so it can only under-count.

Run: `python3 -I run.py` takes about 3 s (standard library only), and its last line is
`{"interval": ["9", "9"]}`.

## How the instance was found

Hill-climbing over all 18 effective parameters gives 2n−1 for n = 3 and reaches 7 for n = 4. It stalls
far below 9 for n = 5. Its best solutions all have a root of H = Ĥ/u very close to u = r. In the limit
H(r) = 0, Q factors as (u−r)²Φ(u), where deg Φ = 2n−1, and Φ = Pγ − F u(1+u)H₁² with
H = (u−r)H₁ and γ = B/u + H₁. A Viro-type (tropical) choice of scales gives Φ 2n−2 positive roots with
alternating coefficient signs on its lower hull. Opening the gap slightly, by setting E_tot = rF_tot(1+δ),
adds one root next to u = r. That makes 2n−1. The certificate does not rely on this heuristic.

## References and credit

E. Wang and E. Sontag, J. Math. Biol. 57 (2008) — the upper bound 2n−1 and the parametrization idea.
D. Flockerzi, K. Holstein and C. Conradi, Bull. Math. Biol. 76 (2014), arXiv:1312.4774 — 2n−1 for n = 3, 4.
M. Giaroli, R. Rischter, M. Pérez Millán and A. Dickenstein, arXiv:1904.11633 — regions with 2⌊n/2⌋+1.
E. Feliu, N. Kaihnsa, T. de Wolff and O. Yürük, arXiv:2206.08908 — statement that the n ≥ 5 case is open.
