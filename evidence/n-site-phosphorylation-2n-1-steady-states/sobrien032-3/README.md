# n-site phosphorylation, n = 7: an instance with 13 = 2n−1 nondegenerate positive steady states

**Claim.** For the sequential distributive 7-site phosphorylation/dephosphorylation network
(kinase E, phosphatase F, 42 reactions, mass action), the explicit positive rational rate constants
and totals listed at the top of `run.py` give **exactly 13 = 2n−1 positive steady states in one
stoichiometric compatibility class, and all 13 are nondegenerate**. `run.py` prints
`{"interval": ["13", "13"]}`; `claim.json` claims the same interval.

The brief counts "2n−1 for any larger n" as progress. Wang–Sontag (2008) proved at most 2n−1 = 13,
so this instance attains the bound, and the maximum for n = 7 is exactly 13. Before this,
2n−1 was established only for n ≤ 4 (Flockerzi–Holstein–Conradi 2014). The companion folder
`sobrien032-1` does n = 5 (9 steady states). The same construction gives n = 5, 6 and 7, but no proof
for general n is claimed here.

**Scope.** This is one explicit instance at n = 7. It certifies a count, as the certified contract permits.

## The instance

All 42 rate constants and 3 totals are listed literally in `run.py` (at most 54 digits each).
For every site, k_on,i = l_on,i = 1. The derived quantities are:

* λ_i = k_cat,i L_i/(l_cat,i K_i) = (2^76, 2^80, 2^48, 2^48, 2^16, 2^16, 1);
* F_tot = 2^188, S_tot = 2^189, E_tot = F_tot · (1 − 10^-6).

The 13 steady states have u = e/f ≈ 8.91e-25, 1.42e-23, 3.15e-21, 9.34e-19, 1.96e-16, 6.45e-14, 1.35e-11, 4.01e-9, 8.41e-7, 2.77e-4, 0.1035, 0.1315 and 0.9959.

## Method (identical to sobrien032-1; summary)

Write s_i, c_i = [ES_i], d_{i+1} = [FS_{i+1}], e, f and u = e/f. At a positive steady state,
c_i = s_i e/K_i, d_{i+1} = s_{i+1} f/L_i and s_{i+1} = λ_i u s_i, so s_i = s_0 Λ_i u^i.
Here K_i = (k_off,i + k_cat,i)/k_on,i, L_i = (l_off,i + l_cat,i)/l_on,i and Λ_i = λ_0⋯λ_{i−1}.
Put P(u) = Σ Λ_i u^i, A(u) = Σ_{i<n} Λ_i u^i/K_i, B(u) = Σ_{i≥1} Λ_i u^i/L_{i−1},
r = E_tot/F_tot and Ĥ = rB − uA. The conservation laws are equivalent to

* s_0 = (u−r)/Ĥ(u), which is > 0 exactly when (u−r)Ĥ(u) > 0;
* f = F_tot Ĥ/(u(B−A)) and e = uf;
* Q(u) = (u−r)P(B−A) + F_tot(u−r)(A + B/u)Ĥ − S_tot Ĥ(B−A) = 0, of degree 2n+1 = 15.

The equivalence uses the exact check A(r) ≠ B(r), which rules out Ĥ(u) = 0 at any steady state.
Positive steady states in the class are therefore in bijection with roots u > 0 of Q satisfying
(u−r)Ĥ(u) > 0. Distinct roots give distinct steady states.

`run.py` does the following:

1. builds Q exactly in `fractions.Fraction`;
2. computes its Sturm chain: it ends in a nonzero constant, so Q is squarefree, and it counts
   14 distinct roots in (0, Cauchy bound];
3. isolates each root by exact bisection;
4. shrinks each isolating interval until the Sturm chain of (u−r)Ĥ shows that factor has no root in
   it, then reads its sign exactly at an endpoint: **13 admissible roots**;
5. encloses each admissible root to relative width < 2^-300 and evaluates all 24 concentrations in
   rational interval arithmetic with outward rounding (320 bits). Every lower bound is > 0;
6. rebuilds the mass-action right-hand side from the 42-reaction list and checks that it encloses 0
   and that the conservation sums enclose the totals. This consistency check is independent of the
   reduction; it also checks W·N = 0 and rank N = 21 exactly;
7. proves nondegeneracy. M is the interval Jacobian with the rows of E, F and S_0 replaced by the
   conservation laws. Because WJ = 0, det M ≠ 0 ⇔ J restricted to the class is nonsingular. det M is
   enclosed by interval Gaussian elimination with every pivot interval excluding 0. All 13
   enclosures exclude 0, their signs alternate, and their relative widths are below 10^-31.

## Error analysis

Every decision except the enclosures is exact rational arithmetic: the Sturm counts, isolation,
admissibility signs, A(r) ≠ B(r), W·N = 0 and rank N. The enclosures (steps 5–7) use rational
endpoints rounded outward, down for lower and up for upper endpoints, so they are rigorous by
inclusion isotonicity. Interval division is asserted to have a divisor excluding 0. Floats are used
only to print summaries. The printed integer counts admissible roots whose determinant enclosure
excludes 0, so it can only under-count. The margins are enormous: positivity bounds and determinant
enclosures are tens of orders of magnitude wider apart than the enclosure widths.

Run: `python3 -I run.py` takes about 15 s (standard library only), and its last line is
`{"interval": ["13", "13"]}`.

## How the instance was found

A degenerate limit H(r) = 0 (H = Ĥ/u) makes Q = (u−r)²Φ(u), with Φ = Pγ − F u(1+u)H₁² of degree 2n−1.
Here H = (u−r)H₁ and γ = B/u + H₁. A Viro-type (tropical) choice of scales gives Φ 2n−2 positive roots.
Opening the gap with E_tot = rF_tot(1+δ) adds one root next to u = r. The certificate does not rely on
this heuristic.

## References and credit

E. Wang and E. Sontag, J. Math. Biol. 57 (2008) — the upper bound 2n−1 and the parametrization idea.
D. Flockerzi, K. Holstein and C. Conradi, Bull. Math. Biol. 76 (2014), arXiv:1312.4774 — 2n−1 for n = 3, 4.
M. Giaroli, R. Rischter, M. Pérez Millán and A. Dickenstein, arXiv:1904.11633 — regions with 2⌊n/2⌋+1.
E. Feliu, N. Kaihnsa, T. de Wolff and O. Yürük, arXiv:2206.08908 — statement that n ≥ 5 is open.
