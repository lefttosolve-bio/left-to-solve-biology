# CTLN target-free clique conjecture: a counterexample at (ε, δ) = (1/4, 1/2); minimum size 6

**Question (b): yes.** At the standard parameters (ε, δ) = (1/4, 1/2) there is a counterexample on
10 neurons (section below). The smallest size at those parameters is only known to lie between 6
and 10.

**Question (a): the minimum is 6** (the interval in claim.json). No loopless digraph on n ≤ 5
vertices, at any legal (ε, δ), has a stable fixed point that is not on a target-free clique, and a
6-vertex example (Geneson, arXiv:2607.21396) is re-verified here exactly. Pull request #5 of this
repository submitted the same interval first. The computation here was done independently, and #5
was found only just before submitting; for (a) this is a second, separately written check.

This is a certified computation (exact integer and rational arithmetic, standard library only),
not a Lean proof.

Run with `python -I run.py` (under a minute on one core).

## Reduction to a statement about one support

A fixed point with support σ and a stable σ-block restricts to a full-support stable fixed point of
the induced digraph G|σ. So it is enough to treat full support on every digraph with n ≤ 5.

* If G|σ is not complete: excluded by the computation below (all digraphs on |σ| vertices).
* If G|σ is complete and some k outside σ receives edges from all of σ: with m = |σ|,
  x_i = θ/(1+(1−ε)(m−1)) on σ, and the input to k is θ − (1−ε)m·x_i = θε/(1+(1−ε)(m−1)) > 0.
  So the off-support inequality fails and σ is not a fixed-point support.

## Parameters

Let N_ij = 1 iff i ≠ j and j does not point to i. Then I − W = εK with K = I + βN + τJ,
β = 1 + δ/ε, τ = (1−ε)/ε. Legality δ > 0, 0 < ε < δ/(1+δ) is equivalent to τ(β−2) > 1,
so (w, r) ↦ β = 2+w, τ = (1+r)/w is a bijection from w > 0, r > 0 onto the legal range.
There is no truncation, grid or sampling: the whole two-parameter range is covered.

## Necessary conditions (all polynomial in (w, r))

Let C = I + βN and K = C + τJ.

1. adj(K)·1 = adj(C)·1, so x = (θ/ε)·adj(C)1 / det K. Stability forces det K > 0 (a_n below), hence
   x > 0 needs u_i = (adj C·1)_i > 0 (Cramer's rule: C with column i replaced by ones).
2. The Jacobian is −εK, so det(zI + K) = z^n + a_1 z^(n−1) + … + a_n must be Hurwitz.
   a_k = Σ_{|S|=k} (det C_S + τ·1ᵀadj(C_S)1), and P_k = w·a_k is a polynomial. All a_k > 0 and all
   Hurwitz determinants D_m > 0; w^m·D_m is the Hurwitz determinant built from the P_k (P_0 = w).
3. n = 5: a_3² > 4 a_1 a_5. With d = a_1a_2 − a_3 and f = a_1a_4 − a_5,
   a_1·D_4 = −(a_5 d² − a_3 d f + a_1 f²). D_4 > 0 and a_1 > 0 make this form negative somewhere,
   and a_5 > 0, so its discriminant a_3² − 4a_1a_5 is positive.

Condition 3 is logically redundant but needed numerically: for two digraphs the characteristic
polynomial becomes (z−S)(z⁴+pz²+q) at one interior point, where D_2 = D_4 = 0 together.

## Exclusion certificate

x = w/(1+w), y = r/(1+r) maps the quadrant into [0,1]². A polynomial p of bidegree (dx, dy)
becomes (1−x)^dx (1−y)^dy p, with Bernstein coefficients p_ij / (C(dx,i)·C(dy,j)). A box is
discarded when **one** condition has all Bernstein coefficients ≤ 0 on it, so that condition is
≤ 0 on the whole box. Otherwise the box is halved by de Casteljau (scaled by 2^degree, integers
only). A digraph counts as excluded only if every box is discarded; hitting the depth or box limit
is reported as not excluded and lowers the printed bound.

There are no rounding errors to analyse: every number is a Python int or Fraction.

Result: 2, 15, 217 and 9607 non-complete digraphs for n = 2, 3, 4, 5 (one per isomorphism class,
OEIS A000273 minus the complete graph), all excluded; at most 9 boxes per digraph. Sizes 2–4
agree with the previously proven results.

## Upper bound and control

The 6-vertex digraph at ε = 1/100, δ = 29/2500: (I−W)x = 1 solved exactly with x > 0, and all
Hurwitz determinants of the exact characteristic polynomial of −I+W are positive. As a control,
the same condition builder used for the exclusions is evaluated at this point: every condition is
positive, and the subdivision does not discard the graph.

## Question (b): a counterexample at (ε, δ) = (1/4, 1/2)

`STANDARD_N` in run.py is the 10×10 non-edge matrix N. The digraph is the complete bidirected graph
on 10 vertices with these 19 directed edges **removed** (j→i): 4→1, 1→2, 3→2, 10→2, 1→3, 6→3, 8→3, 10→3, 2→4, 2→5, 6→5, 1→6, 2→6, 2→7, 3→7, 4→8, 3→9, 5→9, 4→10.
Here β = 3, τ = 3. run.py solves (I−W)x = 1 exactly (every x_i > 0) and checks that all Hurwitz
determinants of the exact characteristic polynomial of −I+W are positive. The support is all 10
vertices, so there are no off-support inequalities, and it is not a clique. The graph was found by a
floating-point local search; only the exact check is part of the claim.

## Credit and tools

6-neuron example: J. Geneson, arXiv:2607.21396. Program and write-up produced with Claude Code
(model claude-sonnet-5-5).
