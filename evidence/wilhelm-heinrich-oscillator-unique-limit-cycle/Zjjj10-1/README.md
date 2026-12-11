# Wilhelm–Heinrich oscillator: a unique periodic orbit on an explicit rational parameter rectangle (certified)

## Result

This is **partial progress** in the sense of the problem: certified uniqueness on an explicit rational
parameter set. It does **not** prove the statement for all κ, and it is not a Lean proof.

**Theorem.** Let κ1, …, κ5 > 0 with κ1 > κ4, put k = κ1 − κ4 and suppose that

  **b := κ3/k ∈ [999/2500, 1002/2500]  and  c := κ5/k ∈ [999/2500, 1001/2500]**
  (i.e. (b, c) ∈ Π = [0.3996, 0.4008] × [0.3996, 0.4004]; κ2 > 0 is arbitrary).

Then κ1 − κ4 > κ3 + κ5 (b + c ≤ 2003/2500 < 1), and the Wilhelm–Heinrich system

  ẋ = (κ1 − κ4)x − κ2xy,  ẏ = κ5z − κ3y,  ż = κ4x − κ5z

has **exactly one** nonconstant periodic orbit in the positive orthant. The orbit is hyperbolic and
orbitally asymptotically stable. Its Poincaré map on the transversal Σ = {X = 1, Y < 1} is a contraction
in the ∞-norm (constant ≤ 0.9641) on the box D = [0.2823, 0.2896] × [0.3882, 0.3948] in (y, z)-coordinates,
and every periodic orbit crosses Σ exactly once per period, at a point of D.

The claimed parameter rectangle strictly contains the box of PR #126
((b, c) ∈ [1999/5000, 2001/5000]² = [0.3998, 0.4002]²) and the box of the RossRichardson-1 candidate
([999/2500, 1001/2500]²): its area is 6 times the former and 1.5 times the latter. The centre
b = c = 2/5 (i.e. κ = (2, 1, 2/5, 1, 2/5)) is inside.

## Method

**Normalization.** With k = κ1 − κ4, y* = k/κ2, z* = κ3y*/κ5, x* = κ3y*/κ4 and
X = x/x*, Y = y/y*, Z = z/z*, τ = kt one gets (H. Smith 2012)

  X′ = X(1 − Y),  Y′ = b(Z − Y),  Z′ = c(X − Z),  b = κ3/k, c = κ5/k,

with equilibrium E = (1,1,1); periodic orbits correspond one-to-one and the regime κ1 − κ4 > κ3 + κ5 is
b + c < 1. So it suffices to treat the (b, c) rectangle above.

**Structure of periodic orbits (hand proof, from the reference code).** Every periodic orbit meets
Σ = {X = 1, Y < 1} exactly once per period, and its crossing point p lies in Q = [0.0815, 1] × [0.2856, 1];
p is a fixed point of the first-return map P and of the composite F = F3∘F2∘F1 of the three crossings
y↑, z↓, x↑. This uses the monotone cyclic-feedback structure with N(a) ≡ 1 (Mallet-Paret–Smith) and the
Jordan curve theorem; see section 2 of the PR #126 README, which this submission follows.

**The certificate in `run.py`** covers Q by three kinds of pieces, each carrying the whole parameter
rectangle Π as additional affine directions (b and c are state variables with b′ = c′ = 0), so every
enclosure holds simultaneously for all (b, c) ∈ Π:

(a) **Contraction box D.** D × Π is split into 4 × 4 pieces; on each the C¹ Lohner integrator encloses
    P and its derivative with respect to (y, z, b, c). The run checks P(D) ⊂ D (enclosure
    [0.282411, 0.289368] × [0.388428, 0.394345]) and ‖∂P/∂(y,z)‖∞ ≤ **0.9641**. By Banach's fixed-point
    theorem P has exactly one fixed point in D, which is the crossing of a periodic orbit; the eigenvalue
    bound makes the orbit hyperbolic and stable.
(b) **Corner C_E = [7/8, 1]² near E.** Blown-up coordinates E + εv with ε ∈ [0, 1/8] and v on two edges;
    the run covers 50 × 4 pieces and excludes all of them (no periodic orbit crosses there).
(c) **The rest of Q \ (D ∪ C_E)**, on an 8 × 8 grid with stored adaptive subdivision trees; every leaf is
    re-verified with a C⁰ Lohner integrator, excluding it from containing a crossing point (sign
    conditions/a priori bounds of section 2 fail or the image is disjoint from the leaf). In this run
    705 far leaves and 200 near-E pieces are excluded; 156 extra subdividing pieces were needed on this
    machine.

It follows that every periodic orbit crosses Σ inside D, and P has exactly one fixed point there: exactly
one periodic orbit.

## Verification and error analysis

Everything is rigorous interval analysis, with zero trust in floating point as exact:

* Midpoint–radius **ball arithmetic** on float64 with directed rounding-error bounds: unit roundoff
  2⁻⁵³, γₙ bounds for sums and products (Higham, Thm 3.1), underflow terms, and strict-comparison
  acceptance tests that fail on NaN.
* `exp` is enclosed with mpmath's interval arithmetic at 80 bits and rounded outward.
* **Taylor coefficients** by recurrences in ball arithmetic with forward-mode automatic differentiation
  (far system in u = ln X; blown-up system near E), and a **Lohner integrator** (C⁰/C¹, Zgliczyński;
  Nedialkov–Jackson–Corliss) with a priori enclosures.
* The exact constants of the reduction (P_LO, P_HI, the contraction box, b + c < 1, the a priori bounds
  M, σ*, ρ*) are checked in exact rational arithmetic with `fractions.Fraction`. The a priori constants
  are monotone in (b, c) and are taken at the global worst corner b = c = 999/2500, which is below the
  claimed rectangle, so they dominate all of Π.
* The program is deterministic and prints `{"interval": ["1", "1"]}` as the last line of stdout
  (progress goes to stderr). Run time ≈ 236 s on one core (Python 3.12, NumPy 2.3.5, mpmath 1.4.1),
  well under the 600 s limit; memory is a few hundred MB.

## Relation to earlier submissions

The program builds on the code of **leandromusser-1** (biology PR #126, commit 7d28fdd): ball
arithmetic, Lohner integrator, the hand proof of the orbit structure, the region Q, the near-E
blow-up and the offline subdivision trees. It also uses the widening and robustness changes of the
**RossRichardson-1** candidate (continuous parameter box [999/2500, 1001/2500]², extra subdivisions in
place of failures, a crossing-time padding check).

Changes in this submission: the parameter box is a rectangle with **separate intervals for b and c**
(the near-E blown-up system carries two independent parameter directions), the b-range is enlarged to
[999/2500, 1002/2500]; the contraction box D is enlarged accordingly (P(D) ⊂ D is re-verified with
contraction constant 0.9641 < 1); all constants are re-derived at the worst corner and re-checked
exactly in rational arithmetic. The resulting parameter set is [0.3996, 0.4008] × [0.3996, 0.4004],
strictly larger than the sets certified in #126 and in that candidate (and containing both).

## Reproduce

    python3 -I run.py      # last line: {"interval": ["1", "1"]}

`claim.json` is `{"interval": ["1", "1"]}`: the maximum number of periodic orbits on the claimed
parameter set is one.
