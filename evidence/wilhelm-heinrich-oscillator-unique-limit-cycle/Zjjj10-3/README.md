# Wilhelm–Heinrich oscillator: uniqueness on a third rational parameter rectangle (c-direction)

## Result

This is **partial progress** in the sense of the problem: certified uniqueness on an explicit rational
parameter set. It does **not** prove the statement for all κ, and it is not a Lean proof.

**Theorem.** Let κ1, …, κ5 > 0 with κ1 > κ4, put k = κ1 − κ4 and suppose that

  **b := κ3/k ∈ [999/2500, 1001/2500]  and  c := κ5/k ∈ [1002/2500, 1004/2500]**

(i.e. (b, c) ∈ Π₃ = [0.3996, 0.4004] × [0.4008, 0.4016]; κ2 > 0 is arbitrary). Then
κ1 − κ4 > κ3 + κ5 (b + c ≤ 2005/2500 < 1), and the Wilhelm–Heinrich system

  ẋ = (κ1 − κ4)x − κ2xy,  ẏ = κ5z − κ3y,  ż = κ4x − κ5z

has **exactly one** nonconstant periodic orbit in the positive orthant. The orbit is hyperbolic and
orbitally asymptotically stable. Its Poincaré map on the transversal Σ = {X = 1, Y < 1} is a contraction
in the ∞-norm (constant ≤ 0.8783) on the box D = [0.2827, 0.2899] × [0.3891, 0.3957] in (y, z)-coordinates,
and every periodic orbit crosses Σ exactly once per period, at a point of D.

**Relation to the first two contributions of this author.** `Zjjj10-1` (PR #186) certifies
b ∈ [999,1002]/2500 with c ∈ [999,1001]/2500; `Zjjj10-2` (PR #209) certifies b ∈ [1002,1004]/2500 with the
same c-range. This third rectangle is the c-direction companion: together the three certify the union of

  b ∈ [0.3996, 0.4016] × c ∈ [0.3996, 0.4004]   and   b ∈ [0.3996, 0.4004] × c ∈ [0.3996, 0.4016]

(total area 2.24·10⁻⁶, **14 times the parameter box of PR #126**; it contains the #126 box and the box of
the RossRichardson-1 candidate). Each rectangle is certified by its own `run.py`; no rectangle assumes
another.

## Method

**Normalization.** With k = κ1 − κ4, y* = k/κ2, z* = κ3y*/κ5, x* = κ3y*/κ4 and
X = x/x*, Y = y/y*, Z = z/z*, τ = kt the system becomes (H. Smith 2012)

  X′ = X(1 − Y),  Y′ = b(Z − Y),  Z′ = c(X − Z),  b = κ3/k, c = κ5/k,

with equilibrium E = (1,1,1); periodic orbits correspond one-to-one and the regime κ1 − κ4 > κ3 + κ5 is
b + c < 1. So it suffices to treat the (b, c) rectangle above.

**Structure of periodic orbits (hand proof, from the reference code).** Every periodic orbit meets
Σ = {X = 1, Y < 1} exactly once per period, and its crossing point p lies in Q = [0.0815, 1] × [0.2856, 1];
p is a fixed point of the first-return map P and of the composite F = F3∘F2∘F1 of the three crossings
y↑, z↓, x↑. This uses the monotone cyclic-feedback structure with N(a) ≡ 1 (Mallet-Paret–Smith) and the
Jordan curve theorem; see section 2 of the PR #126 README.

**The certificate in `run.py`** covers Q by three kinds of pieces, each carrying the whole parameter
rectangle Π₃ as additional affine directions (b and c are state variables with b′ = c′ = 0, so all
(b, c) ∈ Π₃ are covered simultaneously):

(a) **Contraction box D.** D × Π₃ is split into 4 × 4 pieces; on each the C¹ Lohner integrator encloses
    P and its derivative with respect to (y, z, b, c). The run checks
    P(D) ⊂ [0.283558, 0.289826] × [0.389743, 0.394766] ⊂ D and ‖∂P/∂(y,z)‖∞ ≤ **0.8783**. By Banach's
    fixed-point theorem P has exactly one fixed point in D; the eigenvalue bound makes the corresponding
    periodic orbit hyperbolic and stable.
(b) **Corner C_E = [7/8, 1]² near E**, in blown-up coordinates: all 200 pieces are excluded.
(c) **The rest of Q \ (D ∪ C_E)** on an 8 × 8 grid with stored adaptive subdivision trees; every leaf is
    re-verified with a C⁰ Lohner integrator and excluded (a sign condition/a priori bound fails at some
    leg, or the image is disjoint from the leaf). This run excludes 683 far leaves and 200 near-E pieces;
    112 extra subdividing pieces were needed on this machine.

Hence every periodic orbit crosses Σ inside D, and P has exactly one fixed point there: exactly one
periodic orbit.

## Verification and error analysis

All computations are rigorous interval computations; no floating-point value is trusted as exact.

* Midpoint–radius **ball arithmetic** on float64 with directed rounding-error bounds: unit roundoff
  2⁻⁵³, γₙ bounds for sums and products (Higham, Thm 3.1), underflow terms, and strict-comparison
  acceptance tests that fail on NaN. `exp` is enclosed with mpmath interval arithmetic at 80 bits,
  rounded outward.
* **Taylor coefficients** by recurrences in ball arithmetic with forward-mode AD (far system in
  u = ln X; blown-up system near E), and a **Lohner integrator** (C⁰/C¹; Zgliczyński;
  Nedialkov–Jackson–Corliss) with a priori enclosures.
* The exact constants of the reduction (rectangle endpoints, contraction box, b + c < 1, M, σ*, ρ*) are
  checked in exact rational arithmetic (`fractions.Fraction`). The monotone a priori constants are taken
  at the global worst corner b = c = 999/2500, which is below this rectangle, so they dominate all of Π₃.
* Deterministic; prints `{"interval": ["1", "1"]}` as the last line of stdout (progress goes to stderr).
  Run time ≈ 199 s on one core (Python 3.12, NumPy 2.3.5, mpmath 1.4.1), under the 600 s limit; memory is
  a few hundred MB.

## Relation to earlier submissions

The program builds on the code of **leandromusser-1** (biology PR #126, commit 7d28fdd): ball
arithmetic, Lohner integrator, the hand proof of the orbit structure, region Q, the near-E blow-up and
the offline subdivision trees; and it uses the widening/robustness changes of the **RossRichardson-1**
candidate. Changes here: separate parameter intervals for b and c, the parameter rectangle
[999/2500, 1001/2500] × [1002/2500, 1004/2500], the contraction box D above, and re-derived constants
checked exactly.

## Reproduce

    python3 -I run.py      # last line: {"interval": ["1", "1"]}

`claim.json` is `{"interval": ["1", "1"]}`: the maximum number of periodic orbits on the claimed
parameter set is one.
