# Wilhelm–Heinrich oscillator: a unique periodic orbit on an explicit rational parameter box (certified)

## Result

This is **partial progress** as the problem defines it: certified uniqueness on an explicit rational
parameter box. It does not prove the statement for all κ.

**Theorem.** Let κ1, …, κ5 > 0 with κ1 > κ4, and put k = κ1 − κ4. Suppose that

  **κ3/k ∈ [1999/5000, 2001/5000] and κ5/k ∈ [1999/5000, 2001/5000]**   (κ2 > 0 arbitrary).

Then κ1 − κ4 > κ3 + κ5, and the Wilhelm–Heinrich system

  ẋ = (κ1 − κ4)x − κ2 x y,  ẏ = κ5 z − κ3 y,  ż = κ4 x − κ5 z

has **exactly one** nonconstant periodic orbit in the positive orthant. The orbit is hyperbolic and
orbitally asymptotically stable. Its Poincaré map on {x = x*, ẋ > 0} is a contraction (in the
∞-norm, with constant ≤ 0.7952) on a box that contains the orbit's crossing point.

The set of such κ is a cone in R⁵ with nonempty interior (κ1, κ2, κ4 free, and κ3, κ5 in a band of relative
width 10⁻³ around (2/5)k). Examples are κ = (κ1, κ2, κ3, κ4, κ5) = (2, 1, 2/5, 1, 2/5), which is the
centre of the box, and (2, 1, 0.3999, 1, 0.4001).

`run.py` proves this. On one core (Python 3.11, NumPy 2.2.6, mpmath 1.3.0) it takes about 4.5 minutes.
Progress goes to stderr, and the last line of stdout is `{"interval": ["1", "1"]}`, the number of
periodic orbits. The claim is `claim.json` = `{"interval": ["1", "1"]}`.

Non-rigorous float values, for orientation: at b = c = 2/5 the orbit crosses Σ (below) at
(y, z) ≈ (0.285491, 0.391147). Its period is ≈ 17.137 in the normalized time τ = (κ1 − κ4)t.

## 1. Reduction

Put k = κ1 − κ4 > 0 and y* = k/κ2, z* = κ3 y*/κ5, x* = κ3 y*/κ4, the positive equilibrium. Then the
substitution

  X = x/x*, Y = y/y*, Z = z/z*, τ = k t

gives the normalized system (H. Smith 2012, eq. (1.2))

  X′ = X(1 − Y),  Y′ = b(Z − Y),  Z′ = c(X − Z),  b = κ3/k, c = κ5/k,

with equilibrium E = (1, 1, 1). Periodic orbits correspond one-to-one, and the regime
κ1 − κ4 > κ3 + κ5 is b + c < 1. The theorem's κ are exactly those with
**(b, c) ∈ Π = [1999/5000, 2001/5000]²**, so everything below is for these systems. On Π, b + c ≤ 0.8004 < 1.

In the computation, b and c are **state variables** with b′ = c′ = 0. Every set that is integrated
carries the whole box Π as two extra affine directions. Therefore each enclosure holds for every fixed
(b, c) ∈ Π, and the Lohner method tracks the dependence on (b, c) instead of wrapping it.

The code integrates in two coordinate systems:

* **Far from E:** u = ln X, so (u, Y, Z) satisfies u′ = 1 − Y, Y′ = b(Z − Y), Z′ = c(e^u − Z).
* **Near E:** the blow-up (X, Y, Z) = E + ε(v1, v2, v3), with ε a fourth variable and ε′ = 0. This
  gives v1′ = −v2 − ε v1 v2, v2′ = b(v3 − v2), v3′ = c(v1 − v3).

From here on, x, y, z denote X, Y, Z.

## 2. Structure of the periodic orbits (proved by hand)

### 2.1 A priori bounds

Let ρ = z/x and σ = y/x. Since 0 < y,

* ρ′ = c(1 − ρ) − ρ(1 − y) > c − (1 + c)ρ;
* σ′ = b(ρ − σ) − σ(1 − y) > bρ − (1 + b)σ.

On a periodic orbit, at the minimum of ρ we have ρ′ = 0, so min ρ > ρ* = c/(1 + c). Then, at
the minimum of σ, σ_min > bρ*/(1 + b) = σ* = bc/((1 + b)(1 + c)). Both are increasing in b and c, so on
Π they are at least their values at the corner b = c = 1999/5000: ρ* ≥ 1999/6999 and
σ* ≥ 3996001/48986001 ≈ 0.0815743.

At the maximum of x, y = 1, so max x < 1/σ* ≤ 48986001/3996001 ≈ 12.258756 < M = 12.2588. Since z = x at
the maximum of z and y = z at the maximum of y, also z, y < M.

`run.py` checks these constants in exact rational arithmetic (`fractions.Fraction`). It uses the lower
edges 0.0815 ≤ 3996001/48986001 and 0.2856 ≤ 1999/6999 for the region Q below.

### 2.2 Order of events (a discrete Lyapunov function)

Write a = (a1, a2, a3) = (x − 1, z − 1, y − 1). Then

  a1′ = −x a3,  a2′ = c(a1 − a2),  a3′ = b(a2 − a3),

which is a monotone cyclic feedback system with negative feedback. Let N(a) be the number of sign
changes in the cyclic sequence (a1, a2, a3, −a1). By Mallet-Paret & Smith (1990, Prop. 1.1; see also
Mallet-Paret & Sell 1996):

* N(a(t)) is nonincreasing along solutions of any linear system δ′ = A(t)δ with this cyclic sign
  structure (diagonal terms allowed).
* N drops strictly when δ passes through a point with two consecutive zero components.

The deviation a, the difference of two solutions and the time derivative ṗ all satisfy such
systems. For the difference, δ1′ = (1 − y1)δ1 − x2 δ3.

Let p(t) be a nonconstant periodic orbit. Then N(a) is periodic and nonincreasing, so it is constant,
and a never has two consecutive zeros. N is odd (1 or 3):

* **N ≡ 3 is impossible.** The pattern would be (+ − +) or (− + −) forever. Then a3 has constant sign
  and x is monotone, which contradicts periodicity.
* **So N ≡ 1.** The admissible sign patterns of (x − 1, z − 1, y − 1) are (+++), (−++), (−−+), (−−−),
  (+−−), (++−). In each one, the equations allow exactly one component to change sign. For example,
  in (+++) we have a1′ = −x a3 < 0, while a2 or a3 can only reach 0 increasing.

So the orbit runs through the patterns in the fixed cyclic order

  (+++) → (−++) → (−−+) → (−−−) → (+−−) → (++−) → (+++),

and the events happen in the order

  x↓, z↓, y↓, x↑, z↑, y↑,

where x↑ means x crosses 1 upward. At these events the other coordinates satisfy:

* at x↑: y < 1 and z < 1;
* at y↑: x > 1 and z > 1;
* at z↓: x < 1 and y > 1.

**Exactly one cycle per period.** For 0 < s < T, the difference δ = p(t + s) − p(t) satisfies the
linear system above, so N(δ) is constant. Hence (δ1, δ2) ≠ (0, 0): the projection of the orbit onto
the (x, z)-plane is a simple closed curve. It avoids (1, 1), because there a would have two
consecutive zeros.

The curve passes through the quadrants around (1, 1) only in the cyclic order above (counter-clockwise),
crossing each half-axis in one direction only. So its winding number around (1, 1) equals the number
k ≥ 1 of pattern cycles per period. By the Jordan curve theorem, a simple closed curve has winding
number 0 or ±1 around any point off the curve, so k = 1.

**Consequences.** Every periodic orbit meets the section

  Σ = {x = 1, y < 1}  (x′ > 0 there)

exactly once per period. Its crossing point p_γ = (y, z) lies in

  **Q = [0.0815, 1] × [0.2856, 1]**,

and p_γ is a fixed point of both maps below. Distinct orbits have distinct crossing points.

* The first-return map P : Σ → Σ.
* The composite F = F3 ∘ F2 ∘ F1, where:
  * F1 is the first crossing of {y = 1} upward;
  * F2 is the next crossing of {z = 1} downward;
  * F3 is the next crossing of {x = 1} upward.

The orbit's own point also obeys the sign conditions and bounds at each intermediate event (x, y, z < M).

## 3. The certificate

`run.py` covers Q with three kinds of pieces.

### (a) The contraction box D

D = [p1 − 0.003, p1 + 0.003] × [p2 − 0.003, p2 + 0.003], with p = (0.2854912920463335, 0.39114729059396225).
The box D × Π is split into 4 × 4 pieces in (y, z); each piece carries all of Π. On each piece the C¹
Lohner integrator encloses P and its derivative with respect to (y, z, b, c). The run checks two things,
for every (b, c) ∈ Π:

* P_{b,c}(D) ⊂ [0.283147, 0.287852] × [0.389489, 0.392814], which lies in the interior of D;
* ‖∂P_{b,c}/∂(y, z)‖∞ ≤ 0.7952 on all of D.

D is convex, so for each (b, c) ∈ Π the Banach fixed-point theorem gives P_{b,c} exactly one fixed point
in D. That fixed point is the crossing point of a periodic orbit. The eigenvalues of DP there lie in the
disc of radius 0.7952, so the orbit is hyperbolic and stable.

### (b) The corner near E

The corner is C_E = [7/8, 1]². Each point (y, z) of the corner is written as E + ε v, where:

* ε = max(1 − y, 1 − z) ∈ [0, 1/8];
* v = (0, v2, v3) runs over the two edges {v2 = −1} and {v3 = −1} of the square [−1, 0]². These edges
  are parametrized by s ∈ [0, 2]: for s ≤ 1, v = (0, −1, −s), and for s ≥ 1, v = (0, −(2 − s), −1).

In the blown-up system, ε is constant, so a periodic orbit through E + εv must map v to itself. The run
covers s × ε with 50 × 4 pieces, each of size 0.04 × 1/32 and each carrying all of Π. For each piece
it encloses the blown-up composite F (legs v2 = 0 up, v3 = 0 down, v1 = 0 up) and checks one of two
things:

* the image is disjoint from the piece's (v2, v3)-box; or
* a sign condition of §2.2 fails for every point at some leg.

All 200 pieces pass. Because ε is a variable, the pieces keep a fixed size in v as ε → 0. At ε = 0 the
system is the linearization at E, a repelling focus for b + c < 1, and the composite pushes the edges
outward by a definite factor. So the exclusion works uniformly down to ε = 0.

### (c) Everything else

The rest of Q \ (D ∪ C_E) is covered by an 8 × 8 grid of cells, which are subdivided adaptively. The
subdivision trees are found offline and stored in `run.py`, and `run.py` re-verifies every leaf.

For a leaf box B, the C⁰ Lohner integrator propagates B × Π (exactly covered, as an affine set on
{u = 0} in the 5-dimensional state space) through the three legs of F. The box is excluded when one of
these holds:

* a sign condition or a priori bound of §2.2 fails for the whole set at some leg (at y↑: u ∈ [0, ln M]
  and z ∈ [1, M]; at z↓: u ≤ 0 and y ∈ [1, M]; at x↑: y ≤ 1 and z ≤ 1); or
* F(B) is disjoint from B.

When a leg fails or the image is not yet disjoint, the propagated set is split (up to depth 2).

634 leaf boxes are excluded, each together with all (b, c) ∈ Π. If a recorded leaf does not verify on
the checking machine, `run.py` subdivides it further (bounded depth); in the reference run, 14 such extra
pieces were needed. A box inside D or C_E is skipped only after checking that inclusion.

### Conclusion

Q is the union of D, C_E and the excluded leaves.

1. Every periodic orbit's crossing point p_γ lies in Q (§2.1) and is a fixed point of F (§2.2).
2. By (b) and (c), p_γ is not in C_E or in any leaf, so p_γ ∈ D.
3. p_γ is a fixed point of P, and P has exactly one fixed point in D, by (a).
4. Distinct orbits have distinct crossing points, so there is at most one periodic orbit.
5. The fixed point given by (a) is a periodic orbit, so there is exactly one.

## 4. Validated numerics (all in `run.py`)

### Part 1: ball arithmetic

This part is the same as in the Hodgkin–Huxley evidence of the same author.

* **Balls.** Every quantity is a float64 midpoint–radius ball.
* **Rounding.** Radii include u = 2⁻⁵³ relative rounding terms, γ_n bounds for sums and products
  (Higham, Thm 3.1), and η terms for underflow.
* **Exponential.** exp uses mpmath interval arithmetic, rounded outward.
* **Inverses.** Matrix inverses are enclosed via ‖I − RB‖ < ½.
* **Tests.** Every acceptance test is a strict comparison, which is false on NaN.

### Part 2: Taylor coefficients

The coefficients are computed by recurrences in ball arithmetic, with gradients by forward-mode AD.

* **Far system.** u_{k+1} = (δ_{k0} − y_k)/(k+1), y_{k+1} = b(z_k − y_k)/(k+1),
  z_{k+1} = c(E_k − z_k)/(k+1). E = e^u follows from E′ = u′E:
  E_{k+1} = Σ_j (j+1)u_{j+1}E_{k−j}/(k+1), with E_0 = exp(u_0) enclosed.
* **Blown-up system.** The same, with the product ε v1 v2 as a Cauchy product.
* **Parameters.** b and c are state variables (b′ = c′ = 0), so the far system is 5-dimensional
  (u, y, z, b, c) and the blown-up system is 6-dimensional (v1, v2, v3, ε, b, c). The products b(z − y)
  and c(e^u − z) are Cauchy products with a constant series. Their gradients include ∂/∂b and ∂/∂c,
  which the C¹ map on D needs.
* **Check.** The two series were checked against each other (ε = 1), and the crossing enclosures
  against float RK4 runs.

### Part 3: Lohner integrator

This is a C⁰/C¹ Lohner integrator with an a priori enclosure by the high-order test. It is the same
algorithm as the HH evidence (Zgliczyński 2002; Nedialkov–Jackson–Corliss 1999).

* **Sets.** Sets are x = x̄ + C r₀ + B r, and the frame B comes from a column-pivoted QR.
* **Order.** Order 12 is used for the C⁰ legs and order 14 for the C¹ map on D.
* **Poincaré map on D.** The C¹ Poincaré map (first return, with a departure phase on the section)
  gives P by the mean value theorem in time, and DP = (I − f e_xᵀ/f_x) Dφ_τ. Both are enclosed over
  the whole hitting window.

### Part 5: first crossings for wide sets

The legs of F move boxes of size up to about 0.1. For these, the crossing is enclosed by projection
along the field. Let g = s(q_i − c).

**States.** The set as a whole is in one of four states, and a step is committed only if the
condition for the state holds on its a priori enclosure Y:

* **below** (g < 0 on the set): Y misses the target, or g′ < 0 at the target points of Y, or g′ > 0
  on all of Y;
* **above** (g > 0 on the set): g′ has one strict sign at the target points of Y;
* **down** (the set meets the target): g′ < 0 at the target points of Y, so only downward crossings
  can happen and no upward one;
* **up** (the crossing window): g′ > 0 on all of Y.

A first upward crossing can therefore happen only in the up window. In that window g is strictly
increasing, the set starts below and ends above, so every point crosses exactly once.

**Hit point.** Take Q = φ(τ, S) for a time τ in the window. For q ∈ Q, the mean value theorem gives
the crossing-time offset |s| ≤ max|g(q)| / min g′. The trajectory segment from τ to the crossing is
then enclosed by the Taylor-model enclosure over [τ − |s|, τ + |s|]. With w ∈ f(W)/g′(W) over that
segment,

  P(q) = q − g(q)·w ∈ T q + s c w̄ + |g(q)|·rad(w),  T = I − s w̄ e_iᵀ.

This is evaluated on the affine representation of Q. The error is quadratic in the size of the set,
which is why the far region is subdivided.

## 5. How the trees were found (not part of the proof)

The cell grid, D and the corner arcs come from adaptive runs over the box Π. Those runs printed the
leaf boxes, and `run.py` replays the same split rule (`far_split`, `near_split`). The trees only
choose which boxes to test, so a wrong tree can make the run fail but cannot make it pass.

## Limits

* The theorem is for the small box Π = [1999/5000, 2001/5000]² of the normalized parameter plane. That
  is an open set of κ, but it is not the whole region b + c < 1.
* **Larger boxes.** With b and c as states, a larger box needs a larger D: the fixed point moves by about
  1.25 per unit of b and of c. It also needs finer pieces for the C¹ bound. For
  [0.3995, 0.4005]² the bound on ‖DP‖ exceeded 1 with 6 × 6 pieces.
* **Other parameters.** Other (b, c) need new trees. At b = c = 3/10 the same exclusions worked on the
  boxes tried, but a full cover did not fit the 10-minute budget, because the far region needs more,
  smaller boxes there.
* **Covering the whole region.** Covering b + c < 1 by such boxes is a matter of computing time away from
  the Hopf line b + c = 1, but near that line the cycle shrinks to E and a different local argument
  would be needed.

## References

* H. L. Smith, *Global dynamics of the smallest chemical reaction system with Hopf bifurcation*,
  J. Math. Chem. 50 (2012) 989–995, arXiv:1109.5204. This paper gives the normalization (1.2),
  permanence and the open problem.
* B. Boros, J. Hofbauer, *Some minimal bimolecular mass-action systems with limit cycles*,
  arXiv:2202.11034.
* J. Mallet-Paret, H. L. Smith, *The Poincaré–Bendixson theorem for monotone cyclic feedback systems*,
  J. Dyn. Diff. Eq. 2 (1990) 367–421.
* J. Mallet-Paret, G. Sell, *Systems of differential delay equations: Floquet multipliers and discrete
  Lyapunov functions*, J. Diff. Eq. 125 (1996) 385–440.
* P. Zgliczyński, *C¹ Lohner algorithm*, Found. Comput. Math. 2 (2002) 429–465.
* N. Nedialkov, K. Jackson, G. Corliss, *Validated solutions of initial value problems for ordinary
  differential equations*, Appl. Math. Comput. 105 (1999) 21–68.
