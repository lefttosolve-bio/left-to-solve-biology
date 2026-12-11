# The fold of periodic orbits in the 1952 Hodgkin-Huxley equations and the whole bistable range above it

`run.py` proves, with integer arithmetic only, that the space-clamped Hodgkin-Huxley equations with the 1952 constants and
`E_l = 10.613 mV` have a nondegenerate saddle-node (fold) of periodic orbits at a current

    J_LPC in [6.260321274513722572174476265528493568277810, 6.260321274513722572174476265528493568281342]  uA/cm^2.

The same run follows the stable branch from this fold to `J = 9.81`, encloses the first Hopf current `J_H1`, and proves that a
stable periodic orbit and a stable equilibrium coexist for **every** `J` in the open interval `(J_LPC, J_H1)`.

It needs the Python standard library (3.10 or later) and about 195 seconds on one core. This file contains everything needed
to referee the proof: the model, the theorem, its limits, the derivations, the certificate format, and the run specification.

Contents: 1 Model. 2 Theorem. 3 What is not claimed. 4 Arithmetic and validated integration. 5 The fold. 6 Patches.
7 The neighbourhood of the fold. 8 Stability. 9 The stable branch up to J = 9.81. 10 Equilibria and the Hopf current.
11 Certificate format. 12 How to run. 13 Where each statement is checked. 14 Margins. 15 Provenance and audits. 16 References.

## 1. Model, units, sign convention

State `(u, m, n, h)`. Voltage `u` is in mV relative to rest with depolarization positive, time is in ms, the current `J` is in
uA/cm^2, and `C = 1 uF/cm^2`.

    C u' = J - 120 m^3 h (u - 115) - 36 n^4 (u + 12) - (3/10)(u - E_l),        E_l = 10613/1000
    g'   = alpha_g(u)(1 - g) - beta_g(u) g,                                    g = m, n, h

    alpha_n = (1/10) psi((10-u)/10)      beta_n = (1/8) exp(-u/80)
    alpha_m =        psi((25-u)/10)      beta_m = 4 exp(-u/18)
    alpha_h = (7/100) exp(-u/20)         beta_h = 1/(exp((30-u)/10) + 1)

    psi(z) = z/(e^z - 1) = 1/E(z),       E(z) = int_0^1 e^{tz} dt

The rates are those of the 1952 paper at 6.3 degrees C. Writing `psi = 1/E` removes the singularities at `u = 10` and `u = 25`:
`E` is entire and positive on the real line, so the vector field is real analytic and no case distinction is needed.

**Signs.** Hodgkin and Huxley count depolarization as negative. With `V` and `I` as in their paper, `u = -V` and `J = -I`, so their
reversal potentials `-115, +12, -10.613` become `115, -12, 10.613`.

**Dependence on the leak potential.** `J` and `E_l` enter the vector field only through `J + (3/10) E_l`. Replacing `E_l` by another
value changes only the label `J`: every critical current moves by `(3/10)(10.613 - E_l)`. Orbits, periods, multipliers and
normal-form coefficients are the same for every `E_l`. The claim in `claim.json` is for `E_l = 10.613`.

## 2. Theorem

Let `Sigma = {u = 20, u' > 0}` with coordinates `y = (m, n, h)`, let `P(y, J)` be the first return map of the flow to `Sigma` where it is
defined, `A = D_y P`, and `p(x) = det(x I - A) = x^3 - c1 x^2 + c2 x - d`. The eigenvalues of `A` at a fixed point are the nontrivial
Floquet multipliers. `h0` denotes the coordinate `h` on `Sigma`. All numbers below are proved by the run, rounded outward.

**A (fold).** There are `J*` in the interval above and `y0` on `Sigma`, with `h0* ~ 0.35082796133240`, such that

1. `P(y0, J*) = y0`. The orbit has minimal period

       T* in [19.895240712521930625449793236361020267767110, 19.895240712521930625449793236361020267818595] ms

   and crosses `u = 20` upward exactly once per period.
2. 1 is a simple eigenvalue of `A`, and the two other eigenvalues lie inside the unit circle.
3. Let `A v0 = v0`, `(v0)_h = 1`, and `A^T l = l`, `l.v0 = 1`. Then `a = (1/2) l.D^2_{yy}P[v0,v0] < 0` and `b = l.dP/dJ > 0`. So the
   quadratic coefficient is nonzero and the family is transversal in `J`.

**B (two branches near the fold, with explicit size).** Let `s- = 91683/2^18 = 0.34974288...` and `s+ = 369007/2^20 = 0.35191249...`, and
`J_edge = 6.2604`. There is a smooth curve `s -> (m(s), n(s), J(s))`, `s = h0 in [s-, s+]`, of fixed points of `P` through the fold at `s* = h0*`.

1. `J' < 0` on `[s-, s*)`, `J'(s*) = 0`, `J' > 0` on `(s*, s+]`, and `J'' >= 145.007` for `|s - s_c| <= 1e-8`, an interval that contains `s*`.
   Here `s_c = 789994337963873/2^51`.
2. `J(s-) in [6.260430012, 6.260430141]` and `J(s+) in [6.260435798, 6.260435939]`. Hence on this curve there are exactly two periodic
   orbits for every `J in (J*, J_edge]`, one for `J = J*`, and none for `J < J*`.
3. For `s > s*` the orbit is asymptotically (orbitally) stable. For `s < s*` it has exactly one multiplier outside the unit circle; this
   multiplier is real and greater than 1.

**C (the stable branch).** The branch `s > s*` continues as a smooth curve of periodic orbits over `J in (J*, 9.81]`. It has no
further fold, every orbit on it is asymptotically stable, and `T` is the minimal period. At `J = 8` the orbit satisfies

    m in [0.24052906069697, 0.24052906069708]     n in [0.42490470823003, 0.42490470823007]
    h in [0.39231037641663, 0.39231037641670]     T in [16.007712803836, 16.007712803839] ms.

**D (equilibria).** For every `J in (0, 9.8]` there is exactly one equilibrium. It is asymptotically stable for **every** `J in (0, J_H1)`, where

    J_H1 in [9.7754379953931263325136, 9.7754379953931263325137],     u_H in [5.345856397004594, 5.345856397004595] mV.

At `J_H1` one simple pair of eigenvalues crosses the imaginary axis with nonzero speed and the two others have negative real part. So `J_H1` is
the first Hopf current for `J > 0`.

**E (coexistence).** Since `J* < J_H1 < 9.8`, for every `J` in the open interval `(J_LPC, J_H1)` the stable periodic orbit of C coexists with the
asymptotically stable equilibrium of D.

## 3. What is not claimed

* **The counts in B are counts on the certified curve.** They say nothing about periodic orbits elsewhere in phase space, and in
  particular not that there is no periodic orbit at all for `J < J_LPC`.
* **The range in C is half-open.** One multiplier tends to 1 as `J -> J_LPC`, so there is no uniform bound away from the unit circle.
* **The criticality of the Hopf point is not studied.** No Lyapunov coefficient is computed. How the unstable branch of B continues
  below `s-`, and whether it ends at `J_H1`, is not studied either.
* **The orbit at `J = 8` is not identified with a theorem of another author.** Section 9.3 gives the uniqueness box needed for that.
* The claim for `claim.json`, and the only thing compared by machine, is the interval for `J_LPC`.
* Nothing is claimed about `J_H2` or about chaos near `J = 7.86`.

## 4. Arithmetic and validated integration

### 4.1 Balls

A ball is a pair of Python integers `(c, r)`, `r >= 0`, that stands for `[c-r, c+r] * 2^-P`. The functions in sections 1 to 4 of `run.py`
exist for `P = 64, 128, 192` (`kernel(P)`). Products are accumulated exactly at scale `2^-2P` and rounded once; the radius is increased by
2 units to cover this and its own flooring. `exp(n/d)` uses 32 more digits, argument reduction to `|y| <= 1/8`, a Taylor sum
with an explicit tail bound, and repeated squaring. The Taylor coefficients of `E` come from
`E^{(k)}(z)/k! = (1/k!) sum_j z^j / (j! (j+k+1))` with an explicit tail bound. All derivatives `E^{(k)}` increase with `z` because the integrand
`t^k e^{tz}` does, so the end points of a voltage interval give the exact range. The reciprocal `psi = 1/E` is a power-series
reciprocal with ball coefficients.

### 4.2 Taylor coefficients in time

Let `u_0` be the voltage at the start of a microstep and `q(t) = (u(t) - u_0)/16`. The rates are written as `f(u_0 + 16 q) = sum_i g_i q^i`, and the
series of `q^i` in `t` are computed by convolution.

**Delayed powers.** If jets with nilpotent directions are carried, and at most `nu` nilpotent factors have a nonzero product, then the
coefficient of `t^k` in `q^i` vanishes for `k < max(0, i - nu)`. Indeed, the scalar part of `q` is zero at `t = 0`, so the coefficient of `t^0` in `q` is
nilpotent; a term of degree `k` in `q^i` contains at least `i - k` such factors. So at each degree finitely many `g_i` give the exact
coefficient, and the rate series causes no truncation error. The fold uses jets (`nu = 1` and `nu = 2`); the patches carry the
state alone in this way (`nu = 0`) and the variational columns by their own linear recurrences.

### 4.3 A priori enclosure

Consider a microstep of length `h`, an initial box `X0`, and order `p`. Let `c_k(.)` be ball Taylor coefficients of the solution, for the
system extended by the variational equations that are used. The code forms the range of `sum_{k<=p} c_k(X0) t^k` over `[0, h]`, widens each
component on both sides by a positive `e`, calls the result `W`, and checks

    | c_{p+1}(W) | h^{p+1} < e        in every component, strictly.

**Claim.** Every solution starting in `X0` exists on `[0, h]`, stays in `W`, and ends in `sum_{k<=p} c_k(X0) h^k + c_{p+1}(W) h^{p+1}`.

*Proof.* `X0` is in the interior of `W`. Suppose a solution first reaches the boundary of `W` at `t* <= h`. On `[0, t*]` it stays in `W`, so
Taylor's theorem with Lagrange remainder gives a value at `t*` that lies strictly inside `W`, a contradiction. The solution stays
in a compact set where the field is analytic, so it exists on `[0, h]`, and Taylor's theorem at `t = h` gives the end point. QED

### 4.4 Taylor models in the parameter, packed into integers

Sections 6 to 9 treat a whole interval of the parameter at once. A quantity is enclosed by a first-order Taylor model
`(a, b, r)`: for every `t in [-1, 1]` its value lies in `a + b t + [-r, r]`, in units of `2^-64`. Keeping the linear dependence on `t` is what
makes patches of useful width possible.

The pair `(a, b)` is stored as one integer `a + b X`, `X = 2^240`. One product of packed integers gives the exact coefficients of `1`, `t`
and `t^2`, also for sums of products:

    (a + b X)(a' + b' X) = a a' + (a b' + b a') X + b b' X^2.

**No-carry invariant.** The coefficients `c0, c1` of `c0 + c1 X + c2 X^2` can be read off uniquely if `|c0|, |c1| < X/2 = 2^239`. Every packed
factor, and the current `J`, which enters the voltage equation directly, is checked to satisfy `|a| + |b| < 2^104`; otherwise the run fails. A
packed sum contains at most `2^5` terms per convolution, at most `2^2` convolutions, and integer multipliers of total size at most
`2^9`. So `|c0|, |c1| < 2^(208 + 16) = 2^224`. For products with the preconditioner `R` of section 6 the bounds are `|R| < 2^100` (checked), at most
`2^9` terms, and again `2^104`, which gives `2^213`.

**Rounding.** For `t in [-1, 1]`, `t^2 = 1/2 + [-1/2, 1/2]`. So `c0 + c1 t + c2 t^2` becomes the model with constant term `c0 + c2/2`, slope `c1`, and
radius `|c2|/2` plus the propagated radii plus 5 units for all floors. The propagated radius of a product is
`(|a|+|b|) r' + r (|a'|+|b'|+r')`.

**Rates.** On each cell of 1/2 mV in `[-16, 104]` mV a table holds polynomials for the Taylor coefficients `g_k` of the rates and enclosures of
higher coefficients on the whole cell. For `u_0(t) = a + b t +- r` the model of `g_k` consists of the value at `a`, the linear term
`(k+1) g_{k+1}(a) (b t)/16`, and a second-order Lagrange bound over the whole voltage range.

## 5. The fold (pillar A)

### 5.1 Equations

The orbit is cut into `M = 48` arcs with nodes `y_0` on `Sigma` and `y_1, ..., y_47` in `R^4`. `S_i` is the fixed-time flow over arc `i`, and `S_47` is
the flow to the next arrival at `Sigma`. The unknowns `z = (y_0, J, v_0, y_1, v_1, ..., y_47, v_47)` in `R^383` satisfy, with cyclic indices,

    S_i(y_i, J) = y_{i+1},     D_y S_i(y_i, J) v_i = v_{i+1},     (v_0)_h = 1.

At a zero `y_0` is a fixed point of `P` and `(A - I) v_0 = 0` with `v_0` not zero.

### 5.2 Contraction

Let `z_c` be a centre, `X = z_c + [-r, r]`, `R` any matrix, and

    Y >= |R F(z_c)|,     E >= sup_X |I - R DF|,     checked:   Y + E r < r   in every component.

Then `z -> z - R F(z)` maps `X` into its interior and is a contraction in the norm `max |z_a|/r_a`. `R DF` is invertible on `X`, hence so are `R` and
`DF`, and `F` has exactly one zero in `X`. It lies in `z_c + [-(Y + E r), Y + E r]`, and this bound can be iterated.

**Two precisions, one centre.** The residual `F(z_c)` is computed at `P = 192` with order 34 and halved microsteps (690 of them), for the
centre stored in the certificate. The derivatives are enclosed at `P = 128` with order 12 on a box whose centre is `z_c` rounded to
`2^-128` and whose radii are enlarged by one unit `2^-128`. Nearest rounding moves the centre by at most half a unit, so this box contains
`z_c + [-r, r]` for all radii `r` used in the test, and every derivative needed there is enclosed. `Y` and the iterated bounds are kept at scale
`2^-192`. The result is the radius `11081053603055013871/2^192 < 1.77e-39` for `J*`. On stdout the interval is rounded outward to 42
decimals; its half-width is `1766e-42`, and the bound `1.77e-39` is checked for the internal and for the printed interval by
integer cross-multiplication.

### 5.3 Arrival at the section and the period

On the last microstep the code checks `u(0) < 20 < u(h)` and `u' > 0` on the whole tube, so every trajectory in the box crosses once and
transversally. Let `phi` be the fixed-time flow at the crossing, `f = phi_t`, and let the upper index `u` denote the voltage component. For a
direction `d` and a pair `(e, j)`

    tau_d  = - phi_d^u / f^u                                         S_d  = phi_d + f tau_d
    w      = phi_ej + phi_te tau_j + phi_tj tau_e + phi_tt tau_e tau_j
    tau_ej = - w^u / f^u                                             S_ej = w + f tau_ej.

These follow by differentiating `phi^u(tau(y), y) = 20` once and twice. The period of the centre is `T_c`, the sum of the arc times and the
arrival time. Since the first 47 arcs have fixed times, `T*` differs from `T_c` by at most `|tau_y| |delta y_47| + |tau_J| |delta J|`, with `tau_y, tau_J` enclosed over
the box. As a consistency check the run verifies `tau_y . f(y_47) = -1`, which holds because the flow is autonomous: moving the
start along the field by `dt` shortens the arrival time by `dt`.

### 5.4 Derivatives of the return map, spectrum, normal form

At the zero, with `A_i = D_y S_i`, `q_i = dS_i/dJ`, `w_i = D^2 S_i[(v_i,J'),(v_i,J')]` and `J' = 0`,

    A: X_{i+1} = A_i X_i, X_0 = I;     dP/dJ: X_{i+1} = A_i X_i + q_i, X_0 = 0;     D^2P[v0,v0]: X_{i+1} = A_i X_i + w_i, X_0 = 0.

The nominal recurrences are computed at 384 bits. The deviation satisfies `e_{i+1} = A~_i e_i + g_i`, so `|e_i| <= sum_j |K_{i,j+1}| |g_j|` with signed products
`K` of the nominal matrices. Absolute values are taken after these products have been formed, which keeps the cancellation.

**Determinant.** Let `L` be the 4 x 4 monodromy matrix at `y_0`. `L f = f`, `f` is transverse to `Sigma`, and `A` is `L` followed by the projection along
`f`. In a basis made of `f` and a basis of the section `L` is block triangular with blocks 1 and `A`, so `det A = det L`. By Liouville's formula
`det L = exp(int_0^T div f dt)` and

    div f = -120 m^3 h - 36 n^4 - 3/10 - sum_g (alpha_g + beta_g) < -3/10,

because all gates stay in `(0, 1)` (checked on every tube) and all rates are positive. So `0 < d <= exp(-0.3 T) < 1` for every periodic orbit here.

**Spectrum.** `tr A - 1 in [-0.0168, 0.0168]`. The eigenvalues other than 1 have sum `tr A - 1` and product `d in (0, 1)`. For `x^2 - sigma x + d` with
`|sigma| < 1` and `0 < d < 1` the Schur conditions `1 - sigma + d > 0`, `1 + sigma + d > 0`, `d < 1` hold. So both lie inside the unit circle and 1 is simple.

**Normal form.** The vector `l` solves the bordered system `(A - I)^T l + k e_h = 0`, `l.v_0 = 1`; at the fold `k = 0`. The run gives, for all points
of the box, `a in [-45.75, -33.74]` and `b in [0.3725, 0.4655]`. The box is much larger than needed for the fold alone, because section 7.3
uses it for a whole interval of orbits. With `a < 0 < b` the fold is nondegenerate, and near it the critical multiplier along the branch is
`1 + 2 a (s - s*) + O((s - s*)^2)`.

## 6. Patches: periodic orbits for an interval of parameters

### 6.1 Equations

A patch covers an interval of the parameter, parametrized by `t in [-1, 1]`. In an `h0`-patch the parameter is `h0`, in a `J`-patch it is `J`. The
certificate gives a predictor that is linear in `t`: nodes `y_i(t)`, arc times `T_i(t)`, and `J(t)`. The unknowns are, with `M = 99` arcs for
`h0`-patches and `M = 97` for `J`-patches,

* at node 0 (on `u = 20`): `m, n, J` in an `h0`-patch, `m, n, h` in a `J`-patch;
* the nodes `1, ..., M-1`, four components each;
* the time `Theta` of the last arc.

These are `4M` unknowns. The `4M` equations are `S_i(y_i, J, T_i(t)) = y_{i+1}` for `i < M-1` and `S_{M-1}(y_{M-1}, J, Theta) = (20, m, n, h)` of node 0. A zero is
a periodic orbit of period `T_0 + ... + T_{M-2} + Theta`.

### 6.2 Uniform contraction

The predictor is transported with Taylor models, which gives `F(z(t)) = F_a + F_b t +- F_r`. The derivative `DF` is enclosed for all points
of the box `z(t) + [-r, r]` and all `t`. At the end of each microstep the state in the box is rebuilt as predictor plus `|columns| r` (mean
value theorem); along the last arc, where the time is unknown too, the direct enclosure is kept. The test is

    |R F_a| + |R F_b| + |R| F_r + sup |I - R DF| r < r      in every one of the 4M components.

By section 5.2, for each `t` there is exactly one zero in the box, and `DF` is invertible there. By the implicit function theorem the zeros
form a smooth curve. `R` is an untrusted approximate inverse with entries in units of `2^-40`.

### 6.3 First return and minimal period

On each closed microstep one of the following is checked on the tube for the whole box and all `t`: the tube does not meet
`u = 20`; `u' < 0`; `u' > 0` and `u > 20` at the start; `u' > 0` and `u < 20` at the end. Each excludes an upward crossing, end points included. On the
first and on the last microstep `u' > 0`. At a zero the arcs join to one trajectory, which therefore leaves `Sigma` at `y_0` and meets it next
at time `T`. So `P` is the first return map near `y_0` and `T` is the minimal period: a smaller period would give an earlier upward
crossing at `y_0`. The same check is made for the fold in pillar A (345 microsteps) and for all 20,276 microsteps of the 97 patches.

### 6.4 Joining neighbouring patches

Two consecutive patches share the parameter value, the arc times, the current and all nodes of the predictor at the common end.
This is checked as an equality of integers. So the same equations with the same unknowns are solved there. The zero of the left patch is
enclosed again at this end, and the run checks that it lies strictly inside the uniqueness box of the right patch, **in all 4M
components**. Uniqueness then gives the same orbit, and since both curves are smooth near the common parameter value, they join. There
are 29 + 63 = 92 such joins. Different numbers of microsteps in an arc do not matter, because `S_i` is the exact flow.

### 6.5 Transport of a known orbit into a patch

Suppose a periodic orbit is known by enclosures of its section point, current and period. Its parameter determines a small ball of
values `t*`. The run evaluates the residual of the predictor for this ball and propagates the deviation of the orbit from the
predictor,

    x_{i+1} = D_i x_i + q_i (J - J(t*)) + F_i(t*),

where `D_i, q_i` are the derivative enclosures over the box (mean value theorem). It checks that all nodes, the base coordinates, the current
and the last arc time, which is the period minus the preceding arc times, lie strictly inside the uniqueness box. The states of the
orbit at the node times solve the shooting equations, so the orbit is the zero found by the patch at `t*`. No approximate agreement of
numbers is used.

## 7. The neighbourhood of the fold (pillar B)

### 7.1 Two families of `h0`-patches

* An `h0`-run of 30 joined patches covers `[s-, s_end]` with `s_end = 384947/2^20 = 0.36711406...`.
* Three nested patches with half-widths about `1.6e-6`, `2.0e-5` and `7.2e-5` are centred at the fold, on a common centre line.

The fold of pillar A is transported into each of the three nested patches and into every patch of the run whose interval contains `h0*`
(section 6.5). So it lies on all these curves. Two such curves agree on their common interval: along both, the derivative of `P - y`
with respect to `(m, n, J)` is invertible (section 8.1), so the set where they agree is open; it is closed and contains `s*`.

### 7.2 The sign of `J'`

Differentiating the shooting equations along the predictor gives `z*' = z' - (R DF)^{-1} R g`, where `g` is the total derivative of `F` along the
predictor, enclosed over the box and including the velocity terms of the varying arc times. With `w >= |R g|` the correction is bounded by the
solution of `x <= w + |I - R DF| x`. The result is a Taylor model `J'(t) = alpha + beta t +- rho`. This proves `J' != 0` except on an
interval of half-width about `3500 tau^2` around the fold, where `tau` is the half-width of the patch. The nested patches shrink this interval to
about `9e-9`. The run checks that the certified intervals cover `[s-, s_c - w]` with `J' < 0` and `[s_c + w, s_end]` with `J' > 0`, where
`w = 92233720369/2^63 >= 1e-8`.

### 7.3 `J'' > 0` on the remaining window

Let `x(s) = (m(s), n(s), s)`. Differentiate `x = P(x, J)` twice:

    x'' = A x'' + D^2P[(x',J'),(x',J')] + (dP/dJ) J''.

Let `l` solve `(A - I)^T l + k e_h = 0`, `l.x' = 1`. Since `x_h = s`, `x''_h = 0` and `l.(A - I) x'' = -k x''_h = 0`. Therefore

    J'' = - l.D^2P[(x',J'),(x',J')] / (l.dP/dJ) = -2a/b

with `a, b` evaluated at `s`. The enclosures of `a` and `b` in section 5.4 were computed for **all** orbits and tangents in the fold box, with a
current derivative `J'` in a small interval around 0. They give `J'' >= 145.007`, provided that the orbits and tangents over the window lie in
the fold box.

**The motion of the orbits and tangents is proved, not estimated.** The innermost nested patch gives enclosures of `y(s)`, `J(s)`, `y'(s)`, `J'(s)` for
`|s - s_c| <= w` (section 7.2). Relative to the centre `c` of the fold system, the deviations of the states and tangents satisfy

    dy_{i+1} = D S_i dy_i + S_{i,J} dJ + res
    dv_{i+1} = D S_i dv_i + D^2 S_i[c_v, dy_i] + D S_{i,J}[c_v] dJ + S_{i,J} J' + res,

with derivatives enclosed over the fold box. They are propagated through the 48 arcs of pillar A and stay inside the box; the largest
ratio of deviation to radius is 0.814. Since `h0*` lies in the window, `J'(s*) = 0` and `J'' > 0` give `J' < 0` before and `J' > 0` after `s*`.

### 7.4 Counting

`J` decreases strictly on `[s-, s*]` from `J(s-)` to `J*` and increases strictly on `[s*, s+]` from `J*` to `J(s+)`. The run checks
`J* < J_edge <= min(J(s-), J(s+))` in exact arithmetic. This gives the numbers 2, 1, 0 of theorem B.

## 8. Stability without a gap at the fold

### 8.1 The identity `p(1) = det(B) J'(h0)`

Write `I - A = [q1 q2 q3]` by columns. Along the curve `(I - A) x' = (dP/dJ) J'` and `x'_h = 1`, that is `q1 m' + q2 n' + q3 = (dP/dJ) J'`. Replacing the
third column of `I - A` by this combination does not change the determinant, so

    p(1) = det(I - A) = det[q1, q2, (dP/dJ) J'] = J'(h0) det(B),      B = [q1, q2, dP/dJ].

`B` is, up to the sign of two columns, the derivative of `P - y` with respect to `(m, n, J)`, the unknowns of an `h0`-patch at node 0.

**`det B` has one sign on the whole curve.** If `B` were singular at some point of the curve, a nonzero vector `(dm, dn, dJ)` with
`D(P - y)(dm, dn, dJ) = 0` could be extended, arc by arc, to the interior nodes, and to `Theta` because `u' > 0` at the arrival. This would be a nonzero kernel vector of
the shooting matrix `DF`, which is invertible by section 6.2. So `det B` is continuous and never zero on the curve.

**It is positive.** At `J_b = 6606029/2^20 = 6.3000001907...` the first `J`-patch proves `p(1) > 0` directly, and the last `h0`-patch proves `J' > 0`. Section 6.5 shows
that this is the same orbit. Hence `det B > 0`, and `p(1)` has the sign of `J'` everywhere on the curve: there is no interval around the fold on
which the stability remains undecided.

### 8.2 The other conditions

In every patch, uniformly in the parameter, the run verifies

    -p(-1) = 1 + c1 + c2 + d > 0      and      1 - d^2 - |c2 - c1 d| > 0.

`c1 = tr A` comes from the product of the arc derivatives, followed by the projection along the flow. `c2` is the trace of the second exterior
power. Because `Lambda^2(XY) = Lambda^2 X Lambda^2 Y`, the 2 x 2 minors are propagated as products of the 6 x 6 matrices of arc minors. This avoids the
cancellation in `((tr A)^2 - tr A^2)/2`. With `A_a = S_a + c_a S_u`, `c_a = -f_a/f_u`, the projected minors are
`A_a ^ A_b = S_a ^ S_b + c_a S_u ^ S_b - c_b S_u ^ S_a`. For `d` the bound `0 < d <= exp(-0.3 T)` is used.

* **`J' > 0`, or a `J`-patch.** `p(1) > 0`, and the conditions above are the Jury conditions for a cubic. All multipliers are inside the unit
  circle, so the orbit is asymptotically stable. In `J`-patches `p(1) = 1 - c1 + c2 - d > 0` is verified directly.
* **`J' < 0`.** `p(1) < 0`, so the number of real eigenvalues above 1 is odd. `p(-1) < 0`, so the number below `-1` is even. The product of the three is
  `d in (0, 1)`. Three eigenvalues above 1 are impossible. With one eigenvalue `mu > 1`, the other two have product `d/mu in (0, 1)`, so they are not both
  below `-1`, and a complex pair has modulus `sqrt(d/mu) < 1`. So exactly one multiplier lies outside, and it is real and greater than 1.
* **At the fold** the spectrum is given by theorem A.

## 9. The stable branch up to `J = 9.81` (pillar C)

### 9.1 From the fold to `J_b`

On `(s*, s_end]` `J' > 0`, so `J` is a coordinate on the curve. Its range contains `(J*, J_b]`, because the run checks `J* < J_b < J(s_end)`. Stability is proved
in section 8.

### 9.2 From `J_b` to `9.81`

A run of 64 joined `J`-patches covers `[J_b, J_end]` with `J_end = 10286531/2^20 >= 9.81`. Half-widths range from 0.0016 near the fold to 0.073. In each
patch all Jury conditions hold, so 1 is not a multiplier, the branch has no fold, and every orbit is stable. The zero of the first
patch at `J_b` is transported into the last `h0`-patch; this changes the mesh from 97 to 99 arcs, and section 6.5 takes care of it.

### 9.3 The orbit at `J = 8`

`J = 8` is the common end point of patches 48 and 49 of the `J`-run (counted from 0). The enclosure in theorem C is computed there with a residual for
`J = 8` alone. **Uniqueness box.** In patch 48 at `t = +1` the orbit is the only zero of the 388 shooting equations in a box with 388
coordinates. For `(m, n, h, Theta)`, `Theta` the time of the last arc, centres and radii are, over `2^64`,

    centres  4436978024969142272, 7838108408434655232, 7236849111217995776, 1629922897382342656
    radii        1430930553214366,    440649551427691,    893322899857650,   30590328478753491

that is radii of about `7.8e-5, 2.4e-5, 4.8e-5, 1.7e-3`. The other 384 coordinates are the states at the 96 interior nodes, with the centres and radii of the same
patch. Uniqueness holds for this full box. It is **not** claimed for the projection to `(m, n, h)`: a fixed point of `P` in the projected
rectangle is the same orbit only if its states at the interior nodes are in the box as well. To identify the orbit with one that was
certified by other means, transport its enclosure with the method of section 6.5 (`transport` in `run.py`).

## 10. Equilibria and the Hopf current (pillar D)

At an equilibrium the gates have their steady values `g_inf(u)`, and `J = G(u)`.

**Uniqueness.** `G' > 0` on `[-12, 115]` (127 cells). For `u <= -12` all three ionic currents are at most 0, so `J <= 0`. For `u >= 115` the leak current alone
is at least 31.3. So for `0 < J <= 9.8` there is exactly one equilibrium.

**Characteristic polynomial.** With `s_g = alpha_g + beta_g`, `K = 120 m^3 h + 36 n^4 + 3/10`, and `k_g` the product of `-d(u')/dg` and `d(g')/du`,

    det(x I - Df) = (x + K) prod_g (x + s_g) + sum_g k_g prod_{j != g} (x + s_j) = x^4 + a1 x^3 + a2 x^2 + a3 x + a4.

Let `D2 = a1 a2 - a3` and `D3 = a3 D2 - a1^2 a4`. If `a1, a3, a4, D2, D3 > 0`, all eigenvalues have negative real part (Routh-Hurwitz). Values and `u`-derivatives of all these
functions are enclosed with the formulas above; a cell is accepted if the direct range or the mean value form is positive.

**The cover.** Let `[u_L, u_R]` be the interval of half-width about 1/64 around `u_H`. The run proves

* `a1, a2, a3, a4, D2, D3 > 0` on `[-12, u_L]` (128 + 12 cells),
* `a1, a2, a3, a4, D2 > 0` on `[u_L, u_R]` (2 cells), `D3(u_L) > 0 > D3(u_R)`, and `D3' < 0`, `G' > 0` on `[u_L, u_R]`.

So `D3` has exactly one zero `u_H` in `[u_L, u_R]`, and `D3 > 0` on `[-12, u_H)`. Since `G(-12) < 0` and `G` increases, every equilibrium with `0 < J < J_H1 = G(u_H)` has
`u in (-12, u_H)` and is asymptotically stable. `J_H1` is enclosed by `G` at the end points of a small interval on which `D3` changes sign.

**The crossing.** At `u_H` the polynomial is `(x^2 + w^2)(x^2 + a1 x + c)` with `w^2 = a3/a1 > 0` and `c = D2/a1 > 0`. So there is one simple imaginary pair, and the two other
eigenvalues have negative real part. By Orlando's formula `D3` is the product of all sums of two eigenvalues. If the critical pair has real part `r`, the derivative of this
product with respect to `r` at `r = 0` is `-2 a1 ((c - w^2)^2 + a1^2 w^2) < 0`. With `D3' < 0` and `G' > 0` this gives `dr/dJ > 0` at `J_H1`.

## 11. Certificate format

The dictionary `CERT` contains predictors, meshes, orders and trial radii. It has no authority of its own: every number is decoded to an
exact dyadic rational, and all inequalities are checked for these numbers.

| Key | Content |
|---|---|
| `J_edge` | numerator and denominator |
| `A` | fold system: 48 arcs, centre with 176 binary digits, step sizes in units of `2^-14` ms, six radii, orders 34 and 12 |
| `N` | three nested patches on a common centre line `C + (s - s_c) D`, with their half-widths and orders |
| `H` | 30 `h0`-patches: 31 keyframes of 99 arcs; `plus` marks the keyframe at `s+` |
| `C` | 64 `J`-patches: 65 keyframes of 97 arcs, parameters in units of `2^-20` |

Patch `k` of a run joins keyframes `k` and `k+1` linearly. This is why consecutive patches have identical predictors at the common end. A keyframe
holds the other coordinate and, for each arc, the node and the arc time, with 22 binary digits (16 for voltages); four keyframes have 20 more digits.

**Encoding.** Integer arrays are stored as second differences between keyframes, zigzag signed, as base-128 digits, then zlib, then base85. Radii are
stored as `2^-E (9/8)^L` with integers `E, L`. Microsteps per arc are strings of digits.

**The decoder is strict.** Sets of keys, lengths and ranges are checked. Integers must have exactly the type `int`, so Booleans are refused. Text must be
canonical base85 and contain exactly one complete zlib stream with nothing after it, and integers with redundant digits are refused. Decoding is completed
before any other computation starts.

## 12. How to run

    python3 -I run.py
    python3 -O -I -X utf8 run.py

Both give the same result. No check uses `assert`, so `-O` removes nothing. Expected output, one line on stdout:

    {"interval": ["6260321274513722572174476265528493568277810/1000000000000000000000000000000000000000000", "6260321274513722572174476265528493568281342/1000000000000000000000000000000000000000000"]}

| | Success | Any failure |
|---|---|---|
| stdout | the JSON line above | empty |
| stderr | progress and the enclosures of section 2 | progress and the reason |
| exit status | 0 | 1 |

The JSON line is printed only after all checks have passed. The program reads no file and no network, starts no process and
takes no arguments. The numerical bounds quoted in section 2 are enforced by the program or printed by it.

| Measured quantity | Value |
|---|---|
| Elapsed time, Python 3.12.13 | 194.2 s |
| Elapsed time, Python 3.14.10 | 193.1 s |
| Shares of A, B, C, D | about 20, 35, 45 and less than 1 percent |
| Size of `run.py` | 247,551 bytes, of which 123,112 bytes are the certificate |
| Imports | `base64`, `json`, `sys`, `time`, `zlib`, `math.comb`, `operator.mul`, `types.SimpleNamespace` |

The times are for one process on one core of a desktop x86-64 PC under Windows 11. They vary with the state of the machine; an earlier run of the
same checks took 211 s there. Peak memory was not measured. The source contains no floating-point constant, no true division, no `assert` and no non-ASCII character. The
only floating-point numbers are the elapsed times printed to stderr.

## 13. Where each statement is checked

| Statement | Function in `run.py` |
|---|---|
| Elementary functions and rates (4.1) | `exp_q`, `E_coeffs`, `recip_series`, `rate_coeffs` |
| Jets, a priori enclosure, arrival (4.2, 4.3, 5.3) | `taylor`, `conv`, `Step`, `hit_time`, `project` |
| Packed Taylor models (4.4) | `split`, `fin`, `ST.push`, `rates_tm`, `series_tm`, `series_ball`, `step` |
| Fold: residual, box, contraction (5.1, 5.2) | `fold_center`, `fold_box`, `fold_newton`; `approx_inverse` is not trusted |
| `tr A - 1`, `l`, `a`, `b` (5.4) | `mm`, `propagate`, `solve4`, `fold_spectrum` |
| Patch: predictor, box, first return, contraction (6.1 to 6.3) | `patch`, `contraction`; `approx_inverse_tm` is not trusted |
| Joins (6.4) | `refine`, `endpoint`, `joined` |
| Transport (6.5) | `residual_at`, `transport`, `chain` |
| `J'` and its sign (7.2) | `slope`, `sign_ranges`, `covered` |
| Window and `J''` (7.3) | `fold_window`, `fold_spectrum` |
| `c1`, `c2`, `d`, Jury quantities (8.2) | `tmul`, `chain`, `jury` |
| Equilibria and `J_H1` (10) | `jets`, `all_positive`, `cover`, `equilibrium` |
| Order of the parameters, `J_edge`, `J_b`, `J = 8`, final conclusions, output rounding | `verify` |
| Certificate format (11) | `record`, `number`, `ints`, `unblob`, `decode_fold`, `decode_center_patches`, `decode_run` |

The steps done by hand, not by the program, are the arguments in this file: in particular the gluing of the arcs, Liouville's formula, the
identity in 8.1 with the kernel argument, the root count in 8.2, the formula for `J''` in 7.3, the open-closed argument in 7.1, and the crossing in 10.

## 14. Margins of the run

| Quantity | Value | Needed |
|---|---|---|
| Contraction ratio, fold system (383 equations) | at most 0.0572 | < 1 |
| Contraction ratio, worst of 97 patches | at most 0.998 | < 1 |
| Join ratio, worst of 92 joins, all components | at most 0.925 | < 1 |
| Transport ratio, worst of all transported orbits | at most 0.728 | < 1 |
| Window ratio (7.3) | at most 0.814 | < 1 |
| Position ratio of the joining orbit at `J_b` | at most 0.0282 | < 1 |
| `1 - c1 + c2 - d` in the `J`-patches | at least 0.1630 | > 0 |
| `1 + c1 + c2 + d` in all patches | at least 0.6475 | > 0 |
| `1 - d^2 - abs(c2 - c1 d)` in all patches | at least 0.9092 | > 0 |

The trial radii in the certificate were chosen close to the smallest admissible ones, which explains a contraction ratio near 1. This
is not a rounding risk: all comparisons are between integers, and the ratio compares a rigorous upper bound with the radius.

## 15. Provenance and audits

The verifier, the certificate and these notes were written with an AI coding agent (Claude Code). The certificate was generated with floating-point and
75-digit decimal computations that are not part of the proof. No line-by-line review by a human expert has been made so far.

* **First version** (pillar A only, interval of width `6.7e-17`). A second AI model (gpt-6.2-astra) audited it line by line. Its findings, one medium and eight low,
  were addressed. Its ball arithmetic, rate functions, jets and arrival formulas are sections 1 to 4 of `run.py`; the only
  change there is that `project` also returns the derivative of the arrival time.
* **This version** was audited by the same second model in full, with adversarial intent and with its own test programs. It reported one
  critical, one high, four medium and three low findings. The critical one was real: the derivative of the arrival time was multiplied
  by the last step length although it already was in ms, so the error bound of `T*` was too small by a factor of about 86. The auditor
  corrected this in a copy, together with the missing overflow check for `J` (high) and the window radius (medium), and found that all
  97 patches and all conclusions hold. `J_LPC` was not affected.
* **All nine findings are corrected in this file:** (1) the derivative of the arrival time, now also tested by `tau_y . f = -1` in the run; (2) the bound on the packed
  current; (3) the window now contains the radius `1e-8` exactly; (4) 42 decimals on stdout with a check of the printed width; (5) the uniqueness box at `J = 8` is
  that of one patch, stated in all its coordinates; (6) the Hurwitz cover extends to `u = -12`, that is to all `J > 0`; (7) exact comparison of ratios, all unknowns
  included in the transport ratio; (8) strict decoding and a dimension check in `tmul`; (9) exact values in the log, counts of accepted cells and decoded patches, and
  enforced thresholds.
* The enclosure of `T*` agrees in all digits with the one computed by the auditor for the corrected program. The corrected file as a whole has not been audited again.
* **Tests outside the proof.** The auditor compared the packed arithmetic, matrix products, rates and equilibrium polynomials with exact or separately written
  code on several thousand random cases. Sixteen altered certificates were rejected by the version that was audited, and ten malformed ones by this version,
  each with exit status 1 and empty stdout.

## 16. References

* A. L. Hodgkin, A. F. Huxley, A quantitative description of membrane current and its application to conduction and
  excitation in nerve, J. Physiol. 117 (1952) 500-544.
* C. Hendrick, Hopf bifurcations and bistability in the Hodgkin-Huxley equations at the 1952 parameters: computer-assisted
  proofs, preprint, doi:10.5281/zenodo.23096223 (cited as described in the problem file).
* J. Guckenheimer, R. A. Oliva, Chaos in the Hodgkin-Huxley model, SIAM J. Appl. Dyn. Syst. 1 (2002) 105-114,
  doi:10.1137/S1111111101394040.
* Yu. A. Kuznetsov, Elements of Applied Bifurcation Theory, Springer, chapters 3 to 5 (fold and Hopf bifurcations, fold of maps).
* D. Wilczak, P. Zgliczynski, C^r-Lohner algorithm, Schedae Informaticae 20 (2011) 9-42,
  arXiv:0704.0720 (derivatives of Poincare maps).
* J. B. van den Berg, J.-P. Lessard, E. Queirolo, Rigorous verification of Hopf bifurcations via desingularization and
  continuation, arXiv:2006.13373 (related continuation methods for periodic orbits).
