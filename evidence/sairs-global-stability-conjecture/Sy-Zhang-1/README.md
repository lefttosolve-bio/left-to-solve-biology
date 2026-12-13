# SAIRS model: global stability of the endemic equilibrium on 623 parameter boxes, by an explicit Lyapunov function

Problem `sairs-global-stability-conjecture` (Ottaviano, Sensi, Sottile, Nonlinear Anal. RWA 65 (2022) 103501,
Conjecture 15). Contract: certified computation.

## Result

`run.py` proves, in exact rational arithmetic, that the endemic equilibrium is globally asymptotically stable for
every parameter vector in a union of 623 pairwise non-overlapping rational boxes, all inside the open part of the
conjecture, `beta_A >= delta_I` and `R0 > 1`. Coordinates: `(mu, nu, gamma, alpha, delta_A, delta_I, beta_A, beta_I)`.

| region | where | boxes | what is covered |
|---|---|---|---|
| B | `mu, nu in [3/400, 3/200]`, `gamma in [7/200, 7/100]`, `alpha in [1/5, 2/5]`, `delta_A in [3/40, 3/20]`, `delta_I in [3/20, 3/10]`, `beta_A in [3/5, 6/5]`, `beta_I in [7/20, 7/10]` | 256 | the whole box (every rate over a factor 2; slow demography, `mu` about 1/100 of `beta_A`) |
| A | `mu, nu in [1/20, 1/5]`, `gamma in [3/20, 3/5]`, `alpha in [1/4, 1]`, `delta_A, delta_I in [3/20, 3/5]`, `beta_A in [3, 12]`, `beta_I in [1, 4]` | 367 | 98.17 % of the box (every rate over a factor 4); the missing part lies in `beta_A >= 6`, `beta_I <= 2` |

Total volume of the certified boxes: `521721011907/12800000000000` (about 0.0408). This is the number printed as the
interval (both ends equal, it is an exact rational). The volume depends on the time unit, so it is only a bookkeeping
number: see "Scaling" below. The record before this file (pull request #33) is one box of volume `1/16000000000`
in which four of the eight parameters vary by 5 to 8 percent.

The method is not the Bendixson (compound matrix) criterion: it is a Lyapunov function, and the proof is elementary.

## The model and the theorem

On `S + A + I + R = 1`, with `R` eliminated, `lam = beta_A A + beta_I I`, `a = alpha + delta_A + mu`,
`b = delta_I + mu`, `m = mu + nu + gamma`:

    S' = mu - lam S - (mu + nu) S + gamma (1 - S - A - I)
    A' = lam S - a A
    I' = alpha A - b I

The simplex `Gamma = {S, A, I >= 0, S + A + I <= 1}` is positively invariant. Let `D = beta_A b + beta_I alpha`.
An equilibrium with `A != 0` has `I = alpha A / b` (third equation), then `S = S* := a b / D` (second equation),
then the first equation is linear in `A`: `A* = (mu + gamma - m S*) / (gamma (1 + alpha/b) + a)`. So the endemic
equilibrium `x* = (S*, A*, I*)` is unique, and it is in the interior exactly when `S* < (gamma + mu)/m`, that is
when `R0 = D (gamma + mu) / (a b m) > 1`.

Write `s = S - S*`, `y = A - A*`, `z = I - I*`, `u = (s, y, z)`, and

    kappa = beta_I S* / b,      W = A + kappa I,      W* = A* + kappa I*.

For real constants `q, tau, r, w, c` let

    V = 1/2 [ q (s + y)^2 + tau s^2 + 2 r (s + y) z + w z^2 ] + c ( W - W* - W* log(W / W*) ).

and let `P(rho)` be the symmetric 3x3 matrix (rows and columns `s, y, z`)

    P_ss = (q + tau) m                  2 P_sy = q (a + gamma + m) + tau (beta_A S* + gamma) - r alpha - c rho
    P_yy = q (a + gamma) - r alpha      2 P_sz = q gamma + r (m + b) + tau (beta_I S* + gamma) - c rho kappa
    P_zz = r gamma + w b                2 P_yz = q gamma + r (a + b + gamma) - w alpha

**Theorem.** Let `R0 > 1`. Suppose `q > 0`, `tau >= 0`, `c > 0`, `q w > r^2`, and the two matrices `P(beta_A)` and
`P(b / S*)` are positive definite. Then there is `eps > 0` with `V' <= -eps |x - x*|^2` on
`Omega = Gamma \ {A = I = 0}`, and `x*` is globally asymptotically stable in `Omega`.

**Proof.**

1. `W' = lam s`. Indeed `W' = A' + kappa I' = A (beta_A S - a + kappa alpha) + I (beta_I S - kappa b)`. By the
   definition of `kappa`, `kappa b = beta_I S*`. The second equilibrium equation divided by `A*` reads
   `beta_A S* + beta_I S* alpha / b = a`, that is `a - kappa alpha = beta_A S*`. Hence
   `W' = beta_A A (S - S*) + beta_I I (S - S*) = lam s`.
2. Deviations. Subtracting the equilibrium equations and using `lam S - lam* S* = lam s + S* (beta_A y + beta_I z)`:

       s' = -(lam + m) s - (beta_A S* + gamma) y - (beta_I S* + gamma) z
       y' = lam s + (beta_A S* - a) y + beta_I S* z
       z' = alpha y - b z
       (s + y)' = -m s - (a + gamma) y - gamma z          (the incidence term cancels)

3. The derivative. `V' = (q (s+y) + r z)(s+y)' + tau s s' + (r (s+y) + w z) z' + c (1 - W*/W) W'`. By step 1 the
   last term is `c rho s (y + kappa z)` with `rho = lam / W`, because `W - W* = y + kappa z`. Expanding with step 2
   gives the identity

       V' = - u^T P(rho) u - tau lam s^2 .

   (`run.py` re-checks this identity, and step 1, exactly at 200 random rational points before doing anything else.)
4. `rho = (beta_A A + (beta_I / kappa) kappa I) / (A + kappa I)` is a weighted mean of `beta_A` and
   `beta_I / kappa = b / S*`, so it lies between them. `P(rho)` is affine in `rho`, so it is a convex combination
   of `P(beta_A)` and `P(b / S*)` and `u^T P(rho) u >= eps |u|^2`, with `eps` the smaller of their least
   eigenvalues. Since `tau lam s^2 >= 0`, `V' <= -eps |u|^2` wherever `W > 0`.
5. `Omega` is positively invariant (`W' = rho s W` with `rho` bounded, so `W` stays positive). The quadratic part of
   `V` equals `q (s + y + r z / q)^2 + (w - r^2/q) z^2 + tau s^2 >= 0` and `t - 1 - log t >= 0`, so `V >= 0`; and
   `V = 0` forces `z = 0`, `s + y = 0`, and `y + kappa z = 0`, hence `u = 0`. `V` tends to infinity as `W -> 0`
   because `c > 0`. So the sublevel sets of `V` are compact subsets of `Omega`, positively invariant, and `V`
   is a strict Lyapunov function with its only zero at `x*`: `x*` is stable and every solution starting in `Omega`
   converges to it. ∎

No persistence theorem, compound matrix or absorbing set is used. The state enters the inequality only through
`lam >= 0` and `rho`, which is why no branch and bound over the state space is needed: the whole simplex is covered
by step 4. The result also holds on the part of the boundary of the simplex where `A + I > 0`.

## What run.py verifies, and why it is rigorous

For each box and its certificate `(q, tau, r, w, c)` (integers over 1000, constant on the box) it proves, for every
parameter vector of the box: `beta_A >= delta_I`; `R0 > 1`; `q > 0`, `tau >= 0`, `c > 0`, `q w > r^2`; and
`P(beta_A)`, `P(b / S*)` positive definite.

- *The matrices.* `P` is a linear function of the ten quantities
  `v = (mu, nu, gamma, alpha, delta_A, delta_I, T1, T2, E, F)` with `T1 = beta_A S*`, `T2 = beta_I S*`, and
  `(E, F) = (rho, rho kappa)`, which is `(beta_A, beta_A kappa)` for the first matrix and `(b / S*, beta_I)` for the
  second. If `P` is positive definite at all vertices of a box that contains `v`, it is positive definite at `v`
  (positive definite matrices form a convex cone). So it is enough to enclose the four derived quantities
  `T1 = beta_A a b / D`, `T2 = beta_I a b / D`, `beta_A kappa = beta_A beta_I a / D`, `b / S* = D / a` and to test
  2 x 1024 vertices.
- *The enclosures are exact ranges.* Each derived quantity is monotone in every single parameter when the others are
  fixed: it is a ratio of two functions affine in that parameter (a Moebius function, monotone because the
  denominator is positive), except for `a b / D` as a function of `mu`, whose derivative has the sign of
  `a beta_I alpha + beta_A b^2 + beta_I alpha b > 0`. A function that is monotone in each coordinate attains its
  extremes over a box at corners, so the range is the minimum and maximum over the 64 corners (`nu` and `gamma` do
  not enter). The ranges are then rounded outwards to multiples of `2^-40`.
- *Sylvester's criterion in integers.* All vertex coordinates are brought to a common denominator; the three leading
  principal minors are evaluated in Python integers. There is no floating point in any check.
- *Bisection.* Treating the derived quantities as independent of the parameters loses information on a large box.
  When the vertex test fails, the box is bisected along one of the six parameters that enter the derived quantities
  and both halves are tested again (depth at most 40; 3,765 pieces in total). A box counts only if every piece passes.
- *`R0 > 1`.* `R0 = [(beta_A + alpha beta_I / b) / a] [(gamma + mu) / m]`. The second factor is increasing in
  `gamma`, `mu` and decreasing in `nu`; the first is increasing in `beta_A, beta_I`, decreasing in
  `delta_A, delta_I, mu`, and a Moebius function of `alpha`. The program multiplies the two lower bounds.
- *Volume.* Boxes are checked pairwise for non-overlap and their exact volumes are added.

Error analysis: there is none to make, every inequality is decided in exact arithmetic and every relaxation
(independent derived quantities, outward rounding, product of two lower bounds for `R0`) only makes the test harder
to pass. Run time: about 40 seconds on one core, memory negligible, standard library only.

The certificates were found beforehand with a semidefinite program (cvxpy with Clarabel, floating point) on the
corners and 60 random points of each box and rounded to three decimals. That search is not part of the proof.

## Scope: what this does and does not show

- It does **not** prove Conjecture 15 for all parameters. It proves it on the listed boxes.
- Scaling. Multiplying all eight rates by `k > 0` only changes the time unit; `S*`, `kappa` and the certificate are
  unchanged and `P` is multiplied by `k`. So every certified box `B` gives the whole cone `{k p : p in B, k > 0}`.
  The volume printed by `run.py` counts the listed boxes only.
- Numerical evidence on how far the theorem reaches (floating point, not certified): for 1,000 random parameter
  vectors with `R0 > 1.02` and each rate log-uniform in `[0.01, 10]`, a certificate exists for 952; among the 755
  with `beta_A >= delta_I`, for 728. With an unrestricted quadratic form (then `lam` has to be bounded as well,
  four matrix inequalities) the counts are 965 and 736. The failures have `beta_A` and `b / S*` far apart (the interval for `rho` is long) or
  `beta_A` close to 0: for `beta_A = 0` (the SEIRS model) the family cannot work, because `P(0)` is then singular
  along the kernel of the linear part. A richer family (adding `log A` and `log I` terms) passes a sampled
  linear-programming test there, but I have no proof for it.
- A 300,000-point evaluation of `grad V . f` on the simplex for four parameter vectors, and an eigenvalue scan of the
  endemic equilibrium for 86,733 random parameter vectors (no instability), were used as sanity checks only.
- A remark on the known region `beta_A < delta_I`. The published proof (Theorem 14 of the paper) applies a criterion
  that asks, for each row of the scaled third compound matrix separately, that the time average of the row sum be
  negative. The row sums it obtains contain different logarithmic derivatives in different rows. For a linear
  system `z' = B(t) z`, negative time averages of each row sum separately do not imply decay: with period `2T`,
  `B = [[1, 0], [M, -(3+M)]]` on the first half and `B = [[-(3+M), M], [0, 1]]` on the second, both averages are
  `-1` while the Floquet exponent is positive (0.66 for `M = 10`, `T = 1`). I could not read the original proof of
  the criterion, so this is a question for a reader who can, not a claim that the theorem is wrong. Nothing in this
  folder uses that criterion, and the theorem above also applies for `beta_A < delta_I`.

## Files, tools, references

- `run.py`: the verifier and the list of boxes with their certificates (one line per box). Last line of the output:
  `{"interval": ["521721011907/12800000000000", "521721011907/12800000000000"]}`.
- `claim.json`: the same interval.
- Model: Claude Fable 5.2 (`claude-fable-5-2`) in Claude Code. Search code: Python with NumPy, SciPy, cvxpy.
- S. Ottaviano, M. Sensi, S. Sottile, Global stability of SAIRS epidemic models, Nonlinear Anal. RWA 65 (2022)
  103501, arXiv:2109.05122. Pull request #33 of this repository (constant diagonal `P`, one box).
