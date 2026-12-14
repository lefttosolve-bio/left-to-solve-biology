# Feliu–Helmer Conjecture 4.1 holds: network (30) never has more than three positive steady states

Problem: https://lefttosolve.com/biology/p/feliu-helmer-one-reversible-reaction-three-steady-states

**Theorem (claim `["3","3"]`).** For every `n >= 1`, all nonnegative integer vectors `a, b` with `a_i != b_i`, and all
positive rate constants `l1, l2, c_i, kappa_i`, network (30) has at most three positive steady states. Three is attained
(certified witness with `n = 3`, from our PR #286). So the maximum in Conjecture 4.1 is exactly 3.

(The hypothesis `a_i != b_i` loses nothing. By Remark 3.1 of Feliu–Helmer, a species with `a_i = b_i` has `x_i = kappa_i/c_i`
at every steady state and can be removed, leaving a network of the same type. In the reduction below such an index would
have `y_i = 1`.)

**Priority note.** After this submission was prepared we found that Tomás Correia had posted an independent proof of Conjecture 4.1 two days earlier: *At most three positive steady states in fully open mass-action networks with one reversible reaction*, Zenodo, 9 December 2026, https://doi.org/10.5281/zenodo.25021451. That proof uses a concavity/Rolle argument on the net reaction flux and has a Lean 4 verification. The proof below was found independently and takes a different route: convexity of each term `G_j/eps`, reduced through an exact identity to an integer-weight moment inequality (Lemma M). We submit it as an independent proof with its own certificate, and credit Correia's work as earlier.

The proof is elementary and complete. It uses no CAD and no case enumeration. `run.py` re-checks every algebraic identity in
it with exact rational arithmetic, stress-tests every inequality on random and adversarial rational data, and re-certifies
the three-steady-state witness. It builds on our PR #286 (the reduction and family (F)) and on PRs #182 and #259 (n = 2, and
the same-sign case).

## Notation and reduction (as in PR #286)

Put `d = b - a`, `P = {i : d_i > 0}`, `N = {i : d_i < 0}`. Every index lies in one of them. Put `alpha_i = d_i/kappa_i` and
`y_i = 1 + alpha_i R`. The steady-state equations force `x_i = (kappa_i + d_i R)/c_i = (kappa_i/c_i) y_i` with
`R = l1 x^a - l2 x^b`. So positive steady states correspond bijectively to the roots, in the open interval
`I = {R : all y_i > 0}` (which contains 0), of

    Phi(R) = L1 prod y^a - L2 prod y^b - R,    L1 = l1 prod (kappa/c)^a > 0,  L2 = l2 prod (kappa/c)^b > 0.

Dividing by `U := prod y^a > 0`, these are also the solutions of `H(R) := L2 prod y^d + R prod y^(-a) = L1`.

**Step 1 (one side).** For `R > 0`: `y_i > 1` on P and `0 < y_i < 1` on N, so `prod y^d > 1` (strictly, as `n >= 1`). A root
then needs `L1/L2 > prod y^d > 1`. Likewise roots with `R < 0` need `L1 < L2`. If `L1 = L2`, the only root is `R = 0`, giving
one steady state. Swapping the two sides of the reaction (`a <-> b`, `l1 <-> l2`) gives the same network and maps `R -> -R`.
So assume `L1 > L2`; then every root lies in `(0, R+)`, `R+ = sup I` (possibly `+inf`).

Write `v_i = 1 - 1/y_i = alpha_i R / y_i`. On `(0, R+)`: `v_i in (0,1)` for `i in P` and `v_i < 0` for `i in N`.

**Step 2 (derivative).** With `theta = R d/dR` and `theta log y_i = v_i`, differentiating gives

    g := U H' = L2 Z - eps,    Z = sum_j gamma_j G_j,    gamma_j = d_j alpha_j = d_j^2/kappa_j > 0,    G_j = prod_i y_i^(b_i - [i=j]),
    eps := sum_i a_i v_i - 1.

The function `-eps = 1 - sum a_i + sum a_i/y_i` is convex in R, since `(1/y_i)'' = 2 alpha_i^2/y_i^3 > 0`. It equals 1 at R = 0.
So `J = {R in (0,R+) : eps > 0}` is an open interval, possibly empty, and if nonempty its left end `R0` is interior to
`(0, R+)` with `eps(R0) = 0`. Off J, `g >= L2 Z > 0`. If J is empty, H is increasing on `(0,R+)` and there is at most one
root. On J, `H' = 0` iff `F(R) := Z/eps = 1/L2`.

**Step 3 (Rolle).** Suppose every `G_j/eps` is convex on J. Then F is convex on J. F is a rational function, and
`Z >= min Z > 0` near `R0` while `eps -> 0+`, so `F -> +inf` at `R0`; in particular F is not constant on any subinterval.
If a convex function takes the value `1/L2` at three points `r1 < r2 < r3`, it equals `1/L2` on `[r1, r3]`, hence everywhere
on J by analyticity, a contradiction. So H' has at most two zeros in `(0, R+)`, H is monotone on at most three pieces, and
`H = L1` has at most three distinct solutions. **It remains to prove that every `G_j/eps` is convex on J.**

## Step 4: the convexity identity

Fix j and write `G = prod y^beta` with `beta = b - e_j` (so `beta_j = -1` is allowed). Let `tau_k = sum a_i v_i^k`,
`mu_k = sum beta_i v_i^k`, `sigma = tau_1 - tau_2` and `w = tau_2 - tau_3`, so that `eps = tau_1 - 1`. Then on J

    R^2 (G/eps)'' = (G/eps^3) Delta,    Delta := (eps mu_1 - sigma)^2 + sigma^2 + 2 eps w - eps^2 mu_2.      (*)

*Proof.* Since `theta v = v(1-v)`, we get `theta tau_k = k(tau_k - tau_{k+1})` and `theta mu_1 = mu_1 - mu_2`. Hence
`theta eps = sigma`, `theta sigma = sigma - 2w`, and `theta log G = mu_1`. With `F_j = G/eps` and
`h = theta log F_j = mu_1 - sigma/eps`, we get `R^2 F_j'' = theta^2 F_j - theta F_j = F_j (h^2 + theta h - h)`, and

    h^2 + theta h - h = (mu_1 - sigma/eps)^2 - mu_2 + 2w/eps + sigma^2/eps^2 = Delta/eps^2.   QED

Since `G > 0` and `eps > 0` on J, **convexity of `G_j/eps` on J is equivalent to `Delta >= 0` there.**

## Step 5: from Delta to a moment inequality

Put `delta = beta - a = d - e_j`. Then `delta_i >= 0` is an integer on P, because `d_i >= 1`, and `delta_i <= -1` on N.
Let `D1 = sum delta_i v_i` and `D2 = sum delta_i v_i^2`. Since `eps tau_1 - sigma = X := eps^2 + tau_2 - 1`, exactly

    Delta = (X + eps D1)^2 + Y - eps^2 D2,     Y := sigma^2 + 2 eps w - eps^2 tau_2.

- On N: `delta_i v_i > 0` and `delta_i v_i^2 < 0`.
- On P: `0 <= delta_i v_i^2 <= delta_i v_i`. Because the `delta_i` are nonnegative integers,
  `sum_P delta_i v_i^2 <= sum_P delta_i^2 v_i^2 <= (sum_P delta_i v_i)^2`.
- Hence `D1 >= sum_P delta_i v_i >= 0` and `D2 <= min(D1, D1^2)`, using that `min(D, D^2)` is nondecreasing.

So `Delta >= f(D1)` with `f(D) = (X + eps D)^2 - eps^2 min(D, D^2) + Y`. On `[0,1]`, `min(D,D^2) = D^2` and f is affine with
slope `2 eps X`. On `[1, inf)`, f is a convex quadratic with vertex `1/2 - X/eps`. f is continuous at 1. Hence

    min_{D >= 0} f =  X^2 + Y                  if X >= 0,
                      X^2 + 2 eps X + Y        if -eps/2 < X < 0,
                      Y + eps X - eps^2/4      if X <= -eps/2.

So it suffices to prove that these three quantities are `>= 0`. This is **Lemma M**. It involves only integer weights
`a_i >= 0` and points `v_i <= 1` with `tau_1 = 1 + eps > 1`.

## Step 6: Lemma M

Write `t = 1 - tau_2`, so that `X = eps^2 - t` and `sigma = eps + t`, and note `w = sum a_i v_i^2 (1 - v_i) >= 0`. Expanding:

    (i)   X^2 + Y             = 2t^2 + 2 eps t - eps^2 t + eps^4 + 2 eps w
    (ii)  X^2 + 2 eps X + Y   = 2t^2 - eps^2 t + eps^4 + 2 eps^3 + 2 eps w
    (iii) Y + eps X - eps^2/4 = t^2 + eps t + eps^2 t + eps^3 - eps^2/4 + 2 eps w

**(ii)** As a quadratic in t, `2t^2 - eps^2 t + eps^4 + 2 eps^3` has discriminant `-7 eps^4 - 16 eps^3 < 0`, and `w >= 0`.

**(iii)** `X <= -eps/2` means `t >= eps^2 + eps/2 > 0`. So `t^2 >= eps^2/4`, and every other term is `>= 0`.

**(i) with t >= 0.** Rewrite (i) as `2t^2 + 2 eps t + eps^2 X + 2 eps w`; in case (i), `X >= 0`.

**(i) with t < 0.** Here `X > 0`, so the three cases are exhaustive. Put `p = tau_2 - 1 > 0`; the quantity is
`Q = 2p^2 - 2 eps p + eps^2 p + eps^4 + 2 eps w`. If `p >= 1`, then `eps^2 p + p^2 >= 2 eps p^(3/2) >= 2 eps p` by AM–GM, so
`Q > 0`. If `0 < p < 1`, use the following bound.

*Integrality bound.* `tau_3 <= Psi(tau_2)`, where `Psi(q) = floor(q) + frac(q)^(3/2)`.

*Proof.*
- Split each weight `a_i` on a point `v_i > 0` into `a_i` unit atoms, and put `x = v^2 in (0,1]` for each atom.
- Points with `v_i <= 0` only lower `tau_3`, so `tau_3 <= sum x^(3/2)`, where `q' := sum x <= tau_2`.
- `sum x^(3/2)` is convex. On the polytope `{x in [0,1]^m : sum x = q'}` (with `m >= q'` atoms), its maximum is at a vertex.
  A vertex has `floor(q')` coordinates equal to 1 and one equal to `frac(q')`, which gives `Psi(q')`.
- `Psi` is nondecreasing, so `Psi(q') <= Psi(tau_2)`. QED

This is the only use of integrality, and it is necessary. With real weights `a = (1.1275, 1000)` and
`v = (0.999999, 1.725e-4)`, (i) fails.

With `tau_2 = 1 + p`, the bound gives `w = tau_2 - tau_3 >= p - p^(3/2)`, so
`Q >= 2p^2 + eps^2 p + eps^4 - 2 eps p^(3/2) = p (sqrt(p) - eps)^2 + p^2 + eps^4 > 0`.

This proves Lemma M, so `Delta >= 0` on J. Every `G_j/eps` is therefore convex on J, and Steps 1–3 give at most three
positive steady states. ∎

**Remarks.**
- Lemma M has two independent proofs. The second replaces the integrality bound with a peeling argument: remove one unit
  atom at the largest point, whose square is at most the rest of `tau_2`.
- The bound is sharp: one atom at `v = 1` plus small mass, with `eps -> 0`, gives `X^2 + Y -> 0`.

## Independent checks

An independent referee re-derived every step, by hand and with sympy. Using symbolic `alpha` and `L2`, it checked
`U H' = L2 Z - eps`, identity (*) and the Step 5 decomposition for 16 cases with `n <= 3`, including `b_j = 0` with `j in N`
and `a_i = 0`. It then tested the theorem directly on the original system:

- exact Sturm counts for 27,003 random rational instances (`n <= 4`, entries `<= 6`, rates spread over up to 8 decades):
  every count was 1 or 3;
- sign changes of `H'` on 581,412 cases: never more than 2;
- multistart Newton on 258 instances: never more than 3 solutions.

No error was found.

## What run.py checks (exact `Fraction` arithmetic, stdlib only, about 6 s)

1. **Reduction.** `U H' = L2 Z - eps` holds exactly at random rational points of I. Random instances have `n <= 6` and entries
   `<= 6`.
2. **Identity (*).** For every j, exact `R^2 (G/eps)''` (product and quotient rules) equals `(G/eps^3) Delta`, with eps of
   both signs.
3. **Step 5.** On random admissible data, it checks the decomposition of Delta, the bounds `D1 >= 0` and
   `D2 <= min(D1, D1^2)`, `Delta >= f(D1) >= min f >= 0`, and the closed-form minimum against an exact grid of D.
4. **Lemma M.**
   - Expansions (i)–(iii) as exact identities.
   - The integrality bound and (i)–(iii) on random and adversarial integer-weight configurations: points near 1, dust,
     negative points, `eps` down to `1e-6`.
   - The real-weight counterexample, to show that integrality is needed.
5. **End to end.**
   - `Delta >= 0` at sampled points of J for random mixed networks (`n <= 6`, entries `<= 8`).
   - An exact Sturm sweep of random mixed instances with `L1 = H(R0)`, which never gives more than 3.
6. **Witness for 3** (from PR #286): `a=(0,0,3)`, `b=(1,2,2)`, `c=(1,1,1)`, `kappa=(87/2, 67/2, 82/2521)`,
   `l1=1105522606509/235904728588`, `l2=83535916504/656109537832983`.
   - Exactly three roots in I, isolated by exact Sturm into disjoint rational boxes.
   - Mapped to disjoint positive x-boxes, with residuals checked.

The proof itself is the argument above. `run.py` checks every computation in it for consistency; it does not replace
reading the argument. A Lean formalisation (the route the problem names for a full proof) is a natural follow-up.
