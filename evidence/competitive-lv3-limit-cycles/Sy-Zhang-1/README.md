# competitive-lv3-limit-cycles: weak foci of order 6 in Zeeman classes 26 and 28

Problem: https://lefttosolve.com/biology/p/competitive-lv3-limit-cycles

## Result

System: `x_i' = x_i * sum_j A_ij (1 - x_j)`, `A = [[a,b,c],[d,e,f],[g,h,i]]`, all entries positive, equilibrium at `1 = (1,1,1)`.

`run.py` proves that there is a matrix `A26` in Zeeman class 26 and a matrix `A28` in Zeeman class 28 at which the
equilibrium `1` is a **weak focus of order 6** whose six lower Lyapunov quantities (the real part of the Hopf
eigenvalues and the focal values `L_1..L_5`) are independent functions of the entries of `A`. By the Bautin argument
(section 5) every neighbourhood of `A26` (of `A28`) contains an open set of matrices of class 26 (class 28) with **six
hyperbolic limit cycles** in the open positive orthant; open sets contain rational matrices. The per-class values in
the problem statement are 5 for class 26 and 5 for class 28. Claimed quantity: `N = 6` (for each of the two classes).

This is the secondary target of the problem (classes 26, 28, 29), reached by the local route that the verification
note allows ("exact focal quantities at a weak focus of order m, plus a full-rank Jacobian of the lower focal values").
What is **not** claimed:

* The main target (10 cycles, class 27) is not addressed.
* No explicit rational matrix with six cycles is written down, and no periodic orbit is integrated. `A26` and `A28` are
  irrational (algebraic) matrices, each isolated in a box of radius `1e-30`; the rational matrices with six cycles
  exist because all conditions are open. The proof that they exist is the Bautin argument, not a computation.
* The weak foci are certified by an interval Newton (Krawczyk) test and by interval enclosures of sign conditions on
  the whole box, not by symbolic algebraic-number arithmetic. Both are exact statements; a reviewer who wants
  minimal polynomials will not find them here.
* I found no weak focus of order 7 in classes 26, 28 or 29, and none of order 4 or more in classes 30 or 31 (floating
  point searches, section 7).

## 1. The two matrices

Entries marked `*` are exact rationals chosen by me; the others are the centres of the certified boxes (radius `1e-30`
in each free entry); `c = A13` is determined by the Hopf condition.

`A26` (class 26, `L_6 = -1.129122773e-6`):

    a = 1 *                                   b = 2.38694695494096838488288488356390...   c = 0.65015378104646392675383266104048...
    d = 0.71775794032668710781302406685907... e = 1.85248818348306924948913537731693...   f = 6.46446 *
    g = 0.115757 *                            h = 0.18207550238366371596417437380060...   i = 0.45570571050523900266491906579257...

`A28` (class 28, `L_6 = +3.982978149e-2`):

    a = 1 *                                   b = 0.0103524 *                             c = 0.68825436700499522924323340090817...
    d = 1.26064681952870724156481705150168... e = 0.00951218133653070411952562231989...   f = 0.29209693727224799745045077652973...
    g = 0.620396 *                            h = 0.12633618631754144547044846261852...   i = 0.50789430824854526400114682070903...

The 50-digit centres are in `SPECS` inside `run.py`.

## 2. Hopf chart

The linearisation at `1` is `-A`, with characteristic polynomial `t^3 + tau t^2 + S t + D`, `tau = tr A`,
`S` = sum of the principal 2x2 minors, `D = det A`. The eigenvalues are `+-i omega` (`omega = sqrt(S)`) and `-tau`
exactly when `S * tau = D` and `S > 0`. This equation is affine in `c = A13`:

    c = (S0 * tau - D0) / (d h + (a + i) g),   S0 = ae + ai + ei - bd - fh,   D0 = a(ei - fh) - b(di - fg).

So `(a, b, d, e, f, g, h, i)` are coordinates on the Hopf hypersurface. For the real part `alpha` of the complex
eigenvalues, `d alpha / d c = (d h + (a + i) g) / (2 (S + tau^2)) > 0` on the hypersurface (differentiate the
characteristic polynomial at `t = i omega`): the eigenvalues cross the imaginary axis transversally in the direction `c`.

## 3. Focal values

Put `u = x - 1`, so `u' = -A u - u.(A u)` (componentwise product), and `u = T y` with `T = [q, conj(q), v]`, where
`q` and `v` are eigenvectors for `i omega` and `-tau` with first component 1. Then
`y_c' = lam_c y_c + sum_ab B_c,ab y_a y_b`, `B_c,ab = lam_b * sum_r Tinv_cr T_ra T_rb`. The centre manifold and the
normal form on it are computed together: `y = Y(z, zbar)` with `Y_1 = z + ...`, `Y_2 = conj-swap(Y_1)`, `Y_3 = O(2)`,
and `z' = i omega z + sum_k c_k z^(k+1) zbar^k`. Comparing coefficients of `z^j zbar^k` gives

    (i omega (j - k) - lam_c) Y_c[j][k] = [B(Y,Y)]_c[j][k] - sum_m ((j-m) c_m + (k-m) conj(c_m)) Y_c[j-m][k-m].

For `c = 1`, `j = k + 1` the left side is zero: `Y_1[k+1][k]` is set to 0 and the right side defines `c_k`. All other
divisors are nonzero (`i omega (j-k-1)` with `j - k != 1`, or `i omega (j-k) + tau`). In polar form
`r' = Re(c_1) r^3 + Re(c_2) r^5 + ...`, and `L_k = 2 Re(c_k)`. If `L_1 = ... = L_(m-1) = 0` and `L_m != 0` the
equilibrium is a weak focus of order `m`. Every `L_k` is a rational function of the entries of `A` and of `omega`.
The factor 2 is the normalisation of Wang, Shao and Dai (arXiv:2611.29524); `run.py` reproduces their published
`L_5` at their class 26 and class 28 weak foci of order 5 before it does anything else.

## 4. What run.py checks for each box

Unknowns: 5 entries of `A` (`b, d, e, h, i` for class 26; `d, e, f, h, i` for class 28); two entries and `a = 1` are
frozen rationals; `c` is given by the Hopf chart. `X` is the box centre +- `1e-30` in the 5 unknowns.

1. **Existence and uniqueness (Krawczyk).** `F = (L_1, .., L_5)`. The program encloses `F` at the centre `x0` and the
   Jacobian `DF` on all of `X` (forward-mode derivatives carried through the whole recursion), takes `R` = exact
   rational inverse of the midpoint of `DF(X)`, and checks for every row `k`
   `q_k = sum_l |(I - R DF(X))_kl| < 1` and `|R F(x0)|_k + q_k * radius < radius`. Then `F` has exactly one zero in `X`
   and `DF` is invertible on `X`. Observed: `q < 4e-17` and `q < 2e-15`.
2. **Order exactly 6.** The enclosure of `L_6` on `X` has a definite sign (`-1.1291e-6` and `+3.98298e-2`, widths below
   `1e-16`).
3. **Positivity and Hopf chart.** All nine entries, `S` and `tau` are positive on `X`; `d alpha / d c > 0` on `X`.
4. **Zeeman class.** With row sums `r_i`, `alpha_ij = r_i a_ji / a_ii - r_j` (species `j` cannot invade the axial
   equilibrium `R_i` iff `alpha_ij > 0`); the planar equilibrium `Q_k` (`x_k = 0`) exists iff the two `alpha` of its edge
   have the same sign, and `beta_k = (A Q_k)_k - r_k` (species `k` cannot invade `Q_k` iff `beta_k > 0`). A class is a sign
   pattern of `(alpha_12, alpha_21, alpha_23, alpha_32, alpha_31, alpha_13; beta_3, beta_1, beta_2)` up to a relabelling:

       class 26: (+, +, -, -, -, +;  +, -, no Q_2)        class 28: (+, +, -, +, -, +;  +, no Q_1, no Q_2)

   (class 26: on the carrying simplex `R_1` attracts, `R_3` repels, and `R_2`, `Q_3`, `Q_1` are saddles; class 28: `R_1`
   attracts, and `R_2`, `R_3`, `Q_3` are saddles). The program checks every sign, and the positivity of the
   coordinates of each planar equilibrium, on the whole box. The patterns for 28 are the inequalities printed by Hu, Lu
   and Luo (arXiv:2301.06809); the pattern for 26 is my reading of Zeeman's phase portrait. As a guard against a wrong
   pattern, `run.py` requires that the same code puts the published class 26 and class 28 matrices of Wang, Shao and
   Dai in their classes. Smallest margins relative to the row sums: `0.178` (class 26) and `9.2e-4` (class 28; the
   class 28 point has `b` and `e` near `0.01` and sits in a thin part of the class, which the box of radius `1e-30`
   does not notice).

## 5. From the weak focus to six limit cycles (Bautin argument)

Let `p*` be the certified matrix and let `p` range over matrices near it (`a = 1` and the two frozen entries may stay
fixed: six parameters `c` and the five unknowns). For `p` near `p*` the equilibrium `1` has a two-dimensional centre
manifold of any finite smoothness depending smoothly on `p`, attracting because the third eigenvalue is `-tau < 0`, and
on it the system has the normal form

    r' = r (alpha(p) + l_1(p) r^2 + ... + l_5(p) r^10 + l_6(p) r^12 + O(r^14)),    theta' = omega(p) + O(r^2),

with smooth coefficients, `l_k = L_k / 2` on the Hopf hypersurface `{alpha = 0}`. At `p*`: `alpha = l_1 = .. = l_5 = 0`,
`l_6 != 0`. The map `p -> (alpha, l_1, .., l_5)` has rank 6 at `p*`: `d alpha / d c != 0` (step 3), so `{alpha = 0}` is a
smooth hypersurface with coordinates the five unknowns, and the restriction of `(l_1..l_5)` to it has an invertible
Jacobian (step 1); the rank of the full map is 1 plus the rank of that restriction, whatever smooth extension of the
`l_k` off the hypersurface the normal form gives. By the implicit function theorem `(alpha, l_1, .., l_5)` can
therefore take any small values. Choose them with alternating signs, `l_5 l_6 < 0`, `l_4 l_5 < 0`, ..., `alpha l_1 < 0`,
and `|alpha| << |l_1| << ... << |l_5| << |l_6|`: the displacement of the return map on a section of the centre manifold
then has six simple positive zeros (one new zero at each step, at a smaller scale, the previous ones persisting
because they are simple). These are six periodic orbits on the centre manifold, hyperbolic in the full system (simple
zero on the manifold, contraction `exp(-tau T)` transversally), as close to `1` as wished, hence in the open positive
orthant. Positivity of `A` and the class are open conditions (strict inequalities checked on the box), and simple
zeros persist, so the six cycles exist on an open set of matrices of the same class, which contains rational
matrices. A weak focus of order `m` with this rank condition gives `m` cycles; this is the argument behind the
per-class values 5, 5, 6 in the problem statement (weak foci of orders 5, 5, 6).

## 6. Arithmetic and error control

* Real numbers are intervals `[lo, hi] * 2^-400` with Python integers `lo <= hi`. Sums are exact; products, quotients
  and square roots round outward with integer floor operations (`isqrt` for the square root). A division by an
  interval containing 0, or a square root of an interval not certainly positive, raises an exception and the box fails.
* Complex numbers are pairs of intervals. A jet is a value and a gradient with respect to the 5 unknowns, with the
  rules of differentiation applied to intervals; evaluated on the box it encloses the function and its partial
  derivatives on the whole box (first-order automatic differentiation in interval arithmetic).
* Decimal inputs are converted to exact fractions. No floating-point number takes part in a proof step; floats are
  used only to print diagnostics. The matrix `R` of the Krawczyk test is an exact rational matrix, and the test is
  valid for any `R`.
* Nothing is truncated: the focal values are finite rational expressions in the entries and `omega`.

## 7. How the points were found, and what was not found (not part of the proof)

Double, extended and quadruple precision versions of the same recursion; random walks on the manifolds
`{L_1 = .. = L_k = 0}` inside a class (tangent step, Newton projection); sign changes of the next focal value. Class 26:
on the order-5 manifold through the published point `L_5` changes sign inside the class. Class 28: found on the
order-6 surface through an order-8 branch point of class 27, which leaves class 27 into classes 26, 28 and 29. Then
Newton in 70-digit arithmetic. Negative results (floating point, tens of thousands of manifold points each): `L_6`
keeps one sign on the order-6 surfaces in classes 26, 28 and 29 wherever I walked, except across the centre variety
"equal row sums", where every focal value vanishes; classes 30 and 31 were never reached from higher-order surfaces,
and `L_3` kept its sign on the class 30 surface through the published order-3 point. Least-squares searches from 300
random starts per class, with a penalty that keeps the class, found no order 7 in class 29 and no order 4 in class 30
or 31.

## 8. Output and run time

`run.py` needs only the Python 3 standard library, uses no network and no files, and takes about 3 seconds on one
core. It prints the two engine checks, the diagnostics of both boxes, and last the line `{"interval": ["6", "6"]}`.
The number is printed as 6 only if both engine checks and all tests of both boxes pass; otherwise it is 0.

## References

* Wang, Shao, Dai, arXiv:2611.29524v2 (weak foci of orders 5 to 8, per-class values, ancillary data).
* Li, Tian, Yu, arXiv:2611.41209 (order-8 weak focus in class 27, centre conditions).
* Hu, Lu, Luo, arXiv:2301.06809 (classes 28, 30, 31).
* M. L. Zeeman, Hopf bifurcations in competitive three-dimensional Lotka-Volterra systems, Dynam. Stability Systems 8
  (1993) 189-217 (the 33 classes).
