# Certified enclosure of the uniform K=1 NK growth constant lambda_1

**Problem.** `nk-model-uniform-local-maxima-growth-constant`, warm-up target: certify a
rational interval of width at most 1e-12 enclosing the largest eigenvalue `lambda_1` of the
compact symmetric integral operator on L^2[0,1]

    (T g)(x) = int_0^1 F2(x+y) g(y) dy,
    F2(s) = s^2/2            for 0 <= s <= 1,
    F2(s) = 1 - (2-s)^2/2    for 1 <= s <= 2   (CDF of the sum of two U[0,1]),

the uniform K=1 constant of Durrett-Limic (the expected number of local fitness peaks of
Kauffman's NK model with adjacent neighbourhoods grows like `(2*lambda_1)^(N+o(N))`).

**Result.** The program prints, as its last stdout line, the exact rational endpoints

    run output:  [0.571667752904989353575424463747542354976477828...,
                  0.571667752904989353575424464151320812471457466...]

of certified width **4.04e-28**, which is about 1.4e7 times narrower than the 1e-12 the
problem asks for. `claim.json` states the same enclosure padded by 1e-30 on each side
(width 4.06e-28), so the program's output always lies strictly inside the claim. The value
agrees with the numerical estimate 0.5716677529 quoted in the problem statement and lies far
inside the published rigorous bounds [0.571455, 0.609273] of Durrett-Limic.

## Method (certified computer-assisted proof, exact rational arithmetic)

1. **T maps polynomials to polynomials, exactly.**  For a polynomial `p`,
   `(T p)''' (x) = -2 p(1-x)` (the third derivative of F2 is a point mass at 1), and the
   three initial values at x=0 are the rational integrals
   `(Tp)(0) = int y^2/2 p(y) dy`, `(Tp)'(0) = int y p(y) dy`, `(Tp)''(0) = int p(y) dy`.
   So for any rational polynomial `p`, `T p` is computed in exact rational arithmetic
   (`fractions.Fraction`) with no quadrature error. The program asserts this on `p = 1`,
   where `T 1 = 1/6 + x/2 + x^2/2 - x^3/3`.

2. **An approximating polynomial `p`.**  In the shifted Legendre basis `P_i(2x-1)`
   (orthogonal on [0,1], `<P_i,P_i> = 1/(2i+1)`) the Galerkin matrix `A_ij = <P_i, T P_j>` is
   rational and exact; `B_ij = A_ij*sqrt((2i+1)(2j+1))` is its symmetric form in the
   orthonormal basis. With `N = 25` its top eigenpair is computed by `mpmath.eigsy` at 80
   digits. The eigenvector coefficients are rounded to multiples of 2^-150, giving a rational
   polynomial `p` of degree 25. The eigenfunction is analytic, so its Legendre coefficients
   decay super-exponentially and `p` approximates the Perron eigenfunction extremely well.
   The high-precision eigenvector is used only to *propose* `p`.

3. **Lower bound: the Rayleigh quotient, fixed and never moved.**  T is a symmetric compact
   operator, so for every `p != 0`, `lambda_1 >= R(p) = <p,Tp>/<p,p>`. The program evaluates
   `R(p)` in exact rational arithmetic and reports it as the lower endpoint. It also
   certifies that `p >= 0` on [0,1] through the Bernstein basis (every Bernstein coefficient
   of `p` is >= 0; the smallest is 0.358), which the upper-bound certificate below needs.

   The lower endpoint is `R(p)` itself and is never raised during bisection. A failed
   certificate at a trial point `mid` proves only `mid < sup(Tp/p)`, i.e. a statement about an
   *upper* bound on `lambda_1`; treating it as a lower bound would be unsound, so it is not
   done here.

4. **Upper bound: Collatz-Wielandt with an exact sign certificate.**  T is a positive
   operator because `F2(x+y) >= 0`. Hence, if `h > 0` on [0,1] and `(T h)(x) <= u*h(x)` for
   all `x in [0,1]`, then `lambda_1 <= u`. With `h = p`, the inequality `u*p - T*p >= 0` is a
   polynomial inequality on [0,1], certified exactly by expanding `u*p - T*p` in the Bernstein
   basis of its degree and checking that every Bernstein coefficient is a nonnegative
   rational.

5. **Bisection on the upper endpoint only.**  The search for the smallest certified
   supersolution runs on a separate bracket `[a, b]` with `a < sup(Tp/p) <= b`, starting from
   `[0, 1]`: a successful certificate moves `b` down, a failure moves `a` up, and the reported
   upper endpoint is `b`. The loop stops at width 1e-27 or after 400 steps; it reaches width
   4.04e-28 after 90 steps. The certified width is asserted to be at most 1e-12 before the
   endpoints are printed.

## Error analysis (why the interval is rigorous)

* The lower endpoint is `R(p)`, computed in exact rational arithmetic and never modified.
  `R(p) <= lambda_1` holds for every test function `p` by the Rayleigh-Ritz variational
  principle for a self-adjoint operator; no numerical approximation enters the inequality.
* The upper endpoint is certified by the exact Bernstein-coefficient sign test on
  `u*p - T*p` together with the exact positivity certificate of `p`; Collatz-Wielandt then
  gives `lambda_1 <= u`.
* The only high-precision step (the mpmath eigenvector) is used merely to *propose* the
  rational polynomial `p`. The reported interval does not depend on its accuracy: both
  endpoints are re-checked exactly using `fractions.Fraction` (integers only), so no rounding
  error occurs anywhere in the certificate.

## Checks run

* `T_apply` reproduces `T 1 = 1/6 + x/2 + x^2/2 - x^3/3` exactly (asserted in the program).
* `p > 0` on [0,1] is certified exactly; the smallest Bernstein coefficient is 0.3580.
* The final upper endpoint satisfies `hi*p - T*p >= 0` on [0,1] exactly; the smallest
  Bernstein coefficient of that polynomial is 1.45e-28. The same sign test is repeated as a
  final assertion on the printed pair.
* A float Nystrom discretisation of T with m = 400 Gauss-Legendre nodes gives
  0.571667752904, consistent with the enclosure (a sanity check, not part of the
  certificate).

## Files and run

* `run.py`: standard library + `mpmath` only, deterministic, runs in about 0.35 s and prints
  the interval as its last stdout line: `{"interval": ["lo", "hi"]}` (exact rational strings,
  never JSON numbers).
* `claim.json`: the claimed interval, i.e. the same endpoints padded by 1e-30 on each side;
  its width is 4.06e-28, far below the required 1e-12, and the run's output lies strictly
  inside it.

This contribution certifies only the uniform K=1 warm-up constant `lambda_1`. It does not
address the main targets (the K=2 uniform constant and the Gaussian K=1 constant).
