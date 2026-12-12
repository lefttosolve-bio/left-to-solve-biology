# Uniform K=1 (Hwang k=2) adjacent-neighbourhood NK growth constant: exact determination

**Result.** Let `T` be the Durrett–Limic operator of the uniform `K=1` adjacent-neighbourhood
NK model,

    (T g)(x) = ∫_0^1 F_2(x+y) g(y) dy ,   F_2(s) = s^2/2 (0<=s<=1), 1-(2-s)^2/2 (1<=s<=2),

on `L^2[0,1]`, and let `lambda_1` be its largest eigenvalue, i.e. the exponential growth
constant of the expected number of local fitness maxima (`lim_N (1/N) log P(0^N is a local
maximum) = log lambda_1`, Durrett–Limic 2003).  This submission exhibits the explicit 6x6
determinant `det M(lambda)` of exponential terms predicted by the problem statement, shows
that `lambda_1` is a zero of it, and certifies in exact rational interval arithmetic that
**every zero of `det M` in Durrett–Limic's rigorous interval `[0.571455, 0.609273]` lies in
the printed interval**

    [0.5716677529045893507817614590749144554138,
     0.5716677529054893507817614590749144554138]        (width 9e-13 <= 1e-12).

Since `lambda_1` is a zero of `det M` and `0.571455 <= lambda_1 <= 0.609273` (Durrett–Limic's
published rigorous bounds, quoted in the problem statement), `lambda_1` lies in that interval.
The zero is numerically simple (slope of `det M` there about 0.107) and its value is

    lambda_1 = 0.5716677529049893... ,

so `lambda_1` is determined in closed form: it is the zero of the explicit transcendental
equation `det M(lambda) = 0` in `[0.571455, 0.609273]`.  The value agrees with the
independently certified interval of PR #127 (a different method) and with the floating-point
estimate 0.5716677529 quoted on the problem page.  The claim is exactly the printed interval.

## The determinant (derivation, symbolic part)

1. `lambda g = Tg`.  Since `F_2` is C^1 with piecewise constant `F_2''`, differentiating
   once and twice gives, for x in [0,1],

       lambda g'(x) = ∫ F_2'(x+y) g(y) dy,
       lambda g''(x) = ∫_0^{1-x} g - ∫_{1-x}^1 g,

   and, as `F_2''' = -2 delta(·-1)`,

       lambda g'''(x) = -2 g(1-x).                                   (A)

   Applying (A) three more times yields

       g^(6)(x) = -(4/lambda^2) g(x).                                (B)

2. Solutions of (B) are `g(x) = Σ_k c_k exp(omega_k x)` with `omega_k^6 = -4/lambda^2`.
   Let `alpha = (4/lambda^2)^{1/6}` (> 0) and `c = alpha sqrt(3)/2`.  The six roots come
   in three conjugate pairs, giving the real basis

       u1 = e^{cx} cos(alpha x/2),   u2 = e^{cx} sin(alpha x/2),
       u3 = cos(alpha x),            u4 = sin(alpha x),
       u5 = e^{-cx} cos(alpha x/2),  u6 = e^{-cx} sin(alpha x/2).

   (Every eigenfunction is real up to a complex phase, so it lies in this six-dimensional
   space.)

3. The eigen-equation and its first two x-derivatives, evaluated at `x = 0` and `x = 1`,
   give six linear conditions on `(c_1,...,c_6)`; with `J_m = ∫_0^1 y^m g(y) dy` they are

       lambda g(0)   = ∫ y^2/2 g = J_2/2,
       lambda g'(0)  = J_1,
       lambda g''(0) = J_0,
       lambda g(1)   = ∫ (1-(1-y)^2/2) g = J_0/2 + J_1 - J_2/2,
       lambda g'(1)  = ∫ (1-y) g = J_0 - J_1,
       lambda g''(1) = -J_0.

   (Uses `F_2(x+y)` and its x-derivatives at x = 0 and x = 1, which are the explicit
   polynomials above.)  A nonzero eigenfunction therefore forces `det M(lambda) = 0`,
   where `M(lambda)` is the 6x6 matrix of these six conditions in the basis u1..u6.

4. `run.py` evaluates `M(lambda)` and its determinant with rigorous interval arithmetic:
   `alpha` and `sqrt(3)` by integer roots, `exp`, `cos`, `sin` by Taylor series with
   explicit remainder bounds (arguments lie in [0, 1.52] ⊂ [0, pi/2]), the integrals
   `∫ y^m e^{(s+i beta)y} dy` by the exact recursion
   `I_0 = (e^w-1)/w`, `I_m = (e^w - m I_{m-1})/w`, and the determinant by Gaussian
   elimination plus, independently at the two endpoints, a full 720-term Leibniz
   expansion.  All enclosures use outward rounding on integers scaled by 10^40.

## The certificate (what run.py proves, in exact arithmetic)

* `det M(0.571455) < 0` and `det M(0.609273) > 0` (interval signs).
* `det M` changes sign across the printed interval `[lo, hi]`, so it has a real zero there.
* `det M` has **no** zero in `[0.571455, 0.609273] \ [lo, hi]`: an adaptive interval cover
  splits that set into subintervals on which the interval enclosure of `det M` excludes 0;
  refinement continues near the root until the enclosure is sign-definite.  This is a
  finite, rigorous computation.

Since `0.571455 <= lambda_1 <= 0.609273` (Durrett–Limic's published rigorous bounds, quoted
in the problem statement) and `lambda_1` is a zero of `det M` by step 3, all zeros of `det M`
in that interval — `lambda_1` among them — lie in the printed enclosure.  (Simplicity of the
zero is *not* needed for the certificate; it is checked numerically only.)

## Why not simply "the largest root"?

The six conditions are necessary, not sufficient: certain zeros of the determinant are not
eigenvalues.  Numerically (Nyström discretisation, 400 Gauss points) the three largest
eigenvalues of `T` are 0.571667752904, 0.009920595460, 0.001236173035; `det M` has zeros at
0.5716677529, 0.0099205955, 0.0012361730, and also at 0.0019714952, which is not an
eigenvalue.  The identification of `lambda_1` therefore uses Durrett–Limic's published
rigorous bracket (and the independent interval of PR #127), not a "largest zero" claim; only
the necessity direction of step 3 is used by the proof.

## Validation performed

* The interval determinant was checked against an independent 100-digit `mpmath`
  evaluation of the same formulas at 25 rational points in [0.571455, 0.609273]: all true
  values lie inside the computed enclosures.
* The interval `exp`, `sin`, `cos`, 6th root and `sqrt(3)` routines were checked against
  120-digit `mpmath` values; every enclosure contains the true value.
* The determinant was also evaluated by the full Leibniz formula (720 terms, intervals) at
  the two endpoints; the signs agree with the Gaussian-elimination evaluation.
* Runtime of `run.py`: about 22 s on one core (pure Python standard library, no network,
  no floating point in the certification).

## Scope / honesty

This settles the **warm-up** of the problem (the uniform `K=1` constant), in the exact
closed-form sense the problem statement asks for.  The `K=2` uniform constant and the
Gaussian `K=1` constant are not addressed here.  Used: Durrett–Limic (Ann. Probab. 2003)
for the operator, the local-maximum limit and the rigorous bracket [0.571455, 0.609273];
PR #127 of `lefttosolve-bio/left-to-solve-biology` for the independent certified interval;
`tools/oma.sh` of the Left to Solve biology client.
