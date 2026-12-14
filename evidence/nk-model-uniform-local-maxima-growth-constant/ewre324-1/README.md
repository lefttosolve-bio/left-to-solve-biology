# Certified interval for the uniform K=1 growth constant lambda_1 (NK model, adjacent neighbourhoods)

**Task** (warm-up for `nk-model-uniform-local-maxima-growth-constant`): certified rational
interval of width <= 1e-12 for the principal eigenvalue lambda_1 of the Durrett--Limic
operator

    (T g)(x) = integral_0^1 F_2(x + y) g(y) dy,   x in [0,1],

where F_2(s) = s^2/2 on [0,1] and F_2(s) = 1 - (2-s)^2/2 on [1,2] is the CDF of a sum of
two Uniform(0,1) variables. lambda_1 governs the exponential growth rate of the expected
number of local fitness maxima in the uniform K=1 NK landscape with adjacent
neighborhoods: E[#peaks] = (2 lambda_1)^N * exp(o(N)).

**Result.** lambda_1 in [l, u] with u - l = 9e-13 <= 1e-12, where

  l = 0.571667752904989353575424463747542354976477828037022494490773
  u = 0.571667752905889353575424463747542354976477828037022494490774

i.e. lambda_1 = 0.5716677529049894 to 13 digits, consistent with the uncertified
estimate 0.5716677529 on the problem page and with the published rigorous bounds
0.571455 <= lambda_1 <= 0.609273 (Durrett & Limic, 2003). The endpoints printed by
run.py are exact decimals (exact rationals), truncated/rounded outward at the 6e-61
level so the printed interval always contains the exactly certified rational bracket
[Rayleigh, Rayleigh + 9e-13]; the check is in the program.

**Method (exact rational arithmetic only; no floating point is used or trusted).**

1. h is an explicit degree-35 polynomial with rational coefficients. It was produced by
   solving the eigenvalue problem numerically (the coefficients in H_COEFFS are the
   ~80-digit eigenvalue computation rounded to rationals). The certificate does NOT
   depend on that step: h is simply a fixed rational polynomial, and every check below
   is performed on h exactly.
2. T h is computed as an exact polynomial. With H_k(t) = integral_0^t y^k h(y) dy,

       Th(x) = (x^2/2) H_0(1-x) + x H_1(1-x) + (1/2) H_2(1-x)
             + (1 - (2-x)^2/2) (H_0(1) - H_0(1-x))
             + (2-x)          (H_1(1) - H_1(1-x))
             - (1/2)          (H_2(1) - H_2(1-x)).

   (Split the y-integral at the kink y = 1-x of F_2 and integrate by parts.)
3. Lower bound (Rayleigh): T is self-adjoint on L^2([0,1]) with a symmetric nonnegative
   kernel, so its largest eigenvalue satisfies lambda_1 >= l := <h,Th>/<h,h>, computed
   exactly.
4. Upper bound (Collatz--Wielandt): u := l + 9e-13. Since h >= 0 (proved exactly, see
   below) and Th <= u*h on [0,1] (q := u*h - Th is a nonnegative polynomial, proved
   exactly), iterating Th <= u h gives T^n h <= u^n h, hence the spectral radius
   lambda_1 <= u.
5. Both positivity statements are proved with Bernstein coefficients: for a polynomial
   p of degree n, on [a,b] with p(a+(b-a)t) = sum c_j t^j, the coefficients
   beta_i = sum_{j<=i} C(i,j)/C(n,j) c_j satisfy min p >= min beta_i and max p <= max
   beta_i. Here the root interval already has min beta ~ 0.358 for h and ~3.2e-13 for q,
   so no subdivision is needed (the code subdivides and recurses anyway if it ever is);
   if every leaf has min beta >= 0, p >= 0 on [0,1] is proved. All arithmetic is Python
   Fractions, i.e. exact rational arithmetic.

**Running it.** `python3 run.py` prints one JSON line {"interval": ["lo", "hi"]} with
exact rational (decimal) endpoints; it exits non-zero without printing if any certificate
fails. Pure Python standard library, no network, < 1 s on one core, a few MB of memory.
The printed interval equals the one in claim.json exactly (both are the outward-rounded decimals above).

**Scope and honesty.** This certifies only the warm-up: the uniform fitness, K=1 growth
constant. It says nothing about the K=2 uniform constant or the Gaussian K=1 constant,
which remain open. The certificate is self-contained and does not rely on any numerical
eigenvalue solver being correct; the floating-point eigen-solve was used only to
discover the candidate polynomial h.

**References.** R. Durrett, V. Limic, *Rigorous results for the NK model*, Ann. Probab.
31(4):1713-1753, 2003 (paper127.pdf, see Theorem and the Rayleigh-quotient lower bound
0.571455 in Section 4), and the problem page:
https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant
