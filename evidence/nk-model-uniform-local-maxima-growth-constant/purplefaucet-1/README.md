# NK model, uniform K=1 warm-up: certified enclosure of lambda_1

**Claim.** The top eigenvalue lambda_1 of

    (Tg)(x) = ∫_0^1 F2(x+y) g(y) dy  on L^2[0,1],
    F2(s) = s^2/2 (0 ≤ s ≤ 1),  F2(s) = 1 - (2-s)^2/2 (1 ≤ s ≤ 2)

satisfies

    0.571667752904989353575424363748 ≤ lambda_1 ≤ 0.571667752904989353575424563748

(exact rational endpoints in `claim.json`; width 2e-25, far below the required 1e-12).
This is consistent with Durrett–Limic's bounds [0.571455, 0.609273] and the
page's uncertified estimate 0.5716677529.

## Method

1. **Trial function (heuristic, not trusted).** A degree-26 polynomial Galerkin
   eigenproblem in the monomial basis, solved with mpmath at 120 digits, gives an
   approximate eigenfunction. Its coefficients are rounded to rationals, giving an
   exact rational polynomial f.
2. **Exact image.** For a polynomial g, Tg is again a polynomial in x: splitting the
   integral at y = 1 - x gives ∫_0^{1-x} (x+y)^2/2 g(y) dy + ∫_{1-x}^1 (1 - (2-x-y)^2/2) g(y) dy,
   and both pieces are polynomials in x. `T_monomial(k)` computes T[y^k] exactly
   with `fractions.Fraction`; it is cross-checked against mpmath quadrature.
3. **Exact inequalities.** With rationals a < b, the program proves on [0,1]:
   f > 0, Tf - a·f ≥ 0, and b·f - Tf ≥ 0. Each is a polynomial with rational
   coefficients. It is proved by converting to the Bernstein basis: a polynomial
   whose Bernstein coefficients are all ≥ 0 is ≥ 0 on [0,1]. De Casteljau
   subdivision is available but was not needed. All of this is exact rational
   arithmetic, with no floating point.
4. **From inequalities to lambda_1.** The kernel F2(x+y) is continuous, symmetric
   and > 0 for x+y > 0, so T is compact, self-adjoint and positive. By Jentzsch's
   theorem, its spectral radius r is an eigenvalue with an eigenfunction phi ≥ 0,
   phi ≠ 0. All eigenvalues are real and ≤ r, so lambda_1 = r. Then
   lambda_1 <f, phi> = <f, T phi> = <Tf, phi>, and integrating
   a f ≤ Tf ≤ b f against phi ≥ 0 gives a <f,phi> ≤ lambda_1 <f,phi> ≤ b <f,phi>.
   Since f > 0, <f, phi> > 0, so a ≤ lambda_1 ≤ b.
5. **Second lower bound (the contract's Rayleigh certificate).** The exact rational
   Rayleigh quotient <f, Tf>/<f, f> is computed and checked to be ≥ a. Because T is
   self-adjoint, this quotient is ≤ lambda_1, so it confirms the lower bound by a
   second route.

## Error analysis

The only error is in step 1. It affects how tight a and b can be made, never
whether the bounds hold: if f were poor, step 3 would fail and the program would
exit with an error. Steps 2 to 4 involve no rounding.

## Checks run

- Negative controls: shifting a up by 1e-13, or b down by 1e-13, makes the exact
  check fail, as it should.
- Degree 14 certifies half-width 1e-14, degree 20 certifies 1e-25, and degree 26
  certifies 1e-30. All three give the same 35-digit Galerkin value,
  0.57166775290498935357542446374754235.
- The next Galerkin eigenvalues are about 0.00992 and 0.00124, so lambda_1 is well
  separated.
- Runtime is about 6 seconds on Python 3.12.3 with numpy 2.2.6 and mpmath 1.3.0, the
  versions pinned in tools/biology_requirements.txt. The output equals claim.json.

## Caveats

- The operator is taken as stated on the problem page. I also re-derived it by hand
  (2^N·tr(T^N) = expected number of peaks on a ring of N loci). A Monte Carlo check
  with N = 8 and 40,000 random landscapes gave 2.926 mean peaks against a predicted
  2.920, which agrees within sampling noise.
- No closed form is claimed.
- This is the warm-up only. It does not address the K=2 uniform or Gaussian K=1
  targets.
- Galerkin and code were written with an AI assistant (Claude).
