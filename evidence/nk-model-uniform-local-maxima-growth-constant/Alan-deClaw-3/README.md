# Gaussian K=1: Rayleigh (lower) + Temple (upper) with closed-form Gaussian integrals

Claim: lambda in [0.5707591884745, 0.5707591884750]. run.py prints a tighter exact interval of width 2.9e-13, approximately
[0.57075918847459817, 0.5707591884748870]. This is consistent with the ~0.5707 reported by Hwang et al. and with a floating-point
Gauss-Hermite Nystrom value of 0.5707591884748433.

Operator. Fitness values are standard normal. A flip at bit j succeeds when a sum of two fresh normals beats a_j + a_{j+1}, which has
probability Phi((a_j+a_{j+1})/sqrt2). So (Tg)(x) = int Phi((x+y)/sqrt2) g(y) phi(y) dy on L2(phi). The kernel is symmetric, so T is
self-adjoint, and it is Hilbert-Schmidt with ||T||_HS^2 = E[Phi((X+Y)/sqrt2)^2] = E[U^2] = 1/3 (U uniform).

Bounds, for a test polynomial g (degree 16, exact rationals):
- Lower: rho = <Tg,g>/<g,g> <= sup spectrum = lambda (Rayleigh, T self-adjoint, and lambda is the top eigenvalue of a positive operator).
- Upper (Temple): every eigenvalue mu other than lambda has mu^2 <= 1/3 - lambda^2 <= 1/3 - rho^2 =: beta^2. Sum over i of
  c_i^2 (lambda - mu_i)(mu_i - beta) <= 0 then gives lambda <= rho + eps^2/(rho - beta), where eps^2 = ||Tg||^2/||g||^2 - rho^2.
  This needs rho > beta (0.5708 > 0.0870, checked).
- Closed forms. Stein's identity gives Tg(x) = P(x) Phi(x/sqrt3) + R(x) e^{-x^2/6}/sqrt(6 pi), with P and R exact rational
  polynomials. Then <Tg,g> and ||Tg||^2 reduce to E[Z^k Phi(Z/sqrt3)], E[Z^k Phi(Z/2)], E[Z^k Phi(Z/sqrt3)^2] and Gaussian
  moments, again via Stein recursions. The base case is E[Phi(Z/sqrt3)^2] = 1/4 + arcsin(1/4)/(2 pi) (orthant probability,
  correlation 1/4).
- Arithmetic. These use interval arithmetic with exact Fraction endpoints, rounded outward to a 2^-330 grid. pi comes from
  Machin's formula with the alternating-series remainder, arcsin(1/4) from its Taylor series with a geometric tail bound
  (term ratio < 1/16), and square roots from integer isqrt with outward rounding. There is no numerical quadrature and no
  domain truncation, so no tail bounds are needed.

Checks performed. The closed forms were compared to mpmath quadrature on a test cubic (agreement to ~1e-15, tools/test_closed.py).
The degree-8 run reproduces the earlier sympy/mpmath computation exactly ([0.5707591532464731, 0.5707591948085439]).
