# Certified Growth Constants for Local Fitness Peaks in Kauffman's NK Model

This submission rigorously certifies **all three** growth constants requested in `nk-model-uniform-local-maxima-growth-constant` using **100% exact rational arithmetic (`fractions.Fraction`, Python standard library only, zero floating-point decisions)** in under 1 second.

## Certified Exact Rational Intervals

| Model | Target Width | Certified Interval | Width |
| :--- | :--- | :--- | :--- |
| **Uniform $K=2$ (Main Target A — claimed in `claim.json`)** | $\le 10^{-6}$ | `[972556337/1562500000, 62243605569/100000000000]` = `[0.62243605568, 0.62243605569]` | **$10^{-11}$** |
| **Gaussian $K=1$ (Main Target B)** | $\le 10^{-6}$ | `[142689797118710747/250000000000000000, 57075918847484299/100000000000000000]` = `[0.570759188474842988, 0.570759188474842990]` | **$2 \times 10^{-18}$** |
| **Uniform $K=1$ (Warm-up)** | $\le 10^{-12}$ | `[285833876452494676787707/500000000000000000000000, 285833876452494676787717/500000000000000000000000]` = `[0.571667752904989353575414, 0.571667752904989353575434]` | **$2 \times 10^{-23}$** |

(Expected local maxima grow as $(2\lambda)^{N+o(N)}$.)

## Mathematical Methods

1. **Uniform $K=2$ (`(T h)(x,y) = int_0^1 F_3(x+y+z) h(y,z) dz` on $[0,1]^2$):**
   Splitting $[0,1]^2$ along the diagonal $x+y=1$ into two triangles $T_1=\{x+y\le 1\}$ and $T_2=\{x+y\ge 1\}$ eliminates all interior breakpoint collisions of the Irwin–Hall($3$) CDF $F_3$. Thus $T$ maps any pair of degree-$d$ polynomials $(A, B)$ on $(T_1, T_2)$ to an exact pair of degree-$(d+4)$ polynomials $(Q_1, Q_2)$. Using explicit degree-14 rational polynomials $(A, B)$, `run.py` certifies $A>0$, $B>0$, $Q_1 - lA > 0$, $Q_2 - lB > 0$, $uA - Q_1 > 0$, and $uB - Q_2 > 0$ via strictly positive 2D barycentric Bernstein coefficients in exact rational arithmetic (zero subdivision). Elementary Collatz–Wielandt iteration directly yields $(c/(1152C)) l^{N-2} \le P_N \le (C/c) u^{N-2}$ for all $N \ge 4$, hence $l \le \lambda_2^{\mathrm{Unif}} \le u$.

2. **Gaussian $K=1$ (`(T_G g)(x) = int_R Phi((x+y)/sqrt(2)) g(y) phi(y) dy`):**
   In the orthonormal probabilists' Hermite basis $\psi_n(x) = \mathrm{He}_n(x)/\sqrt{n!}$, the matrix entries of $T_G$ follow in closed form from the generating function $\Phi((s+t)/2)$, with exact Hilbert–Schmidt norm $\|T_G\|_{\mathrm{HS}}^2 = 1/3$. For truncation $N=32$, the exact tail norm satisfies $\|T_G - P_N T_G P_N\|_{\mathrm{HS}} \le \bar\varepsilon = 6.96619 \times 10^{-10}$ using Machin rational bounds on $\pi$ and $\kappa = 1/\sqrt{2\pi}$. The lower bound is certified by an exact rational Rayleigh quotient, and the upper bound by an exact Schur-complement reduction to rational Gershgorin diagonal dominance at both endpoints $\kappa_{\mathrm{lo}}, \kappa_{\mathrm{hi}}$.

3. **Uniform $K=1$ (`(T g)(x) = int_0^1 F_2(x+y) g(y) dy`):**
   Certified by a degree-24 rational polynomial $g>0$ via exact rational Rayleigh quotient and degree-27 1D Bernstein positivity for both $Tg - lg > 0$ and $ug - Tg > 0$. Furthermore, solving the exact 6th-order boundary-value ODE yields the exact transcendental characterization $\lambda_1^{\mathrm{Unif}} = 1/(4z^3)$ where $z \approx 0.7590413543728356554340487$ is the smallest positive root of $3 + (3-2z^2)\cos(2z) - 4z(1+z)\sin(2z) + (6+2z^2)\cosh(\sqrt{3}z)\cos(z) + 4\sqrt{3}z(1-z)\sinh(\sqrt{3}z)\cos(z) - 4z(1+z)\cosh(\sqrt{3}z)\sin(z) - 2\sqrt{3}z^2\sinh(\sqrt{3}z)\sin(z) = 0$.
