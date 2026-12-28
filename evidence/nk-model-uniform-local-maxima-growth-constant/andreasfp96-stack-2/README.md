# nk-model-uniform-local-maxima-growth-constant: certified enclosure for uniform $K=2$ ($\lambda_2$)

Problem: https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant

## Summary

This submission (`andreasfp96-stack-2`, complementing `andreasfp96-stack-1` / PR #22 which certified the $K=1$ warm-up) certifies the **main target** for the uniform **$K=2$** NK model (window of 3 adjacent loci) to width $1.3 \times 10^{-8} < 10^{-6}$:

$$0.622436048 \le \lambda_2 \le 0.622436061$$

Here $\lambda_2$ is the principal eigenvalue of the $K=2$ transfer operator on $L^2([0,1]^2)$:

$$(T_2 g)(x, y) = \int_0^1 F_3(x + y + z)\, g(y, z)\, dz,$$

where $F_3$ is the Irwin–Hall CDF of the sum of three i.i.d. $\mathrm{Uniform}[0,1]$ variables. Output interval: `{"interval": ["0.622436048", "0.622436061"]}`.

## Method and Error Analysis

All verification arithmetic in `run.py` uses exact `fractions.Fraction` rational arithmetic only (zero floating-point operations):

1. **Exact Two-Triangle Operator Representation:**
   - Partition $[0,1]^2$ along $x+y=1$ into $T_{\mathrm{low}} = \{x+y \le 1\}$ and $T_{\mathrm{high}} = \{x+y \ge 1\}$.
   - On any piecewise polynomial pair $(g_{\mathrm{low}}, g_{\mathrm{high}})$ on $(T_{\mathrm{low}}, T_{\mathrm{high}})$, the $z$-integral splits only at $z = 1-y$ and $z = 1-x-y$ (on $T_{\mathrm{low}}$) or $z = 2-x-y$ (on $T_{\mathrm{high}}$), producing an exact piecewise polynomial pair of degree $d + 4$ on $(T_{\mathrm{low}}, T_{\mathrm{high}})$.
   - `run.py` self-tests all 66 basis monomials ($a+b \le 10$) using exact $\partial_x^3$ differential identities, continuity across $x+y=1$, and corner values at $(0,0)$ and $(1,1)$.

2. **Subdivided Triangular Bernstein Collatz–Wielandt Enclosure:**
   - Using an explicit degree-10 rational piecewise test function $(g_{\mathrm{low}}, g_{\mathrm{high}})$, `run.py` computes $T_2(g)$ exactly to degree $D = 14$.
   - Each triangle $T_{\mathrm{low}}, T_{\mathrm{high}}$ is subdivided into $4 \times 4 = 16$ sub-triangles ($32$ sub-triangles covering $[0,1]^2$). On each sub-triangle, $g$ and $T_2(g)$ are converted exactly to the degree-$14$ triangular Bernstein basis.
   - All Bernstein coefficients of $g$ on all 32 sub-triangles are verified strictly positive ($g > 0$ on $[0,1]^2$).
   - By Krein–Rutman / Jentzsch (since $T_2^2$ has a continuous kernel on $[0,1]^2$ that is strictly positive almost everywhere — vanishing only when $x=y=z=0$ — which suffices for the adjoint comparison), the adjoint $T_2^*$ has a strictly positive principal eigenfunction $\psi > 0$, so taking $\langle \psi, \cdot \rangle$ on $\ell\, g \le T_2 g \le u\, g$ yields $\ell \le \lambda_2 \le u$.

## Runtime

- Pure Python 3.12 standard library (`json`, `math`, `fractions.Fraction`); runs in ~2 seconds on one CPU core.
