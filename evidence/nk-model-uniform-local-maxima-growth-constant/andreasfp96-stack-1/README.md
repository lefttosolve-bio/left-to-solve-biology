# nk-model-uniform-local-maxima-growth-constant: certified enclosure for uniform $K=1$ ($\lambda_1$)

Problem: https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant

## Summary

`run.py` certifies the uniform $K=1$ NK-model growth constant $\lambda_1$ (the principal eigenvalue of $(Tg)(x) = \int_0^1 F_2(x+y)\,g(y)\,dy$ on $L^2[0,1]$, where $F_2$ is the Irwin–Hall CDF of $U_1 + U_2$) to width $7 \times 10^{-14} < 10^{-12}$ (the problem's warm-up target, improving Durrett–Limic's $[0.571455, 0.609273]$):

$$0.57166775290495 \le \lambda_1 \le 0.57166775290502$$

Output interval: `{"interval": ["0.57166775290495", "0.57166775290502"]}`.

## Method and Error Analysis

Every bound and verification in `run.py` is performed strictly in exact `fractions.Fraction` rational arithmetic (zero floating-point arithmetic):

1. **Exact Polynomial Action and Self-Test:**
   - For each monomial $y^k$ ($k = 0,\dots,18$), `run.py` computes the exact polynomial $(T y^k)(x)$ of degree $k+3$ by integrating over $[0, 1-x]$ and $[1-x, 1]$.
   - `run.py` verifies `T_monomial(k)` independently for every $k$ using the exact differential characterization $(T y^k)'''(x) = -2(1-x)^k$ together with the initial values $(T y^k)(0) = \frac{1}{2(k+3)}$, $(T y^k)'(0) = \frac{1}{k+2}$, and $(T y^k)''(0) = \frac{1}{k+1}$.

2. **Bernstein Collatz–Wielandt Enclosure:**
   - Using an explicit degree-18 rational test polynomial $g(x) = \sum_{k=0}^{18} (G_k / 10^{16}) x^k$ (obtained offline via Chebyshev collocation power iteration), `run.py` computes $(Tg)(x)$ exactly as a degree-21 polynomial.
   - Both $g$ and $Tg$ are converted exactly to the degree-21 Bernstein basis $B_{i,21}(x) = \binom{21}{i} x^i (1-x)^{21-i} \ge 0$ on $[0,1]$.
   - All Bernstein coefficients $b_i$ of $g$ are verified strictly positive ($b_i > 0$), so $g(x) > 0$ on $[0,1]$.
   - Setting $\ell = \min_i (\tilde{b}_i / b_i)$ and $u = \max_i (\tilde{b}_i / b_i)$, non-negativity of $B_{i,21}$ implies $\ell\, g(x) \le (Tg)(x) \le u\, g(x)$ for all $x \in [0,1]$.
   - Because $F_2(x+y) > 0$ on $(0,1]^2$ is a symmetric positive kernel, the principal eigenfunction $\phi$ of $T$ for $\lambda_1$ is strictly positive on $(0,1]$; taking $\langle \phi, \cdot \rangle$ and using symmetry $\langle \phi, Tg \rangle = \langle T\phi, g \rangle = \lambda_1 \langle \phi, g \rangle$ gives $\ell \le \lambda_1 \le u$ rigorously.
   - `run.py` also verifies the exact Rayleigh quotient $\langle g, Tg \rangle / \langle g, g \rangle \in [\ell, u]$ and verifies $[\ell, u] \subseteq [0.57166775290495, 0.57166775290502]$ (width $7 \times 10^{-14}$).

## Parameters and Runtime

- Degree-18 rational test polynomial $g(x)$ with denominator $10^{16}$.
- Dependencies: Python 3.12 standard library only (`json`, `math`, `fractions.Fraction`).
- Execution time: under 0.2 seconds on one CPU core with minimal memory.
