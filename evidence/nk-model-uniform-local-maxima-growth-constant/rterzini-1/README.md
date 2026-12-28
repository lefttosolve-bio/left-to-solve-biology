# Certified Rational Enclosure of Width ~2e-15 for the Uniform K=1 NK Model Growth Constant

## Result
This submission certifies the uniform $K=1$ NK model local-maxima growth constant $\lambda_1$ (Durrett–Limic, *Ann. Probab.* 2003), defined as the principal eigenvalue of the positive symmetric integral operator
$$(Tg)(x) = \int_0^1 F_2(x+y)\,g(y)\,dy \quad \text{on } L^2[0,1],$$
where $F_2(s) = s^2/2$ for $s \in [0,1]$ and $F_2(s) = 1 - (2-s)^2/2$ for $s \in [1,2]$, to lie in the exact rational interval
$$\lambda_1 \in \left[1429169382262471/2500000000000000,\; 357292345565619/625000000000000\right] \approx [0.5716677529049883,\; 0.5716677529049905],$$
of width $U - L \le 2.2 \times 10^{-15}$ (exceeding the warm-up target width $\le 10^{-12}$ by over two orders of magnitude, and tightening the published rigorous interval $[0.571455, 0.609273]$ by $13+$ orders of magnitude).

## Method
We construct a degree-$16$ rational polynomial $h(x)$ approximating the principal eigenfunction of $T$ via exact Legendre–Galerkin projection on $[0, 1]$ (where $\langle P_i, T P_j \rangle$ is evaluated exactly in rational arithmetic).

Because $F_2(x+y)$ is piecewise quadratic with the split at $y = 1 - x$, the image $(Th)(x)$ of any polynomial $h$ of degree $D$ is an **exact polynomial** of degree at most $D + 3$ on $[0, 1]$:
$$(T(y^k))(x) = \int_0^{1-x} \frac{(x+y)^2}{2} y^k\,dy + \int_{1-x}^1 \left(1 - \frac{(2-x-y)^2}{2}\right) y^k\,dy.$$

## Verification and Error Analysis
`run.py` performs the entire certification in **100% exact rational arithmetic** (`fractions.Fraction`), with zero floating-point rounding error:
1. Evaluates $(Th)(x)$ exactly as a rational polynomial of degree $19$.
2. Converts $h(x)$, $(Th)(x) - L h(x)$, and $U h(x) - (Th)(x)$ into the Bernstein basis on $[0, 1]$ via exact binomial coefficients. Since every Bernstein basis polynomial $\binom{m}{r} x^r (1-x)^{m-r}$ is nonnegative on $[0, 1]$ (and they sum to $1$), strict positivity of all Bernstein coefficients rigorously certifies:
   - $h(x) > 0$ for all $x \in [0, 1]$;
   - $L\,h(x) < (Th)(x) < U\,h(x)$ for all $x \in [0, 1]$.
3. By the Collatz–Wielandt theorem for the strictly positive compact integral operator $T$ (with strictly positive principal eigenfunction $g_1 > 0$), $L\,h \le Th \le U\,h$ pointwise on $[0, 1]$ implies $L \le \lambda_1 \le U$.
4. As an independent check of the lower bound, `run.py` also evaluates the exact rational Rayleigh quotient $\langle h, Th \rangle / \langle h, h \rangle$ and verifies it is $\ge L$.
