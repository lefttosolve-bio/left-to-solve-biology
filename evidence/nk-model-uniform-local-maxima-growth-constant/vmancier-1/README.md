# Certified $10^{-15}$-Wide Enclosure for `nk-model-uniform-local-maxima-growth-constant` ($\lambda_1$, uniform $K=1$)

## Result

We rigorously certify that the uniform $K = 1$ growth constant $\lambda_1$ of the NK model satisfies:

$$\lambda_1 \in \left[\frac{571667752904989}{10^{15}},\ \frac{57166775290499}{10^{14}}\right] = [0.571667752904989,\ 0.571667752904990].$$

The interval width is $10^{-15}$, which is **1,000$\times$ tighter** than the warm-up target width $\le 10^{-12}$.

## Method (Collatz–Wielandt)

1. The integral operator $(Tg)(x) = \int_0^1 F_2(x+y) g(y)\,dy$ has a strictly positive kernel on $(0, 1]^2$. For any continuous $g > 0$ on $[0, 1]$, the Collatz–Wielandt theorem gives:
   $$\min_{x \in [0,1]} \frac{(Tg)(x)}{g(x)} \le \lambda_1 \le \max_{x \in [0,1]} \frac{(Tg)(x)}{g(x)}.$$
2. We provide an explicit degree-18 polynomial $g(x)$ with exact integer coefficients embedded in `run.py`, and compute $(Tg)(x)$ as an **exact degree-21 `fractions.Fraction` polynomial** via
   $$(Tg)(x) = \int_0^1 \frac{(x+y)^2}{2} g(y)\,dy - \int_{1-x}^1 (x+y-1)^2 g(y)\,dy.$$
3. Rigorous centered-form interval arithmetic (`mpmath.iv`, `dps = 50`) over $N = 1000$ subintervals certifies $g(x) > 0$, $(Tg)(x) - \text{lo} \cdot g(x) > 0$, and $\text{hi} \cdot g(x) - (Tg)(x) > 0$ for all $x \in [0, 1]$.

## Verification & Dependencies

- Uses only Python 3.12 stdlib + `mpmath` (zero network).
- Runtime: ~1.02 seconds on a single core.
- Last-line output: `{"interval": ["571667752904989/1000000000000000", "57166775290499/100000000000000"]}`.
