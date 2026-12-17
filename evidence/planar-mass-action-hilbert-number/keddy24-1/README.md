# Planar Mass-Action Hilbert Number ($M(3) \ge 4$)

This submission exhibits an explicit two-species, at-most-trimolecular ($M_3$) mass-action reaction network with rational rate constants and certifies at least **4 distinct limit cycles** in the open positive quadrant $\mathbb{R}^2_{>0}$, establishing $M(3) \ge 4$.

## Mass-Action System and Kolmogorov Form

In shifted coordinates $u = x - 1$, $v = y - 1$ around the equilibrium $(x, y) = (1, 1) \in \mathbb{R}^2_{>0}$, the network induces the cubic Kolmogorov ODE:
$$\dot{x} = x\bigl(f_{10} u - v + f_{20} u^2 + u v + f_{02} v^2\bigr), \qquad \dot{y} = y\bigl(u + g_{11} u v + v^2\bigr)$$
with exact rational parameters:
- $f_{10} = -\frac{813304}{3588258816429679}$
- $f_{20} = -\frac{651402471126329}{500000000000000}$
- $f_{02} = -\frac{434397094632239}{625000000000000}$
- $g_{11} = -\frac{798704631553119}{200000000000000}$

Expanding $\dot{x} = \sum_{a+b \le 3} c_{a,b} x^a y^b$ (where every monomial has $a \ge 1$) and $\dot{y} = \sum_{a+b \le 3} d_{a,b} x^a y^b$ (where every monomial has $b \ge 1$) yields an explicit trimolecular mass-action network ($a + b \le 3$ for every reactant complex $aX + bY$) with positive rational rate constants. `run.py` constructs this reaction list explicitly and verifies symbolically in `fractions.Fraction` arithmetic that its mass-action ODE matches the Kolmogorov system identically.

## Rigorous Certification Method

1. **Global transversality in $\mathbb{R}^2_{>0}$:** Using `mpmath.iv` interval arithmetic (45 decimal digits), `run.py` partitions $[0, 2\pi] \times [0, 0.35]$ into $64 \times 16$ boxes and verifies $\dot{\theta}(\theta, r) > 0$ everywhere on the disk. Thus the polar ODE $\frac{dr}{d\theta} = \frac{\dot{r}}{\dot{\theta}}$ is smooth, trajectories are unique, and any orbit with $r(\theta) \le 0.35$ satisfies $x, y \ge 1 - 0.35 = 0.65 > 0$, remaining strictly inside $\mathbb{R}^2_{>0}$.
2. **Validated Poincaré return map:** Using a degree-12 interval Taylor–Mean-Value-Theorem integrator with Picard a-priori enclosures over 80 steps on $[0, 2\pi]$, `run.py` certifies $P(r_k) - r_k$ at five radii:
   - $r_0 = 0.015$: $P(r_0) - r_0 < 0$ ($\approx -5.00 \times 10^{-12}$)
   - $r_1 = 0.035$: $P(r_1) - r_1 > 0$ ($\approx +2.00 \times 10^{-11}$)
   - $r_2 = 0.065$: $P(r_2) - r_2 < 0$ ($\approx -1.00 \times 10^{-10}$)
   - $r_3 = 0.105$: $P(r_3) - r_3 > 0$ ($\approx +4.00 \times 10^{-10}$)
   - $r_4 = 0.160$: $P(r_4) - r_4 < 0$ ($\approx -7.82 \times 10^{-8}$)

By the Intermediate Value Theorem and analyticity of $P(r) - r$, there are at least 4 distinct nested limit cycles in $\mathbb{R}^2_{>0}$.
