# Certified 4-Limit-Cycle Weakly Reversible Trimolecular Mass-Action Network ($W(3) \ge 4$, $M(3) \ge 4$)

## Result

We exhibit an explicit two-species **weakly reversible trimolecular** mass-action reaction network (class $\mathbb{W}_3 \subset \mathbb{M}_3$) and prove rigorously in **50-digit outward-rounded `mpmath.iv` interval arithmetic** that it admits a codimension-4 weak focus at $(x^*, y^*) = (1, 1) \in \mathbb{R}_{>0}^2$ with nonsingular unfolding and $L_4 > 0.43 > 0$. By the Bautin / generalized Hopf bifurcation theorem, arbitrarily small rational perturbations of the rate constants inside $\mathbb{Q}_{>0}^{34}$ produce **at least 4 distinct hyperbolic limit cycles** in the open positive quadrant $\mathbb{R}_{>0}^2$, establishing

$$W(3) \ge 4 \qquad \text{and} \qquad M(3) \ge 4,$$

improving on the published records $W(3) \ge 3$ and $M(3) \ge 3$ (Craciun and Erban, *J. Math. Biol.* 2025, arXiv:2406.05057; Boros and Hofbauer 2022).

## Reaction Network ($\mathbb{W}_3$)

The network uses the 10 trimolecular complexes $(a, b) = aX + bY$ with $a + b \le 3$ and 34 directed reactions `DIR_EDGES` listed explicitly in `run.py`. `run.py` verifies directly that:
1. Every reactant and product complex has molecularity $a + b \le 3$ (trimolecular, $\mathbb{M}_3$).
2. The 34 directed reactions form a **single strongly connected component** on all 10 complexes, so the network is **weakly reversible** ($\mathbb{W}_3$).
3. All 34 rate constants are strictly positive ($k_r > 0.04$ on the entire certified parameter box $B$).

## Rigorous Krawczyk + Bautin Certificate

Fixing 25 rate constants to exact positive rationals (`FIXED_NUM[i] / 1000`), let $z \in \mathbb{R}_{>0}^9$ denote the remaining 9 free rate constants (`FREE_IDX`). Shifted to $(u, v) = (x - 1, y - 1)$, consider the 9-component map
$$F(z) = \big(f(1,1),\; g(1,1),\; f_u(1,1),\; f_v(1,1)+1,\; g_u(1,1)-1,\; g_v(1,1),\; L_1(z),\; L_2(z),\; L_3(z)\big),$$
where $L_1, L_2, L_3, L_4$ are the Poincaré–Lyapunov focal values defined by $\dot H = \sum_{k=1}^{4} L_k (u^2 + v^2)^{k+1} + O(r^{12})$ for $H = \frac{1}{2}(u^2+v^2) + H_3 + \dots + H_{10}$.

`run.py` certifies the following in 50-digit outward-rounded `mpmath.iv` interval arithmetic:
1. **Exact Rational Poincaré–Lyapunov Solvers:** All linear-system inverses for degrees $m = 3, \dots, 10$ are computed via exact rational Gaussian elimination (`fractions.Fraction`) before converting to `mpmath.iv`.
2. **Exact Interval Jacobian via Forward-Mode AD:** On the box $B = z_0 + [-10^{-20}, 10^{-20}]^9$, `run.py` evaluates $F(z_0)$ and the exact interval Jacobian $DF(B)$ using first-order dual-number automatic differentiation (`DualIV`) in `mpmath.iv` (zero finite-difference truncation error).
3. **Krawczyk Contraction:** For an explicit approximate inverse $C$, `run.py` verifies $\|I - C \, DF(B)\|_\infty < 0.01 < 1$ and $K(B) = z_0 - C F(z_0) + (I - C DF(B))(B - z_0) \subset \operatorname{int}(B)$. By the Krawczyk theorem, $B$ contains a unique exact root $z^* \in B$ of $F(z^*) = 0$ with $DF(z^*)$ nonsingular.
4. **Nonzero Fourth Focal Value:** `run.py` verifies $L_4(B) > 0.43 > 0$, hence $L_4(z^*) > 0$.

Since $DF(z^*)$ is invertible, the 4 bifurcation parameters $(\mathrm{Tr}(J), L_1, L_2, L_3)$ can be perturbed independently with alternating signs $\mathrm{sign}(L_4) = +1$, $L_3 < 0$, $L_2 > 0$, $L_1 < 0$, $\mathrm{Tr}(J) > 0$ while keeping $(1, 1)$ an equilibrium and all 34 rate constants strictly positive rationals, unfolding 4 nested hyperbolic limit cycles in $\mathbb{R}_{>0}^2$.

## Runtime and Resources

`run.py` uses only Python 3.12 stdlib (`json`, `fractions`, `math`) and `mpmath`, and runs in ~1 second on a single CPU core.
