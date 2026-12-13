# bd-reducers-of-fixation-exist: Exact 4-Vertex Integer-Weighted Bd Reducer of Fixation

Problem: https://lefttosolve.com/biology/p/bd-reducers-of-fixation-exist

## Result

**YES — Birth–death (Bd) reducers of fixation exist**, settling the open question of Allen et al. (*PLoS Comput. Biol.* 2020) in the affirmative (`claim.json`: `{"interval": ["1", "1"]}`, representing Yes / existence).

In fact, a Bd reducer exists already on **$N = 4$ vertices** with **positive symmetric integer edge weights**: the weighted diamond graph $G = (V, E, w)$ on $V = \{0, 1, 2, 3\}$ with 5 edges and weights
$$w(0, 1) = 6, \qquad w(0, 2) = w(0, 3) = w(1, 2) = w(1, 3) = 1, \qquad w(2, 3) = 0.$$
This graph is connected, undirected (symmetric), has no self-loops, has strictly positive integer weights on every edge, and is non-isothermal (vertex temperatures $T_0 = T_1 = 7/4$, $T_2 = T_3 = 1/4$).

## Exact Fixation Probability & Elementary Positivity Proof

Solving the full $2^4 - 2 = 14$-state Birth–death harmonic balance equations symbolically over $\mathbb{Q}(r)$ (with uniform initialization) yields the exact rational fixation probability
$$\Phi_G(r) = \frac{P_G(r)}{Q_G(r)} = \frac{r^3\bigl(2005 + 7846 r + 13437 r^2 + 6928 r^3 + 2464 r^4\bigr)}{2464 + 9392 r + 26042 r^2 + 27462 r^3 + 27462 r^4 + 26042 r^5 + 9392 r^6 + 2464 r^7}.$$
Comparing against the well-mixed Moran value $\Phi_0(r) = \frac{1 - r^{-1}}{1 - r^{-4}} = \frac{r^3}{(1 + r)(1 + r^2)}$ (after cancelling the common factor $1 + r$) gives the exact reduced identity
$$\Phi_0(r) - \Phi_G(r) = \frac{459\, r^3 (r - 1)^2 (1 + 7 r^2)}{(1 + r^2)\, Q_G(r)}.$$
Because every coefficient of $Q_G(r)$ is strictly positive, both $(1 + r^2) > 0$ and $Q_G(r) > 0$ for all $r > 0$. The numerator $459\, r^3 (r - 1)^2 (1 + 7 r^2)$ vanishes at $r = 1$ (double root, reflecting exact tangency $\Phi_G(1) = \Phi_0(1) = 1/4$ and $\Phi_G'(1) = \Phi_0'(1) = 3/8$) and is **strictly positive for every real $r \in (0, 1) \cup (1, \infty)$**. Therefore $\Phi_G(r) < \Phi_0(r)$ for all $r > 0, r \ne 1$.

## Method & Rigor (Zero Floating-Point Arithmetic)

`run.py` uses only Python 3.12 standard library (`fractions.Fraction`, exact integers) with zero floating-point arithmetic:
1. Validates symmetry, connectivity, zero self-loops, positive edge weights, and non-isothermality.
2. Rebuilds the raw $14 \times 14$ Birth–death linear system directly from the edge-weight transition probabilities $P_{uv} = w_{uv} / \sum_k w_{uk}$ (without assuming any graph symmetry) and solves it symbolically over $\mathbb{Q}(r)$ to recover $P_G(r), Q_G(r)$ identically.
3. Independently solves the raw $14 \times 14$ system in exact `Fraction` arithmetic at 21 distinct positive rationals ($10$ in $(0, 1)$, $r = 1$, and $10$ in $(1, \infty)$), verifying exact equality with $P_G(r)/Q_G(r)$ and $\Phi_G(r) < \Phi_0(r)$ at every $r \ne 1$.
4. Verifies exact integer division of the numerator of $\Phi_0 - \Phi_G$ by $r^3 (r - 1)^2$, yielding $459(1 + 7r^2)$, and double-checks strict positivity of both $459(1 + 7r^2)$ and $Q_G(r)$ on $(0, 1)$ and $(1, \infty)$ using both coefficient positivity and exact primitive Sturm sequences.

## Runtime & Resources
Runs deterministically in ~2–3 seconds under Python 3.12 stdlib only, peak memory < 20 MB.
