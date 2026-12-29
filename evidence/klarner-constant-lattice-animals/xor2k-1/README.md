# Certified Upper Bound `lambda <= 4505/1000 = 4.505` for Fixed 2D Polyominoes (Klarner's Constant)

## Result
`run.py` certifies in **100% exact `fractions.Fraction` arithmetic** (pure Python stdlib, zero floating-point approximation) that Klarner's growth constant of fixed polyominoes (site animals on $\mathbb{Z}^2$, OEIS A001168) satisfies:

$$\lambda \le \frac{4505}{1000} = 4.505$$

improving the baseline upper bound `4.5238` by **`0.0188`**. Combined with the established baseline lower bound `4.00253`, this gives the certified enclosure `["400253/100000", "4505/1000"]`.

## Proof Outline
1. **Canonical Root & Deterministic Block-BFS Exploration on $\mathbb{Z}^2$:** Every fixed polyomino $P$ of size $n$ has a unique translation whose lexicographically smallest cell under $(x,y)$ is $(0,0)$, with $(-1,0)$ and $(0,-1)$ guaranteed empty (decided). Starting at $(0,0)$, `Explore(u)` deterministically expands up to $k=7$ occupied cells in compact BFS order (always popping the frontier cell with fewest undecided neighbors), marks all 4 neighbors of each expanded cell as `Decided`, and recursively calls `Explore(v)` on the remaining discovered frontier cells in deterministic order.
2. **Monotone Ball-2 Window & Injective Grammar:** At each recursive call `Explore(v)`, we retain the canonical 12-cell Ball-2 local window (4 immediate neighbors plus Ring-2 sites adjacent to undecided Ring-1 cells), canonicalized under the 8-element dihedral group $D_4$. Dropping decided cells outside this window is a monotone relaxation, and once `Explore(v)` returns, all 4 neighbors of $v$ are guaranteed `Decided` before the next sibling starts. Because every cell of $P$ is discovered exactly once and every binary choice is recorded unambiguously, the map from fixed polyominoes of size $n$ to derivation trees of weight $n$ in the 12-state positive polynomial grammar $Y_s(z) = P_s(z, Y)$ is injective, hence $A(n) \le [z^n] Y_{\mathrm{root}}(z)$ for all $n \ge 1$.
3. **Exact Rational Power-Series Dominance:** `run.py` builds the complete 12-state polynomial system from scratch and checks in exact `fractions.Fraction` arithmetic that $P_s(r, y) \le y_s$ for all 12 states at $r = 1000/4505$ with explicit $y \in \mathbb{Q}_{>0}^{12}$. By monotone iteration from $Y^{(0)}=0$, $Y_{\mathrm{root}}(r) \le y_{\mathrm{root}} < \infty$, proving $\lambda = \lim_{n\to\infty} A(n)^{1/n} \le 1/r = 4505/1000 = 4.505$.
4. **Independent Sanity Check:** `run.py` also verifies $[z^n] Y_{\mathrm{root}}(z) \ge A(n)$ for $n=1..6$ against exact OEIS A001168 counts (`1, 2, 6, 19, 63, 216`).
