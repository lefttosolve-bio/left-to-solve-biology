# Three layers of linear charge constraints improve the ESS growth bound

For the [partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess), we certify an explicit symmetric integer payoff matrix $A$ of dimension $N = 197{,}568$ with at least $678{,}353{,}076 \times 10^{34637}$ distinct evolutionarily stable strategies (strict local maximizers of $x^\top A x$ on the simplex $\Delta_N$), proving

$$
\gamma = \limsup_{n \to \infty} U_n^{1/n} \ge N_{\mathrm{ESS}}^{1/197568} > 1.497481803380.
$$

The final line of `run.py` encloses the certified growth rate of this construction in `[1.497481803380, 1.497481803381]`. This strictly improves on the best prior two-layer construction in [TheBeems-2 (#380)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380) (`1.497478918420`) by $+2.885 \times 10^{-6}$, and on the published Bomze–Schachinger–Ullrich record $15120^{1/24} \approx 1.49330$.

## Construction: Three Hierarchical Charge Layers

We extend the $4 \times 7$ grid, block-diagonal quadratic form $Q$, and uniform-penalty framework of `TheBeems-2` (`#380`) by organizing $C = 4$ ordered super-groups of $B = 28$ ordered groups of $K = 63$ ordered $4 \times 7$ grids ($7{,}056$ grids total, $N = 28 K B C = 197{,}568$ strategies, total mass $L = 112 K B C = 790{,}272$).

Within each grid (cell $4j + i$ for row $0 \le i < 4$ and column $0 \le j < 7$), define three binary charge functionals supported on rows $\{0, 1\}$:

1. **Group charge** $z$: sum over columns $\{0, 1, 2\}$, rows $\{0, 1\}$.
2. **Super-group charge** $z'$: sum over columns $\{0, 3, 4\}$, rows $\{0, 1\}$.
3. **Global charge** $z''$: sum over columns $\{1, 3, 5\}$, rows $\{0, 1\}$.

The linear constraint system $M x = b$ has $R = 10 K B C + B C + C + 1 = 70{,}677$ rows:

1. On every grid, all $7$ column sums equal $16$ and the first $3$ row sums equal $28$ (forcing the $4$-th row sum to be $28$).
2. On every group of $K = 63$ grids, the sum of $z$ equals $4 \cdot 377 + 2 = 1{,}510$.
3. On every super-group of $B = 28$ groups, the sum of $z'$ equals $2 \cdot 21{,}173 = 42{,}346$.
4. Globally across all $C = 4$ super-groups, the sum of $z''$ equals $2 \cdot 84{,}690 = 169{,}380$.

The block-diagonal quadratic reward $Q$ is identical to `#380`, with $\sum_j ((7 + d_j)\sum_i x_{ij}^2 - d_j(x_{0j} + x_{1j})^2)$, where $d_j = 4$ for $j < 3$ and $d_j = 5$ for $j \ge 3$ (operator norm bound $Q_{\text{bound}} = 12$). The integer payoff matrix is

$$
A = L^2 Q - T (L M - b \mathbf{1}^\top)^\top (L M - b \mathbf{1}^\top),
$$

where `game(i, j)` evaluates any entry exactly and $T = 1 + h^2 q + 2(3h + 1) h^2 q^2 L$ with $h = 400 R$.

## Local Face Catalog and Support Uniqueness

For each group multiplier $\mu \in \{4, 12, 20, 28\}$ (and zero multipliers on the $z'$ and $z''$ rows), `build_catalog()` exhaustively enumerates and verifies five disjoint local face families on a single $4 \times 7$ grid:

- **V** (10 cells, $80{,}640$ grids): ordinary tree arrays valid for every $\mu \in \{4, 12, 20, 28\}$, with $z, z', z'' \equiv 0 \pmod 4$.
- **E** (11 cells, $[28{,}800,\; 23{,}040,\; 23{,}040,\; 28{,}800]$ grids): fundamental cycle $D_e$ with $z D_e = 1$, $z \equiv 2 \pmod 4$.
- **F1** (11 cells, $[39{,}168,\; 38{,}976,\; 38{,}976,\; 39{,}168]$ grids): neutral cycle $D_f$ with $z D_f = 0$ and $z' D_f > 0$.
- **G1** (12 cells, $20{,}736$ grids): simultaneous $E + F_1$ on one grid with $z D_e = 1$, $z D_f = 0$, $z' D_f \ne 0$, and $z' x$ even.
- **F2** (11 cells, $[19{,}200,\; 19{,}104,\; 19{,}104,\; 19{,}200]$ grids): doubly neutral cycle $D_f$ with $z D_f = 0$, $z' D_f = 0$, and $z'' D_f > 0$.

Every face is checked in exact doubled integers for exact stationarity on active coordinates, strict inactive gaps $\ge 1/2$, positive masses $\ge 1$, and exact uniqueness keys.

In each global support $S$ ($|S| = R = 70{,}677$):
- Each of the $C = 4$ super-groups has $B = 28$ groups, exactly one of which is `special1` (containing either $E + F_1$ on distinct grids or one $G_1$); all other $B - 1$ groups contain one $E$.
- Exactly one of the $C = 4$ super-groups is `special2`, placing one $F_2$ grid in one of its $B - 1$ non-`special1` groups on one of its $K - 1$ non-$E$ grids.

Given any global support $S$, every 10-cell grid is $V$ (fixing its masses), every 12-cell grid is $G_1$, and every 11-cell grid is uniquely classified as $E$, $F_1$, or $F_2$ by its one-dimensional local kernel signature $(z D, z' D, z'' D)$. Solving sequentially from trees to $E$/$G_1$ (fixing each group's $z$ and $\mu$), then $F_1$/$G_1$ (fixing each super-group's $z'$), then $F_2$ (fixing the global $z''$) shows $M_S$ is block-lower-triangular with nonzero integer pivots and every entry of $H = M_S^{-1}$ bounded in magnitude by $1 + 6 + 43 + 252 = 302 < 400$ (since each charge has $6$ ones). Because every column of $M$ has at most $5$ ones ($\|M_e\|_2 \le \sqrt{5} < 3$), $\|H\|_2 \le 400 R = h$ and the uniform-penalty theorem from `#380` certifies that every support in the family is a strict local maximizer (ESS) of $x^\top A x$ on $\Delta_N$, and the block-diagonal direct-sum argument yields $\gamma \ge N_{\mathrm{ESS}}^{1/N}$.

## Exact Integer Counting Verification

To count the certified family with zero floating-point error, `run.py` performs all 3D, 2D, and 1D polynomial convolutions using exact two-prime Number Theoretic Transforms (NTT) modulo $P_1 = 998{,}244{,}353$ and $P_2 = 1{,}004{,}535{,}809$ ($P_1 P_2 > 10^{18}$) with Chinese Remainder Theorem reconstruction, verified by a built-in brute-force 3D self-test and explicit per-call overflow assertions $\max(a) \cdot \sum(b) < P_1 P_2$. Intermediate box cropping and exact floor-division scaling (`// 10**shift`) drop only nonnegative terms, preserving a 100% rigorous lower bound at every step. Finally, the growth-rate enclosure `lo**N < total_count * 10**(12*N) < (lo + 1)**N` is verified in exact Python integer arithmetic.
