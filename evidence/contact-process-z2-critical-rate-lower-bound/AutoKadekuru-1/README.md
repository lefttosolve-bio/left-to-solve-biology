# Certified integer union-event lower bound for the $\mathbb{Z}^2$ contact process

With recovery rate $1$ and infection rate $\lambda$ per infected nearest neighbour on $\mathbb{Z}^2$, this contribution certifies the enclosure $[251/630, 1]$, establishing

$$\lambda_c(\mathbb{Z}^2) \ge \frac{251}{630} \approx 0.398412698413.$$

The lower endpoint $251/630$ lies strictly below the exact rational obstruction $1503554478569894899/3773854732514183135 \approx 0.398413448619$ certified in pure integer arithmetic by `run.py`, improving on `mrcoven94-2` (#474, `199189/500000 = 0.398378`, exact obstruction `0.39838069`) by $+34.7\text{ ppm}$ at the claimed endpoints ($+32.8\text{ ppm}$ in exact obstruction) and on the earlier `19909/50000 = 0.39818` baseline by $+232.7\text{ ppm}$. The upper endpoint $1$ follows from Holley and Liggett (1978), $\lambda_c(\mathbb{Z}^d) \le 2/d$ with $d = 2$ (see Liggett, *Annals of Probability* 25 (1997), p. 10). Only the lower endpoint is computational.

## 1. Reduction to the upper invariant measure

Via the standard graphical construction on $\mathbb{Z}^2$ (rate-$1$ Poisson recovery marks at sites and rate-$\lambda$ Poisson infection arrows on directed nearest-neighbour edges), starting fully infected at time $-t$ produces decreasing sets at time $0$ converging to the upper invariant law $\nu$. Coupling from below preserves ordering on all increasing cylinder events, so any nontrivial invariant law satisfies $\rho = \nu(\eta_0 = 1) > 0$. Writing normalized cylinder union probabilities for finite nonempty $A \subset \mathbb{Z}^2$ as

$$v(A) = \frac{\nu(\eta \cap A \ne \varnothing)}{\rho},$$

we have $v(\varnothing) = 0$, $v(\{x\}) = 1$, $1 \le v(A) \le |A|$ for nonempty $A$, and invariance under translations and the $8$-element dihedral group $D_4$ of $\mathbb{Z}^2$. Monotonicity gives $v(B) \le v(A)$ for $B \subseteq A$.

Applying stationarity of $\nu$ to the event $\{\eta \cap A = \varnothing\}$ and dividing by $\rho$ yields the exact generator identity

$$D(A) = \sum_{x \in A} \bigl(v(A) - v(A \setminus \{x\})\bigr) = \lambda \sum_{\substack{x \in A,\, y \sim x \\ y \notin A}} \bigl(v(A \cup \{y\}) - v(A)\bigr) = \lambda B(A).$$

Let $d_A$ be the external boundary edge count (summands in $B(A)$ counted with multiplicity).

## 2. Finite Euclidean window

Every configuration $A$ is canonicalized modulo translations and $D_4$ symmetries as its minimal row-major bitmask packed with bounding-box width $W \le H$. Starting from the singleton, connected configurations are grown by single adjacent cell additions up to size $M = 14$ under the filter

$$w \le 9, \qquad 4|A| + 5D \le 79,$$

where $w = (W - 1) + (H - 1)$ is the $L^1$ bounding span and $D$ is the Euclidean diameter, tested purely in integers via $79 - 4|A| \ge 0$ and $25 D^2 \le (79 - 4|A|)^2$. Single-site deletions are then added recursively down to $\varnothing$ so that disconnected configurations produced by deaths remain closed in the window. This yields $N = 3,932,636$ nonempty dihedral-translation classes (max level size $986,836 < 2^{20}$).

## 3. Union-event inequalities and 3-way convex partition

For every exterior set $X = A \cup \{y\}$ produced by a birth from the interior window ($\max(W+H) \le 12$), `run.py` substitutes only mathematically valid upper bounds (when the collected exterior coefficient $z_X > 0$) or lower bounds (when $z_X < 0$), dispatched strictly on the **actual integer sign** of $z_X$:

1. **Monotonicity lower bound ($z_X < 0$):** for any $i \in X$ with $X_i \in \mathcal{W}$, $v(X) \ge v(X_i)$.
2. **Pair and group submodularity upper bound ($z_X > 0$, `u1`):** for disjoint $i \in X$ and nonempty $J \subset X \setminus \{i\}$ ($|J| \in \{1, 2\}$ or directional prefix closure), $v(X) \le v(X_i) + v(X_J) - v(X_{\{i\}\cup J})$ since $v(X_i) + v(X_J) - v(X_{\{i\}\cup J}) - v(X)$ is the normalized probability of missing $X_{\{i\}\cup J}$ while meeting both $\{i\}$ and $J$.
3. **Order-3 inclusion–exclusion lower bound ($z_X < 0$, `n3`):** for three distinct admissible sites $i, j, l \in X$,
   $$v(X) \ge v(X_i) + v(X_j) + v(X_l) + v(X_{ijl}) - v(X_{ij}) - v(X_{il}) - v(X_{jl}),$$
   whose residual is the normalized probability of $\eta \cap X = \{i, j, l\}$.
4. **Order-4 inclusion–exclusion upper bound ($z_X > 0$, `u2`):** for four distinct admissible sites $S = \{i, j, l, r\} \subseteq X$,
   $$v(X) \le \sum_{\varnothing \ne T \subseteq S} (-1)^{|T|-1} v(X \setminus T),$$
   whose residual is the normalized probability of $\eta \cap X = S$.

For `z_X > 0`, `apply_policy` decodes integer weights $q_1, q_2 \in \{0,\dots,16\}$ with $q_1 + q_2 \le 16$ from the compressed Frank–Wolfe policy `PACKED`, and `verify()` computes exact floor shares

$$z_1 = \lfloor z_X q_1 / 16 \rfloor \ge 0, \qquad z_2 = \lfloor z_X q_2 / 16 \rfloor \ge 0, \qquad z_0 = z_X - z_1 - z_2 \ge 0,$$

applying `u1` to $z_1$, `u2` to $z_2$, and the deterministic submodularity split `parts` (`a + b - c`) to $z_0$. Every positive weight maps purely to upper bounds and every negative weight maps purely to lower bounds, leaving `mism = 0`.

## 4. Rate comparison and exact integer transport

Fix reference rate $p/q = 251/630$. For an arbitrary integer multiplier vector $h \in \mathbb{Z}^{N+1}$ ($h_0 = 0$) with $H = \sum_A |h_A|$, expanding $S = \sum_A h_A (p B(A) - q D(A))$ and replacing every exterior term $z_X v(X)$ with the exact valid inequalities above produces interior residuals $R_A = \text{net}[A]$ satisfying

$$S \le \sum_{A \ne \varnothing} R_A v(A) \le U := \sum_{A \ne \varnothing} \bigl(|A| \max(R_A, 0) + \min(R_A, 0)\bigr).$$

To transport from $\lambda_0 = p/q$ to higher $\lambda$, any site $x \in A$ that has at least one $\mathbb{Z}^2$-neighbour $y \in A$ contributes at most $\nu(\eta_x = 1, \eta_y = 0)/\rho = 1/(4\lambda) \le q/(4p)$ to $D(A)$ by singleton stationarity $1 = 4\lambda(v(\{x,y\}) - 1)$. Letting $m_A$ (`noniso_counts`) be the exact number of non-isolated sites in $A$ (cross-checked against the combinatorial edge-density lower bound $2m \ge e, (2m-e)^2 \ge 4m$ where $e = (4|A|-d_A)/2$), we have $4p D(A) \le 4p(|A| - m_A) + q m_A$. Summing over $h_A > 0$ gives $4p \sum_A h_A D(A) \le W := \sum_{A : h_A > 0} h_A [4p(|A| - m_A) + q m_A]$. Since $S + (q - p/\lambda) \sum_A h_A D(A) = 0$ for any nontrivial invariant law at rate $\lambda \ge p/q$,

$$0 \le U + \left(q - \frac{p}{\lambda}\right) \frac{W}{4p} \implies \lambda \ge \frac{p W}{q W + 4 p U}.$$

## 5. Verification, overflow bounds, and reproduction record

* `search(tables)` constructs the candidate witness `h` using Jacobi-preconditioned `float64` BiCGSTAB (`100` matvecs to residual `9.121e-08`), which serves solely as an untrusted hint.
* `verify(tables, h)` re-evaluates all inequalities directly on the signed 64-bit integer array `h`, checking `0 < (2*Q + 64*P) * M * H < 2^63` in Python `int`s (bounding all 15-term Order-4 redistributions and `16 * z` convex partitions strictly below $2^{62}$ in `int64` arithmetic), confirming $U < 0$, $qW + 4pU > 0$, exact `Fraction` comparison $251/630 < \text{root} < 1$, and strictly positive integer cross-product slack.
* `self_test()` exhaustively verifies all four union-event inequalities and integer 3-way $q/16$ partitions on all $2^5 = 32$ binary configurations on 5 sites, plus dihedral invariance of `encode`/`decode`, `all_cuts` vs explicit deletions, `Index` hash lookups, combinadic unranking, and `noniso_counts`.

Verified locally with `python3 -I run.py` (`439,212` bytes, Python 3.14 / NumPy, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`):

| Quantity | Value |
| --- | ---: |
| Nonempty classes ($N$) | 3,932,636 |
| Deletions with multiplicity | 37,900,316 |
| Births with multiplicity | 103,560,762 |
| Distinct exterior classes | 21,427,000 |
| Upper submodularity overrides (`u1`) | 69,180 |
| Order-4 IE overrides (`u2`) | 67,881 |
| Monotone overrides (`n1` + `mono`) | 2,383 + 12,091 |
| Order-3 IE overrides (`n3`) | 24,818 |
| Sign mismatches (`mism`) | 0 |
| BiCGSTAB matrix applications in search | 100 |
| $H = \sum \|h_A\|$ | 14,260,829,377,061 |
| Singleton residual ($R_1$) | -132,735,120,151 |
| $U$ | -84,933,793,455 |
| $W$ | 71,883,082,640,791,788 |
| Exact rational obstruction | `1503554478569894899/3773854732514183135` (`0.398413448619`) |
| Declared rational bound | `251/630` (`0.398412698413`) |
| Strict integer slack $630 p W - 251 (q W + 4 p U)$ | 21,403,655,685,833,820 |
| Witness SHA-256 (`<i8` little-endian) | `9b387b3d7a0f55ed33192b07c6261829348cb3313b94ca90ffe3f8b18b544d76` |
| Local single-thread runtime (macOS) | 91.28 s real (46.18 s build, 43.28 s search, 1.77 s verify) |
| Peak memory footprint / `ru_maxrss` (macOS) | 2,273,577,216 B / 2,350,268,416 B (0 swaps) |

## Credits

The invariant-measure LP method follows Cho (arXiv:2505.13609, 2025) and Holley–Liggett (1978) via Liggett (1997). The signed integer dual, $D_4$-bitmask canonicalization, rate transport, and vectorized split architecture build directly on `mrcoven94-2` (#474), `mrcoven94-1` (#415), `mv2sa-1` (#408), `TheBeems-1` (#369), `woud420-2` (#330), `ryouiki-1` (#3245), `#235`, and `#108`, adding $4|A|+5D \le 79$ ($w \le 9$, $M=14$), exact `m_noniso` recovery transport, and 3-way $q/16$ Frank–Wolfe convex policy optimization over group submodularity, Order-3 IE, and Order-4 IE splits.
