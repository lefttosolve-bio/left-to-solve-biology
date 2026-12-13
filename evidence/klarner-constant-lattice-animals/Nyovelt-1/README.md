# Certified Lower Bound for Klarner's Constant via Exact BFS Vertical-Edge Density

## Result

Let $A(n)$ be the number of fixed polyominoes (edge-connected sets of $n$ unit squares in $\mathbb{Z}^2$, up to translation), and let $\lambda = \lim_{n \to \infty} A(n)^{1/n}$ be Klarner's constant. Using exact integer and rational arithmetic (`fractions.Fraction`), `run.py` certifies the lower bound

$$\lambda \ge L = \frac{500316470000000003}{125000000000000000} = 4.002531760000000024,$$

paired with the published upper bound $U = \frac{45238}{10000} = 4.5238$ (Vuong Bui, arXiv:2511.00461, 2026). The resulting enclosure is

$$\lambda \in \left[\frac{500316470000000003}{125000000000000000},\; \frac{45238}{10000}\right].$$

This strictly improves both the catalog baseline ($4.00253$) and PR `#478` (`mrcoven94-2`, lower endpoint $\frac{200126588000000001}{50000000000000000} = 4.00253176000000002$), increasing the certified increment above the width-27 twisted-cylinder bound $C = 4.00253176$ by $20\%$ (from $2 \times 10^{-17}$ to $2.4 \times 10^{-17}$).

### Attribution

This certificate builds on:
- **Barequet, Rote, and Shalah (2015/2016)** and **Mira Shalah's PhD thesis (Sec. 3.2.4, pp. 29–30)** for the published width-27 twisted-cylinder lower bound $\limsup_{n\to\infty} c_n^{1/n} \ge C = 4.00253176$.
- **PR `#478` (`mrcoven94-2`)** for the lifted-cylinder gap-filling framework.
- **Vuong Bui (2026, arXiv:2511.00461)** for the upper endpoint $U = 4.5238$.

Our new contributions are:
1. A sharper exact BFS horizontal/vertical query-count encoding showing that fixed plane polyominoes of area $n$ with $r$ horizontal runs and $V$ vertical edges satisfy $A(n, r, V) \le \binom{n+r}{2r}\binom{2n-V}{V}$.
2. Exact rational Chernoff bounds raising the discarded vertical-edge density threshold from $\alpha = 1/6 \approx 0.1667$ to $\alpha = 99/500 = 0.198$ (with growth rate $R < 3.9916 < 4 < C$).
3. Near-unit normalized gap weights $w_d = c_{\mathrm{norm}}(28 - d) L^{d-27}$ ($\sum_{d=1}^{27} w_d \in (0.999999999, 1]$), strictly tightening all 27 gap-filling inequalities.

---

## Proof and Error Analysis

### 1. Twisted-Cylinder Input and Canonical Lift

Define the helical projection $f(x, y) = x + 27y$ from $\mathbb{Z}^2$ to $\mathbb{Z}$. Let $c_n$ be the number of connected $n$-element subsets $S \subset \mathbb{Z}$ (with edges $\pm 1, \pm 27$) translated so that $\min S = 0$. By the published width-27 twisted-cylinder theorem (Barequet–Rote–Shalah 2016; Shalah thesis, Sec. 3.2.4),

$$\limsup_{n \to \infty} c_n^{1/n} \ge C = \frac{400253176}{10^8} = 4.00253176.$$

For each such $S$, run breadth-first search from $0$ in fixed neighbor order $(-27, -1, +1, +27)$ and lift the resulting spanning tree to $\mathbb{Z}^2$ starting at $(0, 0)$ by mapping steps $(-27, -1, +1, +27)$ to $((0,-1), (-1,0), (1,0), (0,1))$. The lifted set $\tilde{S} \subset \mathbb{Z}^2$ is a connected plane polyomino of area $n$ with one cell per element of $S$, unique minimum projection $0$ at $(0,0)$, and projection $f(\tilde{S}) = S$ recovering $S$ uniquely. Let $V(\tilde{S})$ denote the number of vertical unit edges in $\tilde{S}$.

### 2. Exact BFS Bound for Low Vertical-Edge Density ($V \le \frac{99}{500} n$)

Let $P \subset \mathbb{Z}^2$ be any fixed plane polyomino of area $n$ translated so its lexicographically least cell is at $(0, 0)$, with $r$ maximal horizontal runs and $V$ vertical edges.

- **Connectivity ($r \le V + 1$):** Contracting each horizontal run to a single vertex produces a connected multigraph on $r$ vertices with $V$ edges, so $r - 1 \le V$.
- **Exact grid-edge counts:** $P$ has $E_h = n - r$ horizontal edges, $2r$ horizontal boundary pairs (one cell in $P$, one horizontally adjacent cell outside $P$), $V$ vertical edges, and $2n - 2V$ vertical boundary pairs.
- **Prefix-free BFS encoding:** Run deterministic BFS from $(0, 0)$ in fixed direction order $((1,0), (-1,0), (0,1), (0,-1))$. Whenever an unlabelled neighbor $v$ of the popped cell $u$ is inspected, mark $v$ as occupied (`1`) or empty (`0`) and append that bit to the horizontal stream $H$ (if $v - u \in \{(\pm 1, 0)\}$) or the vertical stream $W$ (if $v - u \in \{(0, \pm 1)\}$); already-labelled neighbors emit no bit. Because each internal edge and each boundary pair is queried at most once, $H$ contains $a_1 \le n - r$ ones and $a_0 \le 2r$ zeros, while $W$ contains $b_1 \le V$ ones and $b_0 \le 2n - 2V$ zeros.
- **Exact padding:** Append $(2r - a_0)$ zeros and $(n - r - a_1)$ ones to $H$, yielding $\tilde{H}$ of exact length $n + r$ with $2r$ zeros and $n - r$ ones. Append $(V - b_1)$ ones and $(2n - 2V - b_0)$ zeros to $W$, yielding $\tilde{W}$ of exact length $2n - V$ with $V$ ones and $2n - 2V$ zeros. Since the BFS decoder halts automatically when its queue empties without reading past the original prefixes $H$ and $W$, the map $P \mapsto (\tilde{H}, \tilde{W})$ is injective for each $(n, r, V)$. Therefore:

$$A(n, r, V) \le \binom{n + r}{2r} \binom{2n - V}{V}.$$

- **Exact rational Chernoff bound:** For any $p_h, p_v \in (0, 1)$, the binomial theorem gives $\binom{N}{K} \le p^{-K}(1-p)^{-(N-K)}$. Setting $p_h = 33/100$ and $p_v = 11/100$, `run.py` verifies in exact rational arithmetic that $(1 - p_h)/p_h^2 \ge 1$ and $(1 - p_v)^2/p_v \ge 1$. Hence for $r \le V + 1 \le \alpha n + 1$ with $\alpha = p/q = 99/500$:

$$\sum_{V \le \alpha n} \sum_{r=1}^{V+1} A(n, r, V) \le (n+1)^2 \frac{1 - p_h}{p_h^2} \cdot R^n, \qquad R = (1 - p_h)^{-1}(1 - p_v)^{-2}\left(\frac{(1 - p_h)(1 - p_v)^2}{p_h^2 p_v}\right)^{\alpha}.$$

`run.py` verifies the exact rational inequality $R^{500} < 4^{500}$, proving $R < 4 < C$. Consequently, discarding lifts with $V \le \frac{99}{500} n$ removes $o(C^n)$ sets, so the retained cylinder sets $c_n^{\mathrm{ret}}$ (with $V(\tilde{S}) > \frac{99}{500} n$) still satisfy $\limsup_{n\to\infty} (c_n^{\mathrm{ret}})^{1/n} \ge C$.

### 3. Gap-Filling Injection and Divergent Generating Series

List the elements of a retained cylinder set $S$ in increasing order. A consecutive pair $(s, s+d)$ ($1 \le d \le 27$) whose lifts have different $y$-coordinates is an *eligible gap*. Every vertical edge of $\tilde{S}$ spans an interval $[t, t+27]$ whose endpoints differ in height by $1$, so it contains at least one eligible gap; conversely, an eligible gap $(s, s+d)$ lies in at most $28 - d$ such intervals $[t, t+27]$. Thus

$$\sum_{\text{eligible gaps}} (28 - d) \ge V(\tilde{S}) > \frac{99}{500} n.$$

Independently at each eligible gap $(s, s+d)$, either do nothing (weight $1$, adding $0$ cells) or adjoin the $d$ horizontal cells $(x_s + 1, y_s), \dots, (x_s + d, y_s)$ (weight $w_d$, adding $d$ cells). Because the open intervals $(s, s+d)$ are empty in $S$ and $y_s \neq y_{s+d}$, all added cells are pairwise disjoint and disjoint from $\tilde{S}$. The resulting plane animal is connected, has unique minimum projection $0$ at $(0, 0)$ (fixing translation), and its doubled projections are precisely the right endpoints $s + d$ of the filled gaps.

Given an output animal $P$ with $k$ doubled projections $u_1 < \cdots < u_k$ and any candidate length sequence $(d_1, \dots, d_k) \in \{1, \dots, 27\}^k$, resolving $u_1, \dots, u_k$ in increasing order uniquely identifies the singly occupied base cell at projection $u_j - d_j$ and deletes the $d_j$ cells due east of it. Hence each fixed length list corresponds to at most one preimage $S$, so the total preimage weight of $P$ across all inputs is at most $(\sum_{d=1}^{27} w_d)^k \le 1$, provided $\sum_{d=1}^{27} w_d \le 1$.

With $L = \frac{500316470000000003}{125000000000000000}$ and $w_d = c_{\mathrm{norm}}(28 - d) L^{d-27}$ (where $c_{\mathrm{norm}} = \lfloor 10^9 / \sum_{d=1}^{27} (28-d)L^{d-27} \rfloor / 10^9$), `run.py` verifies in exact rational arithmetic that $\sum_{d=1}^{27} w_d \le 1$ and, for every $d \in \{1, \dots, 27\}$,

$$(1 + w_d L^{-d})^{99} > (L/C)^{500(28-d)}.$$

Since these 27 strict inequalities are finite in number, there exists $a_0 > L/C$ such that $1 + w_d L^{-d} \ge a_0^{(500/99)(28-d)}$ for all $d \in \{1, \dots, 27\}$. Summing $L^{-\text{area}}$ times output weight over all retained $S$ and all subsets of eligible gaps yields

$$\sum_{m=1}^{\infty} A(m) L^{-m} \ge \sum_{n=1}^{\infty} c_n^{\mathrm{ret}} L^{-n} \prod_{\text{eligible}} (1 + w_d L^{-d}) \ge \sum_{n=1}^{\infty} c_n^{\mathrm{ret}} (a_0 / L)^n = \infty$$

because $\limsup (c_n^{\mathrm{ret}})^{1/n} \ge C$ and $C a_0 / L > 1$. Since $\sum A(m) L^{-m}$ diverges, $\lambda = \lim_{m\to\infty} A(m)^{1/m} \ge L$.

### 4. Exactness and Independent Self-Checks

No floating-point arithmetic is used anywhere in `run.py`. Every inequality is verified using Python's exact `fractions.Fraction` and unbounded integer arithmetic, and every assertion raises `RuntimeError` on failure (unaffected by `python3 -O`). In addition to the proof inequalities, `run.py` independently verifies:
1. Exact enumeration of all 3,792 fixed plane polyominoes of areas $n = 1, \dots, 8$ (checking $A(n) = 1, 2, 6, 19, 63, 216, 760, 2725$) and full BFS encode/pad/decode round-trip on every single animal.
2. Exact enumeration of connected cylinder sets for helical widths $W \in \{3, 5, 27\}$ (through areas $6, 6, 5$), verifying the lift bijectivity, $\sum (W + 1 - d) \ge V$, and exact gap-filling encode/decode round-trip over every subset of eligible gaps.

## Verification

Run `python3 -I run.py` with Python 3.12 (standard library only, single core, no network). It completes in under 5 seconds with peak memory under 50 MiB and prints `{"interval": ["500316470000000003/125000000000000000", "45238/10000"]}` as its sole stdout line.
