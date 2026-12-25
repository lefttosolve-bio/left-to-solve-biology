# Two axial time-constant bounds for first-passage percolation on $\mathbb{Z}^2$ (tanaeem-moosa-2)

$$
 0.401664592378 = \frac{200832296189}{500000000000} \le \mu(e_1) \le \frac{10^{17}}{244708886786418781} \le 0.408648828873.
$$

This submission certifies both endpoints in a single self-contained, `pickle`-free Python 3.12 + NumPy verifier (`python3 -I -B run.py` with assertions enabled):
- **Lower bound (`200832296189/500000000000 = 0.401664592378`)**: `+1.240e-5` above our prior PR `#1277` (`0.40165219465025`) and `+4.167e-6` above PR `#1282` (`0.401660425677`), established by a **complete, rigorous 4-mask verifier across all 257 reduced rectangles** (using the 4-mask integer tables `T` from `#1282` repacked in safe JSON+LZMA, with exact 4-mask ownership, transitions, gap-support invariant $I_{\rm gap}(y)$, tight `end_check` with $\eta = 575/10^8$, $e_{\rm slack} = 128$, bit-exact 20-bit IEEE-754 limb arithmetic + provable Higham $\gamma_{98}$ interval bounds, and the cosine/Dirichlet crossing readout from `0thomas-5` / `#1277` with $R = 3.85 \times 10^9$).
- **Upper bound (`10^17 / 244708886786418781 <= 0.408648828873`)**: retained verbatim from our PR `#1277` (`0thomas-5` / `s-d-h-3` `#1184` / Standrik v6).

---

## Part 1: Exact 4-Mask Lower Bound

### 1.1. The four row masks and ownership

Each row $i \in \{0, \ldots, N\}$ is represented by an integer leader $h_i$ and a mask $m_i \in \{0, 1, 2, 3\}$ encoding which subset of $\{h_i - 1, h_i - 2\}$ is absent from row $i$'s owned sites:

| Mask $m$ | Unowned gaps below $h$ | Owned sites $\operatorname{owns}_4(h, m, x)$ |
|---|---|---|
| $0$ | $\emptyset$ (dense) | $x \le h$ |
| $1$ | $\{h - 1\}$ | $x = h \text{ or } x \le h - 2$ |
| $2$ | $\{h - 1, h - 2\}$ | $x = h \text{ or } x \le h - 3$ |
| $3$ | $\{h - 2\}$ | $x = h,\; x = h - 1,\text{ or } x \le h - 3$ |

A site $(i, x)$ belongs to the reached set $A(f)$ if either $\operatorname{owns}_4(h_i, m_i, x)$ holds, or $x \le h_i$ and **every** present neighboring row $j \in \{i - 1, i + 1\} \cap \{0, \ldots, N\}$ of $i$ satisfies $h_j \ge x$ (automatic filling; at the vertical boundaries $i = 0$ and $i = N$, the absent outside neighbor is skipped rather than treated as having leader $-\infty$, so only the single present neighbor in $\{0, \ldots, N\}$ is checked). Initially every row has mask $0$ (all dense).

### 1.2. Transitions and monotonicity ($A(f^e) \supseteq A(f) \cup \{\mathrm{hit}_e\}$)

When a boundary edge $e \in \partial A(f)$ hits an unreached site $x$ in row $i = (h, m)$, we update row $i$ as follows (leaving all other rows unchanged):
1. **Forward horizontal hit or vertical jump to $x = h + 1$**: replace $(h, m)$ by $(h + 1, 3)$ if $m \in \{1, 2\}$ (retaining the unowned gap at $h - 1 = (h + 1) - 2$, filling $h - 2$ if $m = 2$), and by $(h + 1, 0)$ if $m \in \{0, 3\}$ (filling $h - 2$ if $m = 3$).
2. **Vertical jump from neighbor $j$ to $x \ge h + 2$**: replace $(h, m)$ by $(x, 1)$ if $x = h + 2$ (owning $x$ and $h = x - 2$, missing $x - 1$) and by $(x, 2)$ if $x \ge h + 3$ (missing $x - 1, x - 2$). Note that for $x > h$, site $(j, x)$ cannot be automatically filled in $j$ (since $h_i = h < x$), so $(j, x) \in A(f)$ holds **if and only if** $\operatorname{owns}_4(h_j, m_j, x)$.
3. **Gap repairs in row $i = (h, m)$**:
   - $m = 1$: gap $h - 1$ is unreached only if some neighbor $j$ has $h_j \le h - 2$; hitting $h - 1$ gives $(h, 0)$.
   - $m = 2$, $h_j = h - 2$: site $h - 2$ is **already reached** by automatic filling ($h_j = h - 2$ and the other neighbor $k$ has $h_k \ge h$, by the invariant below). Only $h - 1$ is unreached; replacing $(h, 2)$ by $(h, 3)$ keeps $h - 2$ automatically filled ($h_j = h - 2, h_k \ge h$), giving **exact reached-set equality** $A(f') = A(f) \cup \{(i, h - 1)\}$.
   - $m = 2$, $h_j \le h - 3$: both $h - 1$ and $h - 2$ are unreached; hitting $h - 1$ gives $(h, 3)$, and hitting $h - 2$ gives $(h, 1)$.
   - $m = 3$, $h_j = h - 2$: site $h - 2$ is already automatically filled (zero active gap repairs).
   - $m = 3$, $h_j \le h - 3$: gap $h - 2$ is unreached; hitting $h - 2$ gives $(h, 0)$.

Every transition preserves all existing ownership, never decreases any leader, and satisfies $A(f^e) \supseteq A(f) \cup \{\mathrm{hit}_e\}$.

### 1.3. The two support invariants ($I_{12}$ and $I_{\rm gap}$) and exact repair multiplicities

We maintain two inductive invariants (each proved independently of the other):

1. **Front-mark support invariant $I_{12}(x)$**: For every integer $x$, define $M_{12}(x) := \{i \in \{0, \ldots, N\} : h_i = x \text{ and } m_i \in \{1, 2\}\}$. Then **every nonempty subset $S \subseteq M_{12}(x)$ has a neighboring row $r \notin S$ such that $\operatorname{owns}_4(h_r, m_r, x)$ holds**.

   *Proof of preservation of $I_{12}(x)$*: Initially all rows have mask $0$, so $M_{12}(x) = \emptyset$. Suppose an update at row $i$ produces $M'_{12}(x)$ and take any nonempty $S' \subseteq M'_{12}(x)$. Note that every transition preserves all existing ownership, so any witness $r$ with $\operatorname{owns}_4(h_r, m_r, x)$ still satisfies $\operatorname{owns}_4(h'_r, m'_r, x)$ after the update.
   - If $i \notin S'$ or $i \in M_{12}(x)$ already before the update, then $S' \subseteq M_{12}(x)$, so its pre-update witness $r \notin S'$ still satisfies $\operatorname{owns}_4(h'_r, m'_r, x)$.
   - Otherwise $i$ **just entered** $M'_{12}(x)$. Forward steps produce mask $0$ or $3$, and gap repairs never change $h_i$ or map a mask in $\{0, 3\}$ into $\{1, 2\}$. Hence the update must be a vertical jump from a neighbor $j$ to $x \ge h_i + 2$ with $\operatorname{owns}_4(h_j, m_j, x)$. Before the jump, $h_i \le x - 2 < x$, so $\neg\operatorname{owns}_4(h_i, m_i, x)$.
     - If $j \notin S'$, then $j$ itself is adjacent to $i \in S'$ with $\operatorname{owns}_4(h'_j, m'_j, x)$.
     - If $j \in S'$, then $S_0 := S' \setminus \{i\} \subseteq M_{12}(x)$ is nonempty (it contains $j$, which was unchanged). By the inductive hypothesis on $S_0$, there exists a neighbor $r \notin S_0$ of $S_0$ with $\operatorname{owns}_4(h_r, m_r, x)$. Since $\neg\operatorname{owns}_4(h_i, m_i, x)$, necessarily $r \ne i$, so $r \notin S'$ is adjacent to $S_0 \subseteq S'$ with $\operatorname{owns}_4(h'_r, m'_r, x)$. $\square$

2. **Gap-support invariant $I_{\rm gap}(y)$**: For every integer $y$, define the set of rows missing $y$ below their leader:
   $$G(y) := \{i \in \{0, \ldots, N\} : y < h_i \text{ and } \neg \operatorname{owns}_4(h_i, m_i, y)\}$$
   (explicitly, $(h_i, m_i) \in \{(y + 1, 1), (y + 1, 2), (y + 2, 2), (y + 2, 3)\}$). Then **every nonempty subset $S \subseteq G(y)$ has a neighboring row $r \notin S$ with $h_r \ge y + 1$**.

   *Proof of preservation of $I_{\rm gap}(y)$*: Initially all rows have mask $0$, so $G(y) = \emptyset$. Suppose an update at row $i$ produces $G'(y)$ and take any nonempty $S' \subseteq G'(y)$.
   - If $i \notin S'$ or $i \in G(y)$ already before the update, then $S' \subseteq G(y)$, so its pre-update witness $r \notin S'$ still satisfies $h'_r \ge h_r \ge y + 1$.
   - Otherwise $i$ **just entered** $G(y)$. Forward steps $(h, 0/3) \to (h + 1, 0)$ and $(h, 1/2) \to (h + 1, 3)$, $x = h + 1$ jumps, and all gap repairs never introduce a new unowned gap. Hence the update must be a vertical jump from a neighbor $j$ to $x \ge h_i + 2$ with $\operatorname{owns}_4(h_j, m_j, x)$ (so $h_j \ge x$). For $x = h_i + 2$ the only new gap is $y = x - 1 = h_i + 1$; for $x \ge h_i + 3$ the new gaps are $y \in \{x - 1, x - 2\}$. In every case, before the jump $h_i \le y - 1 < y + 1$ and $h_j \ge y + 1$.
     - If $j \notin S'$, then $j$ itself is the required neighbor of $S'$ with $h'_j = h_j \ge y + 1$.
     - If $j \in S'$, then $S_0 := S' \setminus \{i\} \subseteq G(y)$ is nonempty (it contains $j$). By the inductive hypothesis on $S_0$, there exists a neighbor $r \notin S_0$ of $S_0$ with $h_r \ge y + 1$. Since $h_i \le y - 1 < y + 1$, necessarily $r \ne i$, so $r \notin S'$ is adjacent to $S_0 \subseteq S'$ with $h'_r = h_r \ge y + 1$. $\square$

**Exact boundary-edge multiplicities (Corollary of $I_{\rm gap}$)**:
Suppose row $i \in G(y)$ has an active unreached gap $y$, so some neighbor $j$ has $h_j \le y - 1$ (hence $j \notin G(y)$ and $h_j < y + 1$).
- Applying $I_{\rm gap}(y)$ to $\{i\}$ shows $i$ cannot be a vertical boundary row ($0$ or $N$) and its **other** neighbor $k$ satisfies $h_k \ge y + 1$. Thus the low neighbor $j$ with $h_j \le y - 1$ is **unique**, and vertical boundary rows never have active gap repairs.
- Moreover, site $(k, y)$ is **always reached in $A(f)$**: if $k \notin G(y)$ then $h_k \ge y + 1$ implies $\operatorname{owns}_4(h_k, m_k, y)$; if $k \in G(y)$, let $S$ be the maximal contiguous block of $G(y)$ containing $\{i, k\}$. Its boundary neighbor on the $i$-side is $j$ with $h_j < y + 1$, so by $I_{\rm gap}(y)$ the witness must lie on the $k$-side, forcing $k$'s outer neighbor $k'$ to satisfy $h_{k'} \ge y + 1$ (whether $k' \in S$ or $k' \notin S$). Since $h_i \ge y + 1$ and $h_{k'} \ge y + 1$, site $(k, y)$ is automatically filled in $A(f)$.

In `face` (before the outer `2 * D` scaling), every boundary edge in $\partial A(f)$ entering row $i$ carries a uniform weight of **$2$**: row $i$'s own forward horizontal edge is split $1 + 1$ across its two neighboring pairs (`L2045`, with boundary rows receiving the second $1$ in `end()` at `L2021`), every vertical jump edge from neighbor $j$ contributes $+2$ in pair $(i, j)$ (`L2049`), and every active gap repair in row $i$ is charged solely in its unique low-neighbor pair $(i, j)$ with the same factor $2$ per boundary edge (`L2050–2058`):
- $m = 1,\; h_j \le h - 2$: $3$ edges to $h - 1$ (horizontal $h, h - 2$ + vertical from $k$) $\implies +6\,\Delta_{(h,1)}^{(h,0)}$.
- $m = 2,\; h_j = h - 2$: $3$ edges to $h - 1$ (horizontal $h$, auto-filled $h - 2$, vertical from $k$) $\implies +6\,\Delta_{(h,2)}^{(h,3)}$.
- $m = 2,\; h_j \le h - 3$: $2$ edges to $h - 1$ (horizontal $h$ + vertical from $k$) and $2$ edges to $h - 2$ (horizontal $h - 3$ + vertical from $k$) $\implies +4\,\Delta_{(h,2)}^{(h,3)} + 4\,\Delta_{(h,2)}^{(h,1)}$.
- $m = 3,\; h_j = h - 2$: $0$ active repairs.
- $m = 3,\; h_j \le h - 3$: $3$ edges to $h - 2$ (horizontal $h - 1, h - 3$ + vertical from $k$) $\implies +6\,\Delta_{(h,3)}^{(h,0)}$.

### 1.4. Finite reductions, 257 rectangles, and rigorous verification

- **Exterior support (`valid`)**: An exterior row $(l, u)$ with $u \in \{1, 2\}$ requires a neighbor owning $l$ (by $I_{12}(l)$); since every insertion has output floor $-2$, a weak input $d < -2$ cannot come from an outer row owning $l$, forcing $\operatorname{owns}_4(h, m, l)$ on the adjacent central row. For $u = 3$, $I_{\rm gap}(l - 2)$ only requires a neighbor with leader $\ge l - 1$, whose output can reach $l - 3$; hence an exterior with $u = 3$ is strong for $d \ge -3$, and a weak input $d < -3$ forces $h \ge l - 1$ on the adjacent central row.
- **Central support**: A central row $(h, m)$ with $m \in \{1, 2\}$ requires a strong exterior owning $h$ whenever $\neg \operatorname{owns}_4(j, n, h)$ (or when $h = j$ and both $m, n \in \{1, 2\}$, giving 2 rectangles $g \in \{0, 1\}$ for each of $(1, 1), (1, 2), (2, 2)$). When $h = j$ and $n = 3$, the row $(j, 3)$ owns $h$ and is not in $\{1, 2\}$, so it supports $(h, m)$ without splitting. A central row $(h, 3)$ requires an exterior with $l \ge h - 1$ whenever $j \le h - 2$.
- **Large central gap ($d \ge 16$)**: For $d > 16$, replacing $(-d, m)$ by $(-16, 0)$ preserves both invariants (mask $0$ has no gaps) and only changes the destination of the jump into $-14$ from mask $2$ to mask $1$ (`check_edges` verifies $X_2 - X_1 < 0$ across all 100 representative inputs and the exact `-6924` boundary check).
- **257 rectangles**: $d = 0$ yields $10$ ordered pairs $(m \le n)$ plus $3$ split cases for $m, n \in \{1, 2\}$ ($13$ rectangles); $d \in \{1, \ldots, 15\}$ yields $15 \times 16 = 240$ rectangles; $d = 16$ yields $4$ rectangles $(16, 0, n)$ for $n \in \{0, 1, 2, 3\}$; total $13 + 240 + 4 = 257$.
- **Exact arithmetic and Higham $\gamma_{98}$ interval bounds**:
  - `check_rows` (all 4 masks), `check_flat`, `check_prices` (168,064 exact integer tests with $\beta = 4 \cdot 10^{-12}$), `make_forms` (symmetry $X_m = X_m^\top$ for $m \in \{0, 1, 2, 3\}$), `check_edges`, and `end_check` (136,448 exact integer tests with tight 4-mask forward step and $\eta = 575 / 10^8$) all run in exact arbitrary-precision Python integers.
  - `raw()` computes each pair matrix $Z$ in exact arbitrary-precision Python integers via Kronecker-packed `push()`.
  - `project_limbs()` computes $\lceil (x y) / K \rceil$ bit-for-bit identically to exact `int64` arithmetic by splitting $x \in [0, 2^{60}]$ and $y \in [-2^{61} - 128, 2^{61}]$ into 20-bit IEEE-754 `float64` limbs; across $k \le 98$ columns every partial dot product and limb sum has magnitude $\le 4 \cdot 98 \cdot 2^{40} < 2^{48.62} \ll 2^{53}$ (strictly exact, zero rounding error, explicitly asserted at runtime).
  - For fast screening of group-$0$ rows and non-tight left/right group inequalities, `run.py` uses Higham's backward error bound (Theorem 3.1): for binary64 unit roundoff $u = 2^{-53}$ and $n \le 98$, $\gamma_{98} = 98u/(1 - 98u) < 1.09 \times 10^{-14}$; with input rounding of $R/K$, $y$, and credits, the total error is bounded by $1.5 \times 10^{-14}\,\mathrm{fl}(|R/K||y| + |h_L|u_R + |c_L|v_R) + 1$. `run.py` uses `ERR_FACTOR = 3.0e-14` and `+ 2.0` (also absorbing `project()`'s ceiling $+1$), and invokes bit-exact `project_limbs()` on every active right-projection row and every tight singleton left/right group.
- **Crossing readout (`price()`)**: Using the cosine/Dirichlet initial potential $B(w) = 11 + \lceil\sqrt{(4w + 1)\sigma^2 / \pi_0}\rceil$ from `0thomas-5` / `cornels-lab-1` (verified via `check_flat` and Machin's formula for $\pi_0$) with $R = 3.85 \times 10^9$, $c = 1.609438$, $b_0 = 16$, $\lambda = 1/6666$, $e_{\rm slack} = 128$, $m_{\rm loss} = 31$, and exact rational arithmetic yields **`200832296189/500000000000` (`0.401664592378`)**.

## Part 2: Certified Upper Bound

Retained verbatim from our PR `#1277` (`upper_verified()`): certifies $\mu(e_1) \le 10^{17} / 244708886786418781 \le 0.408648828873$ across all 2,601 reduced sheets in exact integer/rational arithmetic.

## Runtime

Run with `python3 -I -B run.py` (single-threaded OpenBLAS configured inside `run.py` before importing NumPy; no `pickle`, no `multiprocessing`, no network). Measured runtime on a single Zen 2 thread: `9m19s` total (`~63s` upper bound across 2,601 sheets + `~8m16s` lower bound across all 257 rectangles, `159,252` groups, `0` exact-fallback singletons, `totals = [159252, 158995, 0, 1532809552, 10022408]`); file size ~283 KB.

## Credits

- **4-mask integer tables (`T`, `V`, `lam_denom = 6666`)**: PR `#1282` (`JustinFleenor-3`, `202134d3`). *(Note: `#1282` omitted `verify_rect()` from `main()` and used `pickle.loads`; this submission repacks `T` in safe JSON+LZMA, supplies the complete 4-mask $I_{\rm gap}(y)$ proof and rigorous 257-rectangle verifier, and upgrades `end_check`/`price()`.)*
- **Upper bound (`10^17 / 244708886786418781`) and cosine/Dirichlet crossing readout**: PR `#1277` (`tanaeem-moosa-2`), `0thomas-5` (`#18391`), `s-d-h-3` (`#1184`), `mellon6767-2` (`#1252`), `mellon6767-1` (`#1248`), `#1229` (`mcmorrod-web-1`), Anton Standrik with Codex (`#1220`, `astandrik-14`, edition 6), `cornels-lab-1` (`#17373`), and Tysxnj (`#17461`).
