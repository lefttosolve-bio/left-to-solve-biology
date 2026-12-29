# Certified Upper Bound on the Exponential FPP Time Constant on $\mathbb{Z}^2$

## Result

We prove the rigorous upper bound

$$0 \le \mu \le \frac{100{,}000{,}000}{211{,}993{,}071} \approx 0.47171353 < \frac{11{,}793}{25{,}000} = 0.47172$$

on the axis time constant $\mu = \lim_{n \to \infty} T(0, n e_1)/n$ of exponential first-passage percolation (i.i.d. $\mathrm{Exp}(1)$ edge weights, equivalently the reciprocal of the axis growth speed of the Richardson/Eden model) on $\mathbb{Z}^2$.

This improves the published rigorous upper bound $\mu \le 0.503$ of Alm & Parviainen (*Combin. Probab. Comput.* 11(5), 2002, 433–445) by more than $0.031$, and is certified in **exact, overflow-checked `int64` arithmetic** with zero reliance on floating-point rounding.

---

## Proof Outline

### 1. Coupled Monotone Sliding-Window Process on an Open Strip

Let $G = (\mathbb{Z}^2, E(\mathbb{Z}^2))$ be the 2D square lattice with i.i.d. $\mathrm{Exp}(1)$ edge weights $\{\tau_e : e \in E(\mathbb{Z}^2)\}$, first-passage times $T(u, v) = \inf_{\gamma : u \to v} \sum_{e \in \gamma} \tau_e$, and infected set $I(t) = \{v \in \mathbb{Z}^2 : T(0, v) \le t\}$.

Fix strip width $W = 10$ and progressive-pruning thresholds $(K_{\mathrm{act}}, K_{\mathrm{pas}}) = (1, 3)$. Consider the open strip subgraph $G_W = (V_W, E_W)$ with $V_W = \mathbb{Z} \times \{0, \dots, W-1\} \subset \mathbb{Z}^2$ and $E_W = \{\{u, v\} \in E(\mathbb{Z}^2) : u, v \in V_W\}$, inheriting the exact same edge weights $\{\tau_e : e \in E_W\}$.

We construct a coupled retained infected set $\tilde{I}(t) \subseteq V_W$, starting at $\tilde{I}(0) = \{(0, 0)\}$. At any time $t \ge 0$, let
- $X(t) = \max\{x : (x, y) \in \tilde{I}(t)\}$ be the rightmost occupied column, and
- $k(t) = |\{y \in \{0, \dots, W-1\} : (X(t), y) \in \tilde{I}(t)\}| \in \{1, \dots, W\}$ be the number of currently infected vertices in the front column $X(t)$.

We retain only vertices in the 3-column window $\{X(t) - 2, X(t) - 1, X(t)\} \times \{0, \dots, W-1\}$ under the following edge-activation and pruning rules:

1. **Active edges.** An undirected edge $e = \{u, v\} \in E_W$ with $u \in \tilde{I}(t)$ and $v \notin \tilde{I}(t)$ is active (transmitting from $u$ to $v$) at time $t$ if and only if:
   - $v \in \{X(t) + 1\} \times \{0, \dots, W-1\}$ (East advance from column $X(t)$ to $X(t) + 1$), OR
   - $v \in \{X(t), X(t) - 1\} \times \{0, \dots, W-1\}$ (any vertical, East, or West edge into columns $0$ or $-1$), OR
   - $k(t) \le K_{\mathrm{act}}$ and $v \in \{X(t) - 2\} \times \{0, \dots, W-1\}$ (vertical or West edge into column $-2$).
2. **Pruning rules.**
   - Whenever an East advance edge infects $(X(t) + 1, y)$, $X(t)$ increments by $+1$, $k(t)$ resets to $1$, and column $X(t) - 3$ is immediately deleted from $\tilde{I}(t)$.
   - When $k(t)$ increases from $K_{\mathrm{act}} = 1$ to $2$, column $X(t) - 2$ enters *passive mode*: edges targeting column $X(t) - 2$ are permanently cancelled, and any vertex $(X(t) - 2, y) \in \tilde{I}(t)$ whose East neighbor $(X(t) - 1, y)$ is already in $\tilde{I}(t)$ is deleted (and similarly whenever $(X(t) - 1, y)$ becomes infected while $2 \le k(t) \le 3$).
   - When $k(t)$ increases from $K_{\mathrm{pas}} = 3$ to $4$, all vertices in column $X(t) - 2$ are deleted from $\tilde{I}(t)$.

An edge $e = \{u, v\}$ rings at time $\tilde{T}(u) + \tau_e$ if it remains active until then, infecting $v$ at $\tilde{T}(v) = \tilde{T}(u) + \tau_e$.

### 2. Pathwise Domination and Exact CTMC Law

- **Pathwise domination ($\tilde{I}(t) \subseteq I(t)$).** By induction on the chronological order of infections in $\tilde{I}$, if $v$ is infected via $e = \{u, v\} \in E_W \subseteq E(\mathbb{Z}^2)$ at $\tilde{T}(v) = \tilde{T}(u) + \tau_e$, then $T(0, v) \le T(0, u) + \tau_e \le \tilde{T}(u) + \tau_e = \tilde{T}(v)$. Hence $\tilde{I}(t) \subseteq I(t)$ pointwise for all $t \ge 0$.
- **Zero edge reuse and memoryless CTMC.** Observe that the lexicographic pair $(X(t), k(t))$ is **monotonically non-decreasing**: internal infections in columns $-1, -2$ leave $(X, k)$ unchanged, internal infections in column $0$ strictly increase $k$ at fixed $X$, and East advances strictly increase $X$. For any vertex $v = (x_0, y) \in V_W$:
  - $v$ can be targeted by an active edge only while $(X(t), k(t)) \le_{\mathrm{lex}} (x_0 + 2, K_{\mathrm{act}})$;
  - $v$ can be pruned only once $(X(t), k(t)) \ge_{\mathrm{lex}} (x_0 + 2, K_{\mathrm{act}} + 1)$.
  Because these lexicographic intervals are strictly disjoint, no vertex is ever infected twice. Similarly, every edge $e = \{u, v\} \in E_W$ can only enter the active set at the exact infection instant of its first-infected endpoint and remains active on a single contiguous time interval (once cancelled by a pruning or passive-mode threshold, $(X(t), k(t))$ never returns below that threshold, and the reverse direction of a horizontal edge cannot activate after its West endpoint is pruned because both require disjoint lexicographic regimes). By memorylessness of $\mathrm{Exp}(1)$, conditional on $\mathcal{F}_t$, the remaining passage times of all currently active edges are i.i.d. $\mathrm{Exp}(1)$.

Consequently, shifting horizontally by $-X(t)$, the relative window state
$$S(t) = \{(x - X(t), y) : (x, y) \in \tilde{I}(t)\} \subseteq \{-2, -1, 0\} \times \{0, \dots, W-1\}$$
is a finite-state continuous-time Markov chain on the reachable set $\mathcal{S}$ from $s_0 = \{(0, 0)\}$, with exact non-negative integer off-diagonal generator entries $Q_{s, s'}$, and $X(t)$ is a unit-jump counting process with intensity $r(s) = k(s) \in \{1, \dots, W\}$.

### 3. Mirror-Symmetry Lumping and Martingale Bound

Vertical reflection $\sigma(c, y) = (c, W - 1 - y)$ preserves $G_W$, $k(s)$, and all transition rates: $Q_{\sigma(s), \sigma(s')} = Q_{s, s'}$ and $r(\sigma(s)) = r(s)$. Quotienting by $\sigma$ via $\mathrm{canon}(s) = \min(s, \sigma(s))$ yields an exact lumping on the canonical reachable state space $\bar{\mathcal{S}}$ ($|\bar{\mathcal{S}}| = 1{,}908{,}368$ states for $W=10, K_{\mathrm{act}}=1, K_{\mathrm{pas}}=3$).

For any integer potential $H : \bar{\mathcal{S}} \to \mathbb{Z}$, scale $S = 10^8$, and positive integer $V_{\min} > 0$ satisfying
$$\sum_{s' \ne \bar{s}} Q_{\bar{s}, s'} \big(H(\mathrm{canon}(s')) - H(\bar{s})\big) + S \cdot r(\bar{s}) \ge V_{\min} \qquad \forall \bar{s} \in \bar{\mathcal{S}},$$
lifting $h(u) = H(\mathrm{canon}(u)) / S$ to the full unlumped reachable set $\mathcal{S}$ gives $(Q h)(u) + r(u) \ge v := V_{\min} / S$ for every $u \in \mathcal{S}$.

Define the zero-mean martingale
$$M(t) = X(t) + h(S(t)) - h(S(0)) - \int_0^t \big(r(S(u)) + (Q h)(S(u))\big)\,du.$$
Let $\tilde{T}_n = \inf\{t \ge 0 : X(t) = n\}$. Since $X(t)$ increases by $+1$ at each jump and $r(s) \ge 1$ everywhere, $\mathbb{E}[\tilde{T}_n] \le n < \infty$ and $X(\tilde{T}_n) = n$. Applying Optional Stopping to $M$ at the bounded stopping time $\tilde{T}_n \wedge K$ ($K > 0$) and using $r + Qh \ge v$ yields
$$v\,\mathbb{E}[\tilde{T}_n \wedge K] \le \mathbb{E}[X(\tilde{T}_n \wedge K)] + \mathbb{E}[h(S(\tilde{T}_n \wedge K))] - h(S(0)) \le n + 2\|h\|_\infty.$$
Letting $K \to \infty$ by Monotone Convergence gives $\mathbb{E}[\tilde{T}_n] \le (n + 2\|h\|_\infty)/v$.

At time $\tilde{T}_n$, some vertex $(n, Y_n) \in \tilde{I}(\tilde{T}_n) \subseteq I(\tilde{T}_n)$ with $Y_n \in \{0, \dots, W-1\}$ satisfies $T(0, (n, Y_n)) \le \tilde{T}_n$. By the triangle inequality on $\mathbb{Z}^2$,
$$T(0, n e_1) \le T(0, (n, Y_n)) + T((n, Y_n), (n, 0)) \le \tilde{T}_n + \sum_{j=0}^{W-2} \tau_{\{(n, j), (n, j+1)\}}.$$
Taking expectations gives $\mathbb{E}[T(0, n e_1)] \le (n + 2\|h\|_\infty)/v + (W - 1)$. Dividing by $n$ and letting $n \to \infty$,
$$\mu = \lim_{n \to \infty} \frac{\mathbb{E}[T(0, n e_1)]}{n} \le \frac{1}{v} = \frac{S}{V_{\min}}.$$
Since $\tau_e > 0$ almost surely, $\mu \ge 0$ trivially.

---

## Verification Architecture (`run.py`)

`run.py` cleanly separates **untrusted computation** from **zero-trust exact verification**:

1. **State generation & approximate solve (untrusted):** Vectorized BFS enumerates the $1{,}908{,}368$ canonical reachable states; Jacobi-preconditioned BiCGSTAB solves $(Q h - v\mathbf{1})/d = -r/d$ in `float64` and rounds $H = \mathrm{round}(10^8 h) \in \mathbb{Z}^{|\bar{\mathcal{S}}|}$.
2. **Independent exact integer verifier (`verify_exact_certificate`):** Reconstructs all transitions directly from the raw bitmasks in `states`, checks that `states` is strictly sorted, canonical, contains $\mathrm{canon}(s_0)$, and is **closed** under all transitions (proving $\bar{\mathcal{S}} \subseteq \text{states}$), checks an explicit `int64` non-overflow bound ($\max\text{-row-rate} \cdot (\max H - \min H) + S \cdot W < 2^{62}$), and computes $V_{\min}$ in exact `int64` arithmetic.
3. **Output:** Emits an exact certified rational enclosure `{"interval": ["0", "<p>/<q>"]}` (with $p/q \approx 0.4717135$, e.g. `100000000/211993071` in the `unshare` sandbox run), which lies strictly inside `claim.json`'s `["0", "11793/25000"]` (`0.47172`), providing a safety margin $> 6.4 \times 10^{-6}$ against cross-platform floating-point variations in the untrusted solver.

## Reproducibility

Tested with `python3 -I run.py` (Python stdlib + NumPy only): runs in ~79 s on 1 CPU core with ~477 MB peak resident memory (`VmHWM`).
