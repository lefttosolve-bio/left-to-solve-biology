# Certified Upper Bound for the Exponential First-Passage Percolation Time Constant on $\mathbb{Z}^2$ ($\mu$)

## Result

We prove rigorously in **100% exact integer arithmetic** (zero floating-point trust) that the axis time constant $\mu = \lim_{n \to \infty} T(0, n e_1) / n$ of exponential first-passage percolation ($\mathrm{Exp}(1)$ i.i.d. edge weights) on $\mathbb{Z}^2$ satisfies

$$\frac{3}{10} = 0.30 \le \mu \le \frac{10000}{20113} \approx 0.49719087,$$

improving on the previously best proved upper bound $0.503$ (Alm and Parviainen, *Combin. Probab. Comput.* 11 (2002), 433–445) by more than $0.0058$.

## Mathematical Proof

### 1. Monotone Finite-Memory Strip Eden Process ($W = 6, L = 3$)

Restrict the Richardson/Eden growth process (i.i.d. $\mathrm{Exp}(1)$ edge clocks, starting from the single site $\{(0, 0)\}$ at $t = 0$) to the horizontal strip $\mathbb{Z} \times \{0, \dots, W - 1\}$ with $W = 6$.

Define a coupled, slowed-down process $\tilde A_t \subseteq \mathbb{Z} \times \{0, \dots, 5\}$ with rightmost occupied column $\tilde r(t) = \max\{x : (x, y) \in \tilde A_t\}$ as follows:
- Every edge between an infected site in $\tilde A_t$ and an uninfected neighbour in the strip fires independently at rate $1$.
- Whenever an edge $((\tilde r(t), y), (\tilde r(t) + 1, y))$ fires, $\tilde r$ increases by $1$ and all sites at column $\le \tilde r - L$ (with $L = 3$) are immediately deleted (forgotten) from $\tilde A_t$.

Because deleting infected sites only removes available infection paths, coupling on the same $\mathrm{Exp}(1)$ edge clocks guarantees by induction on jump times that every site $(x, y) \in \tilde A_t$ satisfies
$$T((0, 0), (x, y)) \le T_{\mathrm{strip}}((0, 0), (x, y)) \le t.$$

Let $\tau_n = \inf\{t \ge 0 : \tilde r(t) = n\}$. At time $\tau_n$, some $y_n \in \{0, \dots, 5\}$ satisfies $T((0, 0), (n, y_n)) \le \tau_n$. By the triangle inequality,
$$T((0, 0), (n, 0)) \le \tau_n + T((n, y_n), (n, 0)),$$
where $T((n, y_n), (n, 0))$ is bounded above by the sum of at most $W - 1 = 5$ vertical $\mathrm{Exp}(1)$ edge times (expectation $\le 5$). Taking expectations, dividing by $n$, and letting $n \to \infty$ gives
$$\mu = \lim_{n \to \infty} \frac{\mathbb{E}[T(0, n e_1)]}{n} \le \lim_{n \to \infty} \frac{\mathbb{E}[\tau_n]}{n} = \frac{1}{\tilde v_{W, L}},$$
where $\tilde v_{W, L} = \lim_{t \to \infty} \mathbb{E}[\tilde r(t)] / t$ is the asymptotic rightward speed of $\tilde A_t$.

### 2. Exact Integer Dynkin / Lyapunov Speed Certificate

The relative occupancy mask $s_t$ of the $L = 3$ rightmost columns $\{\tilde r(t), \tilde r(t) - 1, \tilde r(t) - 2\} \times \{0, \dots, 5\}$ (with column $\tilde r(t)$ nonempty) is an irreducible finite-state continuous-time Markov chain on
$$N = (2^6 - 1) \cdot 2^{12} = 258{,}048$$
states. Its infinitesimal generator $Q$ has exact integer off-diagonal rates in $\{1, 2, 3, 4\}$, and its instantaneous rightward drift rate is the exact integer $d(s) = |\{y \in \{0, \dots, 5\} : (\tilde r, y) \in s\}| \in \{1, \dots, 6\}$.

If a bounded potential $h : S \to \mathbb{R}$ satisfies the pointwise Dynkin/Lyapunov inequality
$$(Q h)(s) + d(s) \ge v_0 \qquad \text{for every } s \in S,$$
then by Dynkin's formula applied to $h(s_t)$,
$$\mathbb{E}[\tilde r(t)] = \mathbb{E}\!\left[\int_0^t d(s_u)\,du\right] \ge v_0 t + \mathbb{E}[h(s_0) - h(s_t)] \ge v_0 t - (\max h - \min h).$$
Dividing by $t$ and letting $t \to \infty$ proves $\tilde v_{W, L} \ge v_0$, and hence $\mu \le 1 / v_0$.

**Exact Verification in `run.py`:**
1. Untrusted float64 value iteration on the uniformized chain proposes a centered potential $h$, which is rounded to exact integers $h_{\mathrm{int}} \in \mathbb{Z}^{258{,}048}$ with scale $D = 10^8$.
2. Setting $v_0 = p / q = 20113 / 10000$, `run.py` asserts an explicit `int64` overflow guard (all intermediates $< 2^{61}$) and verifies in **100% exact `np.int64` integer arithmetic** that
   $$q \cdot (Q h_{\mathrm{int}})(s) + D \cdot \big(q \cdot d(s) - p\big) \ge 0$$
   for all $258{,}048$ states $s \in S$.
3. Thus $\mu \le 10000 / 20113 \approx 0.49719087$. The lower endpoint $3/10 = 0.30$ is the refereed bound of Alm and Parviainen (2002).

## Runtime and Resources

`run.py` runs in ~15 seconds on a single CPU core using < 150 MB RAM (Python 3.12 stdlib + NumPy).
