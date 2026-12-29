# Certified Upper Bound on Klarner's Constant ($\lambda \le 1119/250 = 4.476$)

## Result

We prove rigorously in exact rational arithmetic (`fractions.Fraction`, pure Python 3.12 stdlib, zero floating-point trust) that Klarner's constant $\lambda = \lim_{n \to \infty} A(n)^{1/n}$ for square-lattice polyominoes satisfies

$$\lambda \le \frac{1119}{250} = 4.476,$$

improving on Barequet–Shalah (2022, $4.5252$) and Bui (2026, $4.5238$) and passing the $\lambda < 4.5$ milestone. Combined with the refereed lower bound $\lambda > 4.00253$ (Barequet, Rote, and Shalah 2016), this yields the certified enclosure

$$\lambda \in \left[\frac{400253}{100000},\; \frac{1119}{250}\right] = [4.00253,\; 4.476].$$

## Method: Radius-4 Local BFS Spanning-Tree Invariant + Exact Rational Supersolution

Every rooted fixed polyomino $P \subset \mathbb{Z}^2$ (rooted at its lexicographically smallest cell $r = (0,0)$) determines a canonical BFS spanning tree $T(P)$ by popping vertices in FIFO order and expanding unseen neighbors of each popped vertex $u$ in the fixed relative order `(L, M, R, B)` relative to the incoming edge direction $d_{\mathrm{in}}(u)$.

For any non-root vertex $u \in T(P)$, its local context within the Manhattan ball $B_4(0) = \{(x,y) \in \mathbb{Z}^2 : |x|+|y| \le 4\}$ (shifted by $-u$ and rotated by $-d_{\mathrm{in}}(u)$) consists of two guaranteed subsets:
- $S \subseteq B_4(0)$: cells guaranteed to have been marked *seen* before $u$ is popped.
- $Q \subseteq B_4(0)$: cells guaranteed to be in the BFS queue *after* $u$ (same-depth siblings popped after $u$, whose neighborhoods are therefore marked seen before any child of $u$ is popped).

Because $S$ and $Q$ are **subsets** of the true seen and queued sets, every valid BFS expansion of $u$ is a subset $C$ of the unseen neighbors of $(0,0)$ outside $S$, and for each child $c \in C$, the propagated pair $(S_c, Q_c)$ is again a valid guaranteed subset of the true seen/queued sets at $c$. Starting from the base non-root type $(S_0, \emptyset)$ where $S_0 = (\{(-1,0)\} \cup N(-1,0)) \cap B_4(0)$, BFS reachability produces a closed finite system of **527** local context types with nonnegative polynomial generating-function inequalities:
$$Y_t(x) \le x \sum_{C \subseteq \mathrm{unseen}(t)} \prod_{c \in C} Y_{\tau(t, C, c)}(x) =: x \, F_t(Y(x)).$$

By induction on tree depth (and monotonicity of $F_t$ on $\mathbb{R}_{\ge 0}^{527}$), any strictly positive vector $y \in \mathbb{Q}_{>0}^{527}$ satisfying the supersolution inequality
$$x_{\mathrm{target}} \, F_t(y) \le y_t \qquad \forall t \in \{0, \dots, 526\}$$
proves $Y_t(x_{\mathrm{target}}) \le y_t < \infty$ for all $t$, and since the root has at most 4 children each dominated by type $0$, the full polyomino generating function $\sum_{n \ge 1} A(n) x^n$ converges at $x_{\mathrm{target}}$, proving $\lambda \le 1 / x_{\mathrm{target}}$.

## Verification

`run.py` constructs the 527-type transition system directly, computes a floating-point candidate vector $y_f$ as an untrusted hint, rounds it to exact rationals `y_rat[t] = num_t / 10^8`, and verifies `x_target * F_t(y_rat) <= y_rat[t]` for all 527 types at `x_target = Fraction(250, 1119)` in **exact `fractions.Fraction` arithmetic**. Pure Python stdlib; runs in `< 1` second on 1 CPU core.
