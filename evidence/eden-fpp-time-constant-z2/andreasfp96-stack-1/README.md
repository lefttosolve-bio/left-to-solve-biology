# eden-fpp-time-constant-z2: certified two-sided enclosure

Problem: https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2

## Claim and result

For undirected first-passage percolation (FPP) on the nearest-neighbor bonds of $\mathbb{Z}^2$ with i.i.d. $\mathrm{Exp}(1)$ edge passage times, `run.py` certifies the two-sided axial time-constant enclosure

$$\mu(e_1) \in \left[\frac{173283}{500000},\; \frac{44711}{100000}\right] = [0.346566,\; 0.44711].$$

This strictly improves both endpoints of the published Alm and Parviainen (2002) baseline $[0.30, 0.503]$ ($+0.046566$ on the lower bound and $-0.05589$ on the upper bound, more than halving the rigorous interval width from $0.203$ to $0.100544$). It also improves both ends relative to the existing merged `results.json` entries for this problem ($0.328402$ lower, $0.4785$ upper). The program outputs `{"interval": ["173283/500000", "44711/100000"]}` after checking all inequalities in exact `fractions.Fraction` and overflow-guarded 64-bit integer (`np.int64`) arithmetic.

---

## 1. Exact rational proof of the lower bound $\mu(e_1) \ge 173283/500000 = 0.346566$

### 1.1 Domination by a periodic shadow-height Markov process on $\mathbb{Z}/(2K+1)\mathbb{Z}$
Fix $n \ge 1$ and let $K > n$. Restrict undirected $\mathrm{Exp}(1)$ FPP to the finite box $B_K = [-K, K]^2$ starting at $(0, 0)$. Since every optimal finite path to $n e_1$ in $\mathbb{Z}^2$ is bounded, the box passage times satisfy $T_{B_K}(0, n e_1) \downarrow T_{\mathbb{Z}^2}(0, n e_1)$ almost surely as $K \to \infty$. Couple $B_K$ to an uncapped Markovian shadow-height process $H(t) = (H_y(t))_{y \in \mathbb{Z}_M}$ on the periodic ring $\mathbb{Z}_M$ ($M = 2K + 1$, identifying row indices modulo $M$), initialized at $H_0(0) = 0$ and $H_y(0) = -K$ for $y \ne 0$:
- At $t = 0$, the maximum reached $x$-coordinate $x^{\text{box}}(y, 0)$ in row $y$ satisfies $x^{\text{box}}(0, 0) = 0 = H_0(0)$ and $x^{\text{box}}(y, 0) = -\infty < -K = H_y(0)$ for $y \ne 0$.
- Whenever $x^{\text{box}}(y, t) = H_y(t)$, at most one rightward boundary edge leaves $(H_y, y)$ at rate $1$, matched by $H_y \mapsto H_y + 1$ at rate $1$ (leftward edges never raise $\max_x$).
- Whenever a vertical edge $(a, y \pm 1) \to (a, y)$ in $B_K$ could raise $x^{\text{box}}(y, t)$ above $H_y(t)$, we must have $H_y(t) < a \le x^{\text{box}}(y \pm 1, t) \le H_{y \pm 1}(t)$; there is a single vertical edge $(a, y \pm 1) \leftrightarrow (a, y)$ per column $a$, firing at rate $1$ whenever active, matched by $H_y \mapsto a$ at rate $1$ for every $H_y < a \le H_{y \pm 1}$ (plus unconstrained jumps on the wraparound pair $\pm K$). Hence pathwise domination $x^{\text{box}}(y, t) \le H_y(t)$ holds for all $t \ge 0$ and all $y \in \{-K, \dots, K\}$.

The shadow-height generator $\mathcal{L}$ acts on $H \in \mathbb{Z}^M$ via the local transitions at each row $y \in \mathbb{Z}_M$:
1. $H_y \mapsto H_y + 1$ at rate $1$,
2. $H_y \mapsto a$ at rate $1$ for each integer $a$ with $H_y < a \le H_{y-1}$,
3. $H_y \mapsto a$ at rate $1$ for each integer $a$ with $H_y < a \le H_{y+1}$.

### 1.2 Two-row exponential-moment potential and exact algebraic reduction
Choose rational base $R = 9/4$ ($\theta = \ln(9/4)$), truncation radius $L = 16$, scale denominator $D = 10^6$, and drift rate $\gamma = 23399/10000$. Using explicit positive rationals $g(0), \dots, g(L) > 0$ (`g_int / D`) and antisymmetric coboundary weights $u(0) = 0, u(1), \dots, u(L)$ (`u_int / D`), define for integers $x, y$:

$$f(x, y) := R^{\max(x, y)} \, g(\min(|x - y|, L)), \qquad \Phi(H) := \sum_{y \in \mathbb{Z}_M} f(H_y, H_{y+1}),$$

and

$$U(x, y) := \operatorname{sgn}(x - y) \, R^{\max(x, y)} \, u(\min(|x - y|, L)).$$

By periodicity of $\mathbb{Z}_M$, $\sum_{y \in \mathbb{Z}_M} [U(H_{y-1}, H_y) - U(H_y, H_{y+1})] = 0$ identically for every $H \in \mathbb{Z}^M$. When coordinate $H_y$ jumps to $a > H_y$, only the two consecutive pairs $f(H_{y-1}, H_y)$ and $f(H_y, H_{y+1})$ change. Writing $d_1 = H_{y-1} - H_y$ and $d_2 = H_{y+1} - H_y$, dividing out $R^{H_y} > 0$, and pairing symmetric $(d_1, d_2)$ via $d_1 \le d_2$, the condition $\mathcal{L}\Phi(H) \le \gamma\,\Phi(H)$ reduces completely to showing $D(d_1, d_2) \le 0$ for all integers $d_1 \le d_2$, where

$$D(d_1, d_2) := \big(f(d_1, 1) + f(1, d_2) - f(d_1, 0) - f(0, d_2)\big) + \sum_{k \in \{1, 2\}} \sum_{a = 1}^{\max(0, d_k)} \big(f(d_1, a) + f(a, d_2) - f(d_1, 0) - f(0, d_2)\big) + U(d_1, 0) - U(0, d_2) - \frac{\gamma}{2}\big(f(d_1, 0) + f(0, d_2)\big).$$

All pairs $(d_1, d_2) \in \mathbb{Z}^2$ with $d_1 \le d_2$ partition exhaustively into five cases:
- **Case 1 ($d_1 \le -L, d_2 \le -L$):** No vertical jumps occur ($d_k \le 0$) and $|d_k - 0|, |d_k - 1| \ge L$, so $D(d_1, d_2) = D(-L, -L)$ identically.
- **Case 2 ($d_1 \le -L, -L < d_2 \le 2L$):** For all $a \ge 0$, $a - d_1 \ge L$, so $D(d_1, d_2) = D(-L, d_2)$ identically.
- **Case 3 ($-L < d_1 \le d_2 \le 2L$):** Finite grid verified directly entry by entry.
- **Case 4 ($d_1 \le L, d_2 \ge 2L + 1$):** Exact cancellation gives $D(d_1, d_2) = C_{\text{exp}} R^{d_2} - d_2 f(d_1, 0) + C_4(d_1)$, where $C_{\text{exp}} = \sum_{r=0}^{L-1}(g(r) - g(L)) + \frac{R}{R-1} g(L) + u(L) - \frac{\gamma}{2} g(L)$ and $C_4(d_1)$ is independent of $d_2$. Since $f(d_1, 0) > 0$, certifying $C_{\text{exp}} \le 0$ and $D(\max(d_1, -L), 2L+1) \le 0$ guarantees $D(d_1, d_2) \le 0$ for all $d_2 \ge 2L + 1$.
- **Case 5 ($d_1 \ge L + 1, d_2 = d_1 + m$ with $m \ge 0$):** Factoring $R^{d_1}$ shows $D(d_1, d_1 + m) / R^{d_1} = Q(m)$ is completely independent of $d_1 \ge L + 1$. For $0 \le m \le L$, $Q(m) = D(L + 1, L + 1 + m)/R^{L+1}$ is checked directly; for $m \ge L$, $Q(m) = C_{\text{exp}} R^m - (m - L + 1) g(L) + C_5$, which again strictly decreases in $m$ once $C_{\text{exp}} \le 0$ and $Q(L) \le 0$.

Thus verifying $C_{\text{exp}} \le 0$ and $D(d_1, d_2) \le 0$ on the single finite triangle $-L \le d_1 \le d_2 \le 2L + 1$ (991 exact rational checks in `fractions.Fraction`) rigorously proves $\mathcal{L}\Phi(H) \le \gamma\,\Phi(H)$ for all $H \in \mathbb{Z}^M$ and all $M = 2K + 1$.

### 1.3 From $\mathcal{L}\Phi \le \gamma\Phi$ to $\mu(e_1) \ge 173283/500000$
By localizing $\Phi(H(t))$ on $\{ \Phi \le C \}$, $\mathbb{E}[e^{-\gamma(t \wedge \tau_C)} \Phi(H(t \wedge \tau_C))] \le \Phi(H(0))$ ($H$ has bounded upward rate per site outside any finite jump window). Letting $C \to \infty$ by Fatou's lemma yields $\mathbb{E}[\Phi(H(t))] \le \Phi(H(0)) e^{\gamma t}$. Since $H_y(0) = -K$ ($y \ne 0$) and $H_0(0) = 0$, $\Phi(H(0)) = 2 g(L) + (M - 2) R^{-K} g(0) \le 2 g(L) + (2K + 1) (4/9)^K g(0) \le C_0$ bounded uniformly in $K$ as $K \to \infty$. Using $R^{H_0(t)} g_{\min} \le \Phi(H(t))$, Markov's inequality on $\{ T_{B_K}(0, n e_1) \le c n \} \subseteq \{ H_0(c n) \ge n \}$ gives

$$\mathbb{P}(T_{\mathbb{Z}^2}(0, n e_1) \le c n) \le \liminf_{K \to \infty} \mathbb{P}(H_0(c n) \ge n) \le \frac{C_0}{g_{\min}} \exp\big((\gamma c - \ln R) n\big).$$

For every $c < \ln(9/4) / \gamma$, the right-hand side decays exponentially in $n$, so Borel–Cantelli implies $\mu(e_1) \ge \ln(9/4) / \gamma$. Since $\ln(9/4) = 2\ln(3/2) = 4\operatorname{artanh}(1/5) = 4\sum_{k=0}^\infty \frac{1}{(2k+1)5^{2k+1}}$ has strictly positive terms, `run.py` truncates at $k = 12$ in exact rational arithmetic and verifies $\theta_{\text{lo}} / \gamma \ge 173283/500000$.

---

## 2. Exact integer proof of the upper bound $\mu(e_1) \le 44711/100000 = 0.44711$

### 2.1 Directed Poisson realization on $\mathbb{Z}^2$ and the slower 9-row front comparison
Assign mutually independent rate-$1$ Poisson point processes $\{\Pi_{u \to w}\}$ to all directed nearest-neighbor edges $(u \to w)$ of $\mathbb{Z}^2$, with natural filtration $(\mathcal{F}_t)_{t \ge 0}$. Define the true cluster $R_{\text{true}}(t) \subset \mathbb{Z}^2$ starting at $\{(0, 0)\}$ by adding $w$ whenever $u \in R_{\text{true}}(t^-)$, $w \notin R_{\text{true}}(t^-)$, and $\Pi_{u \to w}$ jumps at time $t$. For each undirected boundary edge $\{u, w\}$ between $R_{\text{true}}$ and its exterior, exactly one directed edge points outward and its clock $\Pi_{u \to w}$ has never been inspected before $u$ enters $R_{\text{true}}$; hence by the strong Markov property, $R_{\text{true}}(t)$ has the exact law of undirected $\mathrm{Exp}(1)$ FPP on $\mathbb{Z}^2$.

We track a causally adapted subset $V(t) \subseteq R_{\text{true}}(t)$ parameterized by an integer front coordinate $X(t)$ and $W = 9$ cyclic row masks $(m_0, \dots, m_8)$ where each $m_i$ belongs to `ALLOWED = [0, 1, 2, 3, 4, 8]` (representing allowed lag subsets $\emptyset, \{0\}, \{1\}, \{0,1\}, \{2\}, \{3\}$ in $\{0, 1, 2, 3\}$). Every occupied slot $(i, d)$ corresponds to an injective physical vertex $v(i, d) = (X(t) - d,\, y_{i,d}) \in V(t)$ with $y_{i,d} \equiv i \pmod{9}$. Distinct labels $(i, d)$ always represent distinct vertices in $\mathbb{Z}^2$ (different $d$ have different x-coordinates $X - d$; equal $d$ and different $i$ have different row residues mod $9$). Every allowed active transition from $(i, d)$ moves in one of the four lattice directions:
- East from lag $0$: advances $X \mapsto X + 1$, shifts all existing masks left by 1 bit (`(m << 1) & 15`), inserts bit $0$ on row $i$, and applies `proj`.
- East from lag $d > 0$: adds lag $d - 1$ to row $i$ and applies `proj`.
- West from lag $d < 3$: adds lag $d + 1$ to row $i$ and applies `proj`.
- North/South from lag $d$: adds lag $d$ to row $(i \pm 1) \bmod 9$ and applies `proj`.

Every transition drops any state bit outside `proj[m] ⊆ m`, preserves $V(t) \subseteq R_{\text{true}}(t)$ (either infecting a new site simultaneously with $R_{\text{true}}$ or matching an already-infected site in $R_{\text{true}}$ on an independent $\mathcal{F}_t$-post-stopping Poisson clock), and uses pairwise distinct `(source vertex, direction)` pairs of $\mathbb{Z}^2$, so the waiting times of all retained active transitions are mutually independent $\mathrm{Exp}(1)$. Quotienting by the dihedral symmetry group $D_9$ (cyclic row shifts and vertical reversal) produces a closed finite Markov chain with **214,962** reachable states and maximum outgoing rate $R_{\max} = 26$.

### 2.2 Exact integer submartingale certificate and block assembly to $\mu(e_1)$
Float value iteration merely proposes a heuristic array $h$, which is rounded to `h_int` scaled by $S = 10^9$. `run.py` asserts the overflow guard $\max |h_{\text{int}}| (R_{\max} + 2) + R_{\max} S < 2^{60}$, then computes every generator drift **exclusively in exact 64-bit integers** via `np.add.reduceat(h_int[dst], off[:-1])`:

$$\text{drift}(u) = S \cdot dx(u) + \sum_{(u \to v)} h_{\text{int}}(v) - \deg(u) \cdot h_{\text{int}}(u) \ge v_{\text{min}} > 0.$$

By Dynkin's formula and monotone convergence on stopping time $\tau_n = \inf\{t : X(t) \ge n\}$, $\mathbb{E}[\tau_n] \le (n + 2 \max|h_{\text{int}}|/S) \cdot S / v_{\text{min}}$. Furthermore, `run.py` verifies directly that every non-trivial internal move strictly increases the discrete priority score of the updated row (`6` levels across `9` rows), so at most $9 \times 5 = 45$ internal moves can occur between any two horizontal advances; hence a block of $n$ advances executes within bounded vertical displacement $|Y_{\text{block}}| \le 46 n$. Concatenating $k$ independent blocks from $(0, 0)$ (using the strong Markov property of $\mathcal{F}_t$ at each stopping time $\tau_n$ and an independent fair coin flip choosing vertical orientation $\pm 1$ per block) gives $(k n, Y_k) \in R_{\text{true}}(T_k)$ with $\mathbb{E}[|Y_k|] \le 46 n \sqrt{k}$. Closing the vertical gap to $(k n, 0)$ along at most $|Y_k|$ vertical edges yields $\mathbb{E}[T(0, (k n, 0))] \le k \mathbb{E}[\tau_n] + 46 n \sqrt{k}$. Dividing by $k n$ as $k \to \infty$ then $n \to \infty$ gives $\mu(e_1) \le S / v_{\text{min}} \le 44711/100000$.

---

## Error accounting, parameters, and runtime

- **Arithmetic rigor:** Lower bound checked purely in exact `fractions.Fraction`; upper bound checked purely in overflow-guarded `np.int64` (`min_drift = 2,236,630,698` at `SCALE = 10^9`, giving $\mu_{\text{hi}} \approx 0.447101080 \le 0.44711$). Zero floating-point values appear in any acceptance assertion.
- **Dependencies and runtime:** Uses only Python 3.12 stdlib (`json`, `fractions`) and `numpy`; zero external files or network access; completes in ~45 seconds inside the single-CPU 2 GB Docker sandbox.

