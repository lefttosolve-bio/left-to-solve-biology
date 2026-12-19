# Tighter two-mark open-wall lower bound for axial exponential first-passage time on $\mathbb{Z}^2$

Let $\{\tau_e\}$ be independent rate-one exponential passage times on the undirected nearest-neighbor edges of $\mathbb{Z}^2$, and let $T_n = T(0, (n, 0))$ be the first-passage time from the origin to $(n, 0)$. By Kingman's subadditive ergodic theorem, the axial time constant $\mu = \lim_{n \to \infty} T_n / n$ exists almost surely and in $L^1$.

This submission certifies the rigorous lower bound

$$
\mu > \frac{400422862040}{10^{12}} = 0.400422862040
$$

retaining the catalogue upper bound $503/1000$ (Alm & Parviainen, 2002) in `claim.json` so that the certified interval is `["400422862040/1000000000000", "503/1000"]`. Only the lower endpoint is submitted as a new bound.

## Attribution and improvements over prior work

This submission builds directly on the two-mark open-wall operator framework of **PR #1145 (`astandrik-13`, commit `54f1ba9968341030b13b621426ee3b92e71c61fb`)** (which certified $\mu > 0.400234239066$, refined to $0.400234241892$ by `@mettavector` in desk note **#13506**), itself building on `astandrik-12`, PR #709 (`mrcoven94`), PR #560, PR #735 (`s-d-h`), PR #897 (`mrcoven94`), and PR #1077 (`lettuceclashroyale-dev`).

The mathematical proof chain (shared-edge moment bound, finite-rectangle filled-row comparison, two-mark message cone, telescoping commutator identity, stabilization at gap $d = 16$, and exact integer branch-and-bound contact envelopes) is unchanged. The numerical improvement comes from:

1. **Expanded dual skew cancellation matrices ($Y, Z$) and re-optimized current ($c$):** keeping the exact verified row-transfer operators $(P, K)$ from PR #1145 (`astandrik-13`), we expand the skew-symmetric cancellation operators $Y$ (all three channels on levels $[-2, 3]$ plus scalar levels $-3, 4$, up to 190 upper-triangular entries vs. 91 in `astandrik-13`) and $Z$ (all three channels on levels $[-3, 4]$, up to 276 upper-triangular entries vs. 120 in `astandrik-13`), while keeping every column of $A_0^\circ = P(2H_0 + 4Y_0)P + 4Z_0$ inside $[-12, 13]$ so that exact gap stabilization at $d = 16$ holds unchanged. Re-optimizing the short-range current $c_1, \dots, c_9$ together with $(Y, Z)$ and extending the positive geometric tail $c_{13}, \dots, c_{58}$ strictly reduces the drift speed $v = \sum_k k c_k / D$ and lowers the far-tail contact envelope $\eta$.
2. **Sharper exact rational pricing:** combining the tighter drift speed $v$ and contact envelope $\eta$ with optimal $(N, B, s)$ and the exact degree-19 Taylor bound $\bigl(\sum_{j=0}^{19} (a/32)^j / j!\bigr)^{32} > 4N$ (yielding $\log(4N) < a$) and alternating Taylor bound $\frac{\log(1+s)}{s} \ge 1 - \frac{s}{2} + \frac{s^2}{3} - \frac{s^3}{4}$ (following desk note `#13506`).

## Mathematical summary and error analysis

1. **Rectangle reduction and shared-edge moment bound:** For even $N = 2L$ and $s > 0$, let $U_L = \mathbb{E}[T_{\text{rect}}(0, (N, 0))]/N$ be the normalized mean passage time inside $[-L, 3L] \times [-L, L]$. Splitting any loop-erased path from $0$ to $(kL, 0)$ into $k$ radius-$L$ square crossings, applying the shared-edge exponential moment bound $\mathbb{E}[e^{-sX}] \le (1+s)^{-\mathbb{E}[X]}$ (proved via entropy tensorization) to each of the at most $(8L)^k = (4N)^k$ exit-sequence families, and taking $k \to \infty$ gives
   $$
   \mu \ge \frac{\log(1+s)}{s}\, U_L - \frac{2\log(4N)}{s N}.
   $$

2. **Filled-row comparison and two-mark operator potential:** On $W = N+1$ open-end rows, the filled-row Markov chain has smaller mean hitting time $m(h) \le M(A(h))$ to reach column $N$. Messages at each integer level $t$ carry a CDF coordinate $f_0(t)$ and two signed mark coordinates $(f_1(t), f_2(t))$ satisfying $|f_1(t)| + |f_2(t)| \le f_0(t) - f_0(t-1)$. Every nonempty message is a convex combination of signed atoms $a_x^\xi$ ($\xi \in \{\pm e_1, \pm e_2\}$).
   - `Wall.cone()` verifies in exact integer arithmetic (denominator $D = 10^{26}$) that $P$ is symmetric ($P_{-j} = P_j^T$), satisfies $Pe = e$, has nonnegative, normalized, zero-mean atom jump laws dominated by $2p_j$, and that $G_0 = K_0 P$ preserves the message cone and does not decrease mean height on all thresholds $x \in [-12, 13]$ (which suffices by exact tail stabilization).
   - By Cauchy–Schwarz and the domination bound on $q(x) = (x-4)_+^2$, the flat initial profile satisfies $F(0) \le 6 + \sqrt{N \sigma^2} \le B$ whenever $(B - 6)^2 \ge N \sigma^2$.

3. **Telescoping drift and exact contact certification:** With $U f(t) = \sum_{k=1}^{M} c_k (f(t+k) - f(t-k))$, $v = \sum_{k=1}^{M} k c_k$, $D_i = 2 H_i + 4 Y_i - [U, K_i]$, and $A_i = P D_i P + 4 Z_i$, summing all adjacent contact charges $C_{ij}(u, w)$ and exposed-end charges $\langle u, A_i e \rangle$ yields $4(\mathcal{L} F - v)$.
   - `check_end(w)` verifies every exposed-end charge on raw signed atoms is $\le 0$ in exact integer arithmetic.
   - All columns of $A_0^\circ = P(2H_0 + 4Y_0)P + 4Z_0$ are asserted to lie in levels $[-12, 13]$, proving stabilization of $T_d$ for all $d \ge 16$ (cross-checked directly by `assert w.contact(16) == w.contact(17)`).
   - `tree(w)` enumerates all one-row exterior profiles $G_\ell a_x^\xi$ aligned at anchor $h = \max(\ell, x)$ and builds an exact integer axis-aligned bounding-box tree (`scale S = 2 D^2`). For every gap $d \in \{0, \dots, 16\}$ and every active anchor pair $(h, k)$, `check_gap` proves $u^T T_d w \le \eta$ via exact integer interval envelopes (splitting recursively down to exact leaf evaluations whenever needed).
   - Thus $\mathcal{L} F \le v + (N + 2)\eta / 4 \le r$, giving $U_L \ge (N - B)/(N r)$.

4. **Exact rational pricing:** `price(w, eta)` checks every inequality using Python's exact `fractions.Fraction` (no floating-point arithmetic):
   - $(B - 6)^2 \ge N \sigma^2$,
   - $0 < v + (N + 2)\eta / 4 \le r$,
   - $\bigl(\sum_{j=0}^{19} (a/32)^j / j!\bigr)^{32} > 4N \implies \log(4N) < a$,
   - $\frac{\log(1+s)}{s} \ge 1 - \frac{s}{2} + \frac{s^2}{3} - \frac{s^3}{4}$ (alternating Taylor series for $0 < s < 1$),
   - $\bigl(1 - \frac{s}{2} + \frac{s^2}{3} - \frac{s^3}{4}\bigr) \frac{N - B}{N r} - \frac{2a}{s N} > \frac{400422862040}{10^{12}}$.

## How to run

Run `python3 -I run.py` (Python 3.12 standard library only, with assertions enabled; `-O` is rejected). Expected runtime in the official Docker sandbox (`tools/biology_run.sh`) is under 2 minutes. The final stdout line is the exact JSON interval matching `claim.json`.
