# Certified Enclosure `339/1000 <= beta <= 2113/5000` (`0.339 <= beta <= 0.4226`) for Random RNA Maximum Base Pairs

This submission rigorously certifies the two-sided rational enclosure
$$\frac{339}{1000} = 0.339 \le \beta \le \frac{2113}{5000} = 0.4226 \qquad (\text{width } 0.0836)$$
for the Nussinov constant $\beta = \lim_{n\to\infty} \mathbb{E}[N(X_n)]/n$ over uniform 4-letter RNA strings $\{A,C,G,U\}^n$ with allowed pairs $\{A,U\}, \{G,C\}, \{G,U\}$ and minimum hairpin loop length 3.

It strictly improves **both** ends of the current merged record `[1343/4000, 4231/10000]` (`[0.33575, 0.4231]`, width `0.08735`, PR #139 `kernl-3`):
- **Lower bound:** `0.33900 > 0.33575` (`+0.00325` improvement)
- **Upper bound:** `0.42260 < 0.42310` (`-0.00050` improvement)

## Part 1: Upper Bound (`beta <= 2113/5000 = 0.4226`)

For every RNA sequence $x \in \{A,C,G,U\}^n$, pick the canonical maximum secondary structure $M^*(x)$ maximizing lexicographically:
1. the number of base pairs $|M|$,
2. the total span $\sum_{(i,j)\in M} (j - i)$,
3. minus the sum of left endpoints $-\sum_{(i,j)\in M} i$.

Every canonical structure $M^*(x)$ satisfies four local necessary conditions:
- **(S) Same-loop saturation:** no two unpaired bases $a < b$ in the same loop with $b - a \ge 4$ can pair.
- **(W) Parent-loop widening:** for any pair $(i,j)$ in loop $L$ and unpaired base $k \in L$, $x_k$ cannot pair with $x_j$ if $k < i$, and cannot pair with $x_i$ if $k > j$.
- **(W-shift-L1) Left-shift into trailing inner base:** if $(i,j)$ is in loop $L$, $j-1$ is unpaired inside $(i,j)$, and $k < i$ is unpaired in $L$, then $x_k$ cannot pair with $x_{j-1}$. Otherwise replacing $(i,j)$ by $(k, j-1)$ creates no crossings (all inner pairs of $(i,j)$ end at $\le j-2$ and all pairs of $L$ between $k$ and $i$ are nested inside $(k, j-1)$), has span $(j-1)-k = (j-i)+(i-k-1) \ge j-i \ge 4$, and either strictly increases span (if $i-k \ge 2$) or preserves span while strictly decreasing the left endpoint ($k = i-1 < i$).
- **(W-shift-R1) Right-shift into leading inner base:** if $(i,j)$ is in loop $L$, $i+1$ is unpaired inside $(i,j)$, and $k \ge j+2$ is unpaired in $L$, then $x_{i+1}$ cannot pair with $x_k$. Otherwise replacing $(i,j)$ by $(i+1, k)$ creates no crossings and strictly increases span by $k - j - 1 \ge 1$.

A 2,588-state loop automaton tracks each inner loop's leading/trailing boundary types `(lt, tt) in {0..4}^2` and enforces all four rules exactly. `run.py` verifies:
1. Exact agreement between the automaton generating series and brute-force enumeration over all $4^n$ strings and all secondary structures for $n \le 7$, plus exact DP verification of all four rules on 200 random strings.
2. An exact arbitrary-precision integer supersolution $F(Y) \le Y$ at $u = 80$, $z = 62779/400000$, proving $\mathbb{E}[u^{N(X_n)}] \le E_0 z^{-n}$ for all $n$.
3. Exact integer comparison $80^{2113} \cdot 62779^{5000} \ge 400000^{5000}$, proving $\beta \le \log(1/z)/\log(u) \le 2113/5000$.

## Part 2: Lower Bound (`beta >= 339/1000 = 0.339`)

Write $n = 2m + 3$, $X = x_1 \dots x_m$, and $Y = x_n, x_{n-1}, \dots, x_{m+4}$. We augment the lookahead-$H=5$, offset-$[-D, D]$ ($D = 30$) zipper alignment policy with **local $k$-mer Nussinov folds** ($k \in \{5,6,7,8,9\}$) on skipped runs of $X$ or $Y$:
- **Zipper match:** pair $(x_p, y_q)$ as $(p+1, n-q)$ (`+1` pair, advances $p,q$ by 1).
- **Skip X / Skip Y:** advance $p$ or $q$ by 1 (`0` pairs).
- **Local $k$-mer fold on $X$ (or $Y$):** consume the next $k$ letters $X[p..p+k-1]$ (knowing the visible prefix $X[p..p+4]$ and revealing $k-5$ fresh independent letters), place the optimal Nussinov secondary structure strictly within $[p+1, p+k]$, advance $p \to p+k$ ($o \to o+k$), and fill the next $H=5$ window with fresh independent letters. Because $[p+1, p+k]$ lies strictly between earlier and later zipper endpoints on $X$ and strictly to the left of $m+1$, local fold pairs never cross any zipper pair or any other local fold.

Exploiting the exact symmetry $V(-o, x_w, y_w) = V(o, y_w, x_w)$, the state space reduces to $31 \times 1024^2 = 32{,}505{,}856$ states (`o in 0..30`, with exact symmetry checked at `o = 0`). `run.py` computes the exact integer local-fold expectations $\sum_{\text{suffix}} N(x_w \| \text{suffix})$ for $k=5..9$, checks policy validity on 200 random strings, verifies an explicit `int64` overflow bound, and checks $1024 \cdot (T(V) - V) \ge 0$ in **exact `int64` arithmetic** at $\lambda = 339/500$. By optional stopping at $\tau = \inf\{t : \max(c_x, c_y) \ge m - 9\} \le 2m$, $\mathbb{E}[N(X_{2m+3})] \ge \lambda(m - 9 - D/2) - O(1)$, proving $\beta \ge \lambda/2 = 339/1000$.
