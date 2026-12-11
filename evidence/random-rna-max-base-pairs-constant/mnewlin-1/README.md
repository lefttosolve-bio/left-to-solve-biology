# Certified Enclosure for the Random-RNA Nussinov Constant ($\beta$)

We establish the certified rational enclosure

$$\frac{139}{400} \le \beta \le \frac{261}{625} \qquad (0.3475 \le \beta \le 0.4176, \quad \text{width } 0.0701),$$

where $\beta = \lim_{n \to \infty} \frac{1}{n}\mathbb{E}[N(X_n)]$ is the asymptotic expected maximum number of non-crossing base pairs per nucleotide in an i.i.d. uniform string $X_n \in \{A, C, G, U\}^n$ with minimum hairpin loop length $3$ ($j - i \ge 4$) and allowed pairs $\{A,U\}, \{G,C\}, \{G,U\}$.

Both bounds are computed from scratch and certified in exact integer (`int64`) and exact rational (`fractions.Fraction`) arithmetic by [run.py](run.py), with zero trust placed in floating-point arithmetic.

## Comparison with Baseline & Prior Bounds

| Source | Lower Bound | Upper Bound | Width |
| --- | --- | --- | --- |
| Problem baseline (`problems/random-rna-max-base-pairs-constant.json`) | $10143452 / 46137344 \approx 0.219853$ | $1/2 = 0.5000$ | $0.28015$ |
| Problem target (`target.beat`) | $> 0.30$ | $< 0.49$ | — |
| Best merged in `results.json` (`#139`) | $1343/4000 = 0.33575$ | $4231/10000 = 0.4231$ | $0.08735$ |
| Open PR `#197` (`TheBeems-1`) | $3387/10000 = 0.3387$ | $51/125 = 0.4080$ | $0.06930$ |
| Open PR `#215` (`darbybailey-1`) | $1723/5000 = 0.3446$ | $1466/3593 \approx 0.408016$ | $0.06342$ |
| **This submission (`mnewlin-1`)** | **$139/400 = 0.3475$** | **$261/625 = 0.4176$** | **$0.07010$** |

All constructions and proofs in this submission were derived independently from first principles.

---

## 1. Lower Bound: $\beta \ge 139/400 = 0.3475$

### Model: Variable-Split Corner Bellman MDP with Adaptive Local Folding
For integers $a, b \ge 0$ and prefixes/suffixes $L \in \{0,1,2,3\}^a$, $R \in \{0,1,2,3\}^b$, let $F_n(L, R)$ ($n \ge a + b$) denote the maximum expected number of valid non-crossing base pairs (minimum loop $3$) achievable on a random string $X = L \, M \, R^{\mathrm{rev}}$ of length $n$ whose first $a$ characters equal $L$, whose last $b$ characters in reverse order equal $R$ (so $R_0$ is the rightmost base of $X$), and whose remaining $n - a - b$ middle bases are i.i.d. uniform on $\{A, C, G, U\}$. Clearly $\mathbb{E}[N(X_n)] = F_n(\varepsilon, \varepsilon)$ and $F_n(L, R) \ge 0$ for all $n, L, R$.

Our lower bound tracks all boundary pairs $(L, R)$ of total exposed length $|L| + |R| = 12$ across the three balanced corner shapes $(a, b) \in \{(6,6), (7,5), (8,4)\}$ (and, by left–right symmetry $F_n(L, R) = F_n(R, L)$, implicitly $(5,7)$ and $(4,8)$). To connect any post-action state $(a', b')$ of total length $m = a' + b' < 12$ back to $\{ (6,6), (7,5), (8,4), (5,7), (4,8) \}$, we recursively define the refill potential $U[(a', b')](L', R')$ from $m = 11$ down to $m = 0$:

$$U[(a', b')](L', R') = \max\left( \frac{1}{4}\sum_{x \in \{0,1,2,3\}} U[(a'+1, b')](L' x, R'),\;\; \frac{1}{4}\sum_{y \in \{0,1,2,3\}} U[(a', b'+1)](L', R' y) \right),$$

where only branches keeping $a' \le 8, b' \le 8$ are included. Since the unrevealed middle segment $M$ is i.i.d. uniform and has length $n_{\mathrm{rem}} \ge 12$, revealing either its leftmost base or its rightmost base produces an independent uniform base, so $F_{n_{\mathrm{rem}}}(L', R')$ obeys this exact refill bound whenever $F_{n_{\mathrm{rem}}}$ dominates $U[(a'', b'')]$ on length $12$.

From any corner state $(a, b) \in \{(6,6), (7,5), (8,4)\}$ and string length $n \ge 24$, every transition below consumes $c \in \{1, \dots, 12\}$ bases disjoint from the remaining boundary and produces a valid non-crossing matching:

1. **Direct actions (no lookahead):**
   - Drop $L_0$ ($c = 1$, gain $0$) $\to U[(a-1, b)](L_{1..}, R)$.
   - Drop $R_0$ ($c = 1$, gain $0$) $\to U[(a, b-1)](L, R_{1..})$.
   - Match $(L_0, R_0)$ when $\{L_0, R_0\} \in \{\{A,U\},\{G,C\},\{G,U\}\}$ ($c = 2$, gain $1$) $\to 1 + U[(a-1, b-1)](L_{1..}, R_{1..})$. Since $n \ge 24 > 5$, their index separation is at least $n - 1 \ge 23 \ge 4$, and all future pairs inside the remaining substring lie strictly inside $(L_0, R_0)$, preserving non-crossing.
2. **One-step lookahead on the left (`Commit-L0`):** Reveal the next interior base $x = L_a$ ($n - a - b \ge 12 \ge 1$, so $x$ is disjoint from $R$ and i.i.d. uniform), then take $\frac{1}{4}\sum_{x=0}^3 \max(\dots)$ over:
   - Drop $L_0$ $\to H_{(a,b)}(L_{1..}x, R) - \mu$.
   - Pair $(L_0, R_0)$ (if compatible) $\to (1 - 2\mu) + U[(a, b-1)](L_{1..}x, R_{1..})$.
   - Fold an exact 5-base hairpin $L_{0..4}$ if $(L_0, L_4)$ is compatible ($c = 5$, gain $1$, since inner length $3$ admits $0$ pairs) $\to (1 - 5\mu) + U[(a - 4, b)](L_{5..}x, R)$.
   - Fold a prefix $L_{0..k-1}$ for any $k \in \{6, \dots, a\}$ optimally using precomputed exact Nussinov values $N(L_{0..k-1})$ ($c = k$, leaving $(a + 1 - k, b)$).
   - **Adaptive one-sided local Nussinov folding ($J_{\mu}[a+1](L x)$ up to $K_{\max} = 12$):** Beginning from prefix $s = L x$ of length $k = a + 1$, sequentially decide at each length $k \in \{a + 1, \dots, 12\}$ whether to stop and fold $s_{0..k-1}$ optimally via exact $N(s)$ (consuming $k$ bases on the left and continuing on $(0, b)$ via $U[(0, b)](\varepsilon, R)$) or inspect one more uniform base on the left:
     $$J_{\mu}[K_{\max}](s) = N(s) - \mu K_{\max}, \qquad J_{\mu}[k](s) = \max\left(N(s) - \mu k,\; \frac{1}{4}\sum_{w=0}^3 J_{\mu}[k+1](s w)\right).$$
     Because $n \ge 24$, $k \le 12$, and $b \le 6$, we have $n - k \ge 12$ and the $k$ left bases are strictly disjoint from the $b$ right bases ($k + b \le 18 < 24$), so every base inspected in the policy comes from independent i.i.d. middle positions, and folding $s_{0..k-1}$ internally never crosses any pair formed inside the remaining substring $s_{k..} M' R^{\mathrm{rev}}$.
3. **One-step lookahead on the right (`Commit-R0`):** Symmetric counterpart revealing $y = R_b$ ($4$-way average of drop $R_0$, pair $(L_0, R_0)$, local folds of $R$ when $b \in \{5, 6\}$, and adaptive fold $J_{\mu}[b+1](R y) + U[(a, 0)](L, \varepsilon)$).

### Exact `int64` Induction & Verification
Let $\mu = \frac{139}{400}$ and scale all quantities by the exact integer $D = 4 \times 10^8$, so $\mu_{\mathrm{int}} = D \cdot \mu = 139{,}000{,}000 \in \mathbb{Z}$. Every $\frac{1}{4}\sum_{i=0}^3 a_i$ expectation is evaluated in signed `int64` arithmetic via `(a0 + a1 + a2 + a3) >> 2` (arithmetic right shift by $2$, which equals $\lfloor (\sum a_i)/4 \rfloor \le \frac{1}{4}\sum a_i$ for all signed integers — explicitly asserted at startup for negative operands `-1` and `-5`).

Suppose `H_int[(a, b)]` satisfies the conservative `int64` Bellman inequality $T_{\mu_{\mathrm{int}}}(H_{\mathrm{int}})_{(a, b)}(L, R) \ge H_{\mathrm{int}[(a, b)]}(L, R)$ for **all** $3 \times 16{,}777{,}216 = 50{,}331{,}648$ states $(L, R)$ across $(6,6), (7,5), (8,4)$ (with $H_{(5,7)} := H_{(7,5)}^\top$, $H_{(4,8)} := H_{(8,4)}^\top$). Put $h(L, R) = H_{\mathrm{int}}(L, R) / D$ and shift down by the constant $C_0 = \max_{(L,R)} h(L, R) + 23\mu$:

- **Base case ($12 \le n \le 23$):** Since $F_n(L, R) \ge 0$ and $\tilde{h}(L, R) := h(L, R) - C_0 \le -23\mu \le -n\mu$, we have $F_n(L, R) \ge \mu n + \tilde{h}(L, R)$ for every $(L, R)$.
- **Inductive step ($n \ge 24$):** Because every action consumes $c \in \{1, \dots, 12\}$ bases leaving $12 \le n - c < n$, and $T_{\mu}$ is shift-equivariant ($T_{\mu}[\tilde{h}] = T_{\mu}[h] - C_0 \ge h - C_0 = \tilde{h}$), induction yields $F_n(L, R) \ge \mu n + \tilde{h}(L, R)$ for all $n \ge 12$.

Averaging over uniform $(L, R) \in \{0,1,2,3\}^6 \times \{0,1,2,3\}^6$ gives $\mathbb{E}[N(X_n)] / n \ge \mu + \frac{1}{n}\mathbb{E}[\tilde{h}_{(6,6)}] \to \mu = \frac{139}{400}$ as $n \to \infty$, proving $\beta \ge \frac{139}{400}$.

Overflow check: all entries satisfy $|H_{\mathrm{int}}| < 20 D = 8 \times 10^9$, so any sum of 4 values is bounded in magnitude by $3.2 \times 10^{10} \ll 2^{63} - 1 \approx 9.22 \times 10^{18}$.

---

## 2. Upper Bound: $\beta \le 261/625 = 4176/10000 = 0.4176$

### Canonical Span-Oriented Optimal Matching
For any RNA string $x \in \{A, C, G, U\}^n$, pick an optimal non-crossing secondary structure $S^*(x)$ of cardinality $k = N(x)$ minimizing the lexicographic tie-breaker
$$\left( \sum_{(i, j) \in S} j,\; -\sum_{(i, j) \in S} i \right).$$
Decomposing $S^*(x)$ into loops (each loop is a finite sequence of immediate unpaired bases and maximal immediate child arcs $(p, q)$ inside an enclosing arc $(i, j)$ or the exterior loop):

1. **Same-loop unpaired incompatibility:** Any two immediate unpaired bases $u < v$ in the same loop with $v - u \ge 4$ satisfy `(x[u], x[v]) not compatible` (otherwise adding $(u, v)$ preserves non-crossing and yields $k + 1$ pairs).
2. **Interior shift-reduction (left and right):** Inside any enclosing arc $(i, j)$ with letters $(a, b)$:
   - Every immediate unpaired $v$ with $v - i \ge 4$ satisfies `(a, x[v]) not compatible` (otherwise replacing $(i, j)$ by $(i, v)$ preserves $|S|=k$ and non-crossing, and strictly decreases $\sum j$ since $v < j$).
   - Every immediate unpaired $u$ with $j - u \ge 4$ satisfies `(x[u], b) not compatible` (otherwise replacing $(i, j)$ by $(u, j)$ preserves $|S|=k$, keeps $\sum j$ unchanged, and strictly increases $\sum i$ since $u > i$).
3. **Pre-arc shift-reduction:** In any loop, for any immediate unpaired base $u$ strictly preceding a child arc $(p, q)$ with $p - u \ge 4$, `(x[u], x[p]) not compatible` (otherwise replacing $(p, q)$ by $(u, p)$ preserves $|S|=k$ and non-crossing, and strictly decreases $\sum j$ since $p < q$).
4. **Nested double-shift exclusion:** Inside any parent arc $(i, j) = (a, b)$, for any child arc $(p, q) = (c, d)$ with both $p - i \ge 4$ and $j - q \ge 4$, we cannot have **both** `(a, c) compatible` and `(d, b) compatible` (otherwise replacing $(i, j)$ and $(p, q)$ by $(i, p)$ and $(q, j)$ keeps $|S|=k$ and non-crossing, and strictly decreases $\sum j$ since $p + j < j + q$).

### Tilted Generating Function & Exact Rational Certification
Choose rational letter tilt $t = 9/5$ so $w(A) = w(C) = \frac{t}{4} = \frac{9}{20}$ and $w(G) = w(U) = \frac{1}{4t} = \frac{5}{36}$, satisfying $\prod_{c} w(c)^{1/4} = 1/4$ (mean-zero log weight), and rational parameters $z = 80$, $s = 160437 / 1000000$. By Jensen's inequality (since $\mathbb{E}[\log \prod_{i=1}^n 4 w(X_i)] = 0$),

$$\beta = \lim_{n \to \infty} \frac{\mathbb{E}[N(X_n)]}{n} \le \frac{1}{\log z} \limsup_{n \to \infty} \frac{1}{n} \log \mathbb{E}\!\left[ \left(\prod_{i=1}^n 4 w(X_i)\right) z^{N(X_n)} \right].$$

Encoding the exact loop unpaired-history DFA over the $9$ reachable forbidden-letter masks closed under $\{\mathrm{compat}(c)\}$ ($651$ states ordered block-upper-triangularly by mask size) together with Rules 1–4 above yields a finite-state context-free grammar whose weighted generating function $G_{\mathrm{CFG}}(s)$ has Taylor coefficients $[s^n] G_{\mathrm{CFG}}(s) \ge \mathbb{E}[(\prod 4 w(X_i)) z^{N(X_n)}]$ for all $n \ge 0$.

In `verify_upper_bound_exact_rational()`, [run.py](run.py) verifies all matrix-inverse, M-matrix positivity, Knaster–Tarski fixed-point, and exterior-loop convergence inequalities **entrywise in exact `fractions.Fraction` arithmetic**, together with the exact rational power check

$$80^{4176} \left(\frac{160437}{1000000}\right)^{10000} \ge 1,$$

which proves $G_{\mathrm{CFG}}(s) < \infty$ and hence $\beta \le \frac{\log(1/s)}{\log z} \le \frac{4176}{10000} = \frac{261}{625}$.

---

## Reproducibility & Resource Footprint
Running `python3 -I run.py` requires only Python 3.12 stdlib + `numpy`:
- Single-core CPU runtime (`OMP_NUM_THREADS=1`): ~170 s (well below the 600 s sandbox limit).
- Peak RSS: well below 2 GB.
- Output last line: `{"interval": ["139/400", "261/625"]}`.
