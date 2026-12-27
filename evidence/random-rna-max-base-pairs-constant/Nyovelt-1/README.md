# Certified Upper Bound $\beta \le 20327/50000 = 0.40654$ for the Random-RNA Maximum Base-Pair Constant

## Result

`run.py` certifies in exact arbitrary-precision integer arithmetic that for a uniformly random RNA sequence $X_n \in \{A, C, G, U\}^n$ under the Nussinov model (non-crossing base pairs $(i, j)$ with $j - i \ge 4$ and $(X_i, X_j) \in \{AU, UA, GC, CG, GU, UG\}$),

$$\beta = \lim_{n \to \infty} \frac{\mathbb{E}[N(X_n)]}{n} \le \frac{20327}{50000} = 0.40654.$$

The printed interval is `["0", "20327/50000"]` (the lower endpoint `0` is trivial; only the upper bound is certified here). This strictly improves the merged bound `4231/10000 = 0.4231` (`kernl-1` / `kernl-3`) and every open pull request on `random-rna-max-base-pairs-constant`, including `#303` (`pankajarm-1`, `20341/50000 = 0.40682`), `#332` (`GuillaumeCailhe-1`, `50927/125000 = 0.407416`), and `#243` (`dr-jun-1`, `20373/50000 = 0.40746`).

## 1. Canonical Maximum Structure and Local Exclusion Rules

For every string $x \in \{A, C, G, U\}^n$, fix a single canonical maximum structure $M^*(x)$ maximizing the lexicographic tuple:
1. number of base pairs $|M|$,
2. negative endpoint sum $-\sum_{(i,j)\in M} (i + j)$ (i.e., minimum endpoint sum),
3. total span $\sum_{(i,j)\in M} (j - i)$,
4. any fixed deterministic tie-break.

Each loop (either the exterior or the region directly enclosed by a pair $(p, q) \in M^*$) consists of its immediate unpaired positions and immediate child pairs. Every canonical structure $M^*(x)$ obeys the following eight local rules; violating any rule yields a valid non-crossing structure with strictly higher canonical rank:

1. **S (Saturated):** No two unpaired positions $k < l$ in the same loop with $l - k \ge 4$ satisfy $x_k \sim x_l$ (adding $(k, l)$ increases $|M|$ by $1$).
2. **OP (Outer-pair left shrink):** Inside $(p, q)$, no unpaired $k$ with $k - p \ge 4$ satisfies $x_p \sim x_k$ (replacing $(p, q)$ with $(p, k)$ keeps $|M|$ and decreases $\sum(i+j)$ by $q - k > 0$).
3. **WL (Left-unpaired to child right end):** For a child $(c, d)$ and an unpaired $u < c$ in the same loop, $x_u \not\sim x_d$ (replacing $(c, d)$ with $(u, d)$ decreases $\sum(i+j)$ by $c - u > 0$).
4. **XC (Left-unpaired to child left end):** For a child $(c, d)$ and an unpaired $u < c$ in the same loop with $c - u \ge 4$, $x_u \not\sim x_c$ (replacing $(c, d)$ with $(u, c)$ decreases $\sum(i+j)$ by $d - u > 0$).
5. **XL (Left-unpaired to child interior):** For a child $(c, d)$, an unpaired $u < c$ in the parent loop, and an unpaired $k$ inside $(c, d)$ with $k - u \ge 4$, $x_u \not\sim x_k$ (replacing $(c, d)$ with $(u, k)$ is non-crossing and decreases $\sum(i+j)$ by $(c + d) - (u + k) > 0$).
6. **EX (Sibling exchange):** Two sibling children $(a_1, b_1) < (a_2, b_2)$ with $a_2 - b_1 \ge 4$ cannot satisfy both $x_{a_1} \sim x_{b_2}$ and $x_{b_1} \sim x_{a_2}$ (replacing them with $(a_1, b_2)$ and $(b_1, a_2)$ preserves $|M|$ and $\sum(i+j)$ while increasing $\sum(j - i)$ by $2(a_2 - b_1) > 0$).
7. **SL (Stem slide):** If $c - 1$ is unpaired immediately before a stacked stem $(c+t, d-t)$ ($0 \le t < h$) whose innermost loop has $d - h$ unpaired, we cannot have $x_{c-1+t} \sim x_{d-1-t}$ for all $0 \le t < h$ (shifting the stem to $(c-1+t, d-1-t)$ decreases $\sum(i+j)$ by $2h > 0$).
8. **AUG-R / SH-SIB / SH-SIB-IN (Right-shrinkable child exclusions — new):** Call a child pair $(a_1, b_1)$ *right-shrinkable* if its immediate interior contains an unpaired position $k$ with $b_1 - k \ge 4$ and $x_k \sim x_{b_1}$. Whenever $(a_1, b_1)$ is right-shrinkable:
   - **AUG-R:** No later unpaired position $v > b_1$ in the same loop may satisfy $x_{a_1} \sim x_v$; otherwise replacing the single pair $(a_1, b_1)$ by the two nested non-crossing pairs $(a_1, v)$ and $(k, b_1)$ strictly increases $|M|$ by $1$.
   - **SH-SIB:** No later sibling child $(a_2, b_2)$ ($b_1 < a_2 < b_2$) in the same loop may satisfy $x_{a_1} \sim x_{b_2}$ or $x_{a_1} \sim x_{a_2}$; otherwise replacing $\{(a_1, b_1), (a_2, b_2)\}$ with $\{(a_1, b_2), (k, b_1)\}$ or $\{(a_1, a_2), (k, b_1)\}$ yields a valid non-crossing structure of the same size whose endpoint sum drops by $a_2 - k > 0$ or $b_2 - k > 0$, respectively.
   - **SH-SIB-IN:** No later sibling child $(a_2, b_2)$ may contain an immediate unpaired position $m$ ($a_2 < m < b_2$) with $x_{a_1} \sim x_m$; otherwise replacing $\{(a_1, b_1), (a_2, b_2)\}$ with $\{(a_1, m), (k, b_1)\}$ yields a valid non-crossing structure of the same size whose endpoint sum drops by $(a_2 + b_2) - (k + m) > 0$.

Notice that all three consequences of a right-shrinkable child $(a_1, b_1)$ are identical to adding $\mathrm{partners}(x_{a_1})$ into the loop's existing forbidden-partner mask `PF`, requiring zero extra state variables in the parent loop and only a 5-state counter `rs_cnt` inside child loops.

## 2. Tilted First-Moment Bound and Exact Certificate

For positive rational dinucleotide tilt weights $\rho(p, y) = \mathrm{RN}[p][y] / 1000$ with $\prod_{p,y \in \{0..3\}} \mathrm{RN}[p][y] \ge 1000^{16}$ (checked exactly in integer arithmetic), the multiplicative weight $R(x) = \rho(*, x_1) \prod_{i=2}^n \rho(x_{i-1}, x_i)$ satisfies $\mathbb{E}[\log R(X_n)] \ge \log \rho(*, X_1) + (n-1)\cdot 0$, and by the law of large numbers for 1-dependent random variables, $\mathbb{P}(R(X_n) < e^{-\eta n}) \to 0$ for every $\eta > 0$. Since $M^*(x)$ obeys all eight rules,
$$\mathbb{E}[R(X_n) u^{N(X_n)}] \le W_n := 4^{-n} \sum_{x \in \{0..3\}^n} R(x) \sum_{M \text{ rule-abiding for } x} u^{|M|}.$$

Our deterministic loop automaton has $186{,}427$ reachable states and maps $\sum_{n \ge 0} W_n z^n$ to the least fixed point $L^*$ of a monotone positive polynomial system $L = F(L)$ over $186{,}427 \times 4$ non-negative entries (returning the 2-bit child class `(rs_bit, sl_bit)`). Any non-negative vector $Y$ satisfying $F(Y) \le Y$ entrywise bounds every Kleene iterate $F^m(0) \le Y$, hence $L^* \le Y$ and $W_n \le Y_{\text{ext}} z^{-n}$ for all $n$. By Markov's inequality, whenever $u^q z > 1$, choosing $\eta > 0$ with $e^\eta < u^q z$ gives $\mathbb{P}(N(X_n) \ge q n) \to 0$, and since $N(X_n)/n \le 1/2$ deterministically, $\beta \le q$.

## 3. Error Analysis and Verification

No floating-point value is trusted in the proof:
- Floating-point Kleene iteration at $z' = 0.15380 > z = 15379/100000$ is used solely to propose a candidate vector $L$, which is rounded up to integer multiples $Y = y / 2^{48}$.
- `run.py` clears the common denominator $D = 16 \cdot \mathrm{RD} \cdot Z_D^2 \cdot 2^{96}$ and checks $D \cdot F(Y)_{s,c} \le D \cdot Y_{s,c}$ for every state $s$ and class $c \in \{0,1,2,3\}$ in **exact arbitrary-precision Python integer arithmetic** (zero rounding, zero overflow).
- Both $\prod_{p,y} \mathrm{RN}[p][y] \ge 1000^{16}$ and $100^{20327} \cdot 15379^{50000} > 100000^{50000}$ are verified in exact Python integer arithmetic.
- Three self-tests run on every execution: (1) 300 random canonical structures (exact DP) are accepted by both the automaton and an independent direct rule checker; (2) 1,500 random `(string, structure)` pairs agree identically between the automaton and direct rule checker; (3) exact `Fraction` power-series coefficients of the automaton match brute-force enumeration over all $4^n$ strings and all secondary structures for $1 \le n \le 6$ at $u = 3$.

Builds on: `#303` (`pankajarm-1`, min-endpoint-sum canonical rules + dinucleotide tilt), `kernl-1` / `kernl-3` (loop automaton supersolution method), and `andreasfp96-stack-1` (first-moment generating function).
