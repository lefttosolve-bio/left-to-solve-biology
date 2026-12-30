# Certified Two-Sided Enclosure for the Random RNA Nussinov Constant ($\beta$)

## Result

We prove rigorously in **100% exact integer and rational arithmetic** (zero floating-point trust) that the Nussinov constant $\beta = \lim_{n \to \infty} \mathbb{E}[N(X_n)] / n$ for uniform random RNA over $\{A, U, G, C\}$ with minimum hairpin loop 3 and valid base pairs $\{AU, GC, GU\}$ satisfies

$$\frac{841}{2500} = 0.3364 \le \beta \le \frac{2167}{5000} = 0.4334.$$

This beats both targets ($L > 0.30$ and $U < 0.49$) simultaneously and achieves the milestone enclosure width $U - L = 0.0970 < 0.10$.

## Mathematical Proof

### 1. Lower Bound: $\beta \ge 841/2500 = 0.3364$ (Symmetric Two-Stream MDP + Exact Integer Lyapunov Certificate)

For any $n \ge 1$, consider a uniform random RNA string of length $2n + 3$ decomposed as
$$Z_{2n+3} = X_n \cdot W_3 \cdot Y_n^{\mathrm{rev}},$$
where $X_n = x_1 \cdots x_n$, $W_3$ (3 padding bases), and $Y_n = y_1 \cdots y_n$ are i.i.d. uniform over $\{A, U, G, C\}$.

Any non-crossing bipartite matching between $X_n$ and $Y_n$ — a sequence of pairs $(i_1, j_1), \dots, (i_m, j_m)$ with $1 \le i_1 < \cdots < i_m \le n$, $1 \le j_1 < \cdots < j_m \le n$, and $\{x_{i_r}, y_{j_r}\} \in \{\{A,U\}, \{G,C\}, \{G,U\}\}$ — corresponds to the secondary structure $\{(i_r, \, 2n + 4 - j_r)\}_{r=1}^m$ on $Z_{2n+3}$:
- Every pair satisfies $(2n + 4 - j_r) - i_r - 1 \ge (n + 4) - n - 1 = 3$ (minimum hairpin loop 3 holds automatically).
- For $r < s$, $i_r < i_s < 2n + 4 - j_s < 2n + 4 - j_r$, so no two pairs cross.

We construct a finite-state two-stream streaming policy with lookahead $k = 5$ on both $X$ and $Y$ (state space $S = \{0,1,2,3\}^5 \times \{0,1,2,3\}^5$, $|S| = 4^{10} = 1{,}048{,}576$). At state $s = (x, y)$, the policy chooses among:
- **Match** (when $\{x_0, y_0\}$ is a valid base pair): record 1 pair ($r = 1$), consume 1 base from $X$ and 1 base from $Y$ ($c = 2$), drawing 2 fresh uniform bases (16 equiprobable transitions).
- **Advance $X$**: $r = 0$, $c = 1$, consume 1 base from $X$ (4 equiprobable transitions).
- **Advance $Y$**: $r = 0$, $c = 1$, consume 1 base from $Y$ (4 equiprobable transitions).
- **Symmetric tie-break** (on diagonal states $x = y$ when unmatched): advance $X$ or $Y$ with probability $1/2$ each ($r = 0$, $c = 1$, 8 equiprobable transitions).

Enforcing exact symmetry under swapping $(x, y) \leftrightarrow (y, x)$ guarantees that the stationary consumption rates of $X$ and $Y$ are identically equal, so stopping when $\max(i, j)$ reaches $n - k + 1$ wastes only $o(n)$ bases by the ergodic theorem.

**Exact Integer Certification:** Let $L = p/q = 841/2500$. Using untrusted float64 relative value iteration solely as a hint, `run.py` constructs an exact symmetric integer potential $h_{\mathrm{int}} : S \to \mathbb{Z}$ (scaled by $D = 10^8$) and verifies in **100% exact `int64` integer arithmetic** (with an explicit overflow guard ensuring all intermediate values lie below $2^{61}$) that for **every single state** $s \in S$, the chosen symmetric action $a = \pi(s)$ satisfies
$$16 q \big(\mathbb{E}[h_{\mathrm{int}}(s') \mid s, a] - h_{\mathrm{int}}(s)\big) + 16 D \big(q \cdot r(s, a) - p \cdot c(s, a)\big) \ge 0.$$
Summing over $t = 0, \dots, T-1$ and dividing by $\mathbb{E}[\sum_{t < T} c_t]$ as $T \to \infty$ yields $\beta \ge 841/2500 = 0.3364$.

### 2. Upper Bound: $\beta \le 2167/5000 = 0.4334$ (Exact First-Moment Generating-Function Supersolution)

For any fixed valid secondary structure $S$ on $n$ bases with $k$ base pairs, each paired position has 6 valid ordered letter pairs out of 16, so $\mathbb{P}(X_n \text{ is compatible with } S) = (6/16)^k = (3/8)^k$. Let $M(n, k)$ be the number of valid secondary structures on $n$ bases with $k$ pairs and minimum hairpin loop 3. Every nonempty structure either starts with an unpaired base or starts with a base pair $(1, j)$ enclosing a structure of length $\ge 3$ inside and an arbitrary structure outside. Since lengths $0, 1, 2$ admit only the empty structure (0 pairs), the bivariate generating function $F(z, y) = \sum_{n \ge 0, k \ge 0} M(n, k) z^n y^k$ satisfies
$$F(z, y) = 1 + z F(z, y) + y z^2 \big(F(z, y) - 1 - z - z^2\big) F(z, y).$$

Fix $t = 212$ and $y = \frac{3}{8} t = \frac{159}{2}$, and let $a_n = [z^n] F(z, 3t/8) = \sum_{k} M(n, k) (3/8)^k t^k \ge \mathbb{E}[t^{N(X_n)}]$. At the exact rational $z_0 = 98131/10^6$, `run.py` sets $F_0 = \frac{1 - z_0 + y z_0^2(1 + z_0 + z_0^2)}{2 y z_0^2} \in \mathbb{Q}_{>0}$ and verifies in **100% exact Python `Fraction` arithmetic**:
1. $F_0 \ge 1 + z_0 + z_0^2$;
2. $F_0 \ge 1 + z_0 F_0 + y z_0^2 (F_0 - 1 - z_0 - z_0^2) F_0$;
3. $t^{2167} z_0^{5000} > 1$ (checked via exact Python integer exponentiation).

By induction on $N$, the partial sums $\sum_{n=0}^N a_n z_0^n$ are bounded above by $F_0$, so $a_n \le F_0 z_0^{-n}$ for all $n \ge 0$. By Markov's inequality with $U = 2167/5000$,
$$\mathbb{P}\big(N(X_n) \ge U n\big) \le t^{-U n} \mathbb{E}[t^{N(X_n)}] \le t^{-U n} a_n \le F_0 \big(t^U z_0\big)^{-n} \to 0$$
exponentially as $n \to \infty$. Since $N(X_n)/n \le 1/2$ deterministically, $\beta = \lim_{n \to \infty} \mathbb{E}[N(X_n)]/n \le U = 2167/5000 = 0.4334$.

## Runtime and Resources

`run.py` runs in ~5 seconds on a single CPU core using < 150 MB RAM (Python 3.12 stdlib + NumPy).
