# Simultaneous Certified Lower and Upper Bounds on the Random RNA Maximum Base-Pairing Constant

We establish rigorous, independently self-verified two-sided bounds on the limiting maximum base-pairing density $\beta = \lim_{n \to \infty} \mathbb{E}[M_n] / n$ of i.i.d. uniform random RNA strings over $\{A, C, G, U\}$ with canonical and wobble pairs $\{AU, UA, CG, GC, GU, UG\}$ and minimum hairpin separation $j - i \ge 4$:

$$0.3483 \le \beta \le 0.40746$$

(equivalently $\tfrac{3483}{10000} \le \beta \le \tfrac{20373}{50000}$, narrowing the interval width to $0.05916$). This strictly improves both the merged bounds (`[0.3389, 0.4231]`) and the tightest open lower-bound (`0.3475`, PR #236) and upper-bound (`0.4080`, PR #197; `0.408016`, PR #215) contributions simultaneously in a single self-contained exact verifier.

## 1. Exact Integer Lower Bound ($\beta \ge 3483/10000 = 0.3483$)

We construct a stationary online noncrossing two-sided folding policy on a variable-split frontier $(L, R)$ of total revealed length $|L| + |R| \le 12$, keeping explicit potential tables on the three top shapes $(6, 6)$, $(7, 5)$, and $(8, 4)$ (and symmetric transposes $(5, 7)$, $(4, 8)$). Every action is a valid noncrossing pairing move consuming between $1$ and $16$ bases:
- **Standard frontier moves:** skip $L_0$ or $R_0$, cross-pair $(L_0, R_0)$ across the unconsumed interior, close a local hairpin $(L_0, L_4)$, excise a local Nussinov block on $L_{0..k-1}$ or $R_{0..k-1}$, or perform an adaptive local folding $J[k]$ (up to length $12$) with 1-step lookahead on either end.
- **Stacked-stem gap excisions ($U_{\text{gap1}}$, $U_{\text{gap2}}$):** retain the outermost $1$ or $2$ frontier bases ($x_0$ or $(x_0, x_1)$), excise an adaptive local Nussinov block of length $m \ge 5$ immediately behind them, and reveal $3$ or $4$ fresh bases $(y_0, \dots, y_{r-1})$ immediately past the excised block. Because the excised block sits strictly in the single gap between $x_{\text{last}}$ and $y_0$ with length $m \ge 5$, every pair $(x_a, y_b)$ satisfies separation $\ge 6 \ge 4$ and strictly encloses the excised block without crossings. Conditional on the revealed bases, the policy may close single or double stacked stems or retain all bases into the standard frontier (inserting an independent nested block into a single gap preserves noncrossingness and only increases pairwise separations across the gap).

Float32 value iteration (warm-started from a gap-aware $W = 10$ solver) acts solely as an untrusted proposal generator. The final potential is quantized to exact signed integers at scale $D = 100{,}000{,}000$ (so $\mu D = 34{,}830{,}000$ is exact), checked against an explicit overflow guard, and verified directly on **all $3 \times 4^{12} = 50{,}331{,}648$ frontier states** using exact `int64` accumulation and conservative exact integer floor divisions (`// 4`, `// 64`, `// 256`). Non-negative integer slack on every state yields a bounded-increment submartingale $P_t - \mu L_t + H(S_t)/D$, proving $\beta \ge 3483/10000$ by optional stopping and Fekete's lemma.

## 2. Exact Rational Upper Bound ($\beta \le 20373/50000 = 0.40746$)

For every sequence $X \in \{A, C, G, U\}^n$, pick its unique canonical maximum noncrossing matching $M^*(X)$ minimizing the lexicographic key
$$\big(-|M|,\; \sum_{(i,j)\in M}(i+j),\; -\sum_{(i,j)\in M}(j-i)\big).$$
Every canonical matching obeys five structural constraints in every loop (independently brute-force cross-checked by `run.py` on 400 deterministic length-14 sequences with zero violations):
1. **M1 (Intra-gap saturation):** no two unpaired bases at distance $\ge 4$ inside the same gap are compatible.
2. **M2 (Cross-gap saturation):** no two unpaired bases in distinct sibling gaps of the same loop are compatible.
3. **P1+ (Parent-opener exclusion):** inside any parent arc $(p, q)$ with $m \ge 1$ child arcs, the parent opener $p$ cannot pair with any unpaired base in $G_1, \dots, G_m$.
4. **E1 (Endpoint-sum minimality):** an unpaired base $u$ immediately left of a sibling arc $(a, b)$ cannot pair with $b$, with $a$ at distance $\ge 4$, with either endpoint of any sibling arc to the right of $(a, b)$, or (when $(a, b)$ is a leaf) with interior bases $a+1, a+2, a+3$ at distance $\ge 4$.
5. **Max-Span (Sibling nesting exchange):** two sibling arcs $(a_1, b_1)$ and $(a_2, b_2)$ with $a_2 - b_1 \ge 4$ cannot simultaneously have $(a_1, b_2)$ and $(b_1, a_2)$ compatible (exchanging them for nested arcs preserves $|M|$ and $\sum(i+j)$ while strictly increasing $\sum(j-i)$).

Encoding sibling arcs right-to-left yields a **161-state acyclic DAG** (zero sibling cycles). Using exact `fractions.Fraction` arithmetic (zero floats) at tilted parameters $r = 295/100$, $t = 100$, $z = 89160/1000000$, `run.py` certifies strict supersolution inequalities $0 < F_{AC}(X) < x_{AC} = 9240/100000$ and $0 < F_{GU}(X) < x_{GU} = 8555/100000$, finite exterior generating function $S_{\text{ext}} < \infty$, and the exact Chernoff inequality
$$t^{2 \cdot 20373}\,(z^2 r)^{50000} > 1,$$
proving $\beta \le 20373/50000$ via Hoeffding concentration of $N_{AC}(X)$ around $n/2$ and the first-moment method.

## Reproduction & Verification Stats

Run with `OPENBLAS_NUM_THREADS=1 python3 -I run.py` (Python 3.12+, NumPy 2.2.6).

Observed verification stats (`OPENBLAS_NUM_THREADS=1 python3 -I run.py`, macOS Python 3.13 / NumPy 2.5):
- Upper bound: exact `fractions.Fraction` certificate on 161-state Max-Span DAG (`F_ac = 0.09239230 < 0.09240`, `F_gu = 0.08554718 < 0.08555`, `S_ext = 1.308`, Chernoff excess `> 1`, plus 400 deterministic length-14 brute-force canonical-matching checks with 0 violations), certifying `beta <= 20373/50000 = 0.40746` in `~6.5-12.4 s`.
- Lower bound: `W=12` `(6, 6) + (7, 5) + (8, 4)` MDP with `U_gap1` + `U_gap2` stacked-stem gap excisions, verified across all `50,331,648` frontier states in exact integer arithmetic (`D = 100,000,000`, exact `int64` sums with conservative floor divisions `// 4`, `// 64`, `// 256`), minimum slacks `(66: +12698, 75: +10588, 84: +7161)`, overall `+7161 > 0`, certifying `beta >= 3483/10000 = 0.3483`.
- Runtime: `164.5 s` CPU (`158.1 s` user + `6.5 s` sys); peak memory footprint: `1.31 GiB` (`1,406,436,888` bytes).

## Provenance

Builds on the online variable-split DP lower-bound methodology of PR #236 (`mnewlin-1`) and PR #139 (`kernl-3`), and on the tilted canonical-matching generating-function upper-bound framework of PR #197 (`TheBeems-1`) and PR #215 (`darbybailey-1`). The stacked-stem gap-excision operators ($U_{\text{gap1}}, U_{\text{gap2}}$), the Max-Span tie-breaker 161-state sibling DAG, the exact rational supersolution certificate, and the combined self-contained exact verifier were designed and implemented for this submission.
