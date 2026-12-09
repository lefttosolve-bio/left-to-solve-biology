# beta > 0.3002: a certified lower bound for the random-RNA base-pair constant

**Result.** beta >= d = 1259527/4194304 ~ 0.300295 (claimed: beta in [0.3002, 1/2]). This improves the exact
enumeration bound 0.21985 (n = 11) and meets the problem's target L > 0.30. The upper end 1/2 is the trivial bound
N(x) <= n/2 (each pair uses two positions); no upper-bound progress is claimed.

## Method

`run.py` analyses a family of pairing strategies that read x_1 x_2 ... left to right, keep a stack of at most K = 7
open bases, and see the current letter and the next H - 1 = 2 letters. On letter x_j a strategy may

- leave x_j unpaired,
- open x_j (push it, if the depth is below K),
- close x_j against the stack entry at depth d, if x_i x_j is AU/UA/GC/CG/GU/UG and j - i >= 4 (hairpin of at
  least 3); the d - 1 entries above it are dropped and stay unpaired inside the new pair.

Each stack entry stores its letter and min(j - i, 4), so a state is (stack, window of H letters): 174,721 stacks times
64 windows = 11,182,144 states. Any run of moves gives a non-crossing secondary structure with minimum hairpin 3 on the
letters read; `self_test()` checks this, and the pair count, on random runs.

Let T be the Bellman operator: T(v)(s, x.r) = max over moves [pairs made + (1/4) sum_y v(s', r.y)]. T is monotone and
T(v + c) = T(v) + c. T^n(0)(s, w) is the best expected number of pairs over n letters from state (s, w), which a real
strategy achieves on X_1 ... X_n (its decisions may look at X_{n+1}, X_{n+2}, but it only pairs letters among
X_1 ... X_n). So E[N(X_n)] >= E_w T^n(0)((), w).

## Error analysis (why the bound is exact)

`run.py` finds v by floating-point value iteration (160 steps), sets V = round(2^20 v) as int64, and computes, in exact
integer arithmetic, 4 * 2^20 * T(V / 2^20) = max(4 * 2^20 * pairs + sum_y V) and the minimum over all states of that
minus 4V. Dividing by 4 * 2^20 gives d = min(T(u) - u) exactly for u = V / 2^20 (no rounding enters this step: the
floats only choose u). By monotonicity and induction T^n(u) >= u + n d, so
T^n(0) >= T^n(u) - max u >= n d - (max u - min u). Hence E[N(X_n)] / n >= d - O(1/n), and since
beta = sup_n E[N(X_n)] / n (superadditivity, Clote-Kranakis-Krizanc-Stacho 2007), beta >= d.

The run takes about 3 minutes on one core with under 1 GB of memory (700 MB traced peak). Increasing K or H raises the bound (K = 6, H = 4
gives 0.2946; K = 7, H = 4 should be near 0.303 but is too slow for the 10-minute limit).
