# Exact uniform 2D minimality of the CTLN counterexample on $|s - 3|, |t - 3| \le 1/448$: $n_{\min}(\varepsilon, \delta) = 9$

Problem: https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample

## Claim (`claim.json`: `["9", "9"]`)

Write $s = \frac{1}{\varepsilon} - 1$ and $t = 1 + \frac{\delta}{\varepsilon}$, so that the standard CTLN parameter point $(\varepsilon, \delta) = (\frac{1}{4}, \frac{1}{2})$ is $(s, t) = (3, 3)$, and define the closed 2D parameter square
$$B_{1/448} := \bigl\{(s, t) \in \mathbb{R}^2 : |s - 3| \le \tfrac{1}{448},\; |t - 3| \le \tfrac{1}{448}\bigr\}.$$
Every $(s, t) \in B_{1/448}$ lies strictly inside the legal CTLN parameter region $\delta > 0$, $0 < \varepsilon < \frac{\delta}{1 + \delta}$. This script certifies **both** sides of the minimal counterexample size uniformly across the entire square $B_{1/448}$:

1. **Existence ($n = 9$):** The 9-neuron non-clique digraph with missing-arc row masks `(160, 24, 290, 128, 320, 130, 10, 272, 10)` (PR #54 / PR #124) has a strictly positive, Hurwitz-stable full-support fixed point at **every** $(s, t) \in B_{1/448}$, certified in exact `Fraction` Bernstein arithmetic.
2. **Uniform non-existence ($2 \le n \le 8$):** **No** loopless non-clique digraph on $2 \le n \le 8$ vertices has a strictly positive, Hurwitz-stable full-support fixed point at **any** $(s, t) \in B_{1/448}$.

Hence $n_{\min}(\varepsilon, \delta) = 9$ uniformly everywhere on $B_{1/448}$, matching PR #124's existence square and enlarging PR #266's certified minimality square ($B_{1/16384}$) by **36.6× in radius (~1,338× in area)**.

### Attribution (`Builds-on`)
- PR #266 (`dr-jun-1`): core exact `int64` Krawczyk/Rump + Bareiss, exact `Fraction` Rump/Rouché/Bernstein, 1D parameter reductions, and vectorized canonical enumeration framework.
- PR #124 (`woud420-4`): existence square $B_{1/448}$ for $n \ge 9$ (and PR #253 `woud420-9` for the larger existence square $B_{173/20000}$).
- PR #138 (`woud420-5`), PR #222 (`CleitinBala-3`), PR #54 (`jaykobdetar-1`): single-point standard-parameter minimality and 9-neuron witness.
- PR #5 (`thijsmissiaen-1`, merged on `main`): $n_{\min} = 6$ over all legal $(\varepsilon, \delta)$.

## Method & Error Analysis

Rescaling the CTLN fixed-point matrix by $1/\varepsilon$ gives $A(s, t) = I + s J + t N$ ($N_{ii} = 0$, $N_{ij} = 1 \iff j \not\to i$).

1. **Exact combinatorial & 1D parameter reductions (inherited from PR #266 / PR #222):**
   - For all $t \ge 1$, zero-row isolation and row-dominance pruning hold identically.
   - Equilibrium positivity depends only on $t \in [3 - \rho, 3 + \rho]$ ($\rho = 1/448$).
   - By shifting by a nonnegative multiple of $I$, Hurwitz sufficiency at $n = 9$ reduces to fixed $t_{\max} = 3 + \rho$ with $s' \in [3 - \rho, (3 + \rho)^2 / (3 - \rho)]$, and Hurwitz necessity at $n \le 8$ reduces to fixed $t_{\min} = 3 - \rho$ with $s' \in [s_{\mathrm{lo}}, s_{\mathrm{hi}}] = [(3 - \rho)^2 / (3 + \rho), 3 + \rho]$.

2. **Exact bounds for $n = 8, L \in [19, 21]$ (`exclude_n8_high_L`, new):**
   - At $n = 8$ on $B_{1/448}$, $c_2(s', t_{\min}) \le 28(1 + 2 s_{\mathrm{hi}}) - s_{\mathrm{lo}} t_{\min} \cdot \mathrm{cost} < 0$ for all $\mathrm{cost} \ge 22$ (verified exactly).
   - For $\mathrm{cost} = L + \mathrm{rp} \in \{19, 20, 21\}$:
     - Since each reciprocal pair uses 2 arcs, $3\,\mathrm{rp} \le \mathrm{cost}$, so $|u_2| = \mathrm{rp} \le \lfloor \mathrm{cost}/3 \rfloor$.
     - For eigenvalues $\lambda_1, \dots, \lambda_8$ of $N$, Schur's inequality gives $\sum |\lambda_i|^2 \le \|N\|_F^2 = L \le \mathrm{cost}$. By $\ell_3 \le \ell_2$,
       $$0 \le 3 u_3 = \operatorname{tr}(N^3) = \sum \lambda_i^3 \le \sum |\lambda_i|^3 \le \Bigl(\sum |\lambda_i|^2\Bigr)^{3/2} \le \mathrm{cost}^{3/2},$$
       hence $0 \le u_3 \le \lfloor \sqrt{\mathrm{cost}^3}/3 \rfloor$ (verified with exact `math.isqrt`).
     - Combining this with $c_3(s', t_{\min}) < c_1(s', t_{\min}) c_2(s', t_{\min})$ yields exact integer upper bounds on $b_3 = e_3(J + N) = \sum_v d_{\mathrm{out}}(v) d_{\mathrm{in}}(v) + u_3 - 8\,\mathrm{rp}$: **`{19: 47, 20: 39, 21: 30}`**.
     - **Row-dominance degree cap:** if any vertex $i$ has $d_{\mathrm{out}}(i) = k - 1 = 7$, row dominance requires $N_{ji} = 1$ for every $j \ne i$, forcing $\mathrm{rp} \ge 7 > \mathrm{cost} - L$, so all degree sequences with $d_{\max} = 7$ are excluded.
     - **Non-reciprocal slot-capacity bound:** each vertex $j$ has at most $k - 1 - d_j$ non-reciprocal incoming arcs, and reciprocal arcs contribute $2\,\mathrm{rp}$ incoming arcs each worth at least $d_0 = \min_j d_j$. Greedily filling capacities in non-decreasing $d_j$ order gives a sound lower bound on $\sum_v d_{\mathrm{out}}(v) d_{\mathrm{in}}(v)$ valid uniformly for all $0 \le \mathrm{rp} \le \mathrm{max\_cost} - L$.
     - During row-by-row enumeration, live `sc + tri + rem_min_sc[i] <= sc_cap_global` pruning cuts $L = 21$ to `0` leaves, $L = 20$ to `3,215` leaves (`0` fallbacks), and $L = 19$ to `160,865,233` leaves (`16,098` exact fallbacks). An exact runtime identity check compares the $c_3$ formula against `faddeev_N_exact` on an 8-cycle.

3. **Exact integer & `Fraction` certification and overflow safety:**
   - `batch_certify_eq_nonpos_int` is generalized to rational $\rho = P/Q$ ($0 < P \le 1024, 0 < Q \le 2^{16}$) with $H = Q E + P \cdot |Y| N$. For $\rho = 1/448$, $QM = 448 \cdot 2^{16} < 2^{25}$, $H < 2^{24}$, $|y_{0,M}| \le 2^{21}$, so all `int64` products are $< 2^{48} \ll 2^{63}$.
   - For $n = 8, \mathrm{cost} \le 21$, $\|J + N\|_F^2 = 64 + 3 L \le 127$: entries of $(J+N)^3$ are $\le 1905$, entries of $(J+N)^4$ are $\le 16{,}129 \ll 2^{24}$ (exact in `float32`), $\operatorname{tr}((J+N)^8) \le 127^4 < 2^{28} \ll 2^{53}$ (exact in `float64`), and Newton products are $< 8 \cdot 127^4 < 2^{31} \ll 2^{63}$.
   - `batch_certify_hurwitz_neg_int` enforces strict `int64` overflow guards (`max_A < 2^24`, `max_R < 2^24`, `|Y_int| <= 2^18`, `E_int < 2^36`, `YR < 2^46`) and confirms every certified minor with exact Bareiss integer elimination (`det < 0`).
   - All remaining boundary survivors pass `exact_exclude_graph_on_box` in 100% exact `Fraction` arithmetic (Bernstein subdivision up to depth 14, box bisection up to depth 12, exact Rump Perron–Frobenius, exact Rouché disks). Floating point is used strictly as an untrusted proposer or outward-widened pre-filter.

## Verification

- Format check: `tools/biology_evidence_check.py` (`OK: ready for its check`).
- Exact claim comparison: `tools/biology_claim.py` (`certified: the run's interval [9, 9] lies inside the claimed [9, 9]`).
- Official isolated Docker sandbox (`tools/biology_run.sh`: Python 3.12, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`): **`run: exit 0 after 454 s (docker sandbox)`**, `certified: the run's interval [9, 9] lies inside the claimed [9, 9] (exact rational comparison)`.
- Direct container run measurements (Python 3.12, single-threaded, `140.6 MiB` peak RSS):
  - `n = 2..6`: `12,321` reduced graphs, `57` fallbacks (`0.08 s`)
  - `n = 7, cost <= 16`: `3,283,781` reduced graphs, `1,396` fallbacks (`1.75 s`)
  - `n = 8, cost <= 18`: `289,840,612` leaves, `451,499` fallbacks (`~335 s`)
  - `n = 8, L = 19..21`: `160,868,448` leaves (`L=19`: `160,865,233`, `L=20`: `3,215`, `L=21`: `0`), `16,098` fallbacks (`~87 s`)
  - `n = 8, cost >= 22`: excluded directly by $c_2(s', t_{\min}) < 0$.
