# Certified axial time-constant bounds for first-passage percolation on $\mathbb{Z}^2$ (`justinehler-1`)

$$
0.40168048625777 = \frac{40168048625777}{100000000000000} \le \mu(e_1) \le \frac{10^{17}}{244708886786418781} \le 0.408648828873.
$$

This submission certifies a strictly narrower two-sided interval for `eden-fpp-time-constant-z2` in a single self-contained, `pickle`-free Python 3.12 + NumPy verifier (`python3 -I -B run.py`, assertions enabled, single-threaded BLAS, no network, no multiprocessing):

- **Lower bound (`40168048625777/100000000000000 = 0.40168048625777`)**:
  - **`+6.41925877e-6`** (`+641925877/100000000000000`) above PR `#1298` (`mcmorrod-web-2`: `401674066999/1000000000000 = 0.401674066999`),
  - **`+1.589387977e-5`** above PR `#1285` (`tanaeem-moosa-2`: `200832296189/500000000000 = 0.401664592378`),
  - **`+2.006058077e-5`** above PR `#1282` (`JustinFleenor-3`: `401660425677/1000000000000`),
  - **`+2.829160752e-5`** above PR `#1277` (`tanaeem-moosa-1`: `1606608778601/4000000000000 = 0.40165219465025`).
- **Upper bound (`100000000000000000/244708886786418781 <= 0.408648828873`)**:
  - Retained verbatim from PR `#1298` / `#1285` / `#1277` (`upper_verified()`).
- **Interval width**: `0.006968342615` (reduced by `6.419e-6` relative to PR `#1298`).

---

## 1. Exact Mathematical Improvements (4-Mask Lower Bound)

Building directly on the exact 4-mask contact model, ownership closure $A(f)$, front-mark support invariant $I_{12}(x)$, gap-support invariant $I_{\rm gap}(y)$, and verified integer tables `T["P"]`, `T["Y"]`, `T["Z"]`, `T["G"]`, `T["I"]`, `T["J"]`, `V`, and `LAM_DENOM = 6666` from PR `#1298` (`mcmorrod-web-2`) and PR `#1285` (`tanaeem-moosa-2`), this certificate eliminates the three dominant error terms inside PR `#1298`'s uniform per-contact drift $\varepsilon = E_{\rm slack}/A + 2 M_{\rm loss}/K + 6\lambda\beta = 3.4657 \times 10^{-16}$, reducing $\varepsilon$ by **$160\times$** to $5/A = 2.1684 \times 10^{-18}$ without altering any insertion law, join table, current table, skew table, or upper-bound certificate:

### 1.1. Exact 4-mask signed-price propagation (`6 * weight * BETA` eliminated: `2.043e-16 -> 0`)

In PR `#1298`, the local price check required a uniform additive slack $\beta = 227/10^{15}$ (`6 * weight * BETA = 2.043e-16`, accounting for `59.0%` of $\varepsilon$) solely because 36 entries of the exact 4-mask uncorrected increment $D_i(a, b) = P(a, G_i b) - Q(a, b)$ at relative heights $y \in \{10, 11, 12\}$ are slightly negative (worst $-2.506 \times 10^{-13}$).

Following the signed-price propagation method of PR `#1252` (`mellon6767`) and PR `#1277` (`tanaeem-moosa-1` / `0thomas-5` / `Tysxnj`), we replace the uniform additive error $\beta$ by an exact local signed correction on the 4-mask price function ($r = 197/200$, $u(x) = r^{|x|}$, $M = 1$, $f(x) = \frac{1}{2}(1 + \operatorname{sgn}(x)(1 - u(x)))$):

$$
W_i(a, b) = D_i(a, b) + u(x - h)\,c(y - h), \qquad
c(y) = \begin{cases}
-c_- = -6 \times 10^{-9}, & y = 6, \\
+c_+ = +15 \times 10^{-12}, & 7 \le y \le 12, \\
0, & y \le 5 \text{ or } y \ge 13.
\end{cases}
$$

Inside `check_prices()`, all assertions are verified in exact arbitrary-precision integer and `Fraction` arithmetic:

1. **Zero-$\beta$ local price grid (`168,064` exact integer inequalities)**: For all $m \in \{0,1,2,3\}$, $y \in [-12, 13]$, $s, t \in \{0,1,2,3\}$, and $x \in [-50, 50]$, `check_prices()` verifies $W_i(a, b) \ge u(x - h)\,\alpha_m(y - h, t)/K \ge 0$ with $\beta = 0$ (and $\alpha = 0$ at $y = 13$). In particular, $\alpha \ge 816/10000$ at $y = -12$ and $\alpha \ge 769/100000$ for all $y < 0$.
2. **Exact 50-step signed-price recursion (`advance()`, `5,032,800` exact integer tests)**: With `scale = 10^60` and lag rates `LAGS = (5, 300, 90, 30, 9) + (3,) * 46` in units of $10^{-9}$ (`DEPTH = 50`, $\tau_\Sigma = \texttt{DEDUCTION} = 572/10^9$), `check_prices()` verifies $\sum_k |k|\,\nu_s(k) \le 1$ and $\sum_k |k|\,p(k) \le 1$, runs the exact arbitrary-precision integer recursion (retaining negative intermediate values from $y = 6$, checking nonpositivity on all $z < 6$ and all $d = -12$, and asserting nondecreasing positive cutoffs $H_0 = 12 \le \dots \le H_{50} = 462$), and verifies the final residual $\text{peak}/\text{scale} \le \beta_{\rm prop} = 11/10^{26}$ (actual $1.049 \times 10^{-25}$). Combined with the lag-0 inequality $c_+ \le \tau_0 \cdot (\min_{y < 0}\alpha/K) \cdot r^{24}$, conditional Jensen's inequality yields the global payment sum bound (with $M = 1$):
   $$\sum_{k=0}^N (R_k + L_k) \le \frac{1 + 2(N + 1)\beta_{\rm prop}}{1 - \tau_\Sigma}.$$
3. **Exact exterior normalization, low-anchor, and large-gap ($d \ge 16$) reductions**:
   - Since $(M/2)(1 - r) = \frac{1}{2}\cdot\frac{3}{200} = 3/400$, `check_prices()` verifies $\frac{3}{400}r^{48} \ge \max(c_-, c_+)$ (exterior normalization raising $x < h_l - 12$ to $h_l - 12$) and $\frac{3}{400}r^{161} \ge 12\max(c_-, c_+)$ (low-anchor reduction raising $z < h_i - 38$ to $h_i - 38$).
   - For the large central gap reduction ($d \ge 16 \to (-16, 0)$), `check_prices()` verifies the two exact affine lower envelopes $r^{18+\Delta}\operatorname{below}(-10+\Delta) \ge (524 - 57|\Delta|)/10000$ ($\Delta \in [-8, 9]$) and $\operatorname{below}(-4+\Delta) \ge (280 - 71|\Delta|)/10000$ ($\Delta \in [-14, 9]$), and verifies that the exact chord-and-unmatched-mass factor satisfies $\text{first} + \text{second} \le \xi = 239/10^9$ (actual $2.382 \times 10^{-7}$).
   - Thus every contact satisfies $C_{ij}(a, b) \le \varepsilon + \lambda(1 + \xi)\mathcal{W}_i$ with $\lambda = 1/6666$, and summing over all $N$ contacts (each $R_k, L_k$ occurring at most 3 times) yields:
     $$v_* = \frac{V}{D} + \frac{1}{4}\left(2\eta + N\varepsilon + 3\lambda(1 + \xi)\frac{1 + 2(N + 1)\beta_{\rm prop}}{1 - \tau_\Sigma}\right).$$

### 1.2. Exact zero-lost-mass 97-column profile extension `R97` (`2 * M_LOSS / K` eliminated: `5.378e-17 -> 0`)

In PR `#1298`, flooring each insertion distribution `R[k, j] = w * K // DEN` discarded up to `M_LOSS = 31` units of $1/K$ per profile, forcing a global worst-case term $2 M_{\rm loss} / K = 5.378 \times 10^{-17}$ in $\varepsilon$.

For every profile $k \in \{0, \dots, 415\}$, let $\text{loss}_k := K - \sum_{j=0}^{95} R_{k,j} \in [0, 31]$. Since the true distribution $p_k = R_{\rm floor}/K + r_{{\rm rem}, k}$ satisfies $r_{{\rm rem}, k} \ge 0$ and $\sum_j r_{{\rm rem}, k, j} = \text{loss}_k / K$, for every vector $y \in \mathbb{R}^{96}$ we have the exact inequality:

$$
p_k \cdot y = \frac{1}{K}\sum_{j=0}^{95} R_{k, j}\,y_j + \sum_{j=0}^{95} r_{{\rm rem}, k, j}\,y_j \le \frac{1}{K}\left(\sum_{j=0}^{95} R_{k, j}\,y_j + \text{loss}_k \max_{0 \le j < 96} y_j\right) = \frac{1}{K}\,R_{97}[k] \cdot [y;\, \max_j y_j].
$$

We append column 96 (`loss_k`) to `R` to form `R97` (`assert R97.min() >= 0 and (R97.sum(axis=1) == K).all()`) and append the exact window maximum row (`w.max(axis=1, keepdims=True)`) in `windows97()` for both right and left projections in `verify_rect()`. For Higham's dot-product backward error over 97 terms, $\gamma_{97}^{(64)} = 97 u_{64}/(1 - 97 u_{64}) < 1.08 \times 10^{-14} \ll C_1 = 4.5 \times 10^{-14}$ and $\gamma_{97}^{(32)} = 97 u_{32}/(1 - 97 u_{32}) < 5.79 \times 10^{-6} \ll C_{32} = 1.2 \times 10^{-5}$, and every tight singleton falls back to bit-exact 20-bit-limb `project_limbs()` over 97 (right) and 99 (left) columns, where $4 \cdot 99 \cdot 2^{40} < 2^{48.64} \ll 2^{53}$ is asserted at runtime. Meanwhile `credits()` continues to use `R` (`R_floor <= R_true`), which is strictly conservative since all gains are nonnegative. Consequently, the lost-mass contribution to $\varepsilon$ is identically **zero**.

### 1.3. Tighter `E_SLACK = 5`, `ETA = 5740554/10^12`, and re-optimized crossing readout `price()`

- Lifting $W_i$ by $c_+ = 15 \times 10^{-12}$ on $y \in \{7, \dots, 12\}$ raises the weak high-relative-height credit floors that previously forced `E_SLACK = 204` in PR `#1298`, allowing all `257` reduced rectangles (including exact zero-lost-mass `R97`) to verify cleanly at **`E_SLACK = 5`** (`40.8x` smaller: `8.847e-17 -> 2.168e-18`), with `141,372` verified groups and `496` bit-exact 20-bit singleton fallbacks.
- `ETA` is tightened to `5740554/10^12` (verified across all `136,448` exact integer boundary tests in `end_check()`, exact max `5.74055356e-6`).
- With $\varepsilon = 5/A = 2.1684 \times 10^{-18}$, re-optimizing the crossing length in `price()` to `LENGTH = 552,565,157,750` (with `pi0 = 31415926535897/10^13`, `c = 1.609438`, `b0 = 16`, `X = 4*R - 41*inv_s`, `Y = 4*R`, and exact 14-digit rational readout verified by all exact inequalities in `price()`) certifies **`40168048625777/100000000000000 = 0.40168048625777`**.

---

## 2. Certified Upper Bound

Retained verbatim from PR `#1298` / `#1285` / `#1277` (`upper_verified()`): certifies $\mu(e_1) \le 10^{17}/244708886786418781 \le 0.408648828873$ across all `2,601` reduced sheets (`3,900,739,005,715` eligible pairs, `11,728,151,113,536` covered configurations).

---

## 3. Verification Summary

- **Static & contract check (`tools/biology_evidence_check.py`)**: `OK: ready for its check` (exit `0`).
- **Single-CPU Docker sandbox (`bash tools/biology_run.sh evidence/eden-fpp-time-constant-z2/justinehler-1 problems/eden-fpp-time-constant-z2.json`, `--cpus 1 --memory 2g --memory-swap 2g --network none --read-only`, image `lts-biology-run:ba0c7bb96b07`)**:
  - `run: exit 0 after 196 s (docker sandbox)` (peak RSS `~730 MiB`),
  - `certified: the run's interval [40168048625777/100000000000000, 100000000000000000/244708886786418781] lies inside the claimed [40168048625777/100000000000000, 100000000000000000/244708886786418781] (exact rational comparison)`,
  - `target established: lower bound 40168048625777/100000000000000 > 3/10; upper bound 100000000000000000/244708886786418781 < 503/1000` (exit `0`).
- **Exact propagation & 257-rectangle counts**: `168,064` price-grid checks, `5,032,800` integer propagation tests (`peak/scale = 1.0487257e-25 <= 11/10^26`), `136,448` exact boundary checks, `141,372` verified groups, `496` exact 20-bit singleton fallbacks, all `257` rectangles verified.
- **`python -O` rejection in Docker**: exit `1` (`Assertions must be enabled`).
- **Positive control (`E_SLACK = 0` tamper test in Docker)**: exit `1` (`AssertionError: ('exact single-row failure', (0, 0, 0, 0), 74, 21077, 1)`).
- **Files & SHA-256 checksums**:
  - `run.py`: `300,569` bytes, `sha256: 80c0902b78d80144c39d7ff42cc0eaf14b4a337327b9aa96676719836bf85d88`
  - `claim.json`: `106` bytes, `sha256: 6c0410e9decbb25a815ef6a14db7f88662f1674c19f608be184176ed40dc6980`

---

## 4. Credits & Provenance

- **Direct base**: PR `#1298` (`mcmorrod-web-2`, `[0.401674066999, 0.408648828873]`) and PR `#1285` (`tanaeem-moosa-2`, `[0.401664592378, 0.408648828873]`), plus the signed-price propagation framework from PR `#1277` (`tanaeem-moosa-1`, `0thomas-5` `#18391`, `mellon6767` `#1252`/`#1248`, `Tysxnj` `#17461`/`#17991`).
- **Prior lineage**: PR `#1282` (`JustinFleenor-3`), PR `#1229` (`mcmorrod-web-1`), PR `#1220` (Anton Standrik with Codex, `astandrik-14`, edition 6), PR `#1184` (`s-d-h-3`), and `cornels-lab` (`#17373`).
