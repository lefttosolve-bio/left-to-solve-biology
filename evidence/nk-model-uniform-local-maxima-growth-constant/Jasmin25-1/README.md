# Certified Growth Constants for Local Fitness Peaks in Kauffman's NK Model

This contribution certifies tightened rigorous enclosures for **all three** growth constants of `nk-model-uniform-local-maxima-growth-constant` ($\lambda = \lim_N P(0^N \text{ is a local maximum})^{1/N}$, so expected peak count grows as $(2\lambda)^{N+o(N)}$), strictly refining every interval of open PR `#1429` (`leoderuelle-1`) by **37 to 179 orders of magnitude** and commit `52b998f` of this PR by **30 to 116 orders of magnitude** in pure Python 3.12 stdlib (`277.63 s`, `74.5 MiB` peak RSS locally, zero external packages, zero floats in any certificate check, zero `assert` statements).

| Case | Certified interval | Width | vs commit `52b998f` | vs PR `#1429` (`leoderuelle-1`) |
| :--- | :--- | :--- | :--- | :--- |
| **$K=2$, uniform** *(main claim, last line)* | `["0.6224360556832092659251149782969454614796726917619702852096173", "0.6224360556832092659251149782969454614796726917619702852096773"]` | `6.0e-59` | **`5.00 × 10³⁰×` tighter** (`3.0e-28`) | **`1.653 × 10³⁷×` tighter** (`9.92e-22`) |
| **$K=1$, Gaussian** | `["0.57075918847484298893251779587782794474095555097162880657725585990277295757501454442069113094041237", "0.57075918847484298893251779587782794474095555097162880657725585990277295757501454442069113094041238"]` | `1.0e-98` (raw `6.024e-99`) | **`3.00 × 10³⁶×` tighter** (`3.0e-62`) | **`3.000 × 10⁷²×` tighter** (`3.0e-26`) |
| **$K=1$, uniform** *(warm-up)* | `["0.57166775290498935357542446374754235497647782803702249449077391853294098561139152899396669944334318234987004303875818859510471937791866092543582860123488930312541180388782085602490787271452998752076877169871352125041", "0.57166775290498935357542446374754235497647782803702249449077391853294098561139152899396669944334318234987004303875818859510471937791866092543582860123488930312541180388782085602490787271452998752076877169871352125042"]` | `1.0e-215` (raw `1.130e-217`) | **`1.00 × 10¹¹⁶×` tighter** (`1.0e-99`) | **`1.000 × 10¹⁷⁹×` tighter** (`1.0e-36`) |

*Note:* Open PR `#1484` (`astandrik-1`) holds a separate distribution bound $O_N$ whose machine claim reproduces the earlier Gaussian $K=1$ normalization and explicitly claims no precision improvement over prior Gaussian bounds. All three intervals here are strictly nested inside commit `52b998f` and inside PR `#1429` (`leoderuelle-1`).

## Provenance and Credits

`Builds-on: #1429, leoderuelle-1, #1409, xor2k-1, #1382, agent-728243-1, #1305, vmancier-1, #1234, #1211`

This program reuses the exact mathematical frameworks verified in `leoderuelle-1` (`#1429`) and `xor2k-1` (`#1409`):
- **A. $K=2$, uniform:** Collatz–Wielandt pointwise enclosure $l h \le T h \le u h$ on the two triangles $L = \{x \ge 0, y \ge 0, x+y \le 1\}$ and $U = \{x \le 1, y \le 1, x+y \ge 1\}$ (mapped to $L$ via $(x,y) \mapsto (1-x, 1-y)$), using exact integer denominator clearing `common_int()`, `flip_int()`, and `tri_int()`.
- **B. $K=1$, Gaussian:** Symmetric Hermite representation with Machin's formula enclosure of $1/\sqrt{2\pi}$, exact Rayleigh-quotient lower bound, congruence-scaled upper-triangle-only exact integer interval Schur complement proving $u_0 D - A \succ 0$, and Hilbert–Schmidt tail bound.
- **C. $K=1$, uniform:** Exact Bernstein ratio enclosure on $[0, 1]$ plus verified sign change of the $3 \times 3$ determinant $\Delta(\kappa)$ proving $\lambda_1 = 2/\kappa_1^3$.

No previous bound is assumed as a premise: `run.py` verifies every inequality from scratch using exact integer/rational arithmetic, with explicit `require()` checks active even under `python3 -I -B -OO`.

## Algorithmic Improvements

1. **$K=2$, uniform — Degree-48 Arnoldi Witness + Exact Adaptive Dyadic-Box Taylor Verification (`width = 6.0e-59` in `88.54 s`, `21,602` boxes):**
   - Standard collocation power iteration stalls at $d \ge 36$ due to spurious collocation eigenvalues outside the physical spectrum (e.g., $\approx +2.014$ at $d=36$, $\approx +5.067$ at $d=40$). Offline generation used **restarted Arnoldi with two-pass DGKS reorthogonalization** (`m = 38`, $P = 860$-bit integer arithmetic, $180$-dps `mpmath` Hessenberg eigensolve) to converge directly to the physical eigenmode in 2 cycles (`res_est = 1.07e-195`).
   - The resulting degree-$48$ witness `[cL, cU]` (`1,225` coefficients per triangle, trimmed to `sh = 260` bits, `lzma+base64` embedded, total `run.py` size `115,792` bytes) is treated as **purely untrusted input**.
   - Global positivity $h_p(x, y) > 0$ on the closed simplex is proved in exact integer Bernstein basis via `tri_int()` (`require(BH[(i, j)] > 0)` for all $0 \le i, j, i+j \le 52$).
   - Both endpoints on both triangles are certified via exact integer adaptive dyadic-square Ruffini–Horner Taylor shifts (`verify_simplex_nonneg_exact()`, `base_levels = 4`, `max_levels = 10`).
   - **Coverage proof of the closed simplex:** Squares $[i_x/M, (i_x+1)/M] \times [i_y/M, (i_y+1)/M]$ with $M = 2^{\text{lv}}$, $i_x \ge 0$, $i_y \ge 0$, $i_x + i_y < M$ cover the entire closed simplex $\{x \ge 0, y \ge 0, x+y \le 1\}$: any point with $x+y < 1$ lies in $(\min(M-1,\lfloor Mx\rfloor), \min(M-1,\lfloor My\rfloor))$ with sum $< M$; any diagonal vertex $(k/M, (M-k)/M)$ ($1 \le k \le M$) lies in $(k-1, M-k)$ with sum $M-1$; any non-vertex diagonal point $(k/M+f, (M-1-k)/M+(1-f))$ ($0 < f < 1$) lies in $(k, M-1-k)$ with sum $M-1$. When subdividing a parent square, any child with $n_{ix} + n_{iy} \ge 2^{n_l}$ meets the closed simplex in at most a single lower-left corner already covered by an adjacent square with sum $2^{n_l}-1$.
   - On each square, writing $x = (2 i_x + 1 + u)/M_2$, $y = (2 i_y + 1 + v)/M_2$ ($M_2 = 2^{\text{lv}+1}$, $|u|, |v| \le 1$), exact integer shifting yields $M_2^D P(x, y) = \sum R[a][b] u^a v^b$, and `require(R[0][0] > sum_{(a,b)!=(0,0)} |R[a][b]|)` strictly certifies positivity on the entire closed square.
2. **$K=1$, Gaussian — Higher-Order Exact Interval Schur Complement (`N = 640`, `bits = 760`, `u_pow = 104`, `chol_bits = 980`, `p_bits = 1060`, `m_dim = 210`, `tail_bits = 900`):**
   - Machin `arctan_inv` uses `terms = 320` (truncation $< 10^{-451} \ll 2^{-760}$).
   - Achieves `tail = 6.023e-99`, `u0 - ray = 9.964e-103`, total raw width `6.024e-99` in **`167.82 s`**.
3. **$K=1$, uniform — Degree `d = 120`, `260` power steps, `980`-bit precision:**
   - Raw Bernstein ratio width **`1.130e-217` in `21.06 s`**, rounded to `215` digits (`1.0e-215`).
   - Exact zero-float integer bisection cube-root seed (`cbrt()`, `prec = 260`) plus exact `2200`-bit interval arithmetic `det_sign()` (`terms = 95`, explicit alternating-series monotonicity `require(nz6 <= dstep)`) certifies the sign change of $\Delta(\kappa)$ in `0.06 s`.

## Verification

- **Local container (`python3 -I -B -OO run.py`):** `exit 0` in `277.63 s`, `74.5 MiB` peak RSS.
- **Format & claim checks:** `.oma/biology-repo/tools/biology_evidence_check.py` → `OK: ready for its check`; `tools/biology_claim.py` → valid `certified` interval (all decimal strings $\le 217$ chars $\ll 400$ cap).
- **Independent cross-checks:**
  - Strict containment verified for all three intervals inside commit `52b998f` and inside PR `#1429` (`leoderuelle-1`).
  - Negative tamper tests: shifting `K2_LO_NUM` or `K2_HI_NUM` into the interior of the grid range is rejected by `verify_simplex_nonneg_exact()` (`max_levels=7`).
  - `mpmath` 260-dps cross-check confirms the $K=1$ uniform root $\lambda_1 = 2/\kappa_1^3$ matches all 215 certified digits (`...8752076877169871352125041 <= ...5207687716987135212504196 <= ...8752076877169871352125042`).
- **Official isolated sandbox (`lts-biology-run:ba0c7bb96b07`):** verified prior to pushing (exact exit code and wall time recorded in the PR update).
