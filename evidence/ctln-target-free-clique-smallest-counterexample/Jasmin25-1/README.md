# Exact uniform 2D minimality of the CTLN counterexample on $|s - 3|, |t - 3| \le 173/20000$: $n_{\min}(\varepsilon, \delta) = 9$

Problem: https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample

## Claim (`claim.json`: `["9", "9"]`)

Write $s = \frac{1}{\varepsilon} - 1$ and $t = 1 + \frac{\delta}{\varepsilon}$, so that the standard CTLN parameter point $(\varepsilon, \delta) = (\frac{1}{4}, \frac{1}{2})$ is $(s, t) = (3, 3)$, and define the closed 2D parameter square
$$B_{173/20000} := \bigl\{(s, t) \in \mathbb{R}^2 : |s - 3| \le \tfrac{173}{20000},\; |t - 3| \le \tfrac{173}{20000}\bigr\}.$$
Every $(s, t) \in B_{173/20000}$ lies strictly inside the legal CTLN parameter region $\delta > 0$, $0 < \varepsilon < \frac{\delta}{1 + \delta}$. This script certifies **both** sides of the minimal counterexample size uniformly across the entire square $B_{173/20000}$:

1. **Existence ($n = 9$):** The 9-neuron non-clique digraph with missing-arc row masks `(160, 24, 290, 128, 320, 130, 10, 272, 10)` (PR #54 / PR #124 / PR #253) has a strictly positive, Hurwitz-stable full-support fixed point at **every** $(s, t) \in B_{173/20000}$, certified in exact `Fraction` Bernstein arithmetic.
2. **Uniform non-existence ($2 \le n \le 8$):** **No** loopless non-clique digraph on $2 \le n \le 8$ vertices has a strictly positive, Hurwitz-stable full-support fixed point at **any** $(s, t) \in B_{173/20000}$.

Hence $n_{\min}(\varepsilon, \delta) = 9$ uniformly everywhere on $B_{173/20000}$, matching **PR #253** (`woud420-9`)'s entire existence square — **3.8752× wider in radius (15.02× larger in area)** than our prior commit on `B_{1/448}`, and **141.72× wider in radius (20,085× larger in area)** than PR #266's `B_{1/16384}`.

### Attribution (`Builds-on`)
- PR #253 (`woud420-9`): existence square $B_{173/20000}$ for $n \ge 9$.
- PR #266 (`dr-jun-1`): core exact `int64` Krawczyk/Rump + Bareiss, exact `Fraction` Rump/Rouché/Bernstein, 1D parameter reductions, and vectorized canonical enumeration framework.
- PR #124 (`woud420-4`), PR #138 (`woud420-5`), PR #222 (`CleitinBala-3`), PR #54 (`jaykobdetar-1`): earlier existence square $B_{1/448}$, single-point minimality, and 9-neuron witness.
- PR #5 (`thijsmissiaen-1`, merged on `main`): $n_{\min} = 6$ over all legal $(\varepsilon, \delta)$.

## Method & Error Analysis

Rescaling the CTLN fixed-point matrix by $1/\varepsilon$ gives $A(s, t) = I + s J + t N$ ($N_{ii} = 0$, $N_{ij} = 1 \iff j \not\to i$).

1. **Exact combinatorial & 1D parameter reductions (inherited from PR #266 / PR #222):**
   - For all $t \ge 1$, zero-row isolation and row-dominance pruning hold identically.
   - Equilibrium positivity depends only on $t \in [3 - \rho, 3 + \rho]$ ($\rho = 173/20000$).
   - Shifting by a nonnegative multiple of $I$ reduces Hurwitz sufficiency at $n = 9$ to fixed $t_{\max} = 3 + \rho$ with $s' \in [3 - \rho, (3 + \rho)^2 / (3 - \rho)]$, and Hurwitz necessity at $n \le 8$ to fixed $t_{\min} = 3 - \rho$ with $s' \in [s_{\mathrm{lo}}, s_{\mathrm{hi}}] = [(3 - \rho)^2 / (3 + \rho), 3 + \rho]$.

2. **Exact tight $c_2$ and piecewise-quadratic $b_3$ bounds for $n = 8$:**
   - Using the exact affine-in-$s'$ identity
     $$c_2(s', t_{\min}) = 28 + (56 - t_{\min}\,\mathrm{cost})\,s' - (t_{\min} - s')\,t_{\min}\,\mathrm{rp}, \qquad 0 \le \mathrm{rp} \le \lfloor \mathrm{cost}/3 \rfloor,$$
     `main()` verifies $c_2(s', t_{\min}) < 0$ at both endpoints of $[s_{\mathrm{lo}}, s_{\mathrm{hi}}]$ for $\mathrm{cost} = 22$ and strictly negative slope in $\mathrm{cost}$ everywhere on $[s_{\mathrm{lo}}, s_{\mathrm{hi}}]$, proving $\mathrm{cost} \le 21$ on $B_{173/20000}$.
   - For $L \in [19, 21]$, `exclude_n8_high_L` maximizes the exact quadratic $c_1(s') c_2(s') - c_3(s')$ separately on $[s_{\mathrm{lo}}, t_{\min}]$ (where $\mathrm{rp} = 0, u_3 = 0$ maximize it) and $[t_{\min}, s_{\mathrm{hi}}]$ (where $\mathrm{rp} \le \min(\mathrm{cost} - 19, \lfloor \mathrm{cost}/3 \rfloor)$ and $0 \le u_3 \le \lfloor \sqrt{\mathrm{cost}^3}/3 \rfloor$ by Schur's inequality maximize it). This tightens the exact integer $b_3$ upper bounds from `{19: 50, 20: 42, 21: 33, 22: 24}` down to **`{19: 47, 20: 39, 21: 30}`** (identical to $B_{1/448}$).

3. **Exact `int64` / `int` acceleration layers (zero floating-point in bounds, strict overflow guards):**
   - **Centered $(s_{\mathrm{mid}}, t_{\min})$ Hurwitz filter + per-$L$ Schur bounds** (`_get_centered_constants`, `CENTER_SCALE = 64`): centers $s' t_{\min}^{m-1} b_m$ at $s_{\mathrm{mid}} t_{\min}^{m-1} b_m$ instead of $3^m b_m$ (~4–5× tighter $D_m$), uses per-batch $L = \|N\|_F^2$ in `exact_cauchy_U(n, max_L)` and $U_2 \le \max \mathrm{rp}$, and uses an infinity-norm fast path before Perron–Frobenius power iteration.
   - **Bit-exact `float32` $M = J + N$ for $k = 4, 5, 6$:** for $n \le 8, L \le 21$, $\|M\|_F^2 = n^2 + 3 L \le 127$, so every partial sum in $M^2, M^3$ and $\operatorname{tr}(M^6) \le 127^3 = 2{,}048{,}383 < 2^{24}$ is exact in IEEE-754 `float32`; `k = 7, 8` promote to `float64`.
   - **Adaptive-scale recursive equilibrium bisection** (`_eq_nonpos_interval`, `max_depth = 3`): writes $t_{\mathrm{mid}} = p_m/q_t$, $t_{\mathrm{rad}} = p_r/q_t$ with per-graph power-of-2 scale $M_g \le 2^{20}$ and guards $q_t < 2^{20}, p_m < 2^{22}, p_r < 2^{16}, |Y| \le 2^{18}, E < 2^{34}, P < 2^{22}, H < 2^{36}$, keeping all `int64` products $< 2^{61} \ll 2^{63}$.
   - **Exact `float32` Newton $(u, v)$ + recursive mid-box Hurwitz + pure-`int` Rouché** (`_batch_uv_newton_f32`, `_batch_certify_mid_plus_rouche`, `exact_rouche_int`): computes $u_m = e_m(N)$ in bit-exact `float32` (for loopless binary $N$ with $n \le 8$, $\operatorname{tr}(N^8) \le 8 \cdot 7^7 = 6{,}588{,}344 < 2^{23}$), recovers $v_{m-1} = b_m - u_m$ (runtime cross-checked at startup against `faddeev_N_exact` on $K_8$ and an 8-cycle), applies exact `int64` Krawczyk/Rump + Bareiss at $(s_{\mathrm{mid}}, t_{\min})$ (`MID_SCALE = 256`, depth `0`, then depths `1..4`), and runs arbitrary-precision pure-`int` Rouché disk certification (zero `Fraction`/`gcd`, scaling by $100^n D^n$ for $D \in \{256, 4096, 65536\}$) on closed disks $D(z_0, r) \subset \{\operatorname{Re} z > 0\}$.
   - Every surviving boundary graph falls through to the unchanged exact `Fraction` verifier `exact_exclude_graph_on_box` (Bernstein subdivision up to depth 14, box bisection up to depth 12).

## Verification

- Negative/tamper unit checks passed: `(z + 1)^8` and `(z - 0.01)(z + 1)^7` rejected by `exact_rouche_int` and `_certify_c_mat_int`; `(z + 0.01)(z + 1)^7` certified unstable by `exact_rouche_int`; `8`-clique equilibrium (`N = 0`) rejected by `batch_certify_eq_nonpos_int`; runtime startup cross-check of `_batch_uv_newton_f32` against `faddeev_N_exact` on $K_8$ and an 8-cycle passed; positive control `n`-clique survival asserted inside `exclude_order_vectorized`.
- Format check: `tools/biology_evidence_check.py` (`OK: ready for its check`).
- Exact claim comparison: `tools/biology_claim.py` (`certified: the run's interval [9, 9] lies inside the claimed [9, 9] (exact rational comparison)`).
- Official isolated Docker sandbox (`lts-biology-run:ba0c7bb96b07`, Python 3.12, `--network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges`, `PYTHONDONTWRITEBYTECODE=1`, single-threaded BLAS): **`exit 0` in `457.90 s` (`458.50 s` wall)**, stdout `{"interval": ["9", "9"]}`:
  - `n = 2..6`: `12,321` reduced graphs, `248` fallbacks (`0.19 s`)
  - `n = 7, cost <= 16`: `3,283,781` reduced graphs, `3` fallbacks (`1.34 s`)
  - `n = 8, cost <= 18`: `289,840,612` leaves, `40,467` fallbacks (`338.31 s`)
  - `n = 8, L = 19..21`: `160,868,448` leaves (`L=19`: `160,865,233` / `173` fallbacks; `L=20`: `3,215` / `0`; `L=21`: `0` / `0`) (`118.04 s`)
  - `n = 8, cost >= 22`: excluded directly by $c_2(s', t_{\min}) < 0$.
