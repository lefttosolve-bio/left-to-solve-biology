# Certified suppression of selection for ℓ-graphs `ℓ_6` through `ℓ_260`

## Result
We prove in pure Python 3.12 (standard library only; zero floating-point arithmetic in the verification phase) that for every even order `N = 2n + 2` with `6 ≤ N ≤ 260` (`2 ≤ n ≤ 129`) and **every real fitness `r > 1`**, the ℓ-graph `ℓ_{2n+2}` is a strict suppressor of selection for the Birth–death Moran process under uniform initialization:

$$\Phi_{\ell_{2n+2}}(r) < \Phi_0(r) = \frac{1 - r^{-1}}{1 - r^{-(2n+2)}}.$$

This improves the certified lower bound on `N_max` from `200` (prior result in `results.json`, PR #433) to `260`.

## Mathematical Method & Proof of Rigor

### 1. Symmetry reduction and exact unnormalized generator
By invariance under permutations of `A` (`|A|=n`), permutations of `B` (`|B|=n`), and swapping `(A, a) ↔ (B, b)`, the Bd Moran chain reduces exactly to states `(i, j, α, β)` with `0 ≤ i, j ≤ n`, `α, β ∈ {0, 1}`, canonicalized into three types for each mutant count `m = i + j + α + β ∈ {0, …, N}`:
- `tp = 0`: `(α, β) = (0, 0)`, `k = i + j = m`, `z = i − j ∈ [−Z, Z]` (symmetric in `z → −z`).
- `tp = 1`: `(α, β) = (1, 0)`, `k = i + j = m − 1`, `z = i − j ∈ [−Z, Z]` (and `(0, 1)` maps to `(j, i, 1, 0)` with `z ↦ −z`).
- `tp = 2`: `(α, β) = (1, 1)`, `k = i + j = m − 2`, `z = i − j ∈ [−Z, Z]` (symmetric in `z → −z`).

Here `Z = min(k, 2n − k)`. Because the total fitness `W = (r − 1)m + N > 0` factors out of the harmonic equation, the fixation probability `h_r(s)` is the unique solution of `(L_r h_r)(s) = 0` on transient states `1 ≤ m ≤ N − 1` with `h_r(0,0,0,0) = 0` and `h_r(n,n,1,1) = 1`, where `L_r = r B_1 + D_1` has exact transition rates (scaled by `2n(n+1)` to integers):
- `i → i+1`: `r (n−i)((n+1)k + 2nα)`, `i → i−1`: `i((n+1)(2n−k) + 2n(1−α))`,
- `j → j+1`: `r (n−j)((n+1)k + 2nβ)`, `j → j−1`: `j((n+1)(2n−k) + 2n(1−β))`,
- `α: 0→1`: `r ((n+1)i + 2nβ)`, `α: 1→0`: `(n+1)(n−i) + 2n(1−β)`,
- `β: 0→1`: `r ((n+1)j + 2nα)`, `β: 1→0`: `(n+1)(n−j) + 2n(1−α)`.

### 2. Well-mixed defect and `U`-coordinates
Let `G_r(s) = (1 − r^{−N}) h_r(s)` and write `G_r(s) = 1 − r^{−m} + r^{−m} U_r(s)`, so `U_r = 0` at `m = 0, N`. A direct edge count gives the exact isothermal defect:

$$r^m \bigl(L_r (1 - r^{-m})\bigr)(s) = (r - 1)\,\delta\, X(s), \qquad \delta = \frac{n-1}{2n(n+1)}, \quad X(s) = n(\alpha+\beta) - (i+j).$$

Define the conjugated operator
$$(T_r U)(s) = r^m \bigl(L_r (r^{-m} U)\bigr)(s) = \sum_{\Delta m = +1} b_1(s \to s')\bigl(U(s') - r U(s)\bigr) + \sum_{\Delta m = -1} d_1(s \to s')\bigl(r U(s') - U(s)\bigr).$$

**Discrete Maximum Principle.** For any `r > 1`, suppose a function `W(s)` vanishes at `m = 0, N` and satisfies
$$(T_r W)(s) + (r - 1)\,\delta\, X(s) \le 0 \quad \text{for all transient } s.$$
Setting `g(s) = (1 − r^{−m} + r^{−m} W(s)) / (1 − r^{−N})`, we have `g(0) = 0`, `g(N) = 1`, and `(L_r g)(s) ≤ 0` everywhere on the irreducible transient class. Hence `L_r(g − h_r) ≤ 0` with zero boundary values, so `h_r(s) ≤ g(s)` for all `s` (minimum principle; no range restriction on `g` is needed). Therefore,
$$n W(1,0,0,0) + W(0,0,1,0) < 0 \implies \Phi_{\ell_{2n+2}}(r) = \frac{n h_r(1,0,0,0) + h_r(0,0,1,0)}{n+1} < \frac{1 - r^{-1}}{1 - r^{-N}} = \Phi_0(r).$$
Notice that `1 − r^{−N}` cancels identically—no exponentials or high-degree rational functions are ever formed.

### 3. Partition of `(1, ∞)` into three exact regimes
For each `n`, `(1, ∞)` is partitioned into three overlapping/contiguous exact regimes:

1. **Weak selection `(1, 1 + t_1]`** (`t = r − 1 ∈ (0, t_1]`, default `t_1 = 1/100`, adaptively halved if needed).
   Write `T_{1+t} = L_1 + t M` with `(M U)(s) = Σ_d d_1 U(s') − Σ_b b_1 U(s)` and `W(s, t) = Σ_{d=1}^{D} W_d(s) t^d` (`D = 3`).
   The exact linear function `W_1(s) = \frac{n-1}{n(n+3)} X(s)` satisfies `L_1 W_1 + δ X = 0` and `n W_1(1,0,0,0) + W_1(0,0,1,0) = 0` identically (both are verified in exact integer arithmetic for every `n`).
   After dividing `T_{1+t} W + t δ X` by `t^2 > 0`, we obtain a degree-`D−1` polynomial in `t ∈ [0, t_1]`, and after dividing `n W(1,0,0,0) + W(0,0,1,0)` by `t^2 > 0`, a degree-`D−2` polynomial in `t ∈ [0, t_1]`. Both are verified strictly using exact integer Bernstein conversion matrices on `[0, t_1]` (non-positivity of the operator polynomial, strict negativity of the `m=1` average).

2. **Intermediate regime `[1 + t_1, 25]`** (in reciprocal coordinates `v = 1/r`, default 8 subintervals covering `[1.01, 25]` with adaptive bisection).
   On each subinterval `v ∈ [v_lo, v_hi]` centered at `v_m = (v_lo + v_hi)/2` with half-width `h = (v_hi − v_lo)/2`, write `S_v = v T_{1/v} = S_{v_m} + s N_op` (`s = v − v_m ∈ [−h, h]`) and `W(s_state, v) = Σ_{d=0}^{D} W_d(s_state) s^d` (`D = 4`).
   Then `S_v W + (1 − v) δ X` is a degree-`D+1` polynomial in `s`, verified `≤ 0` on `[−h, h]` via exact integer Bernstein coefficients, and `n W(1,0,0,0) + W(0,0,1,0)` is verified `< 0` on `[−h, h]` via exact integer Bernstein coefficients.

3. **Strong selection `[25, ∞)`** (`u = 1/r ∈ (0, u_0]`, `u_0 = 1/25`, adaptive doubling of `R_0` if needed, `K = 8`, `K_eff = min(K, N)`).
   We construct a sub-solution `F(s, u) = Σ_{k=1}^{K_eff} F_k(s) u^k` approximating `1 − h_r(s)` on `1 ≤ m ≤ K_eff − 1`, with exact boundary values `F(0,0,0,0) = 1` and `F(m ≥ K_eff) = 0`.
   The coefficients `F_1, …, F_{K_eff − 1}` are computed in exact `Fraction` arithmetic so that the `u^0, …, u^{K_eff − 1}` terms of `r^{−1} L_r F` vanish identically, and `F_{K_eff}` is computed downward in exact `Fraction` arithmetic with positive slack absorbing the `u^{K_eff + 1}` term on `[0, u_0]`.
   Exact integer Bernstein verification checks `(1/r) L_r F(s, u) ≥ 0` on `[0, u_0]` for all `1 ≤ m ≤ K_eff − 1`. By the discrete maximum principle applied to `E = (1 − h_r) − F` (`L_r E ≤ 0`, `E(0) = 0`, `E(m ≥ K_eff) = 1 − h_r ≥ 0`), we obtain `1 − h_r(s) ≥ F(s, u)` everywhere. Finally, exact Bernstein verification proves `avg_{m=1} F(s, u) − u > 0` for all `u ∈ (0, u_0]` (after verifying the `u^1` coefficient is identically `0` and dividing by `u^2 > 0`). Since `1 − Φ_0(r) = u (1 − u^{N−1}) / (1 − u^N) < u` for all `u ∈ (0, 1)`, this yields `Φ_{ℓ_{2n+2}}(r) < Φ_0(r)` for all `r ≥ R_0`.

### 4. Exact polynomial-in-`z` verification (no floating point in proofs)
Floating-point block-tridiagonal collocation (in `z/n`) is used **only** to propose rational witness polynomials `W_d(m, tp; z) = (A_0 + A_1 z + A_2 z^2) / (Q n^2)` with integer coefficients `A_0, A_1, A_2` (`A_1 = 0` for `tp ∈ {0, 2}`). Once rounded to integers, every operator evaluation (`4n(n+1)` scaling removes all denominators) produces an exact integer cubic polynomial `c_0 + c_1 z + c_2 z^2 + c_3 z^3` in `z`. Exact integer cubic Bernstein verification on `[L, R]` (`L = 0` for `tp ∈ {0, 2}`, `L = −Z` for `tp = 1`, `R = Z`), with recursive subdivision down to exact integer evaluation on the parity grid `z ≡ k (mod 2)` when needed, proves non-positivity for **every** valid state `(i, j, α, β)`.

## Error Analysis & Self-Test
There is zero approximation or floating-point error in any accepted step: every inequality confirming `L_r g ≤ 0`, `L_r F ≥ 0`, `avg W < 0`, and `avg F > u` is evaluated in exact arbitrary-precision Python `int`/`Fraction` arithmetic. Running `python3 run.py --self-test` cross-checks `_eval_op_poly_int` directly against state-by-state transition enumeration on `n = 2, 3, 4, 5` and verifies the exact integer Bernstein conversion identities.

## Running
```bash
python3 run.py --self-test
python3 run.py
```
Outputs `{"interval": ["260", "260"]}` on its last stdout line.
