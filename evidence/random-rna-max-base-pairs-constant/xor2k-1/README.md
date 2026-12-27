# Certified lower bound 137/400 = 0.3425 <= beta for random RNA maximum base pairs

**Result.** `run.py` certifies **`137/400 = 0.3425 <= beta <= 1/2`** in exact `int64` arithmetic.
This improves the best merged lower bound on `main` (`1343/4000 = 0.33575` from `kernl-3`, PR #139)
by **`+0.00675`** (`+2.0%` relative). Only the lower bound is claimed here; the upper endpoint `1/2`
is the trivial bound `N(x) <= n/2`.

## Folding family: zipper plus nested local hairpins (H = 6, D = 20)

Let `x` be a uniform random string of length `n = 2m + 3` over `{A, C, G, U}`. Split `x` into two
independent uniform strings of length `m`:
- `X = x_1, ..., x_m` (left half, read forward), and
- `Y = x_n, x_{n-1}, ..., x_{m+4}` (right half, read backward, so `Y_j = x_{n+1-j}`),
leaving a 3-base gap `x_{m+1}, x_{m+2}, x_{m+3}` in the middle.

Building on the zipper alignment strategy of `kernl-3` (PR #139), our causal policy walks along `X` and `Y`
with cursors `(cx, cy)` (offset `o = cx - cy` kept in `[-D, D]`, `D = 20`), observing lookahead windows of
length `H = 6` (`X[cx : cx+6]` and `Y[cy : cy+6]`). At each step it chooses among **7 legal moves**:
1. **Skip X** (if `o + 1 <= D`): advance `cx` by 1 (`0` pairs, `1` base used).
2. **Skip Y** (if `o - 1 >= -D`): advance `cy` by 1 (`0` pairs, `1` base used).
3. **Zipper match** (if `X[cx]` pairs with `Y[cy]`): add `(cx, n - 1 - cy)`, advance `cx, cy` by 1 (`1` pair, `2` bases).
4. **Local L=5 hairpin on X** (if `o + 5 <= D` and `X[cx]` pairs with `X[cx + 4]`): add `(cx, cx + 4)`, advance `cx` by 5 (`1` pair, `5` bases; loop length `4 - 0 - 1 = 3 >= 3`).
5. **Local L=5 hairpin on Y** (if `o - 5 >= -D` and `Y[cy]` pairs with `Y[cy + 4]`): add `(n - 1 - (cy + 4), n - 1 - cy)`, advance `cy` by 5 (`1` pair, `5` bases; loop length `3 >= 3`).
6. **Local L=6 hairpin on X** (if `o + 6 <= D` and `X[cx]` pairs with `X[cx + 5]`): add `(cx, cx + 5)`, advance `cx` by 6 (`1` pair, `6` bases; loop length `5 - 0 - 1 = 4 >= 3`).
7. **Local L=6 hairpin on Y** (if `o - 6 >= -D` and `Y[cy]` pairs with `Y[cy + 5]`): add `(n - 1 - (cy + 5), n - 1 - cy)`, advance `cy` by 6 (`1` pair, `6` bases; loop length `4 >= 3`).

### Why the resulting set of pairs is always a valid secondary structure

- **Loop length >= 3:** Every zipper pair `(i, j)` has `i < m` and `j >= m + 3`, so `j - i - 1 >= 3`.
  Every `L=5` local hairpin has span 4 (loop length 3) and every `L=6` local hairpin has span 5 (loop length 4).
- **Disjoint positions:** Each move advances `cx` and/or `cy` strictly past every base it pairs, and `X` and `Y`
  occupy disjoint index ranges `[0, m-1]` and `[m+3, n-1]`.
- **No crossing pairs:** At step `t`, all prior zipper pairs `(i_prev, j_prev)` satisfy `i_prev < cx` and
  `j_prev > n - 1 - cy`, while all future pairs lie inside `[cx, n - 1 - cy]`. A local hairpin on `X` lies
  entirely inside `[cx, cx + L - 1]`, strictly nested inside every prior zipper pair and strictly to the left
  of every subsequent pair; symmetrically, a local hairpin on `Y` lies strictly inside `[n - cy - L, n - 1 - cy]`,
  strictly to the right of every subsequent pair. Thus no two pairs can ever cross.

## Exact order-4 symmetry and exact `int64` submartingale proof

Encode bases as `0=A, 1=U, 2=C, 3=G` (allowed pairs `{0,1}`, `{2,3}`, `{1,3}`). Two exact involutions preserve
the uniform distribution, all pairing rules, and all 7 moves:
1. **Half-swap:** `(o, X_win, Y_win) <-> (-o, Y_win, X_win)`, restricting `o` to `0 .. D`.
2. **Alphabet involution `phi(b) = b ^ 2` (`A<->C`, `U<->G`):** preserves `{AU, GC, GU}` exactly, restricting
   the first base of `X_win` to `{0, 1}`.

This reduces the `41 * 4^6 * 4^6 = 687,865,856` states to `21 * 2048 * 4096 = 176,160,768` canonical states
with zero approximation.

Let `lambda = 2 * beta = 137/200 = 0.685` and `SCALE = 2 * 200 * 131072 = 52,428,800`. Each move's Lagrangian
reward `matches - lambda * (bases_used / 2)` multiplied by `SCALE` is an exact integer (`R_SKIP`, `R_MATCH`,
`R_HP5`, `R_HP6`). Every transition averages over `4`, `16`, `1024`, or `4096` uniform fresh base suffixes —
all divisors of `4^6 = 4096`.

Floating-point value iteration (warm-started from `H = 5` and solved at `lambda + 0.0005`) produces an `int32`
potential `V_int`. `verify_exact_int64` then checks, in exact `int64` arithmetic with an explicit overflow guard
(`4096 * (max(|V_int|) + 4 * SCALE) < 2^60 << 2^63`), that
```
4096 * T(V_int)(s) >= 4096 * V_int(s)
```
for every canonical state `s` (and hence by symmetry for all `687,865,856` full states).

Under the maximizing policy, `Z_t = sum_{u<t} r_u + V_int(s_t) / SCALE` is a submartingale. Stopping at
`tau = inf{t : cx_t > m - H or cy_t > m - H}` (bounded by `tau <= 2m`, since every move consumes >= 1 base),
optional stopping gives `E[matches] >= lambda * E[(cx_tau + cy_tau)/2] - (max V - min V)/SCALE`. Because
`|cx_tau - cy_tau| <= D` and `max(cx_tau, cy_tau) >= m - H`, we have `(cx_tau + cy_tau)/2 >= m - H - D/2`,
so `E[N(X_{2m+3})] >= lambda * m - O(1)`. Dividing by `2m + 3` and letting `m -> infinity` yields
`beta >= lambda / 2 = 137/400 = 0.3425`.

## Independent self-test & resource usage

- `self_test_folding()` executes the exact optimal policy induced by `V_int` on 60 random RNA strings of length
  803 and verifies every secondary-structure invariant (allowed pairs, loop >= 3, disjoint bases, non-crossing)
  plus empirical pair density (`~0.336` at `n=803` after finite-size boundary loss, `> 0.335`).
- Runtime: ~2 minutes on 1 CPU core (Python 3.12, `numpy==2.2.6`), peak RSS ~1.05 GB (well within the 10 min / 2 GB sandbox limits).
- All checks use explicit runtime exceptions (no reliance on `assert`, safe under `python3 -I -O`).
