# ell-graph-suppressors-moran-bd: certified finite record to order 1024

Problem: https://lefttosolve.com/biology/p/ell-graph-suppressors-moran-bd

This folder claims the interval `["1024", "1024"]`: every even order `N = 6, 8, ..., 1024`
(the ℓ-graph `ℓ_N`, `N = 2n + 2`, for `n = 2, ..., 511`) is certified a suppressor of
selection under Birth–death (Bd) updating with uniform initialization for **all** `r > 1`.
The enclosure is an exact integer compared in exact rational arithmetic.

## Provenance and credit

The mathematical witness `TABLE` and the superharmonicity framework are **not** new here:

* @mrcoven94, PR #433 (`mrcoven94-1`, order 200), introduced the `K_n`-type superharmonic
  witness `B`, the hypergeometric control positivity certificate, and the shifted
  `X = 3/2 + Y` argument covering all `n >= 10`.
* @mattbromage, desk candidate #5569 (`mattbromage-1`, verified in #5632, order 224),
  sharpened the scalar inequality and denominator constant, added exact sharp-`K`
  matching for orders `6..20`, and verified through order 224.
* @147as001, PR #479 (`147as001-1`, order 576), restricted the unused Boolean elimination
  plan `gates()` to `n <= 64` (retaining it everywhere it is consumed plus structural
  coverage through order 130) and extended the finite replay to order 576.
* Earlier finite records and proofs this chain stands on: #344 (@woud420, 66), #322,
  #289, #162, #7 (@brightburrow, 24, merged). A Lean proof of the all-orders statement
  is in PR #97; that is a separate track and is not claimed here.

This submission builds on PR #479 (`147as001-1`) and #5569 (`mattbromage-1`) by
accelerating the exact per-state residual verification (`fast_residual`) so that every
transient orbit across all 510 even orders `N = 6, 8, ..., 1024` (89,871,095 transient
orbits in total) is certified in ~90 s and ~29 MB peak RSS on one core in pure Python
standard library arithmetic.

## Mathematical soundness of the per-order certificate

For an even order `N = 2n + 2`, the Bd Markov chain on `ℓ_N` reduces by `S_n × S_n` and
the half-swap `(i, j, a, b) ~ (j, i, b, a)` to `m = (n + 1)(2n + 3) - 2` canonical
transient orbits `(i, j, a, b)` plus absorbing states `empty = (0, 0, 0, 0)` and
`full = (n, n, 1, 1)`. Every transient state has strictly positive upward weight
(increasing `|z| = i + j + a + b` by 1) and strictly positive downward weight (decreasing
`|z|` by 1): for `0 < i + j + a + b < 2n + 2`, the upward weight sum
`(n-i)((n+1)(i+j)+2na) + (n-j)((n+1)(i+j)+2nb) + (1-a)((n+1)i+2nb) + (1-b)((n+1)j+2na)`
is strictly positive (if `a = b = 0` then `i + j >= 1`, so either `i < n` or `j < n` or
`i = j = n` gives a positive clique or hub term; if `a + b = 1` the `2n` bridge term is
positive; if `a = b = 1` then `i + j < 2n` gives a positive clique term), and downward
positivity follows by complement symmetry `(i, j, a, b) -> (n - i, n - j, 1 - a, 1 - b)`.
Thus absorption occurs with probability 1 and the fixation probability `φ(z)` is the
unique harmonic function with `φ(empty) = 0`, `φ(full) = 1`.

With `s = r - 1 > 0` and `B(i, j, a, b; s) ∈ Z[s]` (degree 4 in `s`, positive common scale
divided by `gcd(*factors) > 0`), set `B_0 = B(0, 0, 0, 0)`, `E = B(n, n, 1, 1) - B_0`,
`T(s) = ((1 + s)^N - 1) B_0 - E`, and
`g(z) = (r^N B_0 - r^{N - |z|} B(z)) / T(s)`.
Then `g(empty) = 0`, `g(full) = 1`, and at every transient state `z` with `|z| = k`,
superharmonicity `(L g)(z) <= 0` is equivalent (since `T(s) > 0` and `r > 0`) to
`F_z(s) >= 0`, where
`F_z(s) = Σ_{up} w(z -> z') (B(z') - (1 + s) B(z)) + Σ_{down} w(z -> z') ((1 + s) B(z') - B(z))`
is a degree-5 polynomial in `s`. Verifying all six coefficients of `F_z(s)` are `>= 0`
certifies `F_z(s) >= 0` for all `s > 0`, hence `φ(z) <= g(z)` by the discrete maximum
principle. Averaging over the uniform initial state gives
`Φ_0(r) - Φ_ℓ(r) >= Φ_0(r) - g_avg(r) = (r^{N-1} s) / ((r^N - 1) T(s) (n + 1)) · C(s)`,
where `S(s) = ((1 + s)^N - 1) / s`, `A(s) = n B(1, 0, 0, 0) + B(0, 0, 1, 0) - (n + 1) B_0`,
and `C(s) = S(s) A(s) - (n + 1) E(s)`. Asserting `min(B_0) > 0`, `min(T) == T[0] == 0`,
`T[1] > 0`, `min(C) == C[0] == 0`, and `C[2] > 0` certifies `T(s) > 0` and `C(s) > 0` for
all `s > 0`, hence `Φ_ℓ(r) < Φ_0(r)` strictly for all `r > 1`.

## Why `fast_residual` is bit-for-bit exact

1. **Precomputed grid & positive scaling.** `build_grid(B)` computes the 64 bivariate
   polynomials `B(i, j, a, b)` for `0 <= i, j <= 3`, `a, b ∈ {0, 1}` once and explicitly
   asserts both cubic degree in `i` and `j` (matching `B(i, 4, a, b)` and `B(4, i, a, b)`)
   and half-swap symmetry `B(i, j, a, b) == B(j, i, b, a)`. At each `n >= 6`, dividing all
   `X`-powers `[(n - 4)^u 4^(deg - u)]` by their positive `gcd` preserves every sign.
2. **Exact streaming along `i`.** Since `B` is cubic in `i` and `j`, exact Newton forward
   differences evaluate `B(i, j, a, b)` at the 9 needed `j`-slots `(0..6, n - 1, n)` while
   keeping only 3 consecutive `i`-rows in memory (`O(1)` memory per order).
3. **Exact per-state polynomial stepping in `j` with boundary cross-checks.** For fixed
   `(n, a, b, i)`, each `B` coefficient has degree `<= 3` in `j` and every Bd transition
   weight has degree `<= 2` in `j`, with boundary weights `(n - j)(...)` and `j(...)`
   vanishing identically at `j = n` and `j = 0`. Thus `j -> F(i, j, a, b; s)` is
   identically a polynomial in `j` of degree `<= 5` across all `j ∈ {0, ..., n}`, uniquely
   determined by its direct transition evaluations at `j = 0, 1, 2, 3, 4, 5`. For every
   nonempty canonical row `(n, a, b, i)`, `fast_residual` computes `F` directly from the
   exact Bd transition weights at `j = 0..5` and `j = n`, asserts the 5th finite
   difference vanishes (`d5 == 0`, confirming degree `<= 4`), steps exact integer forward
   differences through **every** canonical transient state `j ∈ [j_start, j_end)` asserting
   `F_k(j) >= 0` for all `k = 0..5`, and asserts bit-for-bit equality between the final
   stepped value at `j = n` and the independent direct transition evaluation at `j = n`.
4. **Full retention of all cross-checks.**
   * `witness()` checks the symbolic all-orders inequalities (`n >= 10`).
   * `N <= 20`: exact rational function via Krylov + Berlekamp–Massey + exact back
     substitution, sharp-`K` matching, and banded elimination `circuit_at(r = 2)`.
   * `N <= 14`: independent exact Bareiss solve of the full `2^N`-state labelled chain at
     three random rational `r`.
   * `n <= 64` (`N <= 130`): full `chain(n)` and Boolean-semiring `gates(states, rows)`.
   * `n = 6..16`: bit-for-bit cross-check of `fast_residual()` against `residual_direct()`
     on every transient state `F_z(s)` as well as `T(s)` and `C(s)`.

## Rigour, limits, and timing

* Exact integer and `Fraction` arithmetic only; zero floating-point operations.
* Assertions enforced (`if not __debug__: raise RuntimeError(...)`).
* Standard library only (`json`, `sys`, `fractions`, `math`, `random`, `resource`);
  no network, no files, no environment reads.
* Local sandbox check (`BIOLOGY_SANDBOX=unshare`, single core, Python 3.14, assertions on):
  **78 s** wall time, **~29 MB** peak RSS, printing `{"interval": ["1024", "1024"]}` —
  well inside the 600 s / 2 GB sandbox limits (leaving >7x time headroom locally and >2.5x
  headroom on slower CI runners).
