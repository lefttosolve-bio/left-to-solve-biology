# ell-graph suppressors: certified N_max = 28

**Problem.** `ell-graph-suppressors-moran-bd`: for every even order `N = 2n+2` from 6 to
`N_max`, certify that the ℓ-graph `ℓ_N` is a suppressor of selection for the Birth–death
Moran process, i.e. `Phi_0(r) - Phi_{ℓ_N}(r) > 0` for all `r > 1`, where `Phi_0(r)` is the
well-mixed fixation probability. The quantity claimed here is `N_max = 28`.

**This contribution builds on** the merged evidence
`evidence/ell-graph-suppressors-moran-bd/brightburrow-1/` (PR #7), which certified
`N = 6, 8, ..., 24`. The program is that exact-arithmetic pipeline with `N_MAX_TARGET` raised
from 24 to 28, and it re-certifies every even order 6..28 from scratch. Nothing is taken on
trust from the previous run: each order's rational fixation function, its identity certificate
and both positivity certificates are re-derived and re-checked in this run.

## Method (all integer / rational arithmetic; zero floating point)

1. **Symmetry reduction.**  `ℓ_{2n+2}` is invariant under `S_n x S_n` and the swap of
   `a, b`, so the Birth–death chain reduces exactly to the states `(i, j, α, β)` (mutant
   counts `0<=i,j<=n` in A and B, two bits for a and b) with the canonical order
   `(i,α) <= (j,β)`: `m = 404` transient states for `N = 28` (`n = 13`).
2. **Exact integer block-tridiagonal system** `M(r) x(r) = b(r)`, grouped by total mutant
   count `k = i+j+α+β`; rows scaled by `2n(n+1)` and divided by their row gcd.
   `Phi_{ℓ_N}(r)` is the uniform average of the single-mutant fixation probabilities.
3. **Modular evaluation.**  For a prime `p < 1.5e9`, `Phi_{ℓ_N}(r) mod p` is evaluated at
   `r = 1, 2, ..., M` simultaneously with a batched int64 block-tridiagonal Thomas algorithm
   (no overflow: `(p-1)^2 < 2^63`).
4. **Rational reconstruction.**  Cauchy rational interpolation mod `p` at consecutive nodes
   gives `P mod p, Q mod p`; several primes are combined by CRT and rational reconstruction to
   obtain the integer polynomials `P_N, Q_N` with `Phi_{ℓ_N} = P_N / Q_N`
   (`deg P = deg Q = 391` for N = 28).
5. **Deterministic identity certificate.**  The identity `Phi_{ℓ_N} = P_N / Q_N` in `Q(r)` is
   proved mod `p` at `m + max(dP,dQ) + 1` points for enough primes that the product of the
   certifying primes exceeds the Cauchy–Hadamard coefficient bound `B_coeff` of the
   cross-multiplied difference polynomial (`B_bits = 7916`, 260 certifying primes for N = 28);
   then the difference polynomial is identically zero in `Z[r]` (zero error).
6. **Positivity on `(1, ∞)`.**  Substitute `r = 1 + t`. Both `Q_N(1+t)` and
   `Num(Phi_0 − Phi_{ℓ_N})(1+t)` are certified positive for all `t > 0` with exact Pólya
   nonnegative-coefficient tests (with an exact primitive Sturm sequence fallback). For every
   order 6..28 both tests pass by Pólya coefficient positivity (with the factor `t^1` at
   `t = 0` for the difference).
7. **Independent raw-chain validation for `N ≤ 14`.**  For `N = 6, 8, 10, 12, 14` the reduced
   solution is lifted to all `2^N` subsets of the raw graph `ℓ_N` and all `2^N − 2` exact
   integer harmonic-balance equations are checked (plus a direct 62x62 Gaussian solve at
   N = 6), and the average is compared with `P_N(r)/Q_N(r)` at three rational `r`.

## Observed run (single core, OMP_NUM_THREADS=1)

```
[N=  6] deg= 17 m= 19  cert_p=  5 (extra= 0) B_bits= 153 | full-2^N OK | 0.09s
[N=  8] deg= 31 m= 34  cert_p= 10 (extra= 1) B_bits= 302 | full-2^N OK | 0.03s
[N= 10] deg= 49 m= 53  cert_p= 24 (extra= 0) B_bits= 653 | full-2^N OK | 0.13s
[N= 12] deg= 71 m= 76  cert_p= 32 (extra= 0) B_bits= 907 | full-2^N OK | 0.40s
[N= 14] deg= 97 m=103  cert_p= 51 (extra= 3) B_bits=1546 | full-2^N OK | 1.37s
[N= 16] deg=127 m=134  cert_p= 67 (extra= 3) B_bits=2018 | 1.78s
[N= 18] deg=161 m=169  cert_p= 97 (extra= 5) B_bits=2952 | 4.66s
[N= 20] deg=199 m=208  cert_p=110 (extra=10) B_bits=3336 | 8.95s
[N= 22] deg=241 m=251  cert_p=158 (extra=10) B_bits=4806 | 23.46s
[N= 24] deg=287 m=298  cert_p=183 (extra=11) B_bits=5570 | 44.35s
[N= 26] deg=337 m=349  cert_p=232 (extra=20) B_bits=7071 | 80.59s
[N= 28] deg=391 m=404  cert_p=260 (extra=20) B_bits=7916 | 141.91s
total 307.73s, last stdout line {"interval": ["28", "28"]}
```

The final line is `{"interval": ["28", "28"]}`; `claim.json` states the same interval. The
program uses only the standard library, NumPy and exact Python integers
(`fractions.Fraction` only in the independent raw-chain validation), has no network access,
and runs in about 5.1 minutes on one core, inside the 10-minute budget.

## What is claimed / not claimed

* Claimed: for every even order `N` from 6 through 28, `Phi_0(r) > Phi_{ℓ_N}(r)` for all
  `r > 1` (certified by the exact positivity certificates above); hence `N_max ≥ 28`.
* Not claimed: a proof for all `n` (the general statement is still open), nor any statement
  about orders above 28.
