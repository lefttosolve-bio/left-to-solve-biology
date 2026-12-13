# ell-graph-suppressors-moran-bd: certified finite record to order 576

Problem: https://lefttosolve.com/biology/p/ell-graph-suppressors-moran-bd

This folder claims the interval `["576", "576"]`: every even order `N = 6, 8, ..., 576`
(the ℓ-graph `ℓ_N`, `N = 2n+2`) is certified a suppressor of selection for **all**
`r > 1`. The enclosure is an integer, compared in exact rational arithmetic.

## Where the mathematics comes from (credit)

The method is **not** mine, and nothing in the mathematical core is new here:

* @mrcoven94, PR #433 (200), introduced the `K_n`-type superharmonic witness `B`,
  the state-space covering by hypergeometric controls, and the shifted
  `X = 3/2 + Y` positivity argument that makes the bound uniform for `n >= 10`.
* @mattbromage, desk candidate #5569 (`mattbromage-1`, commit `288924f7`, verified
  by an independent verifier in note #5632), sharpened the scalar inequality and
  the denominator constant, added the exact sharp-`K` cross-check for orders 6-20,
  and replayed the interval to 224.
* Earlier finite records the chain stands on: #344 (@woud420, 66), #322, #289, #162,
  #7 (@brightburrow, 24, merged).

`run.py` here is #5569's program with **one** change (below) and a larger `END`.
The all-orders statement for `n >= 10` is proved by the witness's uniform polynomial
positivity, not by the finite replay; the finite replay is the per-order machine
check that the site records as `N_max`. A Lean proof of the general statement exists
in PR #97; that is a different contribution and is not claimed here.

## What run.py checks

Per order `N = 2n+2`, `n = 2 ... 287`:

1. **Chain.** The Bd chain on `ℓ_N` reduced by `S_n x S_n` and by the half-swap
   `(i,j,α,β) ~ (j,i,β,α)`, giving `m = (n+1)(2n+3) - 2` transient states plus the
   two absorbing states. All arithmetic is exact (`int`, `fractions.Fraction`).
2. **Witness.** `B` is built from the integer `TABLE` as a sparse polynomial in
   `Z[X, s]`, `X = n/4 - 1`, `s = r - 1`, and the scalar inequalities that make
   `g = (r^N B_0 - r^{N-k} B)/T` superharmonic are checked once, symbolically
   (all coefficients in `Z[X, s]` nonnegative, plus strictly positive diagonal
   terms). This is the step that covers all `n >= 10` at once.
3. **Residual.** `B` is specialised at the order `n` by the exact four-point
   extrapolation in the count directions (`specialize`), and for every transient
   state the drift polynomial `F_i(s)` (degree <= 5) is formed. The program asserts
   `min(F_i) >= 0` coefficient-wise, together with the boundary conditions
   `T(0) = 0, T'(0) > 0, C(0) = 0, C''(0) > 0`, `B_0 > 0`. Coefficient-wise
   nonnegativity with one strictly positive coefficient is a Bernstein-type
   positivity certificate on `s > 0`, i.e. on `r > 1`.
4. **Cross-checks (kept exactly as in #5569).**
   * `N <= 20`: the exact rational function `Φ_ℓ = P/Q` is recovered from the
     linear system by Krylov + Berlekamp–Massey mod `2^2203-1` and exact back
     substitution; the sharp constant `K_n` is read off by matching linear terms
     and asserted equal to `195, 791/6, 128, 275/2, 11479/75, 345/2, 9554/49,
     2641/12` for `n = 2..9`, with `K_n <= (n+12)^2-1` and a strictly positive
     cubic remainder; the banded elimination replay (`circuit_at` at `r = 2`) must
     reproduce `P(1)/Q(1)`.
   * `N <= 14`: the reduced-chain answer is compared with an independent exact
     solve of the full `2^N`-state labelled chain at three random rational `r`.
   * Banded elimination structure: for every `n <= 64` (i.e. every order up to 128)
     the elimination plan is rebuilt in the Boolean semiring and its assertions
     fire: every pivot row is live and diagonal-free, and the source row reduces
     to exactly `{base, full}`.

## The one change relative to #5569, and why it is not a weakening

In #5569 the elimination plan `gates(...)` is built for every order, but its output
is **used only inside the `N <= 20` branch** (as the `circuit_at` cross-check);
for `N > 20` the value is computed and discarded. That dead work is about 55% of
the total runtime. Here `gates` is built (a) wherever it is consumed, and (b) for
*every* `n <= 64`, where its asserts are a genuine structural check and cost
nothing. So the structural coverage is the same as #5569's *effective* coverage
(#5569 also only used it for `n <= 9`) and is extended to `n <= 64`, while the
per-order certificate for large orders is unchanged: `residual`.

Nothing else in the mathematics, the tables, the inequalities or the cross-checks
was altered; the diff is `END` and the placement of one call.

## Rigour and cost

* No floating point anywhere: integers and `Fraction` only; every assertion is
  enabled (`if not __debug__: raise`), so `python -O` cannot skip a check.
* No files, no network, standard library only (`json, sys, fractions, math, random,
  resource`).
* Local run (`python3 run.py`, one core): see `Timing` below; peak RSS reported by
  the program itself. The official sandbox replay is the one that counts.
* Timing is dominated by the per-order residual over all 286 orders; the work is
  `O(n^2)` per order with big-integer coefficients, hence `O(END^3)` overall.

## Timing

One core, CPython 3.12, standard library only. Measured on the machine that wrote
this folder, with assertions on:

* `N = 224`: 24 s (the #5569 program needs 53 s for the same orders; the difference
  is the discarded plan above `N = 20`), peak RSS 72 MB.
* `N = 448`: 154 s, peak 265 MB.
* `N = 512`: 234 s, peak 333 MB.
* `N = 576` (this folder): **389 s**, peak RSS 408 MB, printing
  `{"interval": ["576", "576"]}`.

That is inside the 600 s / 2 GB budget with a factor 1.5 to spare; the official
sandbox replay number is posted in the CANDIDATE note. The per-order work is
`O(n^2)` big-integer operations, so the total scales like `END^3`: 640 would need
about 530 s here and was not attempted, to keep a real margin.
