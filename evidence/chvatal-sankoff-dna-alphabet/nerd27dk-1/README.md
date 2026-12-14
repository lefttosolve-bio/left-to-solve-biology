# Asymmetric four-letter costs for the fractional-backtracking cover: γ₄ < 267/400 ≈ 0.667500000

For independent uniform words of length `n` over the four-letter DNA alphabet, let `L_n` be
the length of their longest common subsequence and `γ₄ = lim E[L_n]/n`. This certificate proves,
in exact integer and rational arithmetic,

    γ₄ < 267/400 ≈ 0.667500000

`run.py` prints `{"interval": ["0", "267/400"]}` on its last line. The lower endpoint `0` is
trivial; the upper endpoint is the strict bound.

## What is new relative to PR #412 (mrcoven94-1) — Builds-on

This contribution keeps the whole machine of `mrcoven94-1`: the two-letter anchor, the canonical
`M`/single backtracking rule with equal splitting of genuine ties, the gapped drop-transfer
profiles, the adaptive cover, the integer Perron check and the Jensen comparison. Two things
change.

1. **The five pattern costs were shared by both words.** In that encoding an `X`-step and a
   `Y`-step of the same four-letter equality pattern were charged the same price, so the cost
   vector was forced to be symmetric. The canonical rule is *not* symmetric — on a tie it prefers
   the `Y`-deletion, so an `X`-step carries a drop gate that a `Y`-step does not — and the
   spectral sensitivities of the two words are measurably different. The category of a `Y`-step
   is moved from `0..4 / 15..19` to `5..9 / 20..24`, which costs one addition in `outgoing()`
   (and in the independent re-derivation inside `verify_cover()`); every other part of the
   pipeline is untouched. The automaton itself does not change: with equal `X` and `Y` prices the
   edge weights are the same as before, and `run.py` reproduces the same 4,912,508 live states and
   44,664,265 edges as PR #412.
2. **Ten prices and α are re-tuned on the Perron boundary.** With `c^x_s`, `c^y_s > 0` and
   `4 max c ≤ 1` per word, the Jensen step separates into the two words (they are independent),
   and the certified threshold becomes

       B(c^x, c^y, α) = ( Σ_s p_s (−log 4c^x_s) + Σ_s p_s (−log 4c^y_s) ) / log α,
       p = (1,3,3,3,6)/16  (the five classes of the fifteen four-letter equality patterns),

   subject to the cover's weighted transition matrix having spectral radius `< 1`. The prices
   were moved by projected gradient steps on that constraint surface, using the left and right
   Perron eigenvectors for the sensitivities `∂log ρ/∂log c`. The symmetric optimum of #412 is a
   point of this larger family, so the new bound is never worse; at that point the asymmetry
   residual `|proj| = 2.8e-2` (log units) is a hundred times the residual left by the symmetric
   tuning (`3.2e-4`), which is what the improvement comes from.

## Why the bound holds

The derivation is the one in #412's README, with the charge of a letter made explicit per word.

* Padding the words with the anchor gives `4^{-2n} α^{L_n}` for a path of length `ℓ ≤ 2n`; every
  path step is charged `c^x_u` (`X`-step), `c^y_v` (`Y`-step) or `α c^x_u c^y_v` (`M`), so each
  letter of each word is charged exactly once by its four-letter pattern.
* `verify_cover()` re-derives the entire cover from the stored state words — every outgoing
  category, both gates, the anchor, the drop-transfer projection and the hole masks — so the
  matrix used by the Perron check is the matrix of a cover of every canonical path.
* `certify()` rounds each rational price **up** to a multiple of `10^{-9}`, checks the int64
  guards, and verifies for every row `D v_i − Σ_j ⌈10^9 w_ij⌉ v_j > 0` with `1 ≤ v_i ≤ 2^31`,
  proving `ρ < 1` (Collatz–Wielandt). No floating point takes part in that check.
* The suffix after the last `M` contributes at most `(4 max c^x)^{b}` per word, and `4 max c ≤ 1`
  for each word, so it is at most 1.
* Jensen: each four-letter window of either word is uniformly distributed, so
  `E[Π_t 4c^x_{s(t)}] ≥ exp(Σ_s p_s log 4c^x_s)` and the same for `Y`; the words are independent.
  Dividing by `n` and letting `n → ∞` gives `γ₄ log α + Σ_s p_s log(4c^x_s) + Σ_s p_s log(4c^y_s) ≤ 0`.
* The final comparison is the exact integer test
  `α^{8p} · (Π_s (4c^x_s)^{f_s/4} · (4c^y_s)^{f_s/4})^q > 1` for the rational `p/q` printed.

## Parameters and error analysis

`c^x`, `c^y` (denominator `10^8`), `α`, and the certified `p/q` are on the last lines of `run.py`.
The printed bottom line is `p/q`. Everything the bound depends on is either an exact rational
checked by integer arithmetic (`ρ < 1`, the Jensen comparison) or the combinatorial cover, checked
by `verify_cover()` and `local_checks()` (exhaustive over the 4-letter local rules, the 512²
crossing table, the 256 four-letter multiplicities and all 24 alphabet permutations). The only
approximations are the two asymptotic steps of the argument (the `O(n)` path-length factor and the
six boundary windows), both of which are `o(n)`.

The prices printed are the tuned point rounded to multiples of `10^{-8}` (`α` to `10^{-4}`). At those
rounded prices the integer Perron inequality holds with relative slack `2.2·10^{-4}` — about three
orders of magnitude more room than the `1.3·10^{-7}` of PR #412 — so the certificate does not depend
on the search reproducing the same cover to the last state; `certify()` re-checks the whole
inequality from scratch on whatever cover the run builds. The Jensen side has a margin of
`8.2·10^{-5}` in `γ` (`B(c^x,c^y,α) = 0.667408` against the certified `267/400 = 0.6675`).

## Reproducing

    python3 run.py

inside the biology sandbox (Python 3.12, `numpy`, one core, 2 GB, no network); it prints one JSON
line, `{"interval": ["0", "267/400"]}`, taking about four minutes. `--mode` is not used: the
program always runs the full build and certification.
