# A first certified value for gamma(15): crt = 38

## Result

The program embeds one explicit size-15 tanglegram (rooted binary trees `L`, `R`
on leaves `0..14`, identity matching) and computes its minimum crossing number
exactly:

    crt(T) = 38,  i.e.  gamma(15) >= 38.

No explicit value for `n = 15` is published (published explicit baselines are only
`gamma(8) >= 9`, `gamma(16) >= 44`, `gamma(32) >= 208`), so this is the first
certified value recorded for that size and sets the baseline for later
submissions on `n = 15`.  The general upper bound is
`C(15,2)/2 - 15/4 = 48.75`, so 48 is the largest value the bound allows; this is
a baseline, not a record.

## Method

For a fixed layout of `L`, the crossing status of a pair of matching edges
depends only on the flip at the lowest common ancestor in `R` of the two
`R`-leaves.  For an internal node `v` of `R` with child leaf sets `A`, `B`, let

    x_v = # {(a,b) in A x B : rank_L(a) < rank_L(b)}.

Flipping `v` alone swaps `x_v` and `|A||B| - x_v` crossings, and the choices at
different nodes are independent, so the best `R` layout for that `L` layout
contributes `sum_v min(x_v, |A||B| - x_v)`.  The program enumerates **all**
layouts of `L` (every internal node, cherries included: `2^15` orders, the root
flip redundant but kept) and takes the minimum.

The same program checks the formula against the definitional brute force over the
layouts of **both** trees on a fixed 6-leaf tanglegram, so the formula and the
definition are cross-checked.

## Exactness and cost

All arithmetic is Python integer arithmetic: ranks, pair counts, sums and the
minimum.  There are no floats, no randomness, no external libraries and no
precomputed certificate.  The run prints `[38, 38]` and takes a few seconds on
one CPU (`32768` layouts of `L`, `14` internal nodes of `R`, at most `7 * 8`
pairs each).  The optimal layout found has `L` order

    5 11 4 13 12 14 3 9 10 8 1 6 7 2 0

and an `R` order attaining the same value is obtained by the per-node flips; a
direct inversion count on the selected layout pair gives 38, the definitional
value.

## Reproduction

    python3 -I run.py

The last line is `{"interval": ["38", "38"]}`.
