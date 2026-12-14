# A first certified value for gamma(17): crt = 51

## Result

The program embeds one explicit size-17 tanglegram (rooted binary trees `L`, `R`
on leaves `0..16` and a perfect matching `sigma`) and computes its minimum
crossing number exactly:

    crt(T) = 51,  i.e.  gamma(17) >= 51.

No explicit value for `n = 17` is published (published explicit baselines are
only the powers of two: `gamma(8) >= 9`, `gamma(16) >= 44`, `gamma(32) >= 208`),
so this is the first certified value recorded for `n = 17` and sets the baseline
for later submissions on that size.  It is a **baseline, not a record**: the
general upper bound is `C(17,2)/2 - 17/4 = 63.75`, so 63 is the largest value the
bound allows.

## Method

For a fixed layout of `L`, the crossing status of a pair of matching edges
depends only on the flip at the lowest common ancestor in `R` of the two
`R`-leaves.  For an internal node `v` of `R` with child leaf sets `A`, `B`, let

    x_v = # {(a,b) in A x B : rank_L(inv[a]) > rank_L(inv[b])},

where `inv[r]` is the `L`-leaf matched to `R`-leaf `r`.  Flipping `v` alone swaps
`x_v` and `|A||B| - x_v` crossings, and the choices at different nodes are
independent, so the best `R` layout contributes `sum_v min(x_v, |A||B| - x_v)`.
The program enumerates **all** layouts of `L` (every internal node, cherries
included: `2^16` orders, the root flip redundant but kept) and takes the minimum.

The same program checks the formula against the definitional brute force over the
layouts of **both** trees on a fixed 6-leaf tanglegram, so the formula and the
definition are cross-checked.

## Exactness and cost

All arithmetic is Python integer arithmetic: ranks, pair counts, sums and the
minimum.  There are no floats, no randomness, no external libraries and no
precomputed certificate.  The run prints `[51, 51]` and takes a few seconds on
one CPU (`65536` layouts of `L`, `16` internal nodes of `R`, 136 matching pairs
in total).

## Reproduction

    python3 -I run.py

The last line is `{"interval": ["51", "51"]}`.
