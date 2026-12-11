# A first certified value for gamma(13): crt = 25

## Result

The program embeds one explicit size-13 tanglegram (a pair of rooted binary
trees `L`, `R` on leaves `0..12`, with the identity matching) and computes its
minimum crossing number exactly:

    crt(T) = 25,  i.e.  gamma(13) >= 25.

No explicit value for `n = 13` is published (the published explicit baselines are
only the powers of two, `gamma(8) >= 9`, `gamma(16) >= 44`, `gamma(32) >= 208`),
so this is the first certified value recorded for that size and sets the
baseline for later submissions on `n = 13`.  It is a baseline, not a record: the
upper bound is `C(13,2)/2 - 13/4 = 35.75`, so 35 is the largest value the
general bound allows.

## Method

A layout fixes the left/right order of the children at every internal node.
For a fixed layout of `L`, the crossing status of a pair of matching edges
depends only on the flip at the lowest common ancestor in `R` of the two
`R`-leaves.  Hence, writing `A`, `B` for the leaf sets of the two children of an
internal node `v` of `R` and

    x_v = # {(a,b) in A x B : rank_L(a) < rank_L(b)},

flipping `v` alone contributes `x_v` or `|A||B| - x_v` crossings, and the two
choices are independent at different nodes.  The optimal `R` layout for a fixed
`L` layout therefore contributes

    sum_v min(x_v, |A||B| - x_v).

The program enumerates **all** layouts of `L` (every internal node, cherries
included: `2^12` orders; the root flip is redundant but is kept) and takes the
minimum of that sum.  This is the formula stated in the problem's verification
contract; no cherry-flip shortcut is used.

The same program also runs a definitional brute force over the layouts of
**both** trees on a fixed 6-leaf tanglegram and asserts that it agrees with the
formula, so the formula and the definition are checked against each other.

## Exactness and cost

All quantities are Python integers: leaf ranks, the pair counts `x_v`, the sums
and the minimum.  There are no floats, no tolerances, no randomness, no external
libraries and no precomputed certificate; the printed interval is `[25, 25]`.
The enumeration is `4096` layouts of `L` times `12` internal nodes of `R` times
at most `6 * 7` pairs, and runs in well under one second on one CPU.

The optimal layout found has `L` order

    11 1 6 5 3 7 12 9 2 8 4 0 10

and an `R` order attaining the same value is

    11 12 3 8 1 9 0 5 6 2 4 7 10;

counting inversions of the matching directly on these two orders gives 25,
which is the definitional value for that layout pair.

## Reproduction

    python3 -I run.py

The last line of output is `{"interval": ["25", "25"]}`.
