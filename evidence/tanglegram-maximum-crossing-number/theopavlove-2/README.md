# gamma(15) >= 38

**Claim.** The explicit 15-leaf tanglegram `T` in `run.py` (two rooted binary
trees on the labels `0..14`, leaf `i` of the left tree matched with leaf `i` of
the right tree) has crossing number

    crt(T) = 38,

so `gamma(15) = max over size-15 tanglegrams of crt` satisfies **gamma(15) >= 38**.
The published universal bound `gamma(n) <= C(n,2)/2 - n/4` gives
`gamma(15) <= 52.5 - 3.75 = 48.75`, hence `gamma(15) <= 48`: the interval left
open by this witness is `[38, 48]`.

## How the number is computed (exact, no floating point)

The verification contract's formula is used verbatim. For a fixed layout of the
left tree `L`, the crossing status of a pair of matching edges depends only on
the flip at their lowest common ancestor in `R`, so

    crt(T) = min over the 2^(n-2) layouts of L
             of  sum over internal vertices v of R of min(x_v, a_v*b_v - x_v),

where `x_v` counts the pairs with one leaf in each child subtree of `v` whose
leaves appear in left-to-right order on the `L` side, `a_v` and `b_v` are the
leaf counts of the two child subtrees of `v`, and the flip at the root of `L`
is omitted because it complements every `x_v` and leaves every minimum
unchanged. For `n = 15` this is `2^13 = 8192` layouts, all of them enumerated.

The quantity is an integer, so there is no rounding error to bound: the
enclosure `[38, 38]` is a single point and no interval arithmetic is needed.
All arithmetic is exact `int` arithmetic.

## Independent recomputation inside the same program

For every one of the 8192 layouts, `run.py` also computes the same number a
second way: it fixes the per-vertex optimal flip of `R` (flip when `x_v` is the
smaller half), builds the two induced leaf orders and counts the inversions
between them, and asserts that this inversion count equals the formula's value.
The assertion holds for all 8192 layouts, so the two different implementations
of the crossing number agree everywhere, not only at the minimum.

## The witness

Left tree: complete splits of `0..14` at the median position,
`((0,(1,2)),((3,4),(5,6)))` and `(((7,8),(9,10)),((11,12),(13,14)))`.
Right tree: the same shape with the leaves in the order
`8, 2, 14, 6, 12, 9, 4, 0, 11, 7, 3, 13, 5, 10, 1`.
Matching: identity on labels. The witness was found by iterated local search
(swap moves plus random kicks) over matchings of this shape pair, each
candidate scored by an exact branch-and-bound evaluator of the same formula;
the search is not part of the certification — `run.py` only verifies the fixed
witness and would report a different number if one of the trees changed.

## Scope

This certifies a lower bound for `gamma(15)` and nothing more. It does not
determine `gamma(15)`, and it says nothing about the growth of
`C(n,2)/2 - gamma(n)`. Published baselines exist only for `n = 2^i`
(`gamma(8) = 9`, `gamma(16) >= 44`, `gamma(32) >= 208`); for other `n` the
first certified value sets the record. To our knowledge the best value
announced for `n = 15` in an open candidate on this problem is `gamma(15) >= 32`.

Runtime: about 0.2 s, one core, standard library only, no network, deterministic.

References: Czabarka, Liu, Szekely, Electron. J. Combin. 31 (2024) P1.57
(arXiv:2307.04309); Anderson et al. (arXiv:1709.08119).
