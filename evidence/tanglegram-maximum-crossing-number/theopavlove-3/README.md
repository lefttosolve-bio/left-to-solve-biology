# gamma(17) >= 49 (first certified value at n = 17)

**Claim.** The explicit 17-leaf tanglegram `T` in `run.py` (two rooted binary
trees on the labels `0..16`, leaf `i` of the left tree matched with leaf `i` of
the right tree) has crossing number

    crt(T) = 49,

so `gamma(17) = max over size-17 tanglegrams of crt` satisfies **gamma(17) >= 49**.
The published tables carry no value for n = 17 (they list gamma(16) >= 44 and
gamma(32) >= 208), so as far as I can check this is the first certified lower
bound recorded for that size. The universal bound `gamma(n) <= C(n,2)/2 - n/4`
gives `gamma(17) <= 68 - 4.25 = 63.75`, hence `gamma(17) <= 63`; the interval
left open by this witness is `[49, 63]`.

## How the number is computed (exact, no floating point)

The verification contract's formula is used verbatim. For a fixed layout of the
left tree `L`, the crossing status of a pair of matching edges depends only on
the flip at their lowest common ancestor in `L`, so

    crt(T) = min over the 2^(n-2) layouts of L
             of  sum over internal vertices v of R of min(x_v, a_v*b_v - x_v),

where `x_v` counts the pairs with one leaf in each child subtree of `v` whose
leaves appear in left-to-right order on the `L` side, `a_v` and `b_v` are the
leaf counts of the two child subtrees of `v`, and the flip at the root of `L` is
omitted because it complements every `x_v` and leaves every minimum unchanged.
For n = 17 this is 2^15 = 32768 layouts, all of them enumerated; the minimum is
exact, not a heuristic. The quantity is an integer, so the enclosure `[49, 49]`
is a single point and no interval arithmetic is needed. All arithmetic is exact
`int` arithmetic, and the run takes a few seconds.

## Validation of the program itself

`run.py` runs two self-tests before the computation:

* the 15-leaf tanglegram of the earlier accepted submission (evidence folder
  `theopavlove-2`) must give `crt = 38`, and it does;
* for two 6-leaf tanglegrams it recomputes the crossing number from the
  definition (minimum over all `2^(n-1) x 2^(n-1)` layouts of both trees of the
  number of inversions between the two induced leaf orders) and asserts that
  it equals the contract formula. They agree.

A third check was made outside the program: an independent implementation of the
same formula, itself checked against the definition-level brute force on random
tanglegrams with 4 to 8 leaves, gives the same value 49 for these trees.

## How the tanglegram was found (not part of the certificate)

Local search over tree pairs: random binary trees, then simulated annealing with
two moves (swap two leaf labels; replace a random subtree by a random tree on
the same leaf set), scoring each candidate with the exact formula above. The
same search, run at n = 16, reaches 44, which is the published record for that
size, so the pipeline is calibrated against the literature; at n = 17 it reaches
49.
