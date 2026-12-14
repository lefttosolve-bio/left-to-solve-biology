# A size-16 tanglegram with crossing number 46

`run.py` submits one explicit tanglegram `T = (L, R, sigma)` of size 16 and certifies
`crt(T) = 46`. The published lower bound for `gamma(16)` is 44 (Czabarka, Liu and Szekely,
Electron. J. Combin. 31 (2024) P1.57, the construction for `n = 2^i`); the branch-and-bound
upper bound quoted there is 56. So this is a certified improvement to `gamma(16) >= 46`.

## The object

Both trees are rooted binary trees on the leaf set `{0,...,15}` and `sigma` is the identity:
leaf `i` of `L` is matched to leaf `i` of `R`. `L` is the balanced tree in natural order,

    L = ((((0,1),(2,3)),((4,5),(6,7))),(((8,9),(10,11)),((12,13),(14,15))))

and `R` is

    R = (((9,0),((7,(3,12)),((5,11),14))),(((1,15),(10,6)),((2,13),(8,4))))

(newick strings printed by `run.py`; `sigma` is printed as well).

## The computation and why it is exact

A layout fixes the child order at every internal node of both trees. The crossing number of
a layout is the number of pairs of matching edges whose leaves appear in opposite orders on
the two sides. `crt(T)` is the minimum over layouts, and

    crt(T) = min over layouts of L of  sum over internal nodes v of R of min(x_v, a_v*b_v - x_v)

because a pair of matching edges is affected only by the child order at the lowest common
ancestor `v` of its two `R`-leaves: that node alone decides whether the pair is in the same or
the opposite order on the two sides, and flipping `v` trades `x_v` pairs for `a_v*b_v - x_v`.
Pairs are partitioned by that ancestor, so the two choices at distinct nodes are independent
and the per-node minima are attained simultaneously. This is the formula of the verification
contract, applied to every one of the `2^15 = 32768` leaf orders of `L`.

`run.py` enumerates all 32768 layouts of `L` and, for each, all internal nodes of `R`, with
`x_v` counted by explicit double loops over the two child leaf lists. Everything is a Python
`int`: there is no floating point, no sampling, no interval arithmetic and no randomness, so
the printed interval `["46", "46"]` is a proof-bearing exact value, not an enclosure with an
error term. The program asserts that each tree has exactly the leaf set `0..15` and that all
32768 layouts were enumerated; it runs in about 0.2 s and needs no libraries beyond the
standard library.

## Checks done before submitting

* The same formula was compared with the literal definition (minimise the number of
  opposite-order pairs over the layouts of *both* trees) on twelve random tanglegrams with
  `n = 5, 6, 7`; the two values agreed in every case.
* The same search code reproduces `gamma(8) = 9`, the value obtained by brute force in
  Czabarka-Liu-Szekely (Fig. 3), so the implementation is calibrated against a known exact
  value and not only against itself.
* `R` was found by a hill-climbing search over pairs of rooted binary trees with the exact
  crossing number as the objective; the submitted pair is the best one found, and its value 46
  was recomputed from scratch by the program above.

## What this does and does not claim

It claims `gamma(16) >= 46`, i.e. one more than the published lower bound and two more than
the published construction. It does not claim `gamma(16) = 46`; the branch-and-bound upper
bound remains 56.
