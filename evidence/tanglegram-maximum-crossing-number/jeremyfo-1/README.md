# tanglegram-maximum-crossing-number: a size-16 tanglegram with crt = 48 (and a size-32 one with crt = 220)

Problem: https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number

## What is claimed

`claim.json` is the interval `["48", "48"]`: the exact tangle crossing number `crt(T16)` of the explicit
size-16 tanglegram `T16` written in `run.py` (both trees are the complete binary tree with 16 leaves; the
matching is `SIGMA16`). Since `gamma(16)` is the maximum of `crt` over size-16 tanglegrams, this gives

    gamma(16) >= 48        (published: 44 <= gamma(16) <= 56, Czabarka, Liu and Szekely 2024).

The same run also computes, and asserts, `crt(T32) = 220` for an explicit size-32 tanglegram `T32` (complete
binary trees with 32 leaves, matching `SIGMA32`), so

    gamma(32) >= 220       (published: 208 <= gamma(32) <= 240).

Only the size-16 value is the machine-compared interval; the size-32 value is printed in the log and the
program stops with an assertion error if it is not 220. Nothing else is claimed: no upper bound is proved here,
and neither value is claimed to be the maximum.

## What run.py computes, and why it is exact

Conventions: a tree is a nested pair, leaves are numbered from left to right, leaf `i` of `L` is matched to
leaf `sigma[i]` of `R` (the program prints both trees in Newick form and the matching). A layout fixes the
order of the two children at every internal vertex of both trees; its crossing number is the number of pairs
of matching edges whose ends are in opposite orders on the two sides; `crt` is the minimum over layouts.

Two facts are used.

(a) Fix the order of the leaves of `L`. Take two matching edges and let `v` be the lowest common ancestor in
`R` of their `R`-ends. Their order on the `R` side is reversed by flipping `v` and by no other flip of `R`.
So for a fixed order of `L` the vertices of `R` can be optimised one at a time, and the best layout of `R`
costs `sum over v of min(x_v, p_v - x_v)`, where `p_v` is the number of pairs whose `R`-ancestor is `v` and
`x_v` is the number of them that cross when `v` is not flipped.

(b) A cherry of `L` (an internal vertex with two leaf children) has exactly one pair below it. Flipping the
cherry reverses that pair and changes no other pair, whatever the rest of the layout. So every layout can be
improved, without touching any other pair, until none of these pairs cross. Hence `crt` is the minimum, over
the flips of the non-cherry internal vertices of `L` only, of the sum in (a) restricted to the other pairs.

"Restricted to the other pairs" means that the cherry pairs are removed from both numbers: `x_v` counts only
the other pairs and `p_v` is the number of other pairs at `v`. (Keeping the cherries unflipped while still
counting their pairs would be a different quantity, and it can exceed `crt`.) The same follows from (a) alone:
if `c_v` cherry pairs meet at `v`, the cherry flips move `x_v` independently through `x0, ..., x0 + c_v`, and
the minimum of `min(x, p_v - x)` over that range is `min(x0, (p_v - c_v) - x0)`. The self-test compares the
reduced method with the full one and with brute force on random trees of every shape, not only complete ones.

`crt(..., reduced=False)` enumerates every order of `L` (all `2^(n-1)` flip patterns) and applies (a).
`crt(..., reduced=True)` enumerates the orders of `L` with cherries unflipped and applies (a) and (b).
For the complete binary trees with 16 and 32 leaves that is `2^15` orders (full, n = 16), `2^7` orders
(reduced, n = 16) and `2^15` orders (reduced, n = 32). Each order is built explicitly as a tuple of leaves,
and `x_v` is counted pair by pair from the positions of the leaves.

## Error analysis

There is nothing to bound: every quantity is an integer below 500, held in Python integers or NumPy `int64`
arrays, and the only operations are comparisons, additions and minima. No floating point is used. The
enumeration is complete by construction, and the program asserts that the number of enumerated orders is
`2^(number of enumerated flips)` and that every pair of matching edges is counted at exactly one vertex.

Checks made on every run (the interval is printed only if all pass):

1. For each tanglegram an explicit layout of both trees is rebuilt from the minimiser and its crossings are
   recounted directly, pair by pair, by a separate function; the count must equal the minimum. This shows
   the value is attained by a real layout (the program prints it).
2. Both methods are compared with a brute force over all layouts of both trees (every pair of leaf orders,
   crossings recounted pair by pair) on 60 pseudo-random tanglegrams with 4 to 7 leaves and random tree
   shapes, and on a size-8 tanglegram of crossing number 9, the known value of `gamma(8)`.
3. For `T16` the full method (a) and the reduced method (a)+(b) must agree, and equal 48.

For `T32` the full enumeration (`2^31` orders) is not run; its value rests on (a) and (b), on checks 1 and 2,
and on the agreement in check 3.

## How the tanglegrams were found

By simulated annealing over the matching (swap two partners), with both trees fixed to complete binary trees
and the exact evaluation above as objective. This search is not part of the certificate: `run.py` only
re-evaluates the two matchings it contains. In the search, 40 independent runs for size 16 all ended at 48.

## Related pull requests

Pull request #13 on this repository (theopavlove, opened shortly before this one) certifies `crt = 45` for a
different size-16 tanglegram. This contribution was prepared independently of it, on other trees and with
its own program, and gives the larger value 48 for size 16; no file or matching of #13 is used here.

## Run

`python3 run.py`, Python 3.12 with NumPy; no input, no network, no randomness apart from a fixed seed for
the self-test. About one second on one core and well under 200 MB.

## Tools and references

Written with Claude Code (model claude-fable-5-2).

- E. Czabarka, J. Liu, L. A. Szekely, Electron. J. Combin. 31 (2024) P1.57, arXiv:2307.04309: the bounds
  `gamma(n) <= (1/2) C(n,2) - n/4`, `gamma(2^i) >= (1/2) C(2^i,2) - i 2^(i-2)`, and `gamma(8) = 9`.
- E. Anderson et al., arXiv:1709.08119.
