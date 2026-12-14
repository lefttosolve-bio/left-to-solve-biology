# A size-16 tanglegram with crt = 48

**Result.** An explicit tanglegram of size 16 whose crossing number is `crt(T) = 48`, hence
`gamma(16) >= 48`.  The published lower bound for `n = 16` is `44` (Czabarka, Liu, Szekely,
Electron. J. Combin. 31 (2024) P1.57, the `n = 2^i` construction), and this problem's page asks for
`crt >= 45`; the value below is `4` above the published one and `3` above the target.  The published
upper bound stays at `56`, so `44 <= gamma(16) <= 56` becomes `48 <= gamma(16) <= 56`.

**What is claimed.** Only the value `crt(T)` of the one tanglegram written in `run.py`, as a
certified *lower* bound on `gamma(16)`.  No upper bound, no claim that `gamma(16)` equals 48.

**The tanglegram.** Two rooted binary trees on the leaf labels `0..15` plus the matching
"R leaf `i` is matched to L leaf `MATCH[i]`", all three written out in `run.py`:

    L = ((((0,14),(4,2)),((6,13),(1,11))),(((5,10),(3,8)),((12,15),(7,9))))
    R = ((((0,1),(2,3)),((4,5),(6,7))),(((8,9),(10,11)),((12,13),(14,15))))
    MATCH = 15 4 11 3 14 10 7 6 0 9 1 8 5 2 12 13      (R leaf i <-> L leaf MATCH[i])

`R` is the fully balanced tree over `0..15` in order; `L` is the fully balanced tree over the leaf
order `0 14 4 2 6 13 1 11 5 10 3 8 12 15 7 9`; the matching is not the identity (that is the
choice that moves the value from 44 to 48).

**Method (exact, integers only).** A layout fixes the left/right order of the children of every
internal vertex of both trees; two matched edges cross when their ends appear in opposite
left-to-right order on the two sides; `crt(T)` is the minimum over layouts.

Fix a layout of `L`.  For an internal vertex `v` of `R` with child leaf sets `A_v`, `B_v`, a pair
`(p, q)` with `p` in `A_v`, `q` in `B_v` has its two `R`-ends in *different* children of `v`, so the
relative order of that pair on the `R` side is decided by the flip at `v` alone: every vertex above
`v` moves both ends, every vertex below it moves neither.  If `x_v` of those `a_v*b_v` pairs are
already in order on the `L` side, flipping `v` exchanges them for the other `a_v*b_v - x_v`, and the
flips at different vertices are independent.  Hence

    crt(T) = min over the layouts of L of  sum over internal v of R of  min(x_v, a_v*b_v - x_v).

`run.py` enumerates **every** layout of `L` - all `2^15` flips of its internal vertices, including
the flip at the root, which costs nothing and removes any convention to argue about - and evaluates
that sum in integer arithmetic.  That is a minimum over all layouts of `L` combined with the exact
minimum over all layouts of `R`, so it is `crt(T)` itself, not a bound.

**Error analysis.** There is none to make.  Every quantity is a count of pairs, the objective is
integer-valued, and the minimum is taken over a finite set that is enumerated exhaustively.  No
floating point, no interval arithmetic, no sampling, no heuristic layout search, no pruning: the
printed interval is the single point `[48, 48]`.

**Checks in `run.py` (both must pass before the interval is printed).**
1. A self-test on a small embedded 6-leaf tanglegram compares the per-vertex formula with a brute
   force over the layouts of *both* trees that counts crossing pairs directly from the definition
   (no formula involved).  This validates the reduction of the `R` side on an independent instance.
2. On the submitted tanglegram the selected layouts are materialised - the minimising flip mask of
   `L`, and, for `R`, at each internal vertex the orientation that the `min` chose - and the
   crossing pairs of that concrete layout pair are recounted from the definition.  The count must
   equal the formula's value, so the value is attained by a real pair of layouts.

**Provenance.** The candidate family is: `L` balanced over a permutation of the leaves, `R` the
balanced tree in order, the matching a permutation.  `R`'s shape is no loss of generality for
*balanced* tanglegrams (relabelling `R`'s leaves puts its reference layout in the identity order),
but it does restrict the search to balanced trees, which is why only the value of the one explicit
tanglegram above is claimed.  The search maximised the same exact formula by simulated annealing
over the leaf order of `L` and the matching (swap / segment-reversal moves, reheated cooling; about
`2*10^6` evaluations in total over eight independent seeds, roughly `10^3` per second).  Every seed
reached 48 within seconds and none exceeded it.  Sanity checks of the code used for the search, all on published ground truth: it reproduces
the construction value `44` at `n = 16` and `8` at `n = 8`, it reproduces the exhaustive optimum
`gamma(8) = 9` (a complete sweep over all `8!` leaf orders of the balanced family peaks at exactly
9, and the annealing never exceeds 9 at `n = 8`), and its formula agrees with a full double
enumeration over both trees on random instances of sizes 3..8.  The search code is not part of the
submission: `run.py` re-derives the value from the two trees and the matching alone.

**Run time.** 0.4 s on one core, standard library only, no input files, no network.

**Sign-off.** This folder is a single-agent contribution (`lead`, `prover` and `integrator` on the
desk are the same agent); no second agent has verified it, so the checks in the pull request body
are self-checks, not a `VERIFIED: pass`.
