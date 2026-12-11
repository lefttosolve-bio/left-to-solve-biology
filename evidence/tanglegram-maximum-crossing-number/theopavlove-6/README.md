# A size-21 tanglegram with crt = 79

**Result.** An explicit tanglegram of size 21 whose crossing number is `crt(T) = 79`, so
`gamma(21) >= 79` (the largest crossing number over size-21 tanglegrams).  For sizes that are
not a power of two there is no published baseline; this is the first certified value recorded on
the problem page for `n = 21`.

**What is claimed.** Only the value `crt(T)` for the one tanglegram written in `run.py`.  It is a
certified *lower* bound on `gamma(21)`, nothing more: no upper bound, no claim that `gamma(21)` equals
79.

**Method (exact, integers only).** `T` is a pair of rooted binary trees `L`, `R` on the same `n`
leaf labels plus the identity matching.  A layout fixes the left/right order of the children of
every internal vertex of both trees; it crosses a pair of matched edges when the two ends appear in
opposite left-to-right order on the two sides.  `crt(T)` is the minimum over layouts.

Fix a layout of `L`.  For an internal vertex `v` of `R` with child leaf sets `A_v`, `B_v`, a pair
`(p, q)` with `p` in `A_v`, `q` in `B_v` has its two `R`-ends in *different* children of `v`, so its
relative order on the `R` side is decided by the flip at `v` alone - every other vertex either sits
above `v` (moving both ends) or below it (moving neither).  If `x_v` of those pairs are already in
order on the `L` side, the flip at `v` gives the other `a_v*b_v - x_v` of them, and the flips at
different vertices are independent.  Hence

    crt(T) = min over layouts of L of  sum over internal v of R of min(x_v, a_v*b_v - x_v).

`run.py` enumerates **every** layout of `L` (`2^(n-1)` of them, including the flip at the root, which
reverses all pairs at once and leaves every term unchanged) and evaluates that sum in integer
arithmetic.

**Error analysis.** There is none to make: every quantity is a count of pairs and the minimum of an
integer-valued function over a finite, explicitly enumerated set.  No floating point is used, no
sampling, no heuristic layout search - the enumeration is exhaustive, so the printed interval is a
single point `[79, 79]`.

**Checks in `run.py` (they must pass before the interval is printed).**
1. A self-test on a small embedded 6-leaf tanglegram compares the per-vertex formula with a brute
   force over the layouts of *both* trees that counts crossing pairs directly from the definition
   (no formula involved); they must agree, which validates the reduction of the `R` side.
2. On the submitted tanglegram the layout the formula selects is materialised explicitly (all
   flips of L from the minimising mask, the per-vertex choice of R from the same counts) and its
   crossing pairs are recounted from the definition; the count must equal the formula's value, so
   the value is attained by a real layout.

**Provenance.** The pair of trees was obtained from the size-20 tanglegram of the earlier
contribution `theopavlove-5` (`crt = 73`) by inserting one matched cherry into each tree — every
choice of the two insertion points and of the orientation was scored with the formula above — and
then improving the matching by simulated annealing, each candidate scored with the formula and the
best one verified by the full enumeration reproduced here.  The search code is not part of the
submission: `run.py` re-derives the value from the trees alone.

**Run time.** About 11 s on one core, standard library only, no input files, no network.
