# Standard-parameter CTLN nonclique supports

The interval is for the **least number of vertices at the fixed standard
parameters** `(epsilon, delta) = (1/4, 1/2)`, question (b), not the general
parameter minimum in question (a). Exact exhaustive enumeration excludes all
nonclique stable supports of size at most 7. A new, globally nondegenerate
9-vertex witness improves the previously posted 10-vertex upper bound in
[PR #9](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/9).
The resulting interval is [8,9]; size 8 is not decided by this check.


Set the external drive to 1, which loses no generality because uniformly
rescaling the state absorbs the original positive drive. For a support of
size `n`, let `N` be the zero-diagonal indicator of absent directed edges,
with `N[i,j]=1` if j does not point to i. The active Jacobian is
`-A/4`, for `A = I + 3J + 3N`, and the equilibrium on the support solves
`Ax = 4·1` with all coordinates strictly positive. Any support in a larger
network satisfies those conditions for its own induced digraph, so eliminating
its induced digraph suffices without imposing off-support constraints.
A clique with a target cannot be a fixed-point support: the target's input
is `1 - 3n/(3n+1) > 0`. Thus only nonclique induced digraphs need the search.

## Exhaustive enumeration

1. Simultaneously relabel rows and columns so that the row counts of `N`
   are nondecreasing. All such rows are generated, including ties, with no
   assumption of a unique labeling. Within each degree class discard a prefix
   only if swapping two already assigned equal-degree labels would make that
   prefix lexicographically smaller (numeric ordering of the row masks).
   A globally lexicographically least relabeling remains. Omit the all-zero missing-edge matrix,
   which is a clique.
2. If `A` is positive stable, every coefficient of `det(sI+A)` is strictly
   positive: the real factors have two positive coefficients, and the
   conjugate-pair quadratic factors have three positive coefficients. Its
   degree-`n-2` coefficient is the sum of the order-two principal minors.
   Here that equals `7*binom(n,2) - 9*(#missing arcs + #mutually missing pairs)`.
   The enumeration uses this strict bound as a budget, charging the
   reciprocal surcharge when the later row of the pair is chosen. The
   budget cannot increase when more rows are added.
3. If some row of `A` weakly dominates another in all columns and strictly
   dominates it in one, a strictly positive solution of `Ax = 4·1` cannot
   exist. The row-pair masks exclude precisely the applicable dominance
   condition: `N[i,j]=1`, `N[j,i]=0`, and all missing neighbors of j
   outside the pair are missing neighbors of i too, or its reverse.
4. For each surviving matrix compute exact coefficients of `det(sI+A)`
   by Newton identities with a documented signed-64-bit bound. Filter
   nonpositive coefficients, and test all leading Hurwitz determinants
   using rational Gaussian elimination. A positive-stable survivor is also
   checked for a positive solution using exact Cramer's rule. No
   nonclique digraph survives. The new 9-vertex example uses unlimited Python
   integers for Newton identities and the same rational determinant checks.

## Explicit nine-vertex witness

The missing-neighbor row masks of `N` (vertices numbered 0 through 8; source
vertex is the bit index) are:

    [160, 24, 290, 128, 320, 130, 10, 272, 10]

Its fixed point is
`(232,88,400,280,124,16,196,340,196)/1729` at drive 1. The descending
coefficients of `det(sI+A)` are
`[1,36,90,678,1314,2988,4593,4113,3546,1729]`. The exact check recomputes
these algebraic conditions. It also checks every one of the 511 nonempty
principal systems and every uniform-input Cramer determinant for the
stronger global nondegeneracy used in the literature, rather than relying
only on the vacuous off-support condition of this full-support witness.

A floating-point graph search seeded from PR #9 suggested the witness.
The search is not part of the proof: all claimed conditions are checked
from the supplied graph in exact arithmetic. The lower-bound computation
does not use the witness, PR #9, or any pre-generated graph table. An
independent local C++ implementation verified the size-7 exclusion using
descending row counts, lexicographically greatest representatives, and
Bareiss determinants. A second witness replay computed the coefficients
by summing principal minors instead of Newton identities.

The submitted search uses NumPy only for bounded exact integer arithmetic,
requires no external data or network, and regenerates all candidates.
This is a finite exact computation, not a Lean result.
