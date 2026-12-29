# Contact bounds for S100b and S100a on the square lattice

The primary quantity in claim.json is the maximum number of nonconsecutive
H-H contacts of S100b. Its enclosure is **[50, 52]**. The same run gives
**[48, 50]** for S100a. Equivalently the minimum energies lie in
[-52, -50] and [-50, -48], respectively. These are partial bounds. They
leave both record and optimality questions open.

Run `python3 -I run.py` with Python 3.12. The computation uses only the
standard library, integer coordinates, integer bit sets and exhaustive
finite searches. No external tables, solver, network or compiler are needed.
The last output line is the primary interval with string endpoints.

## Witnesses and perimeter

The input strings in run.py are the expanded sequences from the
[problem statement](https://lefttosolve.com/biology/p/hp-2d-square-benchmark-100mers).
The program prints both 99-step witnesses. Starting at the origin, U and R
increase y and x, and D and L decrease them. The checker tests length, unit
steps and 100 distinct positions. For each zero-based i it counts earlier
H indices j strictly below i-1 at Manhattan distance one from H at i.
Thus each non-chain contact is counted once.

For a finite site set S write p(S) for half the number of lattice edges
from S to its complement. Each internal edge uses two of the 4|S| directed
edge ends. For the H sites, internal edges partition into consecutive HH
bonds and contacts C. Consequently

    p(H) = 2|H| - (# consecutive HH bonds) - C.

The program counts overlapping HH bonds. Both sequences have 39. To prove
the two upper bounds it suffices to exclude p(H) <= 20 in both cases.

| Sequence | H | p(H) | Witness C | Excluded C |
| --- | ---: | ---: | ---: | ---: |
| S100a | 55 | 71 - C | 48 | >= 51 |
| S100b | 56 | 73 - C | 50 | >= 53 |

## Necessary sites

Mark every central P of an HPH triple as Q. Its two chain neighbors occupy
distinct adjacent H sites. All marked centers occupy distinct non-H sites
by injectivity. Write X for every non-H lattice site with at least two H
neighbors and Q for the subset actually used as centers. Inserting any
center into H changes the half-perimeter by 2 minus the number of its
already present neighbors, which is nonpositive even if centers touch.
Thus K = H union Q has 64 sites and p(K) <= p(H). This argument also
applies separately to every component of K under side adjacency.

An H with a P neighbor along the original chain must be on the H boundary,
meaning it lacks at least one of its four possible H neighbors. Let B
count all such boundary sites geometrically, including any extras. Counting
distinct chain indices with a P neighbor gives the following requirements.
Odd and even refer to one-based indices.

| Sequence | H odd/even | Q odd/even | Required boundary odd/even | Maximum interior odd/even |
| --- | --- | --- | --- | --- |
| S100a | 28/27 | 4/5 | 15/13 | 13/14 |
| S100b | 28/28 | 4/4 | 15/15 | 13/13 |

## Projection and disconnected sets

For a nonempty side-connected set of width w and height h, every row and
column of its box is occupied. Every horizontal run contributes two
horizontal perimeter edges, and every vertical run contributes two vertical
ones. Hence w+h <= p and the area is at most floor(p squared / 4).
For a union of components half-perimeters add, and the same area bound
follows by summing squares and bounding by the square of the sum.

Each extreme row or column of a K component contains H. Otherwise any Q
there could have at most one H neighbor. An interior row without H contains
a Q and must have H immediately above and below that Q. Thus no two
consecutive rows are H-free. The column argument is identical.

For an uncolored test on several components, translate their boxes so that
the column intervals are consecutive and disjoint and the row intervals
are also consecutive and disjoint, in the same order. No intercomponent
side adjacency can result. This preserves H adjacencies, boundary status
and all used centers. Extra candidate sites can only relax the test. The
sum of the new box dimensions is at most the sum of component K
half-perimeters. Swapping axes if needed puts the smaller dimension first.
We use no checkerboard or embedding constraint on this translated union.

Suppose K is disconnected. Its components contain whole maximal chain
blocks of H and Q. The code verifies that every block has at least two
sites. If d is the minimum K component half-perimeter, then 3 <= d <= 10.
For each d from 5 to 10 the program checks that

    floor(d*d/4) + floor((20-d)*(20-d)/4) < 64.

For d equal to 3 or 4, remove a component attaining d. It has at most
four sites and can account for at most four of the required boundary H
and Q indices combined. The rest has 51 to 56 H sites, with H
half-perimeter at most 17 since the removed H portion had half-perimeter
at least d. Its K box can be packed as above into width at most 8. It
must still provide at least 37 - 4 = 33 boundary H and used Q combined.
For every possible remaining Q count q from 0 to 9, exclude_disconnected
uses the row search below to exclude B >= 33-q and |X| >= q. This proves
connectivity before we use the original geometry.

## Row search and exact arithmetic

The connected case fits into a strip of width 10 with at most 20 rows.
Translations put the first H row at the top and some H in column zero.
We allow narrower shapes in the same strip. Candidate sites cannot lie
outside the H bounding box since there they would have at most one H
neighbor. The search starts and ends with nonempty H rows and allows
isolated empty rows. It may explore additional shapes, which is safe.

The transition from H mask x to y costs the number of horizontal runs in y
plus the population of y outside x, exactly the vertical runs starting
there. The sum equals p(H). A zero row costs zero but cannot be repeated.
After a row with k sites and remaining budget d, suppose j further rows
are nonempty. They require at least j horizontal runs, leaving at most
d-j new vertical runs. Each such row has at most min(w,k+d-j) sites.
Maximizing j times this bound over 0 through d proves the area cutoff.
It is nondecreasing in k and d, justifying the sorted-loop breaks.

In solve, n is the H population still to place. The previous row carries
two pending masks. The mask u marks H with H above and on both sides.
The mask v marks empty sites with exactly one H among those three neighbors.
The next row y completes precisely the interior sites in u intersect y
and the further candidates in v intersect y. In y itself, ready counts
empty sites with at least two known H neighbors immediately. They never
enter the pending mask. At n = 0 the implicit next row is empty, so there
are no more contributions. Empty sites beyond either end cannot qualify.

Bit 64*q+i records a suffix with exactly i additional interiors and at
least q additional candidates. There are at most 56 interiors in any
whole layout, so no interior count carries into another field. Each edge
shifts by its two scores and alternatives combine by bitwise OR. The four
right shifts close downwards by 0 through 15 fields. This suffices because
one step adds at most ten candidates (ready is outside y and the late
additions are inside y). Already smaller thresholds are represented in
the child. Keeping fields 0 through 9 therefore preserves every requested
threshold. Python integers have no fixed word limit. Horizontal reflection
of the previous row and both pending masks preserves every uncolored
suffix score. These cached tests never select a single maximizing layout.

## Checkerboard and chain search

Each unit step changes checkerboard color. The colored recursion tries
both possible correspondences between index parity and color. At entry
color zero means the even columns of the row about to be chosen. Late
scores from the preceding row use the opposite column parity. The state
tracks remaining H of color zero (the total fixes the other count), two
minimum candidate counts and two interior allowances. The colors swap
on advancing a row. The uncolored test only rejects a suffix if even
the summed requirements are impossible. Every viable edge is retained,
with identical suffix states shared. The traversal keeps width <= height
and the lexicographically least row list under horizontal and vertical
reflections. Each orbit has a representative because the strip includes
all such normalized images and both phases are available.

The board uses eleven bits per row, including one padding bit, so neighboring
columns never wrap. The bit index has parity x+y. For every retained H
layout, survives tries all choices of the requisite number of Q sites
by enumerating the omitted subset of X. A chosen center with exactly two
H neighbors forces both as chain neighbors. Two such centers cannot force
the same H because neither marked sequence contains QHQ.

For each compatible color assignment the program places all 64 H and Q
indices injectively. An H needing Q must touch Q. An H needing an ordinary
P must touch the complement of K, which includes space beyond the box.
An H needing both must satisfy both tests and have at most two H
neighbors. The domain sizes must accommodate the corresponding disjoint
classes of indices of each color. Only H without any P chain neighbor
can occupy H interior sites. For each color, exactly the number of these
indices minus the interior count can be spent on boundary sites.

The depth-first search uses a fixed order checked to be a permutation
of the 64 indices. It imposes adjacency to one previously placed chain
neighbor when available. Ignoring any other adjacency and leaving all
ordinary P positions unspecified only enlarges the search. Any actual
fold would pass every test along its own placements. A surviving assignment
raises an error and prevents the interval from being printed. As a
positive control the same placement tests must accept the cores pinned
to the two verified witnesses. Pins are disabled in the refutation.

Exhaustion proves p(H) >= 21 by integrality. Substituting into the
perimeter identity gives the stated upper bounds. The computation uses
no rounding, sampling, timeout-based pruning or unverified search results.
