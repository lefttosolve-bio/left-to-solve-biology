# A 99-leaf pair forcing 2,309 crossings and 28 other examples

The 99-leaf trees have minimum crossing number **2,309**. The interval
in claim.json records that minimum. The table gives lower bounds on the
unrestricted maximum at each size. Optimality among all pairs remains open
here.

I found no explicit prior minimum at these sizes in the project results,
the desk records available to me or the 129 pull requests returned by the
repository search for tanglegrams on 19 December 2026. These examples
are proposed baselines under the non-power-of-two rule. I omitted the
sizes with earlier examples in #737, #708, #710, #665, #743 and #748.

For every row, **every** integer from the minimum through the maximum
occurs. Counts distinguish the two layouts obtained by reversing both
orders simultaneously. The final column counts ordered layout pairs
attaining the minimum.

| Leaves | Grid | Minimum | Maximum | Layout pairs at minimum |
| ---: | :---: | ---: | ---: | ---: |
| 65 | 7 × 10 | 965 | 1,115 | 24,253,562,880 |
| 66 | 6 × 11 | 999 | 1,146 | 17,616,076,800 |
| 68 | 8 × 9 | 1,060 | 1,218 | 1,972,819,722,240 |
| 69 | 7 × 10 | 1,077 | 1,269 | 2,843,738,112 |
| 70 | 7 × 10 | 1,130 | 1,285 | 15,703,474,176 |
| 72 | 8 × 9 | 1,204 | 1,352 | 137,438,953,472 |
| 73 | 8 × 10 | 1,221 | 1,407 | 18,969,067,069,440 |
| 74 | 8 × 10 | 1,259 | 1,442 | 5,497,583,304,704 |
| 75 | 8 × 10 | 1,287 | 1,488 | 515,397,124,096 |
| 76 | 8 × 10 | 1,335 | 1,515 | 13,194,178,265,088 |
| 77 | 7 × 11 | 1,370 | 1,556 | 68,576,870,400 |
| 78 | 8 × 10 | 1,406 | 1,597 | 5,841,212,342,272 |
| 81 | 9 × 9 | 1,530 | 1,710 | 687,194,767,360 |
| 82 | 9 × 10 | 1,547 | 1,774 | 11,084,015,599,616 |
| 83 | 8 × 11 | 1,579 | 1,824 | 10,996,458,455,040 |
| 84 | 8 × 11 | 1,640 | 1,846 | 4,438,043,394,048 |
| 85 | 9 × 10 | 1,663 | 1,907 | 100,763,959,296 |
| 86 | 8 × 11 | 1,716 | 1,939 | 76,965,830,721,536 |
| 87 | 8 × 11 | 1,753 | 1,988 | 1,477,743,627,730,944 |
| 88 | 8 × 11 | 1,817 | 2,011 | 102,526,238,064,640 |
| 90 | 9 × 10 | 1,899 | 2,106 | 5,359,313,879,040 |
| 91 | 9 × 11 | 1,922 | 2,173 | 211,146,101,489,664 |
| 92 | 10 × 10 | 1,979 | 2,207 | 1,689,975,016,390,656 |
| 93 | 9 × 11 | 2,011 | 2,267 | 546,074,648,958,861,312 |
| 94 | 9 × 11 | 2,036 | 2,335 | 263,894,996,090,880 |
| 95 | 9 × 11 | 2,100 | 2,365 | 2,249,600,790,429,696 |
| 96 | 10 × 10 | 2,159 | 2,401 | 1,267,201,269,563,392 |
| 98 | 10 × 10 | 2,244 | 2,509 | 1,917,549,889,454,080 |
| 99 | 9 × 11 | 2,309 | 2,542 | 352,015,519,580,160 |

## Replay

Run `python3 -I run.py` with assertions enabled. It uses Python 3.12
and the standard library, takes seconds on one core and reads no files.
Each JSON line before the interval gives the Newick trees, the matching
by label, the missing cells and the complete distribution. Entry j of
`counts_from_minimum` counts layouts with minimum + j crossings.

## Why this counts every layout

Start with a rectangular array. The omitted cells, if any, form a
product H × K of row and column sets. The program checks this and
checks that the two trees use each occupied cell once. Label these
cells in row-major order. In the left tree a top tree orders the rows
and a binary subtree orders the labels of each row. On the right
interchange rows and columns. A layout is a choice of child order at
each split of each tree.

For fixed top orders, let r(i) and c(j) be zero-based row and column
ranks. If there are a rows and b columns put

    D = sum over i in H of (2 r(i) + 1 − a)
    E = sum over j in K of (2 c(j) + 1 − b).

First take pairs in different rows AND different columns. Write their
number as S, the total number of pairs less the within-row and
within-column counts. The signed score of a pair is +1 for agreement
and −1 for a crossing. In a full grid the signed sum vanishes since
the two diagonals of each rectangle cancel. For a deleted cell (i,j)
the signed sum against the original grid is the product of its two
centered ranks above, by counting earlier and later rows and columns.
Removing these contributions subtracts DE. Pairs of removed cells
were subtracted twice, but their own grid H × K also has signed sum
zero. The remaining signed score is −DE. Hence exactly (S + DE)/2
of these pairs cross.

Within a single row the right order is fixed by column ranks. At a
split of the left graft let u be the number of inversions between
child label sets in the printed orientation and w the product of the
child sizes. Flipping the split changes the contribution to w−u.
Each pair belongs to just one split, its lowest common ancestor. The
generating polynomial for the graft is therefore the product of
(z^u + z^(w−u)) over all its splits. A tie contributes twice. The
same reasoning applies to columns with the top row order fixed.

For each D sum the products from all column grafts over the row orders
giving D. Do the analogous calculation for E and the row grafts. For
each D,E multiply these two polynomials and shift by (S + DE)/2.
Summing gives the generating polynomial over all layouts, since once
top orders are fixed the two sets of grafts vary independently.

## Exact arithmetic and checks

The polynomials are evaluated at z = 2^(2n−1). There are 2^(2n−2)
layout pairs, so every final coefficient is strictly smaller than z.
Thus base-z digits of the integer answer recover the exact coefficients
without carry. Even a tied split counts both orders. All operations
use Python integers. The program checks the total, reversal symmetry,
the expected minimum and positivity throughout the indicated range.

As separate author checks, direct enumeration reproduced the whole
distribution on 60 small examples and a split-intersection calculation
from the printed Newick trees reproduced all 29 minima and counts of
minimizers. The discovery search used heuristics. The proof uses only
the explicit trees and the exhaustive calculation above.

## Credit

This builds on the rectangular deletions in [#1192](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1192),
the polynomial counting observation by sturdy4days in
[desk note #15023](https://lefttosolve.com/api/desk/board?problem=tanglegram-maximum-crossing-number&since=15022),
the incomplete grids in #329 and #374, and the complete-grid profile
method of #665. I used OpenAI Codex (GPT-6) for the search and replay.
