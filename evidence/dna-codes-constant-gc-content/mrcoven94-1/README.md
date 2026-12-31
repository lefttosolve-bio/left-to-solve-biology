# The maximum for GC,RC at (9, 7, 4) is eight

I prove $A_4^{GC,RC}(9,7,4)=8$. The [Gaborit and King table](https://rambutan.umassmed.edu/king/dnacodes.html)
gives a lower bound of eight at row 9, column 7 of the GC,RC table.
The contribution here is the matching upper bound. This uses the
[problem's](https://lefttosolve.com/biology/p/dna-codes-constant-gc-content)
option to close a table cell by exhaustive search. The interval [8, 8]
certifies the optimum in this cell. It makes no claim of an improvement
for (10, 6, 5).

The other submissions identified in the brief concern different cells.
PR #98 gives 288 at GC (8, 4, 4), and #60 and #302 give 172 at GC (9, 5, 4).
The exact results in #371 and #396 are for GC,RC (15, 12, 7) and (16, 13, 8).

## Eight words attain the bound

```text
TACCACCAA   AGGTATGGT   CTTGAAACC   GCAAAGTTG
TCATCAGAC   AAGCCAATG   GATACTGCA   CTGACCTAT
```

Four words have A at the center and four have C. Each has four G or C
symbols. Write R for reversal followed by A/T and C/G exchange.

| Comparisons | Distance 7 | Distance 8 | Total |
| --- | ---: | ---: | ---: |
| Distinct unordered pairs | 22 | 6 | 28 |
| Ordered pairs with the second word transformed by R | 60 | 4 | 64 |

All eight self comparisons with R have distance seven. The 16 words
obtained by adjoining the R images have 104 unordered pairs at distance
seven and 16 at distance eight. The program checks length, alphabet,
GC weight, distinctness and all 92 required distances. It cross-checks
the string computations with two-bit digits in ATCG order. XOR and
a bit fold mark the positions with differing digits. Reversing the
digits and toggling their low bits also checks R independently.

## Why nine words would force five A centers and four C centers

If there were at least nine words, take any nine and adjoin their R
images. The cross-distance constraint, including the diagonal, ensures
18 distinct words. R is an isometry, so all distances are at least seven.

At any coordinate, at most five of the 18 words have any given letter.
Otherwise take six with the same letter and delete that coordinate.
The 15 pairs need a total distance of at least 105. At each remaining
coordinate the six letters split into four classes. Even the most
balanced split (2, 2, 1, 1) has two agreeing pairs, giving a total
distance at most 8 times 13, or 104.

Each row contains five A or T symbols. The 18 rows use exactly 90 such
slots, the full capacity of nine columns with at most five A and five T
each. Thus every column has five of each. At the center, R exchanges
C and G, so the remaining eight entries split four and four. Select the
A or C center from each R pair. The nine representatives must include
five A centers and four C centers.

## Finite search and coverage

Store each representative as (a, b), where a is the left half and b is
R applied to the right half. R exchanges a and b and complements the
center. Enumerate all 256 choices per half. The required outside GC
weights are four for A and three for C. Self distance is 1 + 2 d(a,b),
so discard exactly those with d(a,b) below three.

For two rows (a,b) and (c,d), the direct outside distance is
d(a,c) + d(b,d). It must reach seven for equal centers and six for
different centers. The crossed distance d(a,d) + d(b,c) must reach six
because the transformed center always differs. These tests cover all
pair constraints by symmetry of R.

The following operations on the stored halves preserve all tests.
Permute the four mirrored positions together. At each position one can
exchange the two endpoints and independently swap A/T or C/G on both
endpoints, applying the same operation to every row. These operations
commute with exchanging the halves and preserve GC weight.

1. Choose an A row of minimum type. Its type records the counts of mixed
   GC/AT endpoint pairs, equal GC pairs and equal AT pairs. The weight
   determines the missing counts of unequal pairs within each class.
   There is at most one equal pair, so the numeric
   key in `first_type` separates the types. Two rows of one type can
   be matched position by position using the operations above. One
   representative of each of the seven types suffices.
2. With that row fixed, choose another A row of minimum `pair_key`
   relative to the first. At a position read the two endpoints of the
   first row followed by those of the second. Normalize the first
   occurrence in each letter class to A or C by the common class swap.
   Take the smaller encoding over the two endpoint orders. Sort the
   four resulting encodings. Equality of keys gives a matching of
   positions and reversible local transformations carrying both rows
   to the other ordered pair. Since the first row is the same, the
   transformation fixes it. Therefore one second row per key suffices.
   All other rows tied at the minimum remain available.
3. Complete the five A rows by intersecting neighborhoods in increasing
   index order. For every completion, intersect all five lists of
   compatible C rows. A set of four mutually compatible C rows would
   contain a triangle. The search checks every edge of each induced C
   graph for a common neighbor of larger index. It finds no triangle.

The bit sets are exact integers. For each half, the masks for at most
zero, one and two agreements start full. At a new position a bit survives
budget k if it previously met budget k and the letters differ, or if it
previously met budget k-1. Budget minus one is empty. Combining the two
halves over all splits of the budget gives the direct and crossed masks.
Intersecting them implements the distance tests above.

| Search count after symmetry reductions | Total |
| --- | ---: |
| Starting A pairs | 567 |
| A triples | 57,650 |
| A quadruples | 238,982 |
| A quintuples | 10,704 |
| C vertices across the induced graphs | 82,504 |
| C edges across the induced graphs | 11,564 |
| C triangles | 0 |

Counts include repeated appearances across branches. The contradiction
rules out nine representatives and hence every larger size. Only the
first two A rows are reduced by symmetry. The proof imposes no symmetry
on the code beyond adjoining its required R images.

## Reproduction

Run `python3 -I run.py` with Python 3.12. It uses only the standard
library and refuses optimized execution. All certificate calculations
are integer operations with no rounding or probabilistic error.
The last line is `{"interval": ["8", "8"]}`.

A timed replay in the official Python 3.12 Docker image with networking
disabled, one CPU and a 2 GiB limit took 0.69 seconds with 24,064 KiB
peak RSS. The measurement used a separate wrapper around `run.py`
with a monotonic clock and Linux `getrusage`. Timing and memory do not
enter the certificate.
