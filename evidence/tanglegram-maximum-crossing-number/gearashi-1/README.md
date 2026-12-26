# One more unavoidable crossing at 896 leaves

Two explicit tanglegrams give **γ(896) ≥ 199,373** and **γ(1,792) ≥ 800,079**.
The point interval in `claim.json` is the minimum for the new 896-leaf
pair. The larger pair has a separate exact minimum in the same run.
The unrestricted maxima remain open.

| Pair | Matched edge pairs | Maximum agreements minus disagreements | Minimum crossings |
| --- | ---: | ---: | ---: |
| 896 leaves, [PR 1354](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1354) | 400,960 | 2,216 | 199,372 |
| 896 leaves, new | 400,960 | 2,214 | 199,373 |
| 1,792 leaves, new | 1,604,736 | 4,578 | 800,079 |

## Reproduction

Run `python3 -I run.py` with assertions enabled. The program uses only
standard-library integers. Each new pair has one JSON record with both
Newick trees, the matching (label i on the left maps to label i on the
right), attaining leaf orders and all nonzero component sizes and scores.
The control and two Walsh calculations have their own records. The last
line gives the interval. No input files, numerical tolerance or search
seed are needed.

## What changed at 896 leaves

Start with the 14 × 64 grid in [brownjasonlee-2, commit 35500cf](https://github.com/brownjasonlee/left-to-solve-biology/tree/35500cf107d265e5e0fa932877537464008d3a37/evidence/tanglegram-maximum-crossing-number/brownjasonlee-2).
We keep the row tree, the 64 column grafts, and all split masks except
the eight-bit ones. The control rebuilds the original. Its 8 × 56 sign
matrix repeats the same 28 words twice. Our replacement uses 56 distinct
words in `PANEL`. For eight-bit x its score is

    T(x) = sum over words m of |8 − 2 popcount(x XOR m)|.

The maximum over all 256 choices of x falls from 128 to 126. This saves
two units in the signed objective and hence adds one crossing. Modulo
global reversal, the new scores 98, 106, 110, 114, 118, 122 and 126 occur
1, 1, 4, 2, 25, 28 and 67 times. To find the words we exchanged orbits
under the coordinate permutation (0 1 2 3)(4 5), minimizing squared
excess above 126 with a tabu search. The verifier recomputes both maxima
and the complete trees independently of that search. Optimality over
other 8 × 56 matrices is open here.

## How to reconstruct the pairs

Use label iq+j for row i and column j, with 0 ≤ i < 14 and q equal to
64 or 128. The left top tree on rows is `TOP`. The right top tree
groups successive halves of the columns. Its row subtree in column j
uses `GRAFTS[j mod 64]`. The words use hexadecimal leaf labels and
postfix joins. A dot replaces the last two stack elements with their
ordered pair.

Inside each left row, start with its labels in increasing order. At
a node with 2s entries use the next s-bit mask m. From consecutive pair
k send the item at index 2k + bit k of m to the first child and the
other to the second. Keep the pairs in order. Consume each mask list
in row order and recursively visit the first child before the second.

For 128 columns, the 8 × 112 panel uses all seven-bit words except the
16 in `OMIT`. The score on all 128 words is constantly 280, and the
omitted words have minimum 30, giving maximum 250. We found the omitted
set by local swaps. The next three panels use submatrices of the Walsh
matrix H with entries (−1) raised to the binary dot product of the
indices. The 56 × 16 one uses indices 8 through 63 against `CHAR`,
the 28 × 32 one omits rows 0, 1, 2, 4, and the 14 × 64 one uses the
first 14 entries of `CHAR` against all columns. The other masks are
listed directly in `panels`.

## Why the minima are exact

An internal sign of +1 keeps the reference child order, and −1 flips
it. For each pair of matched edges, its reference order on each side
is changed precisely by the sign at the lowest common ancestor of the
two leaves on that side. Our program visits every pair, accumulating
+1 for agreement or −1 for disagreement at that pair of ancestors.
The resulting integer matrix A gives the number of agreements minus
disagreements as xᵀAy for the two vectors of signs. Hence the minimum
crossing count is (binom(n,2) − max xᵀAy)/2.

Nonzero connected components have disjoint variables and their maxima
add. Fixing the signs on one shore makes the optimum on the other
the sum of absolute column sums, attained by their signs. Except for
the 28 × 32 block below, the smaller shore has at most 16 vertices.
Enumerate all its assignments with one sign fixed, since reversing
both shores preserves every product. Consecutive reflected Gray words
differ at the low set bit of the step number. The code updates just
that row's contribution. It recovers the attaining orders in the
original trees and counts inversions separately.

| Leaves | Component maxima, sorted by smaller shore |
| ---: | --- |
| 896 | 448 + 448 + 224 + 168 + 126 + 600 + 100 + 100 |
| 1,792 | 896 + 896 + 448 + 336 + 250 + 1,200 + 200 + 196 + 156 |

## Which four rows to delete from the order-32 Walsh matrix

Among **all choices of 28 distinct rows of H₃₂**, the smallest possible
maximum signed sum is **156**. The full-tree verifier first checks the
28 × 32 component entry by entry against the designated submatrix.
The extra comparison with the other type of deletion is independent
of the crossing certificate.

An invertible linear change of row labels permutes columns by the
transpose action. Translating all row labels only negates some columns.
Thus affine-equivalent deletions have the same maximum. Translate one
of the four deleted labels to zero. The other three distinct nonzero
vectors have rank two or three over the binary field. In rank two they
are a basis of a plane and its sum, giving deletion {0,1,2,3}.
In rank three they extend to a basis, giving {0,1,2,4}.

Multiplying retained row signs by the entries of column j just permutes
the column sums by XOR with j. Together with global reversal this realizes
all 64 sign patterns on six selected rows, as checked explicitly. Thus
fix those six signs positive and enumerate the remaining 2²² assignments.

| Deleted rows | Maximum | Normalized maximizers |
| --- | ---: | ---: |
| 0, 1, 2, 3 | 160 | 168 |
| 0, 1, 2, 4 | 156 | 768 |

The packed integer represents 32 signed column sums biased by 32 in
base 256. Every digit stays in [4,60] since each sum has 28 terms of
magnitude one. Linear updates by twice a signed row therefore preserve
the exact representation. Byte translation gives absolute deviations
from 32. The maximizing vector is re-evaluated by ordinary dot products.

## Credit and scope

This builds on [PR 1354](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1354)
(brownjasonlee-2, desk #21434 and #21435) for the 896-leaf data and
control, and [PR 1215](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1215)
(PengbiaoXuEPFL-2) for the order-64 row set and Walsh precedent.
The grid and component approach follows [darbybailey-3](https://github.com/darbybailey/left-to-solve-biology/tree/981f0a6d1887cacadcfc5f6b5c7aaff451beeef8/evidence/tanglegram-maximum-crossing-number/darbybailey-3)
and [PR 184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184).
For the connection to switching see [Czabarka, Liu and Székely (2024)](https://doi.org/10.37236/12194).
The 28-row result concerns Walsh submatrices only. Neither example
determines the asymptotic order of the general deficit.
