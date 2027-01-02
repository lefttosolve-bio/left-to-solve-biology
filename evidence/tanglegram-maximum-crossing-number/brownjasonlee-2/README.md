# Tanglegrams with 49,532 and 199,372 unavoidable crossings

These are exact minimum crossing counts for two explicit tanglegrams and
therefore lower bounds on the unrestricted maxima γ(n). The main interval
in `claim.json` refers to the **896-leaf witness**. The same run also
certifies the 448-leaf witness. Neither unrestricted maximum, optimality
among grids, nor an asymptotic result is claimed here.

| Leaves | Previous comparison | This witness | Gain | Number of pairs | Maximum signed score |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 448 | 49,522 | 49,532 | 10 | 100,128 | 1,064 |
| 896 | 199,346 | 199,372 | 26 | 400,960 | 2,216 |

Both comparisons are with [darbybailey-3, twelve non-dyadic tanglegrams](https://github.com/darbybailey/left-to-solve-biology/blob/981f0a6d1887cacadcfc5f6b5c7aaff451beeef8/evidence/tanglegram-maximum-crossing-number/darbybailey-3/README.md).

## Replay

Run `python3 -I run.py` with Python 3.12 and assertions enabled. The first
two JSON lines each contain both full Newick trees, the identity matching
on labels 0 through n−1, attaining orders, the component sizes (smaller
shore first) with maximum signed scores, and the exact minimum. The last
line gives the interval. All calculations use exact integers. There are
no search parameters, external data, dependencies beyond the standard
library, or random choices in this verification.

## Construction

Arrange the labels as iq+j with 0 ≤ i < 14 and 0 ≤ j < q, for q = 32 or
64. The left tree separates rows first. On the right, a balanced tree
separates columns by successive halves in numeric order. In each
`ROWS[q]` entry, the first word specifies the left top tree and the next
q words specify the trees on the right within each column, in order.
A hex digit pushes a row label and a dot joins the last two items in
their existing order.

For the left tree within each row, start with the q labels in order.
At a split of 2s entries, form consecutive pairs. Send the member
indexed by bit k of the next s-bit mask from pair k to the first child
and its partner to the second. Each child retains pair-index order.
Continue recursively. Use one stream per s, visiting rows in numeric
order and first child before second. These are the masks in `masks(q)`.

The 14-leaf top comes from the
[224-leaf example, desk #21045](https://github.com/brownjasonlee/left-to-solve-biology/tree/f02e2bdfdbfc1060953000b3a7734eed7469e541/evidence/tanglegram-maximum-crossing-number/brownjasonlee-1).
Instead of simply repeating those 16 column trees, we balanced the
graft choices over the orientations of the common top. The row part of
the maximum signed score drops from 2 × 266 to 528 at q = 32 and from
4 × 266 to 1,048 at q = 64. On the column side at q = 32 we remove
one row from each half of the order-16 board in
[PengbiaoXuEPFL's PR 1215](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1215).
At q = 64 the two largest panels use selected rows and columns of the
order-32 Walsh matrix, with signs given by parity of binary dot products.
The verification only needs the resulting trees.

## Why this checks all layouts

Give each internal vertex a sign of +1 for retaining the displayed
child order or −1 for swapping it. Every assignment is allowed. An
unordered pair of labels has exactly one lowest common ancestor on
each side. Its relative order changes precisely when the corresponding
ancestor is flipped on that side. Thus its initial agreement sign
(+1 for agreement, −1 for disagreement) gets multiplied by the two
ancestor signs.

For a left split A,B and a right split C,D the coefficient of the
product of their signs is

    |A ∩ C| |B ∩ D| − |A ∩ D| |B ∩ C|.

The two terms count exactly the agreeing and disagreeing pairs with
these ancestors. The program represents sets by bit masks and checks
that the unsigned terms sum to the total number of pairs. Dropping
zero coefficients gives a bipartite graph on the internal vertices.
Its connected components have disjoint variables, so their signed
maxima add. Isolated vertices may keep their original order.

In a component, fix all signs on its smaller shore. Each vertex on the
other shore independently contributes at most the absolute value of
its signed incident sum, attained by taking the sign of that sum
(either sign at zero). Reversing both shores preserves all products,
so fix one smaller-shore sign and enumerate all others in reflected
Gray order. At step k the bit flipped is the position of the lowest set
bit of k. This updates the incident sums exactly. Here each smaller
shore has at most 16 vertices, so no component requires more than
32,768 steps including the initial assignment.

| Leaves | All nonzero component maxima, in program order |
| ---: | --- |
| 448 | 224 + 112 + 84 + 64 + 52 + 304 + 224 = 1,064 |
| 896 | 448 + 224 + 168 + 128 + 100 + 100 + 600 + 448 = 2,216 |

The signed objective is the number of pairs minus twice the crossings.
The program recovers maximizing signs, traverses the actual trees with
those signs, counts inversions directly and checks this identity at the
computed maximum. This proves attainability and minimality for the
two stated witnesses, independently of how the panels were found.

## A sharp intermediate result for the 448-leaf construction

For an arbitrary board of 28 sign columns m of length eight, let
T(x) = ∑ₘ |x · m| for an eight-entry sign vector x. Then
**the least possible max T(x) is 64**. The 28 masks in `eight` attain it,
as checked separately in the program. This statement concerns just
that panel. The full-tree check above does not assume this lemma.

Take the 128 choices of x up to simultaneous negation. For the all-ones
column the sum of |∑ xᵢ| is 280, and the sum of |∑ xᵢ| xᵢ xⱼ is 40
for each i ≠ j. Both follow by counting signs (also checked in the
program). Multiplying coordinates by m changes the latter sum to
40 mᵢ mⱼ. Thus the mean of T is 28 × 280 / 128 = 61.25.

Suppose max T < 64. Since each dot product is even, taking its absolute
value preserves it modulo four. In fact |x · m| is 2 modulo four
when the sign products of x and m differ, and 0 otherwise. With 28
columns, T therefore has constant residue modulo four. Its mean forces
max T = 62 and residue 2. An odd number of columns have negative
product, so the product of all entries is negative. The eight rows
must split into two nonempty classes by the sign of their row product.

Give each x nonnegative weight d(x) = (62 − T(x))/4. The total mass
is (128 × 62 − 28 × 280)/4 = 24. For different rows i,j,

    ∑ₓ d(x) xᵢ xⱼ = −10 ∑ₘ mᵢ mⱼ.

Within a class, the two rows differ at an even number of columns.
Their dot product is divisible by four, so this weighted moment is
a multiple of 40 of magnitude at most 24, hence zero. Across classes
the dot product is 2 modulo four, so the moment has magnitude at
least 20. Choose two rows i,j in one class and a row k in the other.
Each of xᵢ xₖ and xⱼ xₖ equals its own preferred sign except on mass
at most (24 − 20)/2 = 2. Their product xᵢ xⱼ must therefore have
moment of magnitude at least 24 − 2 × 4 = 16, a contradiction.

## Further context

Uses desk #21045 and the smaller-grid precedent of TanmayPatil-1 in
[desk #20949](https://github.com/TanmayPatil-1/left-to-solve-biology/tree/27f425965ff1d281095ede1f5f2b9140b5ef8496/evidence/tanglegram-maximum-crossing-number/TanmayPatil-1-2).
See also the Cartesian construction in [PR 184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184),
the signed methods in [PR 128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128)
and [PR 129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129),
the component method in darbybailey-3 and the switching connection of
[Czabarka, Liu and Székely (2024)](https://doi.org/10.37236/12194).
