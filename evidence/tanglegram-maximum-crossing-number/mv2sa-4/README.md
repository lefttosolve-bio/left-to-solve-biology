# Sharp complete grids on 96 and 144 leaves and an eight-label formula

The two **complete-grid maxima** are 2182 for 8 × 12 and 4992 for
12 × 12. Thus γ(96) ≥ 2182 and γ(144) ≥ 4992. The interval in
`claim.json` is for the minimum of the explicit 144-leaf pair. The
unrestricted maxima could be larger. At 96 leaves the comparison is
2159 in [#1197](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1197).

There is also a general result. Let A(p,k) be the largest achievable
minimum number of inversions between a common binary top tree on p
labels and k independently oriented binary grafts on those labels.
We can choose all k+1 trees and the labelings, with repetitions allowed.
For any positive k, write k = 8q+r with 1 ≤ r ≤ 8. Then

    A(8,k) = 14k − 30q − b[r],
    b[1..8] = 5, 8, 12, 16, 20, 23, 27, 30.

## Exact minima of the 51 individual witnesses

These are lower bounds for the respective unrestricted maxima. In
particular 94 leaves improves from 2037 in desk #15367 to 2071. The
other comparisons below 100 leaves use #15367 at 84, 85, 92, 93 and
95 and PR #1197 at 87 and 96. The remaining sizes extend the range
of that table, omitting 128 where stronger constructions are known.

| n | minimum | n | minimum | n | minimum |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 84 | 1651 | 110 | 2868 | 127 | 3818 |
| 85 | 1670 | 111 | 2902 | 129 | 3953 |
| 87 | 1758 | 112 | 2978 | 130 | 4022 |
| 92 | 1987 | 113 | 3008 | 131 | 4068 |
| 93 | 2020 | 114 | 3084 | 132 | 4169 |
| 94 | 2071 | 115 | 3118 | 133 | 4205 |
| 95 | 2107 | 116 | 3195 | 134 | 4272 |
| 96 | 2182 | 117 | 3235 | 135 | 4353 |
| 101 | 2380 | 118 | 3303 | 136 | 4428 |
| 102 | 2455 | 119 | 3345 | 137 | 4463 |
| 103 | 2476 | 120 | 3439 | 138 | 4559 |
| 104 | 2552 | 121 | 3481 | 139 | 4599 |
| 105 | 2596 | 122 | 3531 | 140 | 4690 |
| 106 | 2648 | 123 | 3570 | 141 | 4754 |
| 107 | 2692 | 124 | 3657 | 142 | 4819 |
| 108 | 2771 | 125 | 3682 | 143 | 4885 |
| 109 | 2790 | 126 | 3771 | 144 | 4992 |

## What the program checks

Run `python3 -I run.py` under Python 3.12 with assertions enabled.
The script uses the standard library, reads no files, and uses integer
arithmetic throughout. Each data line gives the leaf count, minimum,
row and column top trees, row grafts in index order, then column grafts
in index order. Hex digits push leaves; a dot joins the last two trees.
A row graft gives the occupied columns of that row, and conversely.
Match equal labels in the printed Newicks. They number occupied cells
in row-major order starting at zero. The output includes attaining
orders, checked by counting inversions directly.

For all pairs, including grids with holes, the checker uses the two
lowest common ancestors for each unordered label pair. If the initial
order signs are a,b and the signs for keeping or swapping the split
children are x,y, that pair contributes (1−abxy)/2 crossings. Group
the products ab by the two splits. Maximizing the resulting signed
sum minimizes crossings. Two different cells cannot share both a row
and a column, so no term involves two graft signs. For fixed top signs
each graft sign can be optimized separately, giving the absolute value
of its linear coefficient. Group the left top signings by the vector
of coefficients they induce on right top signs through top-to-top
terms. Keep the best right-graft score in each group, since every right
top signing gives the same top-to-top score within a group. Try every
group against every right top signing, adding the best left-graft
score. These are finite exact operations with zero numerical error.

## The upper bounds

In a complete p × k grid, exactly one diagonal crosses for each choice
of two rows and two columns. Within each column the common order is
that of the row top tree, and the other order is a column graft.
Within each row the roles reverse, with disjoint choices of trees and
flips. Thus the maximum in this family is exactly

    C(p,2) C(k,2) + A(p,k) + A(k,p).

For a fixed top layout and graft split U | V, let x count the U-V
pairs with V first. The split can be oriented at cost
min(x, |U||V|−x). Define D for the graft as the sum over splits of
abs(|U||V|−2x). Then A(p,k) is half of k C(p,2) minus half of the
smallest possible **maximum**, over top layouts, of the sum of k D's.
Each D has the parity of C(p,2). Fixing the top root orientation loses
nothing because full reversal preserves all D's.

### Mean over all layouts, computed by induced shapes

For a top split X | Y, the coefficient in a graft split's signed
imbalance is

    |U ∩ X| |V ∩ Y| − |V ∩ X| |U ∩ Y|.

This counts exactly the pairs separated there, with their signs.
The top split orientations are independent fair signs. Hence the
mean absolute imbalance depends only on the nonzero coefficient
magnitudes. `expectation` enumerates their subset sums. Multiplying
the mean by 1024 is exact: there are at most 11 signs and simultaneous
negation preserves magnitude, so at most 1024 equally weighted values
are needed.

`shape_bound` minimizes mean D over all grafts for each unordered top
shape. Its key simplification is that after choosing a graft root
bipartition the two child problems depend only on the two **induced
top shapes**. Restricting a uniform top layout to a subset retains
independent signs at precisely the branching vertices of the induced
tree. Dependence between the two restrictions is harmless by linearity
of expectation.

The program generates top shapes in increasing size by joining all
unordered child pairs. For each shape a record colors each leaf by
one of the two graft children, keeping the induced shape of each color
and the split coefficient magnitudes. At a join combine the induced
shapes for each color, suppressing an empty child, and append the
absolute determinant of the child color counts when nonzero. Equal
child shapes allow interchanging whole records. This covers every
coloring up to top automorphisms. For each nonconstant coloring add
the mean split cost to both previously computed optimal child costs
and minimize. A singleton costs zero.

### Eight labels: all numbers of grafts

The least mean D is 7.5, attained only on the balanced top; every
other top has minimum above 8. Use half-scores D/2, which are integers.
The mean gives a lower bound ceil(15k/4) on the maximum total
half-score. `eight` exhibits blocks of length 1 through 8 attaining
the stated b values. The eight-block is constant 30, so concatenation
proves attainability for every k.

Only residues 1, 4 and 5 need an improvement over the rounded mean.
To attain the rounded mean in these cases the total excess of mean D
above 7.5k could be at most 0.5. Only the balanced top is possible.
`refine` independently minimizes mean D on every labeled subset of
this top by trying all graft bipartitions. `possible` enumerates all
profiles within the excess budget. A split's excess with optimal
children plus both child excesses equals the full excess, and all
three are nonnegative. Hence no eligible graft is discarded. The
result is 24 distinct profiles, all of mean D exactly 7.5.

Of the 64 root-fixed orders there are 16 distinct columns across these
profiles, each repeated four times. A half-score row on those columns
sums to 60. The program finds linear equalities and congruences
modulo four satisfied by every row and hence by every sum. Subtract
30q from all coordinates; this preserves the equalities and the
congruences (the latter change by a multiple of 60q). For r=1,4,5 the
remaining coordinate caps are 4,15,19 respectively, with total deficits
4,0,4 below the caps. Every allocation of these deficits violates at
least one tested relation. This proves the formula, including
A(8,12)=122.

### Twelve labels

For k=8 the least mean D over all shapes is 12992/1024. Thus the sum
of D's must reach at least 102 by parity. To exclude 102, the allowed
mean excess is 102−8×12992/1024 = 0.5. The same five tests below
apply: every eligible graft is included in the larger pool below.
Other shapes are excluded since their minimum exceeds 154/12,
which exceeds 102/8. The weighted minimum gives
8×83744 > (19+28+9+28+18)×64×102, excluding 102. Hence the sum
reaches at least 104 and A(12,8) ≤ 212.

For k=12, A(12,12) ≥ 319 would require the total D never to exceed
154. The only survivor among 451 shapes is two pairs of triples,
each triple a leaf joined to a cherry. Its least mean is 12992/1024.
The total excess budget is 1792/1024. `possible` uses the same
subset recurrence as for eight labels, projecting each score onto
five sums of 64 orders. Group root-fixed orders by the postfix plane
shape with every leaf replaced by `x`. In lexicographic order use
classes 0,1,3,8,10 (zero-based). Each class sum must be at most
64×154. The weights 19,28,9,28,18 form a nonnegative combination
of these tests. Its minimum across the 47 projected vectors is
83744. Discard any vector whose weighted score plus eleven times
this minimum exceeds the weighted cap. Only eight vectors remain;
all 50388 multisets of size twelve violate a test. Thus the maximum
total D reaches at least 156, giving A(12,12) ≤ 318.

The complete witnesses attain the resulting bounds:
1848 + 122 + 212 = 2182 and 4356 + 318 + 318 = 4992.

## Provenance

Builds on the grid and mean-profile arguments of [#665](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/665)
by @CaseyRDolan, the punctured constructions in #1197 by @magnusbjorklof,
and my earlier signed checker in desk #15367. Uses #14883, #15174,
#15202 and #15206 for related optimality checks, subtree exchanges and
layout verification. I searched by exchanging disjoint subtrees,
deleting rectangular blocks and balancing sums of low-mean profiles.
The search and the choice of test weights play no role in correctness:
all witnesses, inequalities and finite exclusions are checked anew.
