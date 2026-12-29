# Tanglegrams on 512, 1,024 and 2,048 leaves and the exact switching value at order 16

For the [tanglegram problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number),
the interval in `claim.json` is the exact minimum number of crossings of the
first new witness, **64,828 at n = 512**. The same program produces and
certifies two larger witnesses. Each number is a lower bound on the
unrestricted maximum γ(n).

| Leaves | Previous comparison | New minimum | Sum of optimal signed scores |
| ---: | ---: | ---: | ---: |
| 512 | 64,824 in [PR 300](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/300) | 64,828 | 1,160 |
| 1,024 | 260,672 in [woud420-6](https://github.com/woud420/left-to-solve-biology/tree/902072dcf289ebe23971161c5a51d866562e17c9/evidence/tanglegram-maximum-crossing-number/woud420-6) | 260,676 | 2,424 |
| 2,048 | 1,042,432 from the published dyadic bound | 1,045,572 | 4,984 |

**Exact result in the prefix family.** The first value is optimal among
all binary prefix matchings on two perfect 512-leaf trees. We also find
the exact maxima in that family at every smaller power of two. The key
step proves that every 16 × 16 sign matrix admits row and column switches
with signed sum at least 56. An explicit board attains 56. In the
Gale–Berlekamp formulation this gives G₁₆ = 56 and R₁₆ = 100.

Two further results concern restricted classes. For boards whose
16 rows are distinct characters of the five-dimensional binary cube, the
optimal switching maximum is 108. In complete 8 × 16 and 12 × 16 grids
the two previously exhibited lower bounds 3,934 and 8,959 are sharp.
The unrestricted maxima remain open here.

## Replay and error analysis

Run `python3.12 -I run.py` with assertions enabled. No installation,
network or optimization software is needed. Every tree record prints
both Newick trees, a matching from zero-based left labels to right labels,
an attaining layout on each side, and the minimum. The first two sizes
include the previous controls. Additional records give finite enumeration
statistics. The final line reports the 512-leaf interval. All certificate
arithmetic uses integers or exact rational numbers. There is no random
sampling, floating-point tolerance or numerical extrapolation.

## Perfect-tree witnesses

Use the digital prefix construction of NickPlaysCrypto. Both trees are
perfect binary trees of height h. The fixed reference labels are the h-bit
words in numerical order. Given a left label x, form the right label one
bit at a time. With t leading bits of y already fixed, let i be the first
h−t−1 bits of x and let j be this t-bit prefix of y. Append bit t of x
(counting from the least significant end) XOR the bit specified by
`entry` at (i,j). The program verifies bijectivity directly.

The sign boards below have r rows and c columns with r ≤ c. Transpose
them at the opposite level when r < c. A bit 0 denotes +1, a bit 1 denotes
−1 and H denotes the Walsh matrix with entry (−1) raised to the parity
of the binary dot product. Row and column indices start at zero.

* Up to four rows, and for the 8 × 128 board, cycle over all columns with
  positive first entry. For 8 × 32 use order-eight Walsh columns with the
  first row negated on copies two and four. For 8 × 64 use eight copies
  with sign words shifted by XOR offsets 0, 2, …, 14.
* The 512-leaf control uses the order-sixteen Walsh matrix. For the new
  central board take H of order eight. Let P be cubing in the field of
  eight elements in the binary polynomial basis modulo t³+t+1.
  Its values in order are (0,1,3,4,5,6,7,2). Put K[i,j] = H[i,P(j)].
  Use the block rows [H H] and [K −K].
* The 1,024-leaf control uses two order-sixteen Walsh matrices side by
  side with sign words shifted by 0 and 6. For the new 16 × 32 and 16 × 64
  boards select the 16 Walsh rows indexed by `ROWS[32]` and `ROWS[64]`.
  A search over row sets produced these indices. Reproduction needs
  only the two displayed tuples in the program. Use H of order 32 for
  the central board at n = 2,048.

## Exact minima from the trees

For every pair of left leaves x < y, find its lowest common ancestor u
and that of its partners v. In binary heap notation the ancestor is the
common prefix including the leading 1, found by shifting past all bits
down to the most significant differing bit. Add +1 to A[u,v] if the two
partners are in increasing order in the reference drawing and −1
otherwise. In particular `recover` uses all 2,096,128 pairs at the largest
size. It does not infer the scores from the board construction.

Each pair's order on either side depends only on the flip at its own
ancestor. For independent flip signs x and y on internal vertices,
agreements minus disagreements equal xᵀAy. The program verifies that
all nonzero entries have left and right depths summing to h−1. At those
positions it checks every entry against its prescribed sign. The
complementary depth blocks have disjoint sets of signs, so their maxima
add. For a board B with r ≤ 16, try every row signing up to total reversal.
The best column signs give the sum of the absolute column scores.

For order 32 write the board with block rows [H H] and [H −H], now
with H of order 16. A row signing (u,v) gives p = (u+v)/2 and q = (u−v)/2,
two vectors with complementary supports and entries ±1 on those supports.
Conversely every such pair is allowed. Write F(S) for the largest sum of
absolute entries of Hp over p supported exactly on S. Then the answer is

    2 max over S of [F(S) + F(S complement)].

Indeed the two column groups can be signed independently. Maximize over
column signs w first to get F(S) = max_w Σ_{i in S} |(Hw)_i|.
The code uses all w up to reversal. Translating a row index on the
four-bit cube only negates some columns of H, and an invertible linear
change of row index permutes the columns. Thus simultaneous affine
images preserve the objective for S and its complement. The program
enumerates all 65,536 supports in orbits generated by three explicit
invertible affine maps and evaluates one representative per orbit.
Full generation of the affine group is unnecessary. It recovers the
maximizing signs and checks the achieved score directly.

The scores in order of left depth are

    512     256 128 96 72 56 72 96 128 256
    1024    512 256 192 144 108 108 144 192 256 512
    2048    1024 512 384 280 212 160 212 280 384 512 1024

The minimum equals half the difference between the total pair count and
the sum of the scores. As an additional check the program reconstructs
the two leaf orders and counts inversions directly.

## Exact switching value at order sixteen

For a 16 × 16 sign board A put

    S(A) = max xᵀAy = max over y of Σᵢ |Aᵢ·y|,

where x and y range over sign vectors and Aᵢ is row i. Define G₁₆
as the minimum of S(A) over all boards. The two equal maxima follow
by optimizing row signs separately. The finite proof below gives

    G₁₆ = 56,     R₁₆ = (256−G₁₆)/2 = 100.

Here R₁₆ is the maximum over initial boards of the minimum number
of lit lamps attainable by switching. For context,
[Jung, v1.0.6](https://doi.org/10.5281/zenodo.24979055) reports
100 ≤ R₁₆ ≤ 102 and credits [Banica](https://zenodo.org/records/24546490)
for an order-sixteen witness with maximum 56. The contribution here
is the matching lower bound for every sign board.

The checker is `solve16()` inside `run.py`. Run the complete file
with `python3.12 -I run.py`. All quantities in the proof are integers
or fractions. Linear programming was used to discover small probability
distributions. The proof checks the explicit weights by counting.
It uses no optimizer or floating-point decisions.

### Averaging over column switches

Choose two or three rows, called anchors. Negate columns to make the
first anchor positive. Group the columns by the other anchors' signs.
With two anchors the group labels are 0,1. With three they are
00,01,10,11. A bit of one denotes a negative sign. Write n for the
vector of group sizes.

For each n used below the code gives a list of vectors k with positive
integer weights. Choose k in proportion to its weight. Within group j
negate a uniform kⱼ-subset of its nⱼ columns, independently across
groups given k. Finally optimize all row signs.

For a row with uⱼ negatives in group j, the number of choices in that
group that leave uⱼ+kⱼ−2t negatives is

    C(uⱼ,t) C(nⱼ−uⱼ,kⱼ−t).

The function `cell` lists these counts for every feasible overlap t.
Multiply the counts across groups. If the total number of negatives
is b the contribution is |16−2b|. Divide by the total number of
choices and average over k. This gives the exact expected contribution
E(u) of that row. The code adds E(u) for the anchors. For all remaining
rows it exhausts every vector 0 ≤ uⱼ ≤ nⱼ, taking the minimum either
over all u or separately for each parity of Σuⱼ. The lower bounds
for the individual rows can be added by linearity of expectation,
even though every row sees the same switches. S(A) is at least that sum.

### The congruence split

Every row or column negation changes the sum of all entries by a
multiple of four. Initially that sum equals 256 minus twice the number
of negative entries. Let h be the smaller of the numbers of rows of
product +1 and product −1. Since 16 is even, h has the parity of the
total number of negative entries. Every switched sum is therefore
0 modulo four for h even and 2 modulo four for h odd.

**Even h.** Choose any two rows with the same product. Their distance
is even. Negate the second row if necessary to make their distance d
at most eight. The group sizes are (16−d,d), with d = 0,2,4,6,8.
Using `even` and the unrestricted row minimum for the fourteen remaining
rows gives at least 18297/350 in all cases. This exceeds 52. The
congruence gives S(A) ≥ 56.

**Odd h.** Choose the first anchor from the minority class. Normalizing
its columns to make it positive multiplies all row products by its
original product. Exactly h rows are now of positive product. Row
negations preserve all row products. If m anchors are of positive
product, use the even-Σu minimum for h−m further rows and the odd-Σu
minimum for all the remaining rows.

* If h = 1, choose a second row from the other class. The distance
  after optionally negating that row is 1,3,5 or 7. The distributions
  in `odd` give at least 838421/15000, greater than 54.
* If h is 3, 5 or 7, first check whether two minority rows have
  distance at most four after allowing row negation. If so choose
  them. Their normalized distances are 0, 2 or 4.
* Otherwise choose any three minority rows. All pairwise distances
  lie between six and ten. The four group sizes have the same parity,
  as each of their six pair sums is a distance or its complement.
  Every pair sum is at most ten.

For the three-row case the group sizes may be sorted in decreasing
order. The four group labels are the relative sign patterns of three
rows modulo simultaneous sign reversal. Negating the last two rows
individually generates every translation on the two binary bits.
Permuting the three rows and renormalizing the first permutes the
three nonzero labels arbitrarily, as these specify the exceptional
row. Together these operations give all 24 permutations of the four
groups. Renormalization by a minority row preserves the choice of
positive-product class.

The decreasing quadruples of sum sixteen, common parity and largest
pair sum at most ten are

    (7,3,3,3), (6,4,4,2), (5,5,5,1), (5,5,3,3), (4,4,4,4).

The program enumerates them. For each h = 3,5,7 it checks the three
two-row cases and all five three-row cases. The smallest expected
total is 108034541/1999998, strictly greater than 54. Thus S(A) ≥ 56
also for odd h.

### Attainment

Take the 8 × 8 Walsh matrix H and form K by permuting its columns
via (0,1,3,4,5,6,7,2), the cubing map over the field of eight elements
in the binary basis modulo t³+t+1. For the board [H H; K −K] the
checker enumerates all column signs up to simultaneous reversal,
optimizing each row separately. Its maximum is exactly 56.

## Exact prefix-family maxima through 512 leaves

Fix two perfect binary trees of height k, with leaf labels the binary
words of length k. Consider every matching having exactly one matched
pair in each pair of prefix cells whose prefix lengths sum to k.
This is the binary prefix family of NickPlaysCrypto (desk 384), also
used by woud420 and atlasruntime. With the order-sixteen switching
result, the exact largest minimum crossing counts in this family are

| leaves | 1 | 2 | 4 | 8 | 16 | 32 | 64 | 128 | 256 | 512 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| prefix maximum | 0 | 0 | 1 | 9 | 48 | 220 | 948 | 3,934 | 16,044 | 64,828 |

Other tree pairs or matchings can have different optima. In particular,
the last entry does not give the unrestricted value of γ(512).

### Independent boards

If two prefix lengths sum to s ≤ k, their rectangle has 2^(k−s)
matched pairs, by extending one prefix until the lengths sum to k.
For s ≥ k the rectangle contains at most one pair. At two internal
vertices the agreement coefficient is the determinant of the 2 × 2
table of counts in their child rectangles. For s < k−1 the four
counts are equal. For s ≥ k at most one cell is occupied. Only
s = k−1 can contribute. There the table has one unit per row and
column and determinant ±1.

Conversely prescribe every such sign independently. At prefixes
u,v of complementary lengths adding to k−1 require the next right
bit to equal the next left bit, complemented if the sign is negative.
Given the full left label, these equations generate the right label
one bit at a time. Given prefixes of lengths adding to k, first
recover the missing left bits by reading the specified right bits
backwards, then generate the remaining right bits. Each complementary
rectangle contains precisely one matched pair, including those with
one full prefix and one empty prefix. The signs therefore define a
valid matching.

Let G(p,q) be the least switching maximum over all p by q sign boards.
Each internal vertex is in one independent depth block, and any
combination of boards is realizable. With n = 2^k the exact maximum
in this family is consequently

    [C(n,2) − Σ_{i=0}^{k−1} G(2^i, 2^(k−1−i))] / 2.

### Computing the small rectangular constants

By transposition take p ≤ q. For a fixed board the switching maximum
is the maximum over row signs x of F(x) = Σⱼ |x·cⱼ|, where cⱼ are
the columns. Its mean is q w(p) for w(p) the mean absolute sum of p
fair signs. If 2^(p−1) divides q, equal numbers of every antipodal
column class make F constant and attain the mean.

For p = 4 or 8 every even-order Walsh coefficient of |Σᵢ xᵢ| is
nonzero, which the code checks by one finite sum per order. For a
column c its coefficient on a subset S is multiplied by Πᵢ∈S cᵢ.
Thus constant F would require all nonconstant even moments of the
column multiset to vanish. Appending the negatives of the columns
also cancels odd moments. Walsh inversion forces this doubled set
to be uniform, so 2^(p−1) must divide q. Otherwise F must exceed
its mean somewhere, and its values are even for even p.

This gives lower bounds 8, 36 and 72 for (p,q) = (4,4), (8,16)
and (8,32). For (8,8) the mean is 35/2. If a pair of rows is
nonorthogonal, condition on the product of their two signs. Choosing
the better product adds at least twice the degree-two coefficient
5/16, giving more than 18. If all rows are orthogonal, each row
differs from the first in four places. The row products are equal,
so the number of negative entries is even. Every switched sum then
has residue zero modulo four, giving at least 20. Hence G(8,8) ≥ 20
in both cases.

The code checks attainment of all four bounds by Walsh columns,
negating their first coordinate in every second full copy of the
board. The only remaining board through 512 leaves is (16,16).
The separate computation `solve16` gives G(16,16) = 56. The short
routine `prefix_through_512` evaluates the resulting table.

## Optimality among distinct character rows on five bits

For each set of 16 distinct row labels in the five-bit cube take the
matrix of their characters on all 32 points. The minimum over these row
sets of the largest signed score is 108. The witness above gives one
direction. For the other direction affine changes of the row labels
preserve the objective as above. If the affine span has dimension four,
the set is an affine hyperplane. Its board is two copies of H of order
16 up to signing and permutation. Signing its rows by the four-bit
function (−1) raised to x₁x₂ + x₃x₄ gives absolute score four in each
column by factoring the two two-bit sums. The total is 128.

Otherwise fix an affine basis inside the set and normalize it to
0,1,2,4,8,16 in binary notation. Each further point has a unique
description as the sum of an odd number of basis points. The 26 choices
have weights three and five. Any permutation of the six points extends
to an affine map. Use a six-cycle and a transposition of consecutive
basis points to group the 5,311,735 ten-subsets into 8,658 orbits.
For each representative `prove_rectangular_optimum` exhibits a row
signing reaching at least 108. It suffices to try the 1,024 signings
with the six basis signs positive. The six fixed rows contribute
6 − 2 wt(j) at column j. The ten others contribute 10 minus twice
the Hamming distance of their signing mask from the column mask.
The orbit counts are checked and no search heuristic enters this proof.

## A separate explanation of the 512-leaf central improvement

For the new 16 × 16 central board M at 512 leaves, orthogonality gives the squared length of Mz as 256 for every sign
vector z of length sixteen. All entries of Mz are in the same residue
class modulo four, since distinct rows of M differ in eight places.
If they are 2 modulo four, each absolute entry u satisfies
(u−2)(u−6) ≥ 0. Summing gives an absolute sum at most 56. If they
are divisible by four, the absolute sum is a multiple of eight
because the entries divided by four have squared sum sixteen.
Cauchy–Schwarz leaves only equality at 64 to exclude. Equality would
require all absolute entries to be four.

Write z = (x,y), v = (x+y)/2 and w = (x−y)/2. Then v,w have
complementary supports and values ±1 on their supports. Equality
would imply that Hv and Kw have all absolute entries two. Parseval
forces both supports to have size four. A signed four-point support S
with flat Walsh magnitudes must be an affine plane. Indeed its
autocorrelation vanishes at every nonzero shift, by Walsh inversion
of the squared transform. If the four points did not sum to zero,
a difference of two of them could arise from just that unordered
pair and the corresponding autocorrelation would be ±2.

Thus supp(v) and P(supp(w)) must both be affine planes. The
complement supp(w) of a plane in three binary dimensions is another
plane. But the sum of the cubes of a, a+d, a+e, a+d+e is
de(d+e), nonzero for independent d,e. Hence P maps no plane to
a plane. This rules out 64, and the enumeration attains 56.

## Two sharp complete-grid results

Among **complete** 8 × 16 and 12 × 16 grids the respective largest
minimum crossing counts are **3,934 and 8,959**. The witnesses in
[mv2sa, PR 1206](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1206)
already give both lower bounds. Here we add upper bounds for the
whole of each grid class. Arbitrary binary top trees and grafts are
allowed. Unrestricted tree pairs could do better. These are separate
finite results for review. The numerical interval for the main
witness does not depend on them.

### Scores and means

A complete p × k grid has one matched pair in each cell. The left
top tree orders rows, with a graft in each row ordering its columns.
Interchange rows and columns for the right tree. Each two rows and
two columns give one crossing between opposite corners. Hence pairs
in distinct rows and columns have total signed agreement zero. The
two remaining optimizations use disjoint signs.

Define B(p,k) by choosing a common top tree on p labels and k grafts
on the same labels. With a top layout fixed, each graft split U | V
can independently earn the absolute value of the signed imbalance
between U and V. Write D for the sum of these fields over one graft.
Maximize total D over top layouts, then minimize this maximum over the
trees and labels. This gives B(p,k). The desired grid maximum is

    [C(pk,2) − B(p,k) − B(k,p)] / 2.

We prove B(8,16) = 120, B(16,8) = 140, B(16,12) = 210 and
B(12,16) = 208. Every total D has parity k C(p,2), even here.

For a top split X | Y, the coefficient of its sign in the field of
U | V is the determinant of the counts of the two colors U,V in X,Y.
Only branching vertices in the top tree restricted to U ∪ V matter.
The signs there remain independent under uniform layouts.

We use the split estimate of t-choudhury
([PR 128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128),
[PR 129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129)).
For color sizes a,b the absolute coefficients sum to at least
h = a+b−gcd(a,b). Indeed let g₁,g₂,g denote the gcds of the two
child count vectors and their sum. The determinant magnitude is at
least g₁+g₂−g. Parallel vectors give equality at zero, and otherwise
the magnitude is at least g₁g₂. Telescope over the tree. Splitting
a coefficient of magnitude m into m independent unit signs can only
decrease the expected absolute sum, by convexity on the interval
between the original endpoints. Adding independent signs cannot
decrease it. Thus the split mean is at least w(h), the mean absolute
sum of h fair signs. By induction D has mean at least

    F(1) = 0,
    F(n) = min over a+b=n of F(a) + F(b) + w(n−gcd(a,b)).

The code computes F with exact fractions. In particular F(8)=15/2,
F(12)=203/16 and F(16)=275/16, giving B(8,16) ≥ 120 immediately.

### When the top is forced

For colors of equal size s, call a split transversal if the restricted
top consists of s opposite-color cherries joined by a binary skeleton.
Otherwise, descending through equal-color-count subtrees from the root,
some first node of counts (t,t), t ≥ 2, has a nonparallel split.
Its determinant is a nonzero multiple of t. At that node the gcd
inequality above has slack at least t−1, since
g₁g₂ − (g₁+g₂−t) ≥ t−1. Thus the total magnitude is strictly above s
and has parity s², so is at least s+2. Keeping a double coefficient,
splitting the rest into units and dropping excess units gives a mean
at least E|2+S_s|, where S_s is the sum of s fair signs. For even s
this exceeds w(s) by 2 C(s,s/2)/2^s, greater than 1/2 at s=2,4,8.

Consequently a graft on n=4,8,16 with mean below F(n)+1/2 forces
a perfect top. The code checks that every unequal root partition costs
at least 1/2 extra in the recurrence. An equal root must therefore be
transversal, and both restrictions are copies of the same skeleton.
Apply the argument to a child recursively, down to two labels.

Suppose B(16,k) ≤ 138 or 208 for k=8 or 12, respectively. The entire
mean excess budget above k F(16) is 1/2 or 7/4. Some graft forces a
perfect top. On this top the least excess of a nontransversal or
unequal root is at least 15/8. To verify that number, `colorings`
joins every unordered pair of child colorings. With m leaves per child
and first-color counts a,b the new determinant magnitude is m|a−b|.
The eight unit coefficients characterize the transversal case because
only cherry vertices can contribute units. For every other coloring,
we add the exact root mean to the two F bounds for the children.

All k graft roots must therefore be transversal. Their fields involve
only the eight cherry signs. After fixing them, all child grafts
together still have mean at least 2k F(8) over the other signs.
A putative example would give an eight-row, k-column sign board with

    max over sign vectors x of sum over columns c of |x·c| ≤ 18 or 28.

### Excluding both small switching boards

The function `exclude` enumerates prefixes of rows. Column negations
make row one positive. Negate further rows to have at most half their
entries negative. For fixed d row signs, average over all remaining
row signs. A column with t negative signed entries contributes the
binomial average of |8−2(t+j)| for j successes in 8−d fair trials.
Any partial mean over the cap rules out the prefix. Applying this
test to any two rows gives the allowed distances `good`, excluding
equal rows. The prefix test enumerates signs up to simultaneous
negation.

Encode negative entries as set bits. Choose the lexicographically
smallest list of (weight, integer mask) over permutations of the
remaining rows and of all columns. The row keys increase strictly.
Within each class of equal column prefixes the next row's negative
bits must occupy the least significant places, as exchanging two
columns would otherwise reduce the key. Thus every surviving board
has a representative among the enumerated extensions. The counts
at depths one through eight are

    q=8     1  1   1   3   8   24   32  0
    q=12    1  3  10  60  81  235  529  0.

This proves both sixteen-label lower bounds by parity.

### The last axis, B(12,16)

Suppose the total never exceeds 206. Some graft has mean at most
206/16 = 103/8 = F(12)+3/16. The recurrence leaves just two possible
root partitions.

* For 4 | 8 the root must have eight unit magnitudes. A larger total
  magnitude is at least ten by parity and w(10) exceeds w(8)+3/16.
  A double coefficient with six units already has mean 5/2.
  At a node of counts (t,2t), t ≥ 2, the determinant is a multiple
  of t, so the split must preserve the ratio. This gives four triples.
  Each triple consists of a mixed cherry and a singleton because a
  monochrome cherry would give magnitude two. The induced top on the
  four first-color leaves is perfect by the preceding half-unit
  argument. Thus the top is a balanced arrangement of four triples.
* For 6 | 6 the bound is exactly 103/8. Equality requires a
  transversal root, hence the top consists entirely of cherries.
  This rules out the preceding triple shape. Every graft must then
  have mean 103/8 and be transversal at the root. Since the sum would
  be constant, conditioning on the six cherry signs forces the sum
  of sixteen absolute fields |x·c| to be constant. This is impossible.
  For the function |Σ xᵢ| on six signs, the code checks that all
  even nonconstant Walsh coefficients are nonzero, one per size by
  symmetry. In |x·c| each coefficient is multiplied by the product
  of the corresponding signs of c. Constancy forces these products
  to sum to zero across columns for each nonempty even subset. Add
  the negation of each column, which also cancels all odd subsets.
  Walsh inversion would make the resulting 32 columns uniform on
  all 64 sign vectors.

### Excluding the balanced arrangement of four triples

The remaining finite proof refines the weighted top-order approach of
[mv2sa, PR 1205](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1205).
Use consecutive triples. Write r for the four signs at triple roots,
s for the four cherry signs, and average over the three signs joining
triples. Fix the last r positive by simultaneous reversal. In binary
mask order assign the eight r choices weights (19,14,14,9,14,9,9,14),
summing to 102. They are constant on the three classes of absolute
r-sum 4, 2 and 0. Average uniformly over s. Scale the weighted
expectation by 128 × 102.

For any label subset, `best` minimizes that scaled cost over grafts
by trying each unordered root partition and adding its child minima.
The seven random signs may be permuted and negated for this average.
The four r coefficients may be permuted as the weights are symmetric
under relabeling and simultaneous reversal. The whole-tree minimum
is 167,488. Thus the allowed excess across all sixteen grafts is

    206 × 128 × 102 − 16 × 167488 = 9728.

At each graft node the excess equals its two child excesses plus
the cost of using that particular partition with optimal children
minus the node minimum. All three terms are nonnegative. Consequently
`profiles` can discard excesses above 9728 anywhere. It keeps the
unpermuted sum over the eight joining-sign choices at every (r,s),
combining by pointwise addition. There are 576 surviving profiles.

For each r sum over all s to obtain the conditional mean times 128.
This gives 36 distinct vectors. Summing their entries within the
three r classes gives seven types. Of all multisets of sixteen types,
eight meet the classwise caps. For each of these, enumerate every
refinement to a multiset of sixteen mean vectors. `lookup` indexes
the choices for the largest type by eight coordinate thresholds.
Intersecting the eight bit sets is exactly the coordinatewise cap
test. There are 6,228 surviving multisets.

Finally, for each cherry i compute the vector of conditional means
of sᵢD given r, also scaled by 128. The code checks that for a given
mean vector this new vector is fixed up to overall sign. If D totals
at most 206 in every layout, the nonnegative residual 206−ΣD has
absolute correlation with sᵢ at most its conditional mean for every r.
Hence the signed sum of those new vectors must be coordinatewise
bounded in magnitude by the residual mean vector. We allow every
sign choice separately for each i. Equal vectors of multiplicity m
need only the m+1 signed multiplicities −m,−m+2,…,m. For every one
of the 6,228 multisets at least one cherry fails even this relaxed
test. Therefore B(12,16) ≥ 208.

### Attainment without outside data

For a top of size 2h made by expanding each of h labels to a cherry,
make each graft root transversal. Its first child takes one member
of each cherry, selected by a board column, and its second child
takes the complements. Both children see the h-label skeleton.
Their combined list can be prescribed recursively. The cherry signs
occur only in the root fields, so board maxima at successive levels
add. The code supplies the columns as bit words and enumerates
every board maximum, including an eight-by-twelve board of value 30.
This realizes all three dyadic-axis bounds.

For the twelve-label axis, start with the three-label top ((a,b),c)
and expand twice. Use the indicated six-by-sixteen and three-by-thirty-two
boards. At the next level use the two grafts ((a,c),b) and ((b,c),a)
once each under every three-row board column. Their two cherry
contributions are one each and their other contributions are
|x+y| and |x−y| for the two remaining top signs. They sum to four.
The total is 32+48+32×4 = 208. Combining axes proves the two stated
complete-grid maxima.

The two `make` calls print the actual grid witnesses and their layouts.
For each axis, `scan` enumerates every top order up to reversal and
optimizes every graft split independently using inversion masks for each
order. It checks both attaining inversion counts after combining the
axes. This check is independent of the universal upper bounds.

## Builds-on and scope

* The prefix construction comes from NickPlaysCrypto, [desk 384](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1).
* The shifted Walsh boards come from woud420, [desk 1370](https://github.com/woud420/left-to-solve-biology/tree/902072dcf289ebe23971161c5a51d866562e17c9/evidence/tanglegram-maximum-crossing-number/woud420-6), and atlasruntime, [PR 299](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/299) and [PR 300](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/300) (desk 2178 and 2332).
* The value 56 for an order-sixteen switching board is known. See
  [Banica](https://zenodo.org/records/24546490) and [Jung](https://doi.org/10.5281/zenodo.24979055).
  The construction above uses a field permutation to attain this
  value and applies it to the central tanglegram block. The matching
  universal lower bound is proved above by averaging over the switches
  determined by two or three selected rows.
* For the relation to switching games and the published bounds see
  [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309).
* The use of character row subsets for rectangular blocks also builds on
  [dr-jun, PR 414](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/414).
  The ground sets, selected rows and proof of the five-bit optimum above
  are specific to this submission.
