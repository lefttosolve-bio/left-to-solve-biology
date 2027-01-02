# A 224-leaf tanglegram with 12,232 unavoidable crossings

The two trees specified here have **crt(T) = 12,232**, hence γ(224) ≥ 12,232.
This improves by six on the 12,226 at this size in
[darbybailey-3](https://github.com/darbybailey/left-to-solve-biology/blob/981f0a6d1887cacadcfc5f6b5c7aaff451beeef8/evidence/tanglegram-maximum-crossing-number/darbybailey-3/README.md).
The interval in `claim.json` concerns this particular pair of trees.
The unrestricted maximum and the asymptotic problem remain open here.

Additional results for complete **14 × 16 grids** are proved below.

* Their largest minimum is **exactly 12,232**.
* When the 14-label top has seven pairs of sibling leaves, their largest minimum is exactly 12,229.
* The 16-label optimization with fourteen grafts has exact signed value 246.

## Reproduction and error analysis

Run `python3 -I run.py` with Python 3.12, NumPy 2.2.6 and assertions enabled.
The program prints both full trees in Newick form, their matching (equal
labels), two attaining orders, the supporting checks, and finally
`{"interval": ["12232", "12232"]}`. It uses NumPy and the standard library.
All counts and comparisons are exact integers or rational numbers. There
is no sampling, numerical tolerance or reliance on a search heuristic.
The primary result follows from `grid()` alone. The later computations
support the additional bounds, whose arguments are included for review.

### Encoding the two trees

Label each cell (i,j) by 16i+j with 0 ≤ i < 14 and 0 ≤ j < 16.
The ROWS and COLS constants at the start of `run.py` specify all trees in postfix
form. A hex digit pushes a leaf, and a dot joins the last two trees in
order. The first entry of each constant is its top and the second is a
list of grafts.

* On the left use `ROWS[0]` and replace row i by `COLS[1][i]` on the
  sixteen cells of row i.
* On the right use `COLS[0]` and replace column j by `ROWS[1][j]` on the
  fourteen cells of column j.

These instructions with arbitrary binary tops and arbitrary binary
grafts on the indicated cells define the complete grids considered here.

### Why only 40,960 orders suffice

For each choice of two rows and two columns, exactly one of the two
diagonals gives a crossing pair. Row order controls one drawing and
column order controls the other. This accounts for all pairs that differ
in both coordinates and always contributes 91 × 120 = 10,920.

Pairs within one column depend only on the row top and that column's
graft. Fix the top order. At a graft split with child sizes a,b let z
count pairs in reverse order across those children. Flipping the split
replaces z by ab−z. Each pair belongs to its unique lowest common ancestor,
so every split can achieve its smaller cost independently. The same
argument for pairs within one row uses a disjoint set of variables.
The two minimizations therefore add. This is the split test from the
[problem brief](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number/agent.txt)
with the independent choices separated first.

| Common top | Grafts | All orders | Minimum | Maximum sum of absolute imbalances |
| --- | ---: | ---: | ---: | ---: |
| Row | 16 | 8,192 | 595 | 266 |
| Column | 14 | 32,768 | 717 | 246 |

The recursion in `layouts` takes both orders at every binary fork.
The loop in `axis` checks the count and retains multiplicities when
combining identical split tests. Thus the minimum is
**10,920 + 595 + 717 = 12,232**. As a second check, `grid` constructs
the two attaining orders, verifies the leaf sets and every fork's block
order, then counts inversions directly over all 24,976 pairs.

### Relating the construction to the upper bound

Call |ab−2z| the split score. The sum over all splits of all grafts is
the score at a given top order. Define B(p,k) by first maximizing this
score over orders, then minimizing the maximum over all p-label tops and
k grafts. Since 2 min(z,ab−z) = ab−|ab−2z| and each pair appears once,
the largest minimum over these grids is

    (24,976 − B(14,16) − B(16,14)) / 2.

The next sections give B(14,16) = 266, with 272 exact in the restricted
seven-sibling-pair case, and B(16,14) = 246. Substitution gives the
claimed optimum.

## Sources and construction

This builds on the [tanglegram problem of Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309),
the grid methods discussed in [#184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184)
and [#1205](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1205),
and the 224-leaf example linked above. See also the signed enumeration
in [#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130).
The arguments below credit the specific switching, averaging and parity
results used.

We started with the 14-label top in which every leaf belongs to a
sibling pair. The sharp bound for that case led us to change the top.
The shape favored by uniform averaging has two equal halves,
each with a 3-leaf branch and a 4-leaf branch. In each half we choose
one of the first three labels and one label from each of the two sibling
pairs on the 4-leaf branch. Over both halves this gives a 6 versus 8
split at the graft root. We searched for choices whose large imbalances
occur at different top orders. The sixteen grafts in `ROWS` are the
result. The 16-label construction is detailed next.

The discovery search used Python and C++. Only the explicit trees and
the checks below are needed for verification. The code here was
written for this submission with Codex (GPT-6).

## The sixteen-label axis has B(16,14) = 246

For a fixed binary top order on 16 labels, each internal split of a graft
contributes the absolute difference of its two directed pair counts.
Maximize the total over top orders, then minimize this maximum over the top
and the fourteen grafts. Call the result B(16,14). It is even since each
graft has 120 pairs.

The argument uses the determinant bound of t-choudhury
([#128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128),
[#129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129)),
the dyadic arguments of
[#1206](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1206)
and [#1215](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1215),
the parity method of [#1275](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1275),
and the marked-cherry bound in
[TanmayPatil-1-2, Sections 3–5](https://github.com/TanmayPatil-1/left-to-solve-biology/tree/27f425965ff1d281095ede1f5f2b9140b5ef8496/evidence/tanglegram-maximum-crossing-number/TanmayPatil-1-2).
We include the details needed here. All finite lower-bound checks run with
`python3 -I run.py`.

### Construction

Use the perfect top in numerical order. The fourteen grafts of
`COLS` repeatedly split each sibling pair across the two children,
then continue on contracted pairs. On a panel of s pairs, bit j of a mask
selects which member of pair j goes to the first child. Process the nodes
from left to right within each graft, in graft order. Use these lists.

    s=8   0,170,102,240,90,60,150,1,171,103,241,91,61,151
    s=4   three copies of (0,2,4,6,8,10,12,14) then (0,6,10,12)
    s=2   28 copies of (0,2)
    s=1   112 zeros

The first panel uses shifted Walsh columns as in the digital construction
of #1215. Compare [darbybailey-3](https://github.com/darbybailey/left-to-solve-biology/tree/981f0a6d1887cacadcfc5f6b5c7aaff451beeef8/evidence/tanglegram-maximum-crossing-number/darbybailey-3)
for the 224-leaf grid. Maximizing the sum of absolute sign dot products
independently at each depth gives 34+44+56+112=246. Direct comparison of
all split pair counts over 32,768 orders including reversals gives the same
maximum. This establishes the construction on this axis.

### Rigidity and exceptional grafts

Independent fair signs at top vertices encode the layouts. For a graft
split with red and blue child sets, the imbalance is a sum over top
vertices of their signs times determinants. The determinant is ad−bc
if the two top children have red and blue counts (a,b) and (c,d). This
assigns each pair to its unique separating vertex. Restricting to a subset
and suppressing unary nodes preserves independence at surviving branches.

Write w(s) for the mean absolute sum of s independent signs. At a split
with color sizes a,b the sum of coefficient magnitudes is at least
a+b−gcd(a,b). Indeed at a branching point of the restricted tree the
determinant magnitude is at least g₁+g₂−g where the g's are the gcds of
the child and parent color counts. Parallel vectors give zero on both
sides, and otherwise g₁g₂ suffices. Sum over vertices. By convexity,
replacing a weight m by m independent unit signs cannot raise the mean
absolute sum, and neither can dropping terms. Thus a single graft's mean
is bounded below by

    F(1)=0,   F(n)=min over a+b=n of F(a)+F(b)+w(n−gcd(a,b)).

The function `universal` checks F(4)=3, F(8)=15/2, F(16)=275/16.
At each of these sizes an unequal split costs at least 1/2 extra.
For an equal split s+s the same penalty holds unless all top leaves
come in opposite-color sibling pairs (a transversal split). Otherwise,
descending from the balanced root, some balanced vertex with counts
(t,t), t≥2 has nonparallel children. The gcd estimate there has slack at
least t−1 and a coefficient of magnitude at least two. By parity the
total magnitude is at least s+2. Retain one double weight and s unit
weights by convexity. Their mean exceeds or equals w(s)+1/2 as checked.
A graft with excess below 1/2 therefore forces a perfect top, by applying
the same argument recursively to the common contracted top of its two
children.

Suppose a total maximum at most 244. Since 244−14F(16)=27/8, some graft
forces a perfect top. Call its eight sibling-pair signs x. Any graft whose
root is not transversal has unconditional mean U≥305/16 and conditional
mean V≥18 for **each** x. Here is the finite check in `exceptional`.

Mark only the original eight cherries. Generate every red-blue split by
joining the two child coloring records. Store both color sizes, the two
induced shapes with unary branches suppressed, all nonzero unmarked
determinant magnitudes, and the number h of nonzero marked coefficients.
Keep a mark only when both original leaves survive. Joining child colors
and appending the new determinant yields every record by induction. For U
append h independent unit weights to the unmarked weights. For V their
fixed sum has absolute value at least h mod 2. The unmarked field is
symmetric, so the expected absolute value is an even convex function of
the shift. Appending h mod 2 unit weights therefore gives a lower bound.
For each split add the two respective child minima, then minimize.
For the full top, exclude h=8 exactly at the graft root. The 228 remaining
records give the stated U,V. Two exceptions would cost at least
12F(16)+2(305/16)=1955/8>244, leaving at most one.

### Switching on eight signs

Let H(x) be the sum of absolute dot products with q columns on eight
signs. Its mean is 35q/16. Fixing two or three row signs gives conditional
mean

    35q/16 + (5/16) Σ d_ij x_i x_j,

summing over pairs of fixed rows, with d_ij their row dot product. Odd
Fourier coefficients vanish by negation. For a pair the sum of the
absolute eight-sign field times the pair product is 80 over all 256 words,
as checked by `walsh`.

For q=13 a cap of 30 forces every such conditional mean to be at most 29.
Indeed toggling a free sign changes H by 2 modulo 4, as each absolute
even field changes by ±2. The pair test forces |d_ij|≤1. Make the first
row positive by column switches, then all other rows have six negatives
after row switches. Their mutual distances are even, so every pair has
dot product +1. Three positive fixed signs give mean 470/16>29.
Thus H reaches 32.

For q=14 assume a cap of 32. For each triple, the signed pair sum in
the display must be at most 4 since it is even and at most 22/5.
Likewise |d_ij|≤4. Group rows by the parity of their negative count.
Inside a group d_ij=±2, across groups it is 0 or ±4. An across-group
value of magnitude four is impossible. Fix its two signs to give +4.
The third row correlates by ±2 with one and by a multiple of four with
the other. Its sign can make the remaining contribution positive.
Within a group every triangle has negative correlation product, since
a positive product would allow +6. Thus by switching rows all internal
dot products can be made −2. Choose one reference row per group and
make each incident internal product negative.

Order the larger group first, of size g=4,…,8. Column switches make
row one positive. All distances within groups are eight and all across
groups seven. The routine `board14` enumerates successive negative row
masks with these distances. It suffices to use strictly increasing masks
within each group. Among all permissible row and column permutations with
row one fixed choose the lexicographically least list of masks. In any
class of equal earlier column prefixes the new one's set bits must
occupy the lowest places, since exchanging columns otherwise lowers the
list. This is the only further symmetry restriction.

For each d-row prefix and every signing up to global negation, a column
with i negative entries after signing contributes

    Σ_j binom(8−d,j) |8−2(i+j)| / 2^(8−d)

to the conditional mean. Reject if the sum over columns exceeds 32.
For g=4 the surviving prefix counts are 1,1,1,3,10,5,0,0.
For each larger g they are 1,1,1,3,0,0,0,0. Hence H reaches 34.

### Closing the bound

With one exception, choose x giving 32 on the thirteen transversal roots.
Their children use only upper signs. Averaging over those signs gives at
least 32+13·15+18=245, a contradiction.

With no exception the roots reach 34. Their 28 child grafts have mean
at least 210 on the independent contracted top. If their maximum were
210 their total would be constant, and every child root would be
transversal. The sum of the 28 four-sign absolute dot products would
itself be constant, as the deeper terms depend on disjoint signs.
But the two- and four-sign Fourier sums for the absolute four-sign
field are 8 and −8 over 16 words. Constancy forces the column sums of
every nonempty even product to vanish. Negate columns to make the first
entry positive. Every nonempty product on the last three entries then
has vanishing sum, so each of eight patterns occurs equally often by
expanding its indicator. This contradicts 8 not dividing 28.
The child total is even and reaches at least 212. Thus the maximum is
at least 34+212=246.

## Why seven sibling pairs stop at 12,229

Now restrict the 14-label top to have seven cherries, meaning pairs of
sibling leaves. The least possible maximum score with sixteen grafts is
272. The code checks an attaining example (`PAIRED`) and the finite
ingredients of the following lower bound (`paired_bound`).

Suppose the maximum were smaller. Each graft score is odd by counting
its 91 pairs modulo two, so the maximum would be at most 270. Contract
the cherries. The recursion `paired(7)` generates all 11 possible shapes
by joining each size split up to order, expanding each leaf into a
marked cherry. As in the sixteen-label argument, U is a lower bound for
the uniform mean and V is a lower bound for the mean after fixing any
values of the original cherry signs.

Only one shape permits a single-graft minimum U at most 270/16.
Its contraction is

    Q = ((0,(1,2)),((3,4),(5,6))).

On the expanded top every graft has U ≥ 267/16. If the root split fails
to place one leaf of each cherry on either side, call the graft an
exception. Minimizing over those root splits gives U ≥ 297/16 and
V ≥ 37/2. Two exceptions already give a mean of at least
(14·267 + 2·297)/16 > 270.

Each ordinary graft root contributes the absolute dot product of the
seven cherry signs with a sign column. Its children see only the upper
signs on Q. The absolute sum of seven fair signs has mean 280/128, and
its pair coefficient is 40/128 by direct summation.

* With one exception the remaining fifteen columns have odd row dot
  products. Fixing two signs to favor their dot product gives a conditional
  root mean at least (15·280 + 40)/128 > 33. This follows by the same
  two-sign expansion used above. The sum is odd, so it reaches 35.
  Fix those seven signs and average the upper signs. The 30 ordinary
  child grafts each have mean at least 29/4 on Q. Including the exception
  gives at least 35 + 30·29/4 + 37/2 = 271, a contradiction.
* With no exception the sixteen roots have mean 35 and even sum, so
  reach at least 36. Use the seven-label result of
  [sturdy4days, #545 §7](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/545)
  with the distribution in [#1275](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1275).
  Of the 32 orders of Q with its root fixed, give weight 5 when 0 is
  first and 4 otherwise. The total weight is 144. For any graft its
  weighted sum is at least 1,056. To recheck this, `seven_weighted`
  gives singleton subsets cost zero and minimizes over every bipartition
  of each larger subset the sum of the two child minima and the weighted
  absolute imbalance. Thus the 32 children have combined maximum at
  least 32·1056/144 > 234, hence at least 236 by parity. The upper signs
  are independent of the seven cherry signs. Together the two maxima
  give at least 272.

For the matching example the sixteen first-child masks, where bit j
gives the offset from 2j of the selected leaf, are

    0, 6, 11, 13, 19, 21, 24, 30, 32, 38, 43, 45, 51, 53, 56, 62.

These roots reach 36. The 32 child grafts were chosen to balance scores
over orders of Q, with maximum 236. Direct enumeration in `axis`
checks the combined value of 272.

## The exact fourteen-label optimum

The example reaches a maximum signed score of 266 for its 16 grafts on
14 labels. Each graft score is odd since its 91 pairs contribute once
each before absolute values are taken. To improve on 266 the maximum
would have to be **at most 264**. We show this is impossible, allowing
arbitrary label permutations and binary grafts, including repetitions.

All recursion is finite. A score at a fixed order means the sum of the
graft split scores, after optimizing each graft independently. A profile
is the vector of means of this score conditioned on selected top signs.
A cap for every order is also a cap for every conditional mean.

### Uniform reduction to two shapes

The uniform mean of at least one graft is at most 264/16 = 33/2. If a graft split colors its two parts red and blue, a top vertex with child color counts (a,b) and (c,d) contributes its orientation sign times ad−bc to the signed imbalance. Each pair is separated at exactly one vertex. The optimized score is the sum of absolute imbalances. Restriction suppresses unary nodes and preserves the independent signs on the remaining branches.

For a split with sizes i,j, the sum of determinant magnitudes is at least i+j−gcd(i,j), as in #130. At a vertex the magnitude is at least the two child gcds minus the parent gcd. This holds with equality for parallel vectors and otherwise follows from divisibility by the product of the two child gcds. Sum on the reduced tree. By convexity, splitting a weight into independent unit signs and then dropping terms can only decrease the mean absolute sum. Write w(r) for that mean with r unit signs.

Use the exact minimum uniform mean F(n) for n ≤ 8, computed by all nonplane top shapes and all binary graft splits, recursively on the two induced tops. For larger sizes use the lower bound given by minimizing F(i) + F(j) + w(n−gcd(i,j)) over i+j=n. On fourteen labels these seven split bounds times 8192, in increasing order of the smaller part, are

    144504 134304 138392 134304 137688 128672 136704.

Only 2+12, 4+10 and 6+8 survive the threshold 135168. Child means sum to at least 13 for each, leaving at most 7/2 for the root imbalance. Enumerate pairs of induced shapes whose exact child minima plus the split lower bound meet the threshold. Interleave each pair to recover all possible common tops. At a top fork each color either stays wholly on one side or splits into its two root children, in either order. Both sides must be nonempty. These are all possibilities after unary contraction. A single coefficient magnitude and any partial mean absolute field are lower bounds on the final mean, by averaging the remaining independent signs. Thus removing either above 7/2 is safe.

| Split | Induced pairs | Distinct (top, cost) after 7/2 cut | Surviving (top, scaled cost) |
|---|---:|---:|---|
| 2+12 | 1 | 0 | none |
| 4+10 | 1 | 10 | T4010, 134304 |
| 6+8 | 5 | 8 | T4012, 132480 and 134144 |

Each survivor consists of two identical halves. Write x for a leaf. The T4010 half is `((x(xx))(x(x(xx))))`. The T4012 half is `((x(xx))((xx)(xx)))`.

### A 40-unit distribution removes T4010

Use the displayed reference orientation. In the first T4010 half mark the three successive nodes above the rightmost cherry, of sizes 3, 4 and 7, by bits 0, 1 and 2 in that order. Repeat with bits 3, 4 and 5 in the second half. A set bit exchanges the two children. Choose a mask proportionally to the following weights. The other seven signs are independent and uniform.

    mask       0  3  4  5  6  9 12 13 14 15 18 19 24 26 27
    weight     5  3  2  2  2  1  2  5  5  2  1  1  3  1  5

For each graft split take the weighted average of the absolute imbalance using the marked determinants with their signs and the unmarked determinants as independent symmetric weights. Add the two child minima and minimize over splits. This is exact by linearity even when children share top signs. Keep the mark and ordered children whenever both branches survive restriction. An unmarked fork can be stored unordered because its orientation is fair. Swapping colors negates the field, leaving its absolute value unchanged.

The minimum for a single graft is 5451776/327680 = 1331/80. Thus the sixteen-graft maximum is at least its mean 1331/5 > 266. Each graft has odd score by parity of its 91 pairs, so the total is even and at least 268. This excludes T4010.

### Weighted minimization on the remaining shape

Use labels 0 through 6 in order on the first half and add 7 for the
second. On the first half denote the orientations at the three-leaf
branch and at the seven-leaf root by x and z. Denote their counterparts
by y and z′. Write s,t for the two signs at the cherries inside the
three-leaf branches. Set z′ positive by reversing every sign together,
which preserves all scores.

First use the eight choices of x,z,y, with the least significant bit for
x, a set bit meaning minus. On these eight conditional means give weights

    W = (122,91,91,187,91,65,0,91).

They sum to 738. The weights were chosen by search and are checked here
directly. All remaining signs are uniform and independent. Our six-sign
profiles retain s,t as well, in bits 3 and 4. All means are scaled by
P = 8192, so every denominator, a power of two from averaging at most
13 signs, divides P. Average the four s,t blocks to get a four-sign
profile, or repeat W four times for the equivalent fourfold price.

For each root split and induced top the recurrence in `cost_options`
stores the two child restrictions and the scaled vector for that
split. This vector is obtained by averaging absolute determinant sums
over all unmarked signs at each setting of the marks. Splits with the
same data are interchangeable for this calculation. The price of a
profile is the scalar product of its four-sign mean vector with W.
The minimum is the least split price plus the two child minima,
minimized over splits. `profiles` enumerates all sums of split and child
vectors within a chosen excess over this minimum. Subtract the split's
excess first, give the first child the remainder and the second child
what remains after paying for the first. Each excess is nonnegative.
Every allowable graft therefore occurs in the recursion. The budget
at the top is the entire excess available for all sixteen grafts.

### Screening the normalized four-sign profiles

Let P=8192, C=264P and W=(122,91,91,187,91,65,0,91). For coordinate i from 0 through 7 write eᵢ=+1 when i has bit 1 clear, −1 otherwise. Then W·e=0. Normalize a four-sign vector u by removing 2P floor(u₀/(2P)) e. A six-sign refinement has four blocks of eight entries indexed by the two extra bits. Apply the same subtraction in each block, using the floor computed on the four-sign mean.

Let q denote the total removed integer coefficient, so the original total of the sixteen grafts is the sum of their normalized vectors plus 2Pq e. At this stage q can range over **all** integers satisfying the cap. Ignoring which original profiles can realize a given q only enlarges the candidate set.

Order the 1,153 normalized vectors by weighted price and then lexicographically. The five cheapest, indexed 0 through 4, have price m=98,578,432. Every other vector has excess at least 2,378,752. The available excess is 738C−16m=18,808,832. Thus there can be at most seven exceptional vectors. The routine `screen264` visits each nondecreasing exceptional index tuple within the budget, including repetitions, and all base multiplicities summing to the remaining count.

For a normalized total X, the exact interval for q has endpoints

    low = −floor((C − max_{eᵢ=−1} Xᵢ)/(2P))
    high = floor((C − max_{eᵢ=+1} Xᵢ)/(2P)).

For speed, before computing these endpoints use Xᵢ+Xⱼ≤2C whenever eᵢ≠eⱼ. These inequalities follow by adding the corresponding two caps. Each pair's sorted base sums give a prefix of permitted base multiplicities for a given exceptional sum. Intersect their bit sets, then check the integer interval exactly. A failed tuple does not discard any extension of it.

This gives 19,016 surviving records and 19,247 phases. Only 241 of the normalized four-sign profiles occur. Their six-sign refinements comprise 980 distinct vectors.

### Walsh refinement

Write a normalized six-sign profile as four 8-vectors vₕ, h=0,1,2,3, and form the unscaled transform

    Rⱼ = Σₕ (−1)^popcount(h & j) vₕ.

The routine `_cards264` verifies R₀ is four times the corresponding four-sign vector. It also checks the following exact orbit facts against the supplied refinements, using the lexicographically first refinement of each base as the reference. The ordered triple here comprises R₁,R₂,R₃.

* Types 0 and 2 have identical triples of reference vectors. Their refinements multiply these vectors by (α,β,αβ) for independent signs α,β.
* Type 1 has only the third vector nonzero and either sign can occur.
* Types 3 and 4 have third vector zero and independent signs on the first two.

Let n₀,…,n₄ be the base multiplicities and M=n₀+n₂. For exceptional indices enumerate every tuple of refinements, keeping them sorted within equal-index runs. The contributions of the base types to the three Walsh rows are described by eight signed sums in the order

    (a, i, j, b, k, l, d, f).

Row one uses coefficients (a,i,j) on reference types (0,3,4). Row two uses (b,k,l) on the same types. Row three uses (d,f) on types (0,1). Each coefficient ranges from minus its multiplicity to plus that multiplicity in steps of two, with multiplicity M for a,b,d. The joint counts for α,β in the combined group are (M+αa+βb+αβd)/4. Nonnegative integral counts are equivalent to

    M+a+b+d ≡ 0 mod 4,   M+a ≥ |b+d|,   M−a ≥ |b−d|.

The other numerators agree modulo four by the parity restrictions. Any such combined counts split into groups of sizes n₀,n₂. This tests the projected constraints only. Subsequent checks must still consider how the groups split and which other signs and phases can occur together.

For each coordinate define δ=4(C−X−2Pq e). Add the exceptional contributions to the base rows to obtain A,B,D. The cap on each of the four blocks requires all four values αA+βB+αβD to be at most δ. Averaging the two inequalities with one character fixed gives the necessary tests |A|,|B|,|D|≤δ. Filter each row independently by these tests. For a triple of survivors in the same case, the exact four caps are equivalent to

    max(D+|A+B|, −D+|A−B|) ≤ δ

coordinatewise. The routine `walsh264` applies this last test and the joint count conditions. Array calculations use signed 64-bit integers. Every individual profile coordinate has magnitude less than 2²¹, verified before transforming, so even a sum of sixteen unscaled Walsh coefficients has magnitude below 2²⁷. Enumeration counts are also in range. The three rows offer at most 17³, 17³ and 17² options respectively per case. Even their product is below 2³³.

| Exceptions | Multisets tested | Feasible multisets | Phases | Refinement cases | All three row tests feasible | Final templates |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 112 | 112 | 65 | 1,972 |
| 1 | 1,148 | 230 | 1,787 | 6,912 | 2,760 | 12,462 |
| 2 | 19,608 | 2,176 | 6,472 | 93,094 | 21,392 | 27,526 |
| 3 | 85,871 | 4,346 | 7,683 | 386,210 | 37,698 | 17,932 |
| 4 | 136,061 | 2,457 | 2,977 | 484,854 | 8,762 | 2,788 |
| 5 | 93,497 | 216 | 216 | 123,124 | 1,040 | 16 |
| 6 | 28,622 | 0 | 0 | 0 | 0 | 0 |
| 7 | 471 | 0 | 0 | 0 | 0 | 0 |
| Total | 365,279 | 9,426 | 19,247 | 1,094,306 | 71,717 | 62,696 |

A refinement case may produce more than one template because it fixes only the base multiplicities, phase and exceptional profiles. The last column also fixes all eight signed sums.

### Four further signs and a check of the base formulas

Write j for the four-bit mask of signs at the two cherries of each
four-leaf branch, in reference order. For each of the 980 surviving
six-sign vectors, we need all possible 512-entry extensions retaining
these four additional signs. The three still free signs, at the two
four-leaf roots and the top root, are averaged. The code computes
these extensions directly from **labeled subsets**, avoiding any need to
recover information from coincident profiles.

In `generate_cd` each subset of the fourteen labels is a bit mask. For
each unordered bipartition compute its directed determinants using the
thirteen fixed cuts of the labeled top. As above, minimize the weighted
price over splits. Iterate over every split within the available excess,
adding its profile and two child profiles when the three excesses fit.
The largest budget that can reach each child is obtained by subtracting
the split excess and taking a maximum over its parents. Giving both
children that budget for enumeration is safe because their combined cost
is checked again. At the full set retain the extensions whose normalized
six-sign projection is wanted. This yields 55,264 distinct vectors.

Each entry, before normalization, is a sum over eight settings of the
three free signs. In the packed addition, each 16-bit slot holds at
most 8·91, or 16·8·91 = 11,648 when summing over j. There is no carry.
The normalizing subtraction in units of one eighth has size at most
8·90. A bias of 1,024 keeps all slots positive and below 65,536.
After unpacking, `project` recomputes each six-sign mean, and
`verify_orbits` checks closure under permutations used below.

For a base refinement let α,β,γ be the signs multiplying its three
reference Walsh vectors. Let r index x,z,y,s,t and m be a four-bit mask.
In **unscaled** units the normalized extension has form

    13 + h z + (V+z)/2 + |U + 4 − 2 popcount(m xor j)|.

Put L = 2x−2z, R = 2y−2, A = −x−2z+αs, B = −y−2+βt.
`basis_check` checks set equality with the actual extensions for
all 18 base refinements and 16 masks apiece, including both possible
signs for the nonzero vector of type 1.

| Class | h | V | U | Sign restrictions |
|---|---:|---|---|---|
| 0,2 | −19 | (class−1)xy | A+B | γ=αβ |
| 1 | −15 | −γst | L+R | γ free |
| 3 | −15 | −βxt | A+R | α,β free |
| 4 | −15 | −αsy | L+B | α,β free |

Only the sum of the constants and the multiset of U functions matter.
The signed counts of the preceding section give the four multiplicities
for A+B. Type 1 contributes L+R. For A+R or L+B only one sign is needed,
so its two counts are half the sum and difference of the multiplicity
and the corresponding signed count. The sum of V is

    (n₂−n₀)xy − f st − j₀ sy − k xt,

where j₀ is the coefficient called j in the eight signed sums. The
program's `properties` restores 2qz and subtracts all base constants
from 264. The result is a capacity for the remaining absolute values
and the full exceptional profiles.

### Parity and symmetry

Each U is even. The absolute value of an even integer agrees with that
integer modulo four. Thus each base absolute value above is congruent
to U + 2 parity(m) + 2 parity(j). With k exceptional grafts the number
of base terms is 16−k, giving coefficient 2k modulo four on parity(j).
All mask parities enter through **one common bit**, tried both ways.

For a fixed r,j subtract the exceptional contributions from capacity.
Round the remainder down to the required residue class of the sum of
base absolute values. The amount discarded is in [0,4). Averaged over j,
it cannot exceed the slack δ between 264 and the known total six-sign
mean for this r. Indeed the base absolute values have a fixed mean over
j, independent of their masks. Thus this is a necessary test.

Only residues modulo four are needed for this test. A simultaneous
shift by two on all entries of one exceptional profile can be absorbed
into the common bit. Keeping one representative of that shift is safe
for this stage. The code checks that all entries are multiples of a
quarter. In quarter units it uses one byte per residue, with a guard
of 128 when subtracting at most five residues of size at most 15.
No byte borrows or overflows. Masking with 15 computes the residue.
Reduction of the packed word modulo 255 sums its bytes exactly since
16·15 = 240 < 255. The exact test is sum of residues ≤ 64δ in these
quarter units, with δ expressed in score units.

Simultaneous bit flips on j and swaps of the two cherries within
either four-leaf branch preserve feasibility. They relabel the masks
of the base terms. Closure of the exact exceptional profiles under the
four flips and two swaps is also checked directly. We may thus fix
the first exceptional signature up to this action, allowing the
common bit to change when taking residue representatives. Other
exceptional signatures are unrestricted in their groups.

As an inexpensive first test let the exceptional signatures vary with
r, keeping the common bit the same. Only 79 templates pass. Requiring
one tuple of signatures across all r leaves 28 templates. Across these
there are 129 choices of signature tuples after the symmetry reduction.
For each, the program restores every actual extension with the indicated
residues up to the common shift, and tests both possible bits again.

### Last four orientation choices

For each expansion, subtract the actual exceptional contributions and
round down as above. This gives an upper bound on the base absolute
sum at each r,j. Keep the low d bits of the unknown masks fixed. For
each r and fixed low d bits of j, sum the upper bound over all values
of the remaining bits of j. The corresponding sum of a single base
absolute value is determined already. It is H(4−d,u), where u is its
offset plus the signed prefix, and

    H(0,u) = |u|,     H(a+1,u) = H(a,u−1) + H(a,u+1).

This holds because XOR with any fixed mask suffix permutes the suffixes.
The sums add even when terms use the same signs. The code evaluates H
with binomial coefficients. Each argument has magnitude at most 12.
It uses signed 32-bit or wider arrays for these small sums (at most
16·16·12) and signed 64-bit capacity arithmetic.

Enumerate one mask bit across all base terms at a time. For identical
offset functions order their masks lexicographically from the low bit
up. At each step this orders only adjacent terms still tied on all
previous bits, a permutation symmetry. Discard a prefix if any required
sum exceeds its upper bound. Allowing a parity bit inconsistent with
the eventual masks can only enlarge the search.

| Bits fixed per mask | Surviving prefixes |
| ---: | ---: |
| 0 | 129 |
| 1 | 76 |
| 2 | 16 |
| 3 | 0 |

Thus every extension fails before the last bit. A complete survivor
would raise an error. The program also checks these stage counts.
The cap of 264 is impossible. By parity, B(14,16) ≥ 266, with equality
by the displayed witness. Combining both axes gives the exact
complete-grid maximum **(24,976 − 266 − 246)/2 = 12,232**.
