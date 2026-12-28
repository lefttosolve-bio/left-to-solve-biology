# A sharp 7 × 16 tanglegram grid and an 8 × 13 construction

**How many crossings can two trees force even after every branch has
been optimally oriented?** The two explicit pairs for the
[Left to Solve problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) give
**γ(112) ≥ 2987** and **γ(104) ≥ 2560**. The interval in `claim.json`
is the minimum for the 112-leaf pair. The comparison column comes
from the submitted table in [#1205](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1205).

| Leaves | Grid | Opposite corners | Same column | Same row | Minimum | #1205 | Gain |
| ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 112 | 7 × 16 | 2520 | 109 | 358 | **2987** | 2978 | 9 |
| 104 | 8 × 13 | 2184 | 132 | 244 | **2560** | 2552 | 8 |

The maximum within **all complete 7 × 16 grids** is exactly 2987.
The seven-label formula, including the exceptions at 11 and 16
grafts, was already given by **sturdy4days** in
[#545, §7](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/545).
We missed that result in the initial submission. We include our
separate verification below. The other direction of the grid bound
requires proving B(16,7) = 124. At 16 grafts a change of the common
seven-leaf tree gives the last crossing in the 112-leaf bound.
Both unrestricted maxima remain open here.

## Replaying the witnesses

Run `python3 -I run.py` with Python 3.12. Only the standard library is
used. Each witness record prints two Newick trees, every matched pair,
two attaining orders and the minimum. The last line gives the primary
interval. All checks use integers or exact fractions. The numerical
error is zero. The replay does not need any search software or files.

A top tree orders groups of leaves. In a complete p × k grid, the
left top orders p rows. Each row has a binary tree on the k columns,
called a graft. The right top orders columns and each of its grafts
orders rows. Cell (i,j) has label i × k + j on both sides, starting
at zero. In the input words a hexadecimal digit pushes a leaf and
a dot joins the last two trees.

Each pair of rows and pair of columns gives exactly one crossing
between opposite corners. The remaining two costs use disjoint
sets of flips. To minimize within columns, fix a row top order.
At each opposing graft split U | V let x count pairs with the V
label first. The two orientations cost x and `|U| × |V| − x`. These choices
are independent since each pair belongs to exactly one split, its
lowest common ancestor. The same calculation applies within rows.

Write D for the sum of `abs(|U| × |V| − 2x)` over the splits of
one graft. This is the number of agreements minus disagreements
after orienting the graft optimally. For k grafts on p labels, `axis` maximizes
their total D over all top orders with the top root fixed. Reversing
the whole order leaves D unchanged, so this covers all possibilities.
Subtract that maximum from k C(p,2) and divide by two to get the
minimum cost. Here C(p,2) = p(p−1)/2.

The program also orients every graft and counts inversions of the
two full leaf lists directly. This proves attainability separately.

The search used low-mean grafts and exchanges that penalized high
scores across orders. For 104 leaves a 4 + 9 split on the 13-label
top gave total maximum agreement 136, paired with 100 on the other
side. For 112 leaves, `example112` puts one leaf of each of eight
cherries in each half of every row graft. A cherry is a pair of
sibling leaves. In row i the choice from cherry j uses the parity
of the number of shared 1-bits of i and j.
The fourteen half-grafts then act on eight labels. On the opposite
side, a 2 + 5 top allows the sixteen scores to sum to 118 on every
order. The explicit trees suffice for both lower bounds.

## Optimality in the 7 × 16 family

Use B(p,k) as in [#1215](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1215).
For each choice of a common p-label top and k labeled grafts,
maximize the sum of the k scores D over the top layouts. B(p,k)
is the minimum of this maximum over all choices of trees and
labelings. Repetitions are allowed. Since the
two sides can be chosen independently, the best grid minimum is

    (C(pk,2) − B(p,k) − B(k,p)) / 2.

We prove B(7,16) = 118 and B(16,7) = 124. Thus the optimum is
(6216 − 118 − 124)/2. The witness above attains both bounds.

### Seven labels with sixteen grafts

Let T be the seven-label top `((0,(1,2)),((3,4),(5,6)))`.
The following short average bound is all that the 7 × 16 result needs.
The last section on seven labels sharpens it to an exact formula for
every graft count.

**Profile enumeration.** There are eleven unordered top shapes. The
program joins all smaller shape pairs, sorting equal-size pairs to
avoid duplicates. We can label each top once because every labeling
of every graft is considered. A profile is the 32 values of D on
root-fixed orders. For each subset, `profiles` tries every nontrivial
bipartition with the smallest label on the first side. It adds the
two child profiles and the split field coordinate by coordinate.
Starting with the zero singleton profile generates every possible
profile by induction. Identical profiles can be reused freely.

On ten shapes the minimum profile sum is at least 236, giving mean
at least 59/8. On T divide the orders into X (label 0 first) and Y
(the rest), each of size 16. For a profile let x,y be its sums on X,Y.
The minimum of 5x+4y is 1056. Dividing by 144 gives a weighted
mean of at least 22/3. Thus on **every** top the maximum is at least
22k/3 and has the parity of 21k. For k=16 this already forces 118.

### Sixteen labels with seven grafts

We use the gcd estimate from [#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130)
and adapt the split and forced-top arguments in
[#128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128),
[#129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129),
[#1206](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1206)
and [#1215](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1215).
For seven grafts a parity argument suffices for the final switching bound.

Under a uniform top order, the imbalance at a graft split of sizes
a,b is a sum of independent fair signs with integer coefficients.
Restrict the top to the split labels, suppressing unary nodes.
The remaining flips are still independent. Color the two graft
children red and blue. At each top node the coefficient is the
determinant of its two children's (red,blue) count vectors, by
counting separated pairs with signs.

The absolute coefficients sum to at least a+b−gcd(a,b). Indeed, if
the child vector gcds are g₁,g₂ and the parent gcd is g, the absolute
determinant is at least g₁+g₂−g. Parallel vectors give equality at
zero. Otherwise the absolute determinant is a positive multiple of
g₁g₂, which is at least g₁+g₂−g. Summing cancels the internal gcds,
leaving one per leaf minus the root gcd. Replacing a
coefficient of magnitude m by m independent unit signs cannot raise
the mean absolute sum, by convexity between the endpoints ±m.
Dropping independent signs also cannot raise the mean.

Let W(n) be the mean absolute sum of n fair signs. A lower bound F
on the mean D of any graft follows by induction and linearity.

    F(1) = 0
    F(n) = min over a+b=n of F(a) + F(b) + W(n−gcd(a,b))

The function `sixteen` checks F(8)=15/2 and F(16)=275/16.
At n=4,8,16 every unequal split costs at least F(n)+1/2. At an
equal split of size s+s, call the coloring transversal if the top
consists of s red-blue cherries joined by a binary tree. Otherwise
some balanced node with counts (t,t), t≥2, has nonparallel children.
Indeed if every such node splits into balanced children, descending
gives the required cherries. The determinant there is a nonzero
multiple of t, and the gcd inequality has slack at least t−1 since
g₁g₂−g₁−g₂+t ≥ t−1. Total magnitude exceeds s and has the parity
of s² by counting pairs, so is at least s+2. By the same convexity
argument, split one magnitude m≥2 into one independent sign of
weight two and m−2 unit signs. Split the other coefficients into
units and keep s of the unit signs. The resulting mean absolute
field E|2+S_s|, for S_s a sum of s fair signs, exceeds W(s) by at
least 1/2 as checked in the code.

Thus mean D below F(n)+1/2 forces a perfect top (all leaves at
the same depth) at n=4,8,16. The root must be transversal.
Contracting its opposite-color cherries to single leaves gives
the same top for both children. Since F(2s)=2F(s)+W(s) here, each
child has mean excess below 1/2. Recurse down to two leaves.

Suppose the maximum for seven grafts were at most 122. The whole
mean excess budget is 122−7F(16)=27/16. Some graft forces a perfect
top. On this top `sixteen` enumerates every root coloring by joining
pairs of states. For two m-leaf children with red counts a,b the
new absolute coefficient is m|a−b|. Eight unit coefficients exactly
characterize a transversal, since only cherries can give units.
For every other nonconstant coloring the root mean plus both child
bounds is at least 305/16. Even one such graft would exceed the
budget, so all seven roots are transversal.

Their total root field H is a sum of seven absolute dot products
on eight cherry signs. Its mean is 7W(8)=245/16 > 15. Flipping
one cherry changes each even dot product by ±2. Taking absolute
values preserves its residue modulo four. Thus H changes by two
modulo four. Pairing signings by this flip, a maximum of at most
16 would force mean at most 15. Consequently H reaches at least 18.

Each child graft sees just one label from each cherry. Its score
depends only on flips above the cherries. The fourteen such scores
can therefore be optimized independently of H.
Their sum has mean at least 14F(8)=105 and is even, so it reaches
at least 106. Hence the full
maximum is at least 124, a contradiction. This finishes the grid bound.

## Verifying the seven-label formula of #545

The notation in §7 of #545 counts inversions. Ours counts signed
agreement, so B(7,k) here equals 21k minus twice the value there.
The formulas agree for every k, including the two exceptions.
The argument below uses parity masks and projected sum tests.

For any positive integer k write k = 12q + r with 0 ≤ r < 12. Then

    B(7,k) = 88q + b[r], except B(7,11) = 83 and B(7,16) = 118.

    r        0   1   2   3   4   5   6   7   8   9  10  11
    b[r]     0  11  16  25  32  41  46  55  60  69  76  85

The proof is a finite computation. Here is why the finite tests
exclude every better score, including at arbitrarily large k.

### Constructions and reduction to finitely many cases

The program checks blocks of lengths 1 through 12 on T. Concatenating
blocks adds at most their individual maxima. Thus q copies of the
twelve-block and the indicated remainder give the regular bound.
For 11 and 16 use the separate blocks on the 2 + 5 top
`((0,1),((2,3),(4,(5,6))))` in `seven` and `example112`.
These give the two exceptional improvements.

Every profile entry is odd since there are 21 pairs. To rule out any
improvement let h be the claimed bound minus two. On T we use the
regular bound throughout, even for 11 and 16. We show below why
only one period needs checking on T.

For other tops h is at most 22k/3 + 7/3, by the twelve table entries.
Their uniform lower bound 59k/8 exceeds this for k > 56. The program
checks through 56, dropping cases below the mean. It tests k=1
directly. At k=4, cap 30 leaves slack 16 above 4 × 236 in the sum
over all orders. Only the two shapes of minimum sum 236 are possible.
Their next profile sum is at least 248. At least three profiles must
be minimal and the fourth has sum at most 252. `four_grafts` tries
all unordered triples with repetition and intersects bit sets of
possible fourth profiles meeting each cap. All intersections are empty.

### Turning an order cap into a finite sum problem

Fix the top. Let w be the positive order weights used above, m the
least weighted profile sum and e(u) = w·u − m the excess cost of a
profile u. Call profiles of zero cost base profiles. A cap h on k
grafts requires the vector identity

    (k, h 1) = sum of k vectors (1, u) + (0, s),

where 1 is the constant one vector and s is coordinatewise nonnegative
and even. The first coordinate counts grafts. The total available
cost is H = h sum(w) − km. The grafts consume their excess costs and
the slack s consumes w·s.

**Parity of the slack.** Let r(u) have bits (uᵢ−1)/2 modulo two.
Choose a base profile v. Associate to u the mask r(u) XOR r(v).
For a multiset of grafts let x be the XOR of its masks. The bits of
s/2 modulo two must be

    x XOR ((k mod 2) r(v)) XOR ((((h−k)/2) mod 2) 1).

This follows by subtracting one from each profile entry before
dividing by two. Twice the resulting bit vector is the forced part f
of s. The rest of s consists of nonnegative multiples of four.

`cheapest` starts at mask zero with cost zero. It repeatedly appends
a mask, retaining the least total excess for each XOR up to the
largest budget under test. Equal masks need only their cheapest cost
here. This admits any number of grafts, so the resulting distance
d(x) is a lower bound for the required excess. If H−w·f < d(x),
discard that mask. Otherwise the remaining target is (k,h 1−f)
with remaining cost L = H−w·f.

**Removing the base profiles.** The function `projection` constructs
an additive map P from integer vectors to a product of cyclic groups.
It checks P(1,u)=0 for every base profile. This is the only property
of the chosen coefficients needed besides additivity. Each coordinate
is an integer dot product reduced modulo a power of two. The column
operations seek useful coefficients by eliminating entries of the
base evaluations. Combining tests or having different inputs with
the same image can only make exclusion more difficult.

The projected target must now be a sum of the following terms of
total cost exactly L.

* Each positive-cost graft contributes P(1,u) at cost e(u).
* Four slack units at order i contribute P(0,4eᵢ) at cost 4wᵢ,
  where eᵢ is the unit vector at i.

For T, increasing k by 12 and h by 88 leaves H unchanged because
88 × 144 = 12 × 1056. It adds 38 to (h−k)/2, preserving parity. The
program checks P(12,88 1)=0. The projected targets, costs and
mask distances therefore repeat exactly. In particular, we do not
need to assume that a putative better family contains a twelve-block.
This proves the reduction to k=1,…,12.

**Exact sum test.** For some large remaining targets the program
checks d(x)>0 and tries removing one positive-cost graft in every
possible way, updating the target, cost and XOR. At least one such
graft must occur. The residual cost must still cover the new distance.
Each removal lowers cost. Once L is at most 192 on T or 36 elsewhere,
we can forget the remaining XOR restriction and test just the
projected sum. Every relaxation retains any actual solution.

For a table limit U of 96 on T or 20 elsewhere, `smaller_sums`
builds all projected sums at every cost through U. It starts with the
empty sum and processes one term at a time in increasing total cost,
allowing repetition. For L ≤ U use direct membership. For U < L ≤ 2U,
any list of terms can be cut into two parts of cost at most U with
at most one middle term, by cutting where the running cost first
exceeds U. The suffix then costs less than U. The function `reachable`
tries both the two-part case and every necessary middle term using
complement lookups. If the middle cost c is at most 2U−L, it fits
in the cheaper part because c+(L−c)/2 ≤ U. Such cases are already
covered by the two-part test.

Each modular coordinate occupies its binary width plus one zero
guard bit. Adding two packed values and keeping only the data bits
reduces each coordinate separately. For subtraction the guard bits
are set first to prevent borrowing between coordinates. Thus set
membership uses exact group arithmetic. No projected target survives.
The program prints the number of distinct tests by top shape.

## Prior work and scope

The grid construction builds on
[#390](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/390)
and [#665](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/665).
The eight-label formula and profile approach in #1205 and the
sixteen-label arguments in #1206 and #1215 motivate this analysis.
In particular #1215 proves sharpness for 8 × 16 and 12 × 16.
Here we claim the two improved witnesses and the sharp 7 × 16
bound. We make no priority claim for the seven-label formula.
No optimality is asserted for the
8 × 13 grid or for arbitrary tree pairs. See also
[Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309)
for the extremal problem and its relation to switching.
