# A 160-leaf grid and a uniform crossing bound

This companion to the 104- and 112-leaf constructions gives two further results.

| Result | Scope | Independent replay |
|---|---|---|
| $\gamma(160)\ge6184$ | Exact minimum for one pair, sharp among complete $10\times16$ grids | `grid160.py` in Part I |
| $\limsup_{n\to\infty}(\tfrac12\binom n2-\gamma(n))/n\le2.007$ | All sufficiently large leaf counts | `bounds.py` in Part II |

The main `run.py` and `claim.json` still report the 112-leaf minimum of 2,987.
The two stand-alone programs below use only the Python standard library.
The written upper bound for complete grids and the asymptotic argument require
mathematical review. Each part can be checked separately.

Prepared with OpenAI Codex. [Desk entry 20949](https://lefttosolve.com/api/desk/board?problem=tanglegram-maximum-crossing-number&since=20948) points to the [original code and proofs](https://github.com/TanmayPatil-1/left-to-solve-biology/tree/27f425965ff1d281095ede1f5f2b9140b5ef8496/evidence/tanglegram-maximum-crossing-number/TanmayPatil-1-2).

## Part I. A sharp 160-leaf grid

How many crossings can two binary trees force after we choose the best
possible layout of each tree? For the
[Left to Solve problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number),
the explicit pair in `example` gives **γ(160) ≥ 6,184**. This improves
[Darby Bailey’s 160-leaf example](https://github.com/darbybailey/left-to-solve-biology/blob/981f0a6d1887cacadcfc5f6b5c7aaff451beeef8/evidence/tanglegram-maximum-crossing-number/darbybailey-3/README.md)
from 6,183 to 6,184.

We also prove that **6,184 is the maximum over all complete 10 × 16
grids**. The proof allows arbitrary binary top trees, grafts and
labelings. The unrestricted maximum may be larger. The main extra
difficulty compared with the 8 × 16 and 12 × 16 cases of
[#1215](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1215)
is that a near-optimal construction could afford two exceptional
grafts. We give a conditional average bound and rule out the last
equality case using single flips and the Fourier coefficients of an
eight-sign sum.

The proof in Part II for all sufficiently large leaf counts
bounds the worst-case shortfall from half of all leaf pairs
by $2.007n+O(n^{7/8}\log n)$. That construction does not require
a complete grid and is independent of the finite witness.

### 1. Checking the example

Save the code at the end of Part I as `grid160.py` and run
`python3 -I grid160.py` under Python 3.12. Only the standard library is
used. All counts, bounds and comparison tests are exact integers or
fractions. There is no numerical error. The first output line contains
both Newick trees, the matching, two attaining orders and their
crossing count. The final line is the interval. The proof of grid
optimality is separate from the computation of the witness minimum.

Each cell (i,j) has label 16i+j on both sides, with indices starting at
zero. The left top tree orders rows, and in each row a graft orders the
columns. On the right, interchange the roles of rows and columns. In
a postfix tree string, a hexadecimal digit pushes a leaf and a dot
joins the two latest trees. Each of the two choices of graft families
may contain repetitions.

For two rows and two columns exactly one opposite-corner pair crosses.
Within a single column, fix the row top order. A split U | V in its
graft has x pairs with the V label earlier in this order. Its best
orientation costs min(x, |U| |V| − x) crossings. All these choices are
independent since every pair belongs to just one split, its lowest
common ancestor. The same reasoning works in the rows, using a disjoint
set of choices.

Call the sum of abs(|U| |V| − 2x) over a graft's splits its score. For
a given common top and k grafts on p labels, maximize their total score
over top orders. The function `axis` checks all 2^(p−2) orientations
up to reversal, which preserves every score. It recovers optimizing
orders, and `grid` counts inversions on the two full leaf lists as a
separate attainment check.

| Source of crossings | Calculation | Minimum |
| --- | ---: | ---: |
| Opposite corners | 45 × 120 | 5,400 |
| Within columns | (16 × 45 − 174)/2 | 273 |
| Within rows | (10 × 120 − 178)/2 | 511 |
| Total | (12,720 − 174 − 178)/2 | **6,184** |

Following #1215, write B(p,k) for the **least** possible maximum
score over all choices of a p-label top and k grafts. The two axes
are independent. The rest of the proof shows B(10,16) ≥ 174 and
B(16,10) ≥ 178. The example attains both simultaneously.

### 2. The ten-label axis

Give each internal node of the top an independent uniform sign for
keeping or reversing its two children. Color the labels at a graft
split red and blue by child. If a top node has child color counts
(a,b) and (c,d), its sign has coefficient ad−bc in the imbalance of
the split. This counts the signed pairs whose lowest common ancestor
is that node. The split score is the absolute value of this signed
sum. The function `field` convolves the independent signs exactly.

For uniform signs, restricting a top tree to a subset and suppressing
unary nodes leaves independent signs at the remaining branching
vertices. Hence the minimum expected graft score on a fixed top has a
simple recurrence. Try each nonconstant root coloring, add its mean
absolute imbalance to the minima on the two induced tops, then take
the least result. A leaf costs zero. Independence of the two induced
orders is unnecessary because expectations add.

The code `shapes` generates all unordered top shapes by joining smaller
shapes. In `parts`, each coloring records both color sizes, both induced
shapes and the list of nonzero absolute coefficients. The last field
is reserved for fixed signs in Section 4. Joining records combines
the shapes of each color, suppresses empty branches and appends the
determinant magnitude when nonzero. This includes every coloring by
induction. The recurrence in `lower` therefore covers all grafts.
It is the induced-shape method of
[#1205](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1205).

Of 98 shapes, 97 have mean at least 87/8 per graft. The remaining
top `01.234...56.789....` has uniform minimum 171/16. For this top
we use the weights of **sturdy4days** in
[#545, §7](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/545).
Fix the first postorder sign by reversal, then index the remaining
signs by bits 0 through 7 in postorder. Use weight 6 if bits 2 and 6
differ. Otherwise use 11 if bits 1 and 5 agree, and 1 if they differ.
The weights sum to 1,536.

For these dependent signs `ten` works on actual subsets of labels.
For every unordered bipartition it builds the signed determinant sum
on every word and takes the weighted sum of its absolute values.
Adding the two child minima and minimizing gives a weighted minimum
of 16,576, hence mean 259/24. Thus on every top, 16 grafts have a
maximum strictly above 172. Its parity is that of 16 × 45, giving
at least 174.

### 3. A forced top and a switching bound

We recall the arguments of
[#128](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/128),
[#129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129),
[#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130),
[#1206](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1206),
#1215 and [#1275](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1275).
Write w(s) for the mean absolute sum of s independent fair signs.

At a split of sizes a and b the absolute coefficients sum to at least
a+b−gcd(a,b). Indeed, let g₁,g₂ be the two child color-count gcds and
g the parent gcd, on the induced top. The determinant magnitude is at
least g₁+g₂−g. Parallel vectors give equality at zero. Otherwise the
magnitude is at least g₁g₂ ≥ g₁+g₂−g. Sum over the induced tree. By
convexity, replacing a coefficient of magnitude k by k independent
unit signs cannot increase the expected absolute sum. The new sum
has mean zero and lies between −k and k before addition to the other
terms. Discarding independent terms cannot increase the mean either.

Consequently a uniform lower bound for the mean score of one graft is

    F(1) = 0
    F(n) = min over a+b=n of F(a)+F(b)+w(n−gcd(a,b)).

The code verifies F(8)=15/2 and F(16)=275/16. For n=4,8,16 the
minimum is attained at an equal split s+s, and every unequal split
costs at least 1/2 more.

Call a root split transversal if the top consists of s sibling leaf
pairs (cherries), each with one leaf of each color. At an equal split
failing this condition some balanced node with counts (t,t), t≥2,
has nonparallel children. Otherwise descent from the balanced root
would give the required cherries. At that node the determinant is a
nonzero multiple of t. The gcd estimate has slack at least t−1,
since g₁g₂−g₁−g₂+t ≥ t−1. The total magnitude exceeds s and has the
parity of s², hence is at least s+2. Keep a coefficient of magnitude
two by splitting one large coefficient, split the rest into units,
and retain s units. The resulting mean of abs(2+S_s), with S_s a sum
of s signs, exceeds w(s) by at least 1/2 for s=2,4,8, as checked.

It follows recursively that mean below F(n)+1/2 forces a perfect
top at these three sizes. The root must be transversal. Its children
see the same contracted top, and each child has mean less than 1/2
above its own lower bound. At size two the top is already perfect.

Suppose for contradiction that ten grafts on 16 labels have maximum
at most **176**. This is the only cap to exclude by parity. At least
one graft has mean below F(16)+1/2, so the top is perfect.

Let x be the eight cherry signs. At each transversal root the
imbalance is a dot product with a sign vector of length eight.
The two child scores depend solely on the other top signs. Write
H(x) for the sum of absolute root imbalances of all transversal
grafts. For q such grafts the following lower bounds hold.

| q | 8 | 9 | 10 |
| --- | ---: | ---: | ---: |
| Maximum of H is at least | 20 | 24 | 26 |

For q=8 use the argument from #1215. The mean is 8w(8)=35/2.
The coefficient on a pair of coordinates in the expansion of
abs(Σ xᵢ) as a sum of sign products is 80/256=5/16. If two rows of
the 8 × 8 sign matrix have nonzero inner product, conditioning on the
better product of their two signs increases the mean by at least
2 × 5/16. The maximum is even and exceeds 18. Otherwise after column
sign changes the first row is positive and all others have four
negatives. Each switched total is divisible by four, since the
initial number of negatives is even and every row or column flip
preserves that parity. Again the maximum is at least 20.

For q=9,10 the function `board` excludes caps 22 and 24 respectively.
It extends the prefix test in #1215. Normalize the first row positive
by column flips. Negate each further row if needed to have at most
q/2 negatives. For any two rows, averaging over the other six signs
bounds their Hamming distance, by trying both relative signs. In
particular equal rows are impossible. Among the normalized boards
obtained by permutations of the remaining rows and all columns take
the lexicographically least list of (weight, negative mask) row keys.
Its keys strictly increase. Within every class of identical previous
column prefixes, the next row's negative bits occupy the least
significant available positions. Swapping two such columns would
otherwise decrease that key and preserve the previous ones.

For d fixed row signs and t signed negatives in one column, its
mean absolute sum over the remaining signs is

    Σ_j C(8−d,j) abs(8−2(t+j)) / 2^(8−d).

The code discards a prefix if this sum over columns exceeds the cap
for any choice of signs on the first d rows, up to global negation.
All remaining signs have unbiased marginals. The surviving prefix
counts in increasing depth are

    q=9    1  4  13  26   36   56  0  0
    q=10   1  4  17  75  102  173  0  0.

No board survives. The order-ten bound is attained by the masks in
`example`.

### 4. Controlling nontransversal grafts

Call every other graft exceptional, including any unequal root split.
For each exceptional root coloring we compute two bounds on its entire
score on the perfect top.

* U is the ordinary uniform lower bound from Section 2.
* V is a bound for the conditional mean **for every fixed x**, averaging
  only the signs above the cherries.

Mark the eight original cherry vertices as fixed, carrying the mark
through restrictions only if both leaves survive. A newly exposed
cherry does not acquire a mark. At any split, h nonzero fixed
coefficients contribute a shift that is a sum of h signs, since their
magnitudes are one. Its absolute value is at least h mod 2. The
remaining field is symmetric, so its expected absolute value after
adding a shift is even and convex in the shift. Use h mod 2 as a
lower bound on the absolute shift regardless of x. Minimize the
resulting child costs recursively as in Section 2. This can relax
dependencies between choices and thus remains a lower bound. For U
simply include h further independent unit coefficients.

The function `sixteen` checks all 228 distinct exceptional records
after combining equivalent records. It gives

    U ≥ 305/16,             V ≥ 18,
    V = 18   implies        U ≥ 77/4.

When V=18 and U=77/4, the root sizes are 4 and 12. The root field
uses four cherry coefficients of magnitude one and four independent
upper coefficients of magnitude two.

Three or more exceptions would make the mean at least
7 × 275/16 + 3 × 305/16 > 176. We treat the remaining cases separately.

**No exceptions.** The ten roots reach 26. Their twenty child grafts
on the contracted perfect top can be optimized independently of x.
They have maximum at least 152 by the eight-label formula of #545
or #1205. Here is a direct check. If the maximum were at most 150,
the mean bound 20 F(8)=150 would force constant total and equality in
every mean. Each child root would be transversal. Its four cherry
signs are independent of all descendant scores, so the sum of twenty
absolute dot products on four signs would be constant. This requires
the number of vectors to be a multiple of eight, as shown in Section 5.
Thus the even total reaches 152 and the full score reaches 178.

**One exception.** Choose x attaining at least 24 on the other nine
roots. The conditional mean of the full score is then at least
24 + 9 × 15 + 18 = 177, a contradiction.

**Two exceptions.** Choose x attaining at least 20 on the eight
transversal roots. The conditional mean is at least
20 + 8 × 15 + 2 × 18 = 176. Both V bounds must equal 18. The
unconditional mean is now at least 8 × 275/16 + 2 × 77/4 = 176.
Equality is necessary throughout. In particular the total score is
constant on **every** top layout and both exceptional roots have
the special fields described above.

### 5. Why the last equality case is impossible

Fix x and average over the upper signs. The transversal child
contribution is independent of x. Choose one exceptional graft
and any of the four cherry coordinates involved at its root.
Toggling this coordinate changes its conditional mean by **strictly
less than two**. Indeed the two leaves of the cherry are separated
at the root, so this sign affects no other split in that graft.
Each absolute root field changes by at most two. Giving all four
upper terms positive signs or all four negative signs produces
opposite changes of size two, since their combined magnitude eight
dominates the four cherry terms. Both events have positive probability.
In the other exceptional graft this flip changes just one split by
at most two, since the two leaves have a unique lowest common ancestor.

Thus the two exceptions' combined conditional mean changes by less
than four. But H changes by a multiple of four. Each of the eight
even dot products changes by ±2, and replacing an even number by
its absolute value preserves its residue modulo four. Since the total
was constant, H is invariant under each of the four chosen flips
for every x.

For completeness, products of distinct signs form an orthogonal
basis of functions on the sign cube. For abs(Σ xᵢ) on eight signs
the sums against a product of any 2, 4, 6 or 8 signs are respectively
80, −16, 16 and −80 before division by 256, checked by `walsh`.
On four signs the sums at degrees 2 and 4 are 8 and −8. A column c
in a dot product multiplies the coefficient on a subset by the
product of its entries on that subset.

Choose the four invariant coordinates and a fifth coordinate j.
Negate each of the eight columns if necessary to make its entry at
j positive. Every nonempty even product on the four coordinates has
sum zero across columns, by invariance and the nonzero coefficients.
For an odd product include j to get the same conclusion. Hence every
nonconstant sign product on the four coordinates has zero sum.
Expanding the indicator of any pattern as a product of four factors
(1 ± xᵢ)/2 shows each of the 16 patterns occurs equally often.
Eight columns cannot do so. This excludes two exceptions and finishes
the proof. The four-sign statement used in Section 4 follows in the
same way, fixing one coordinate and using all eight patterns on the
remaining three.

### Independent check on the printed trees

A separate calculation used only the two Newick strings and the
matching. Give each leaf pair a signed entry at the two lowest common
ancestors according to whether the printed orders agree. Summing at
each entry leaves 656 nonzero entries. The bipartite support graph
has six nontrivial components. Enumerating the signs on the smaller
side of each component and optimizing the other signs independently
gives maxima 80, 40, 32, 26, 30 and 144. These sum to 352, giving
the same minimum (12,720 − 352)/2 = 6,184.

### Credit and scope

The signed crossing formulation is from
[Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309).
See also [#390](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/390)
and [#665](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/665)
on grids. The witness replay adapts the 112-leaf calculation in this pull request. We searched for grafts
and sign boards using C++ and checked the construction in Python.
The 160-leaf minimum requires only the witness computation. The exclusion
of better complete grids uses the written proof as well as the
finite checks, and needs human review.

### Stand-alone finite replay

```python
"""A sharp 10 by 16 tanglegram grid. Use python3 -I grid160.py."""

import json
from collections import Counter
from fractions import Fraction
from functools import cache
from math import comb, gcd


def check(value):
    if not value:
        raise ArithmeticError("certificate check failed")


def leaves(t):
    if isinstance(t, int):
        return (t,)
    return leaves(t[0]) + leaves(t[1])


def parse(word, n):
    stack = []
    for c in word:
        if c == ".":
            b, a = stack.pop(), stack.pop()
            stack.append((a, b))
        else:
            stack.append(int(c, 16))
    check(len(stack) == 1 and sorted(leaves(stack[0])) == list(range(n)))
    return stack[0]


def replace(t, images):
    if isinstance(t, int):
        return images[t]
    return (replace(t[0], images), replace(t[1], images))


def newick(t):
    if isinstance(t, int):
        return str(t)
    return "(" + newick(t[0]) + "," + newick(t[1]) + ")"


def layouts(t, fixed=False):
    # The first child varies fastest, then the second, then this node's flip.
    if isinstance(t, int):
        yield (t,)
        return
    left, right = [tuple(layouts(child)) for child in t]
    for flip in range(1 if fixed else 2):
        for b in right:
            for a in left:
                yield b + a if flip else a + b


def splits(t):
    if not isinstance(t, int):
        yield from splits(t[0])
        yield from splits(t[1])
        yield leaves(t[0]), leaves(t[1])


def reversed_pairs(rank, a, b):
    return sum(rank[x] > rank[y] for x in a for y in b)


def orient(t, rank):
    if isinstance(t, int):
        return (t,)
    a, b = (orient(child, rank) for child in t)
    return b + a if 2 * reversed_pairs(rank, a, b) > len(a) * len(b) else a + b


def inversions(a, b):
    check(len(a) == len(set(a)) == len(b) and set(a) == set(b))
    rank = {x: i for i, x in enumerate(b)}
    return sum(rank[x] > rank[y] for i, x in enumerate(a) for y in a[i + 1:])


def axis(top, grafts):
    n = len(leaves(top))
    for t in [top, *grafts]:
        check(sorted(leaves(t)) == list(range(n)))
    cuts = [cut for t in grafts for cut in splits(t)]
    best = -1
    for count, order in enumerate(layouts(top, fixed=True), 1):
        rank = {x: i for i, x in enumerate(order)}
        total = sum(abs(len(a) * len(b) - 2 * reversed_pairs(rank, a, b))
                    for a, b in cuts)
        if total > best:
            best, opt, opt_rank = total, order, rank
    check(count == 2 ** (n - 2))
    orders = [orient(t, opt_rank) for t in grafts]
    cost = sum(inversions(opt, g) for g in orders)
    check(2 * cost + best == len(grafts) * comb(n, 2))
    return best, cost, opt, orders


def grid(row_top, col_top, row_grafts, col_grafts, expected):
    p, k = len(row_grafts), len(col_grafts)
    check(len(leaves(row_top)) == p and len(leaves(col_top)) == k)
    a, same_col, rows, col_orders = axis(row_top, col_grafts)
    b, same_row, cols, row_orders = axis(col_top, row_grafts)
    rect = comb(p, 2) * comb(k, 2)
    value = rect + same_col + same_row
    check((a, b, value) == expected)
    check(2 * value + a + b == comb(p*k, 2))
    row_ids = [[i*k + j for j in range(k)] for i in range(p)]
    col_ids = list(zip(*row_ids))
    left = replace(row_top, [replace(t, v) for t, v in zip(row_grafts, row_ids)])
    right = replace(col_top, [replace(t, v) for t, v in zip(col_grafts, col_ids)])
    ids = list(range(p*k))
    check(sorted(leaves(left)) == sorted(leaves(right)) == ids)
    x = [i*k + j for i in rows for j in row_orders[i]]
    y = [i*k + j for j in cols for i in col_orders[j]]
    check(inversions(x, y) == value)
    print(json.dumps(dict(n=p*k, L=newick(left)+";", R=newick(right)+";",
                          matching=[[u, u] for u in ids], left_order=x, right_order=y,
                          rectangles=rect, same_column=same_col, same_row=same_row,
                          worst_agreements=[a, b], minimum=value)))
    return value


def trees(n, words):
    return [parse(word, n) for word in words.split()]


TOP8 = parse("01.23..45.67...", 8)


def example():
    top10 = parse("01.23..45.67.89....", 10)
    cols = trees(10, """
        952..70..81.643.... 93.740...81.5.62... 93.61.4..82.70.5... 953..60..842..71...
        90.4.63..82.5.71... 93.70.5..81.62.4... 92.741...853..60... 92.641...83.750....
        943..71..80.652.... 91.653...80.742.... 951..73..842..60... 940..62..851..73...
        950..62..83.71.4... 952..61..80.743.... 940..72..81.653.... 951..72..80.643....
    """)
    # A constant-score block of eight, twice, then four more.
    block = trees(8, """
        70.42..61.53... 71.53..60.42... 73.40..62.51... 71.52..63.40...
        72.50..63.41... 70.53..61.42... 73.41..62.50... 71.42..63.50...
    """)
    halves = block*2 + trees(8, """
        71.53..62.40... 70.42..61.53... 72.51..63.40... 70.43..62.51...
    """)
    top16 = replace(TOP8, [(2*j, 2*j+1) for j in range(8)])
    masks = [66, 7, 36, 114, 105, 117, 59, 8, 17, 94]
    roots = max(sum(abs(8 - 2*(x ^ m).bit_count()) for m in masks) for x in range(256))
    check(roots == 26 and axis(TOP8, halves)[0] == 152)
    rows = []
    for i, m in enumerate(masks):
        first = [2*j + ((m >> j) & 1) for j in range(8)]
        rows.append((replace(halves[2*i], first),
                     replace(halves[2*i+1], [x ^ 1 for x in first])))
    return grid(top10, top16, rows, cols, (174, 178, 6184))


# Uniform and conditional lower bounds. Shapes have 0 = empty, 1 = leaf.
# Each internal triple (f, l, r) remembers whether its sign is held fixed.
def join(x, y, fixed=False):
    if not x or not y:
        return x or y
    if str(x) > str(y):
        x, y = y, x
    return (fixed, x, y)


@cache
def shapes(n):
    if n == 1:
        return (1,)
    return tuple(sorted({join(x, y) for a in range(1, n//2+1)
                         for x in shapes(a) for y in shapes(n-a)}, key=str))


@cache
def parts(t):
    # Color sizes, induced shapes, free magnitudes, count of fixed units.
    if t == 1:
        return {(1, 0, 1, 0, (), 0), (0, 1, 0, 1, (), 0)}
    out = set()
    fixed, l, r = t
    for a, b, x, y, u, h in parts(l):
        for c, d, s, z, v, k in parts(r):
            e = abs(a*d-b*c)
            if fixed:
                check(l == r == 1 and e <= 1)
            coeff = tuple(sorted(u + v + ((e,) if e and not fixed else ())))
            out.add((a+c, b+d, join(x, s, fixed), join(y, z, fixed),
                     coeff, h+k+int(fixed)*e))
    return out


@cache
def field(coeff, bias=0):
    count = Counter({bias: 1})
    for c in coeff:
        nxt = Counter()
        for a, k in count.items():
            nxt[a+c] += k
            nxt[a-c] += k
        count = nxt
    return Fraction(sum(abs(a)*k for a, k in count.items()), 1 << len(coeff))


def value(record, conditional):
    a, b, x, y, coeff, h = record
    root = (field(coeff, h % 2) if conditional else
            field(tuple(sorted(coeff + (1,)*h))))
    return lower(x, conditional) + lower(y, conditional) + root


@cache
def lower(t, conditional=False):
    if t == 1:
        return 0
    return min(value(p, conditional) for p in parts(t) if p[0] and p[1])


def ten():
    means = sorted((lower(t), str(t)) for t in shapes(10))
    top = parse("01.234...56.789....", 10)

    def shape(t):
        return 1 if isinstance(t, int) else join(*map(shape, t))

    check(len(means) == 98 and means[0] == (Fraction(171, 16), str(shape(top))))
    check(means[1][0] == Fraction(87, 8))

    # Weighted bound on the exceptional top from PR 545, section 7.
    # Fix the first split in postorder. Remaining signs are bits 0..7.
    def weight(i):
        if ((i >> 2) ^ (i >> 6)) & 1:
            return 6
        return 1 if ((i >> 1) ^ (i >> 5)) & 1 else 11

    w = [weight(i) for i in range(256)]
    check(sum(w) == 1536)
    masks = [(sum(1 << i for i in x), sum(1 << i for i in y))
             for x, y in splits(top)]
    check(len(masks) == 9)

    def root_score(a, b):
        coeff = [((x & a).bit_count()*(y & b).bit_count()
                  - (x & b).bit_count()*(y & a).bit_count()) for x, y in masks]
        z = [sum(coeff)]
        for c in coeff[1:]:
            z += [s-2*c for s in z]
        return sum(t*abs(v) for t, v in zip(w, z))

    dp = [0]*1024
    for s in range(1, 1024):
        if s.bit_count() == 1:
            continue
        a = (s-1) & s
        best = 46*sum(w)
        while a > (s ^ a):
            b = s ^ a
            best = min(best, dp[a] + dp[b] + root_score(a, b))
            a = (a-1) & s
        dp[s] = best
    check(dp[-1] == 16576 and 16*dp[-1] > 172*sum(w))
    print("10-label shapes, first two means, weighted exceptional bound",
          len(means), means[0][0], means[1][0], Fraction(dp[-1], sum(w)))


def walsh(m):
    # The even nonconstant characters have nonzero coefficients.
    sums = []
    for k in range(2, m+1, 2):
        sums.append(sum((-1)**((x & ((1 << k)-1)).bit_count()) * abs(m - 2*x.bit_count())
                        for x in range(1 << m)))
    check(all(sums))
    return sums


def board(q, cap):
    # No 8 x q board at or below cap. Store minus signs in a row mask.
    full = (1 << q) - 1
    tally = [0]*9

    # W[d][t] / 2^(8-d) is the conditional mean of one column absolute sum
    # when the first d signed entries have exactly t minuses.
    W = [[sum(comb(8-d, j)*abs(8-2*(t+j)) for j in range(9-d))
          for t in range(d+1)] for d in range(9)]
    good = {a for a in range(q+1)
            if max(a*W[2][1]+(q-a)*W[2][0], a*W[2][0]+(q-a)*W[2][1])
            <= (cap << 6)}
    check(0 not in good)

    def dfs(rows, classes, patterns):
        d = len(rows)
        tally[d] += 1
        check(d < 8)
        trial = [0]
        for part in classes:
            prefixes = [0]
            rest = part
            while rest:
                rest &= rest-1
                prefixes.append(part ^ rest)
            trial = [u | v for u in trial for v in prefixes
                     if (u | v).bit_count() <= q//2]
        old = (rows[-1].bit_count(), rows[-1])
        for u in trial:
            if (u.bit_count(), u) <= old:
                continue
            if any((u ^ v).bit_count() not in good for v in rows):
                continue
            kept = []
            for v in patterns:
                for mask in (u, u ^ full):
                    z = tuple(a + ((mask >> j) & 1) for j, a in enumerate(v))
                    if sum(W[d+1][t] for t in z) > cap << (7-d):
                        break
                    kept.append(z)
                else:
                    continue
                break
            else:
                groups = [a for p in classes for a in (p & u, p & ~u) if a]
                dfs(rows + [u], groups, kept)

    dfs([0], [full], [(0,)*q])
    print("Excluded 8 by", q, "at", cap, "prefix counts", tally[1:])


def sixteen():
    def mean(n, offset=0):
        return field((1,)*n, offset)

    F = [0, 0]
    for n in range(2, 17):
        costs = [F[a] + F[n-a] + mean(n - gcd(n, a)) for a in range(1, n//2+1)]
        F.append(min(costs))
        if n in (4, 8, 16):
            check(min(costs[:-1]) >= F[n] + Fraction(1, 2))
            check(mean(n//2, 2) >= mean(n//2) + Fraction(1, 2))
    check((F[8], F[16]) == (Fraction(15, 2), Fraction(275, 16)))
    check(10*(F[16]+Fraction(1, 2)) > 176)
    t = 1
    for i in range(4):
        t = join(t, t, fixed=(i == 0))
    bad = [p for p in parts(t) if p[0] and p[1] and p[-1] != 8]
    check(min(value(p, False) for p in bad) == Fraction(305, 16))
    check(min(value(p, True) for p in bad) == 18)
    cheap = [p for p in bad if value(p, True) == 18]
    check(min(value(p, False) for p in cheap) == Fraction(77, 4))
    for p in cheap:
        if value(p, False) == Fraction(77, 4):
            check(sorted(p[:2]) == [4, 12] and p[4:] == ((2,)*4, 4))
    check(7*F[16] + 3*Fraction(305, 16) > 176)
    check(8*F[16] + 2*Fraction(77, 4) == 176)
    print("Nontransversal records, conditional minimum, cheap records",
          len(bad), 18, len(cheap))
    print("Walsh sums", walsh(4), walsh(8))
    board(9, 22)
    board(10, 24)


if __name__ == "__main__":
    answer = example()
    ten()
    sixteen()
    print(json.dumps({"interval": [str(answer), str(answer)]}))
```

## Part II. A uniform bound on the crossing deficit

Write $\gamma(n)$ for the largest minimum crossing count among all binary
tanglegrams with $n$ matched leaves. For each of the $\binom{n}{2}$
pairs of matches, reversing one entire tree toggles whether they cross.
Consequently the best layout has at most half the pairs crossing.
The following construction gets within a linear error of that ceiling.
For all sufficiently large integers $n$ we obtain
$$
 D(n)=\tfrac12\binom n2-\gamma(n)\le 2.007n+O(n^{7/8}\log n).
$$
This gives $\limsup_{n\to\infty}D(n)/n\le2.007$. It improves the
uniform coefficient $C+0.604235\approx2.01658$
from [woud420-14](https://github.com/woud420/left-to-solve-biology/blob/7ffc794abd7de0a1d4b7e815b69508331425dec0/evidence/tanglegram-maximum-crossing-number/woud420-14/README.md). Here $C$ is half the sum of $w(2^j)/2^j$ for $j\ge 0$, with $w$ defined below.
The argument combines the square array and digital
bundles of [#301](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/301)
and [#294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294),
the joint optimization of attachments and group corrections used
in woud420-14, and the cell rounding of
[#291](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291).
We use three equal classes with two kinds of triple. At a pile split
we sometimes move up to three leaves in total, some in each direction.
This gives signed combinations of ranks as extra choices. We integrate
the resulting piecewise linear scores exactly. The accompanying
integer and rational calculation checks the numerical inequalities,
while the asymptotic argument requires mathematical review.

For fixed reference orders write $H_{uv}$ for the determinant of the
two-by-two table counting matches between children of splits $u,v$.
Each leaf pair contributes its signed comparison precisely at its two
lowest common ancestors. Thus the best agreement (noncrossings minus
crossings) is $B(H)=\max_{x,y} x^THy$ over signs at the splits. The
deficit of this tanglegram equals $B(H)/2$. We bound the score for
separate blocks and add the bounds.

### Array and trees

The same three classes of labels on each side will control both the cost of rounding the group sizes and the crossings within small triples.

Let $a$ be the largest number of the form $3\cdot2^d$ at most $n^{1/4}$.
Give each side a top tree on $a$ groups with three equal classes in
the shape $((X,Y),Z)$. Each class is a perfect tree on $a/3$ groups.
Distinguish one group A in class X.
Write $n=aT+t$ with $a\le t<2a$. Let $L$ be the least integer congruent
to $T$ modulo $a$ with $L\ge 2\sqrt{tn/a^2}$, and set $q=(T-L)/a$.
Let $r$ be the floor of the smaller root of $X(L-X)=qt$ and $s=L-r$.
For large $n$, $q\sim n/a^2$, $L^2\ge 4qt$, and
$$
 L,r,s=\Theta(\sqrt{aq}),\qquad |rs-qt|\le L.
$$
Indeed $L<2\sqrt{tn/a^2}+a$, the smaller root is at least $qt/L$,
and rounding costs at most $L$ by the derivative bound. Prescribe
$$
 N_{ij}=q+r[i=A]+s[j=A]+t[i=j=A].
$$
The total is $n$. All two-by-two minors vanish except those using
both exceptional indices, which have magnitude $|qt-rs|$. Aggregating
rows and columns into top splits adds their constituent minors, and
each minor appears at one pair of splits. This costs at most
$(a-1)^2L=O(n^{7/8})$.

In left group $i$ we need $Q=q+r[i=A]$ copies of every opposite
group label, plus $S=s+t[i=A]$ extra copies of $A$. On the right
interchange $r,s$. In each group use a balanced binary tree on $S$
piles, splitting lists by halves with rounding. Pile $l$ has one
extra $A$ leaf and
$$
 k=\lfloor lQ/S\rfloor-\lfloor (l-1)Q/S\rfloor
$$
bundles with one leaf for every label. Thus $k=\Theta(n^{1/8})$.
Each bundle has a binary bottom tree specified below, subject to a
possible deletion of up to two labels. All splits between the top and bottom trees
are called middle splits.

At a split above piles with child counts $(Q_i,S_i)$ of bundles and
extras ($i=0,1$), the sum of absolute determinants against all
opposite top splits is $(a-1)|Q_0S_1-Q_1S_0|$. Only ancestors of $A$
matter, and their other children partition the other labels. The floor
rule makes $|Q_i-S_iQ/S|\le 1$, so the charge is at most
$a(S_0+S_1)$. Summing levels and groups gives $O(n^{7/8}\log n)$
per direction.

### Moving up to three leaves in a pile

Fix an order y of the opposite top labels. For count vectors b,c
the signed comparison between them, ignoring pairs of equal labels,
is the alternating bilinear form
$$
 K(b,c)=\sum_{i\text{ before }j}(b_i c_j-b_j c_i).
$$
This is exactly the signed sum over the opposite top splits. Write
$z(b)=3K(b,\mathbf 1)/a$. On the unit vector $e_i$ this gives the
scaled rank $3(a+1-2\operatorname{position}(i))/a$, positions starting
at one. Each middle split costs at most $|K|$ of its child vectors.

Put $u=z(e_A)$. A pile of $k$ bundles has total vector
$k\mathbf 1+e_A$. For a modified pile choose a vector W and a
fraction p. Split the pile into two parts of vectors
$$
 k_1\mathbf 1+W,\qquad k_2\mathbf 1+e_A-W,\qquad
 k_1=\lfloor pk\rfloor,\quad k_2=k-k_1.
$$
Here W is a signed sum of up to three distinct unit vectors, none at A.
A positive term moves a label from the second part into the first.
A negative term moves a label the other way. Keep the extra A in the
second part. Give each part a balanced tree on its bundle positions
with one position modified. In that position delete any labels with
negative coefficients in the part's modification from the bundle.
Then attach each positive extra as a separate
singleton above that bundle, one at a time. These attachments count
as middle splits. The bottom tree left in the position contains no
label twice. Both $k_1,k_2$ tend to infinity. For an ordinary pile
just use one part with k positions and modification $e_A$.

At the pile root the cost in a modified pile is
$(ak/3)|v-pu|+O(a)$ where $v=z(W)$, by bilinearity and rounding.
Inside the first part only ancestors of the modified position and the
singleton attachments can contribute to the middle score. The sibling
subtrees at those ancestors contain $k_1-1$ full bundles in all, so
the cost is $(a/3)(k_1-1)|v|+O(a)$. The second part works the same
way. Thus the middle splits of a pile cost at most
$$
 \frac{ak}3 g_p(u,v)+O(a),\qquad
 g_p(u,v)=|v-pu|+p|v|+(1-p)|u-v|.
$$
Use $|u|$ in place of g for ordinary piles.

Inside class X let $R_i$ be the labels that first differ from A at
bit i, for $1\le i\le6$. Use the following distribution. Each signed
index $\pm i$ adds $\pm e_B$ to W for a label B sampled uniformly in
$R_i$. The samples are independent. The last column is measured in parts per thousand.

| Signed indices | $100p$ | Piles per thousand |
|---|---:|---:|
| +4 | 80 | 93 |
| +5 | 88 | 123 |
| −1,+4 | 46 | 55 |
| −1,+5 | 46 | 48 |
| −1,+6 | 47 | 49 |
| −2,+5 | 29 | 72 |
| −2,+6 | 28 | 42 |
| −3,+6 | 27 | 109 |
| +1,−2,+3 | 57 | 33 |
| +1,−2,+4 | 59 | 40 |
| +1,−2,+6 | 60 | 35 |
| +1,−3,+5 | 56 | 67 |
| +2,−3,+4 | 71 | 42 |
| +2,−3,+5 | 71 | 24 |
| +2,−4,+6 | 72 | 63 |
| +3,−4,+6 | 76 | 42 |
| +3,−5,+6 | 73 | 33 |
| +4,−5,+6 | 83 | 30 |

Apply this distribution to all $(a-1)s$ piles outside the distinguished
left group (on the right replace s by r). For these piles
$k=q/s+O(1)$. To limit the number of choices, take one representative
in each subtree at depth $\lfloor d/2\rfloor$ in class X, for
$d=\log_2(a/3)$. Replace each sampled label by its representative.
For large a this preserves the sets $R_i$ and changes any rank by
$O(a^{-1/2})$ since each subtree is contiguous. The function g is
uniformly Lipschitz in v, so the total error is $O(n/\sqrt a)$.
Round the target frequencies of the $O(a^{3/2})$ individual
type and label choices to integers within one with the prescribed
total. All g are bounded by an absolute constant. Replacing k by
$q/s$ and rounding the frequencies costs $O(a^2s+a^3q/s)=O(n^{7/8})$
in total, uniformly over y. Use ordinary piles in the distinguished
group, costing $O(aq)=O(n^{3/4})$ for their middle splits. Thus
the total pile score is at most $n\,\mathbb E g/3+O(n^{7/8})$
per direction, with expectation under the displayed distribution.

### Triples and the joint estimate

Temporarily restore all deleted labels to their original bundles,
keeping attachments outside. Each full bundle has a perfect tree on
$a/3$ positions, each position holding a triple with one label from
each of X,Y,Z. Assign 81.8 percent of the triples the shape $((X,Z),Y)$
and the rest $((Y,Z),X)$, rounding the total once. We estimate the
score of these triple interiors jointly with the piles because the
opposite top order y is the same.

By reversal assume class Z comes last. Write $s'=2$ when X is first
and $s'=0$ when X is second. Then $u\in[s'-1,s'+1]$. For $s'=2$
the first triple shape costs one in optimized signed agreement and
the second costs three, since the first shape's paired labels straddle
the remaining label. For $s'=0$ these costs swap. The mean per triple before rounding
is $b_2=1.364$ or $b_0=2.636$. There are at most $n/3$ triples.

We claim, uniformly in y,
$$
 b_{s'}+\mathbb E g\le 7267/2000.                         \tag{1}
$$
Here are details reducing the check to elementary rational arithmetic.
Divide $[s'-1,s'+1]$ into 64 equal bins, numbered $t=0,\ldots,63$.
For large a no actual u is at a bin endpoint. In bin t, the scaled
ranks for labels of $R_i$ are the midpoints of equal subdivisions
of $[l_i,l_i+h_i]$, where
$$
 h_i=2^{1-i},\quad
 l_i=s'-1+h_i\left(\left\lfloor t/2^{6-i}\right\rfloor
                       \mathbin{\mathrm{xor}}1\right).
$$
Indeed the two sibling subtrees occupy adjacent aligned intervals
in either order. Replace each sampled rank by a continuous uniform
variable on this interval. The expectation can only increase by
convexity of g in each sampled rank and the midpoint inequality.
The new expression is convex in u for each fixed bin. Both endpoints
therefore suffice.

For a word of length r at least one, the new v has the law of
$c+U_1+\cdots+U_r$ with independent uniforms $U_j$ of widths $w_j$
starting at zero. The letter $+i$ gives width $h_i$ and adds $l_i$
to c, while $-i$ gives the same width and adds $-l_i-h_i$ to c.
Start c at zero. Write $M(z)=\mathbb E|z+U_1+\cdots+U_r|$.
Using $|x|=2x_+-x$, $x_+=\max(0,x)$, repeated integration gives
$$
 M(z)=\frac{2\sum_{J\subseteq\{1,\ldots,r\}}(-1)^{r-|J|}
 (z+\sum_{j\in J}w_j)_+^{r+1}}{(r+1)!\prod_j w_j}
 -z-\tfrac12\sum_jw_j.
$$
The row contributes $M(c-pu)+pM(c)+(1-p)M(c-u)$ before weighting.
The following table reports the maximum over each group of eight
successive bins, including $b_{s'}$ and rounding upward in units
of $10^{-4}$.
$$
\begin{array}{c|rrrrrrrr}
s'\backslash\lfloor t/8\rfloor&0&1&2&3&4&5&6&7\\
0&36335&36331&36333&36335&36335&36333&36331&36335\\
2&36335&35887&36130&36040&36335&36330&36334&36333
\end{array}
$$
The exact maximum of the endpoint bounds is $116271/32000$ at $s'=2,u=1$. This proves (1)
and bounds the joint score by $(7267/6000)n+O(n^{7/8})$ per direction.

### Remaining blocks

**Above triples inside bundles.** Assign each class independently
to the $a/3$ triple positions using the prefix rule of #294. Read
its $d=\log_2(a/3)$ label bits in reverse order to form the position
word. At each step XOR the next input bit with an arbitrary table
bit indexed by the still unread label prefix, the existing position
prefix, the class and the bundle. Given j initial label bits and
$d-j$ initial position bits, reversing the steps recovers the label.
Thus boxes of total prefix length d have size one. Only depth sums
$d-1$ give nonzero determinants. At those depths each box contains
two matches in opposite corners, giving precisely the freely chosen
signs. At smaller sums the four child counts agree and at larger sums
the box has at most one match. These position splits have zero
determinants against the two splits ordering X,Y,Z, because each triple
has one of each class.

For each depth $j$ inside classes, strip out the triple interiors and consider the block of determinants against position splits of complementary depth $d-1-j$. Its sign matrix has $m=3\cdot 2^j$ rows
and b columns with $mb\le n/2$. Independent fair signs give expected
absolute column sum $w(m)$ for fixed row signs, where w is the expected
absolute sum of m fair signs. The total has upper tail at most
$\exp(-z^2/(2mb))$ above its mean by bounded differences, since
changing one entry changes it by at most two. With $z=2m\sqrt b$
the union bound over $2^m$ row signings gives a block costing at most
$bw(m)+2m\sqrt b$. Summing gives $T_3 n+O(\sqrt{an})$ per direction,
where
$$
 T_3=\tfrac12\sum_{j\ge0}\frac{w(3\cdot2^j)}{3\cdot2^j}<.79578.
$$
For the numerical bound $w(3)/3=1/2$, and at even m use
$c_m=w(m)/m=\binom m{m/2}2^{-m}$. Sum through $M=3\cdot2^{10}$
and bound the remaining tail by
$c_M(1+\sqrt2)(1+1/(2M))/2$, using $\sqrt2<1.41422$.
Indeed $\sqrt{m+1}c_m$ decreases for even m by its consecutive
ratio, and the tail is bounded by a geometric series.

Now make the prescribed deletions. For any retained signs the score
in each affected bundle changes by at most $2(a-1)$ in absolute value, since the
induced order extends to the full tree. At most two bundles per pile change, and there are $O(as)=O(n^{5/8})$ piles on either side. This costs $O(n^{7/8})$ overall. Bottom against middle or bottom vanishes since each actual
bundle has at most one leaf in any opposite group.

**Middle against middle.** In each group cell we still have a free
choice of a bijection of the tips representing that cell. In the
middle tree, each bundle or singleton gives at most one tip for any
given opposite group. At depth $d$ from the root of a group,
each node has $O(q2^{-d})$ tips for the cell. Above piles this
follows from halving $S$ and the bound $O(Q/S)$ per pile. Within a
pile there are at most a constant number of additional levels on
each path besides the balanced tree on $O(Q/S)$ positions. The
depth is at most $\log_2 q+O(1)$. Empty branches and earlier leaves
can be retained with zero or unary padding.

In a cell of size $p\ge q$, process pairs of middle nodes in increasing
sum of depths. At a pair with overlap $N$ and established child margins
$A',B'$, choose the upper left count $X$ by unbiased rounding of
$A'B'/N$ to adjacent integers, independently at each step given the
past. Set all counts zero if $N=0$. Complete the other counts from
the margins. Both rounding choices are feasible since the permitted
interval $[\max(0,A'+B'-N),\min(A',B')]$ has integer endpoints
and contains the mean. Margins at a
group root come from the prescribed tip sets. Thus the final table
specifies a bijection. The determinant $NX-A'B'$ is centered and
has range length at most $N$.

For nodes of sizes $U,V$ in this cell with overlap $N$, we have
$$
 \mathbb E(N)_2\le (U)_2(V)_2/(p)_2,\qquad (x)_2=x(x-1).
$$
Indeed the same independent uniforms can be processed a full left
depth at a time, in order of right depth within it, since only ancestor
pairs determine margins. Condition on the already fixed overlap profile
of a left node $u$ before splitting it. For a child $w$ of $u$ and a
right step $v\to v'$, further condition on $N_{wv}$. The new overlap
is adjacent rounding of $N_{wv}N_{uv'}/N_{uv}$. This minimizes the
second factorial moment at fixed mean among integer variables, by
linear interpolation of the convex sequence $(x)_2$. Comparison with
selecting $N_{wv}$ items uniformly among $N_{uv}$, of which $N_{uv'}$
are marked, bounds its conditional second factorial moment by
$(N_{wv})_2(N_{uv'})_2/(N_{uv})_2$. A vanishing denominator forces
the descendant moment to vanish. The ratio is fixed by the conditioned
profile. Iterating down the right path telescopes it, and repeating
down the left path proves the estimate.

For middle depths $d,e$ let $Z$ be the sum of $N^2$ over overlaps
at least two across all cells. The tip bound gives
$\sum(U)_2=O(q^2/2^d)$ per cell and similarly on the right.
Thus $\mathbb E Z=O(a^2 q^2 2^{-d-e})$ by $N^2\le2(N)_2$ for
$N\ge2$. Given previous depth sums, each signed score at these
depths has exponential moment at most $\exp(\lambda^2 Z/8)$ by
Hoeffding's lemma. At most $a(2^d+2^e)$ signs are involved. Bound
the exponential of the maximum by summing the exponentials and
optimize $\lambda$ to obtain conditional expected score
$O(\sqrt{a(2^d+2^e)Z})$. Taking expectation gives
$O(a^{3/2}q2^{-\min(d,e)/2})$. Summing costs
$O(n\log n/\sqrt a)$ in expectation, and some choice attains this
bound. Adding all blocks and dividing by two proves the result since $7267/6000+.79578<2.007$.


### Checking the constants

Save this block as `bounds.py` and run `python3 -I bounds.py`. It checks
the distribution, the bin endpoint bounds and the tail inequality.
All comparisons use fractions. The decimal output is for orientation.
The construction and the error estimates require mathematical review.

```python
"""Exact finite inequalities for the three-class construction."""
from fractions import Fraction as F
from math import comb, factorial, prod

# Each tuple specifies signed ring indices, percentage p, piles per thousand.
PLAN = (
    ((4,), 80, 93),
    ((5,), 88, 123),
    ((-1, 4), 46, 55),
    ((-1, 5), 46, 48),
    ((-1, 6), 47, 49),
    ((-2, 5), 29, 72),
    ((-2, 6), 28, 42),
    ((-3, 6), 27, 109),
    ((1, -2, 3), 57, 33),
    ((1, -2, 4), 59, 40),
    ((1, -2, 6), 60, 35),
    ((1, -3, 5), 56, 67),
    ((2, -3, 4), 71, 42),
    ((2, -3, 5), 71, 24),
    ((2, -4, 6), 72, 63),
    ((3, -4, 6), 76, 42),
    ((3, -5, 6), 73, 33),
    ((4, -5, 6), 83, 30),
)

def mean_abs(c, widths):
    # E |c + sum of independent uniforms on [0, width]|
    d = len(widths)
    value = F(0)
    for mask in range(1 << d):
        z = c + sum(w for j, w in enumerate(widths) if mask >> j & 1)
        value += (-1)**(d-mask.bit_count()) * max(0,z)**(d+1)
    return 2*value/(factorial(d+1)*prod(widths)) - c - sum(widths)/2

def endpoint(s, t, u):
    value = F(2636 if s == 0 else 1364, 1000)
    for word, num, parts in PLAN:
        widths = []
        c = F(0)
        for digit in word:
            i = abs(digit)
            h = F(2, 2**i)
            lower = s - 1 + ((t // (64 >> i)) ^ 1)*h
            c += lower if digit > 0 else -lower-h
            widths.append(h)
        p = F(num,100)
        value += F(parts,1000)*(mean_abs(c-p*u, widths)
                + p*mean_abs(c, widths) + (1-p)*mean_abs(c-u, widths))
    return value

def check():
    assert __debug__
    assert all(0 < num < 100 and z > 0 and len({abs(j) for j in w}) == len(w)
               and 1 <= len(w) <= 3 and all(1 <= abs(j) <= 6 for j in w)
               for w, num, z in PLAN)
    assert sum(parts for _,_,parts in PLAN) == 1000
    peak = 0
    witness = None
    for s in (0,2):
        caps = []
        for t in range(64):
            v = max(endpoint(s,t,s-1+F(j,32)) for j in [t,t+1])
            if v > peak:
                peak = v
                witness = s, t
            caps.append(-(-10000*v//1))
        print(s, [max(caps[j:j+8]) for j in range(0,64,8)])
    tail = F(1,4)
    for j in range(1,11):
        m = 3*2**j
        z = F(comb(m,m//2),2**(m+1))
        tail += z
    tail += z*F(241422,100000)*(1+F(1,2*m))
    print("Peak", witness, peak, float(peak), "tail bound", float(tail))
    print("Total", float(tail+peak/3))
    assert peak == F(116271,32000) < F(7267,2000)
    assert tail < F(79578,100000)
    assert F(79578,100000)+F(7267,6000) < F(2007,1000)

if __name__ == '__main__':
    check()

```
