# 528 ordinary constant-GC words at length ten and distance five

$$
\boxed{528\le A_4^{\mathrm{GC}}(10,5,5)\le 1234}
$$

The witness improves the first Gaborit–King table's 504 by **24 words
(4.76%)**. It also attains the largest possible weight-five slice of
any binary affine quaternary code of length ten whose entire parent
code has distance at least five. The unrestricted maximum remains open.
The construction imposes no reverse-complement condition.

One literature comparison remains unresolved. Rasool et al. report
271 reverse-complement representatives. A valid list at this weight
would imply 542 ordinary words. I could not verify that list. The
percentage above refers to the checked benchmark of 504.

## Reproduction

Run `python -I run.py` with Python 3.12. The first line of JSON gives
the parameters, all 528 strings in `words`, the distance distribution,
counts for the affine bound and the integer dual totals. The last
line matches `claim.json`.

```json
{"interval": ["528", "1234"]}
```

The verifier needs only the standard library and uses integer arithmetic.
The prescribed offline Docker run in `lts-biology-run:ba0c7bb96b07`
mounted only `run.py` read-only and used one CPU. It took 3.406 seconds
including startup and printed 7,315 bytes. An instrumented repeat on
Python 3.12.16 produced identical output in 3.658 seconds. Peak process
RSS was 11,776 KiB by `resource.getrusage` and the cgroup reported
7,491,584 bytes for memory.peak. Both `-O` and `-OO` exited 1 with
empty stdout.

## Construction

Use two bits per symbol, a GC bit and a sign bit. In order of GC bit
plus twice the sign bit the letters are A, C, T, G. Encode an entire
word by $g+1024s$ for ten-bit masks $g,s$, with the lowest bit on the
left. Take all XOR sums of subsets of the following ten integers.

```
17776 149792 168752 74352 33347 82773 49705 394080 524752 901488
```

XOR each result with 16. Keep exactly those with five GC bits set.

I looked for a parent with **two separate parity checks** on the GC
mask. A single odd parity check with uniform fibers gives two words
for each of the 252 masks. By requiring even weight on the first four
positions and odd weight on the last six, I could instead get four
words per mask on a more favorable set of masks. The number retained is

$$
 4\left[\binom40\binom65+\binom42\binom63+\binom44\binom61\right]
 =4(6+120+6)=528.
$$

To find the rows I fixed an eight-word additive code on the last six
positions and assigned cosets to generators of the seven-dimensional
prefix space. The first four prefix generators change one sign each.
The next three toggle the GC bits on pairs 01, 02 and 03. In the
six-symbol coordinates used by `additive_bound`, the seven tail
representatives were 86, 91, 185, 291, 166, 368 and 225. I used 2039
as the mask selecting the six GC functionals, then changed the tail
bases to put these bits in the low plane. The last three rows generate
the tail kernel. The search is unnecessary for reproducing the result.

The program checks the rank, minimum nonzero weight and GC multiplicities
of the parent. It then checks the actual strings for length, alphabet,
weight, distinctness and every one of the 139,128 pair distances.

| Hamming distance | Unordered pairs |
| ---: | ---: |
| 5 | 13,864 |
| 6 | 20,200 |
| 7 | 30,176 |
| 8 | 37,840 |
| 9 | 29,800 |
| 10 | 7,248 |

I separately verified the printed list and histogram using two bit
planes and a population count.

## Why 528 is sharp for affine parents

Here an affine parent is a translate of a binary subspace of ten
two-bit symbols. Its minimum distance before filtering must be at
least five. Arbitrary per-position letter permutations are covered
since every permutation of four elements is affine over two bits.
This part is independent of the upper bound for unrestricted codes.

### Reduction to a six-symbol quotient

Work with the linear part. The kernel of projection onto any four
symbols has dimension at most three. Indeed a length-six code of
size $M$ and distance five satisfies
$5M(M-1)\le6(3/4)M^2$ by counting ordered disagreements per
coordinate. Thus $M\le10$.

At dimension three this kernel has a unique form up to basis,
coordinate and symbol changes. Each of its six coordinate maps from
three bits to two kills at least one nonzero input. Each nonzero input
can be killed at most once by distance five. A map of rank below two
would kill at least three, requiring at least eight nonzero inputs
overall. Thus the six kernels pick out six distinct nonzero inputs.
A basis change sends the omitted input to 7. Permute positions to
put the six killed inputs in order from 1 through 6. Surjections
with the same kernel differ by an invertible output map. This proves
the normalization used in the program.

Pack the tail in two six-bit planes. The program checks this normal
form for the span $T$ of 1070, 2581 and 3520. Its top three bits
range bijectively over all triples. Each coset therefore has a
unique representative below 512, and representatives add by XOR.
Write $D(z)$ for the least symbol weight in $z+T$. The program
checks that the maximum is four and 45 cosets attain it.

Whenever this kernel occurs, the prefix determines a tail coset
linearly. A prefix of symbol weight $i>0$ must map to a coset with
$D\ge5-i$. A free prefix position allowing all three nonzero
single changes would require three tail cosets $x,y,x+y$ with
$D=4$. A single change elsewhere would require a further $z$ with
$D(z)=4$ and distance at least three from all three. The verifier
tests all 24 unordered choices of $x,y$ and finds no such $z$.

Consequently dimension eleven is impossible. It would force a full
eight-bit prefix with a three-dimensional kernel. A larger parent
would contain an eleven-dimensional subspace. At dimension ten there
can be no linear relation supported on at most three symbols either.
Extending its support to four positions forces prefix rank seven,
with exactly that one relation and a three-dimensional tail kernel.
The unused position is free and some single change on another
position respects the relation. This again contradicts the check.

### Restricting the possible GC checks

Dimensions below ten give at most 512 words. For dimension ten let
$H$ be the space of binary checks on the projected GC masks of the
linear part. Its dimension equals the dimension lost by projecting
onto the GC plane. The lost subspace is a binary sign code of length
ten and distance at least five. Appending a parity bit gives distance
at least six. Counting ordered disagreements now gives
$6M(M-1)\le11M^2/2$, hence $M\le12$ and $\dim H\le3$.

For a shift with GC mask $b$, the weight-five slice has size

$$
 \sum_{h\in H}(-1)^{h\cdot b}
 [z^5](1-z)^{|h|}(1+z)^{10-|h|}.
$$

Indeed summing the characters over $H$ gives the fiber size on the
translated image and zero outside it. The coefficients by check
weight are 252, 0, −28, 0, 12, 0, −12, 0, 28, 0, −252.
Without the all-ones check the size is at most $252+7\cdot28$.
With it, each check has its complement in $H$. Since weights one
through three are impossible, only weights four, five and six remain
besides zero and ten. To get above $504+24$ would require more than
one complementary pair of weights four and six.

### Finite test for a second pair

Put one weight-four check on the prefix. Its image is exactly the
space of prefixes with even GC parity, by the rank bound above. The
tail also has even GC parity. Normalize $T$ as above, allowing all
nonzero linear functionals as tail GC bits. The four individual
prefix sign changes map to distinct distance-four cosets $q_i$.
Permuting the prefix sorts them. Testing all their subset sums for
the required distances leaves 1,434 quadruples. The program tries
every six-position parity mask $m$ killing $T$ and the four $q_i$.
This gives 7,560 cases.

Any additional check must use a proper nonempty subset of the six
tail GC bits, up to adding known checks. Its restriction must kill
$T$ and all $q_i$. The verifier tests these subsets up to complement
by omitting the last bit. Only 246 cases have a possibility, each
with one complementary pair of triples. We can complement the tail
independently and add the prefix check. Thus an extra even check
would use the tested triple and exactly one prefix position $k$.

For each pair $i,j$ let $p_{ij}$ be the tail coset for toggling
just these two prefix GC bits. The program lists its possibilities.
Total tail parity must be even and the triple parity must equal
$[k\in\{i,j\}]$. Adding sign changes on a subset $S$ gives prefix
weight $2+|S\setminus\{i,j\}|$, so the tail must satisfy

$$
 D\left(p_{ij}+\sum_{a\in S}q_a\right)\ge3-|S\setminus\{i,j\}|.
$$

It tests every triple $x=p_{01},y=p_{02},z=p_{03}$ against the
remaining pair requirements for $x+y,x+z,y+z$. Any surviving
triple has $x+y+z$ in the span of the four sign cosets. Then toggling
all four GC bits and suitable signs permits the zero tail, violating
distance five. This rules out a second pair and proves the affine
maximum.

## Upper bound for arbitrary codes

Assume a code of $m=1235$ words exists. A larger code would also
contain such a subset. Use ordered pairs including the diagonal.
Let $r$ count GC positions of the first word that are AT in the
second. There are also $r$ opposite changes. Put $u=v=5-r$ for
the shared GC and shared AT counts. Let $j,t$ count disagreements
within those two classes. Off the diagonal $2r+j+t\ge5$.

### Association-scheme kernels

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and $(u)_i$ for a
falling factorial. The 39 positive weights in `PSD` multiply

$$
 K_a(u,j)K_b(v,t)\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
 (u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2 .
$$

The value is zero if $a>u$ or $b>v$. To see positivity, select
$a$ GC and $b$ AT positions and a list of $\ell$ ordered pairs of
positions, all disjoint. The feature is zero if the selected
classes fail to match. Otherwise multiply the signs on the selected
positions (positive for A and C) and the differences of GC bits
within the ordered pairs. The inner product sums sign products to
the two $K$ factors. Each pair contributes positively if it joins
a shared GC to a shared AT, negatively if it joins opposite changes.
Choosing the negative slots and assigning distinct positions yields
the displayed sum, with an extra factor $2^\ell$ for orientations.
Thus the kernel is a positive multiple of a Gram matrix. Its total
over all word pairs is nonnegative.

For $\ell=0$ each column with odd sum adds at least one to the
kernel total. Let $h$ count GC masks of odd multiplicity, necessarily
odd. Signs disappear modulo two. For $h=1$, each feature selecting
positions compatible with that mask has odd sum. This gives
$\binom5a\binom5b$ such columns. For $h\ge3$, the three choices
$(a,b)=(5,5),(5,0),(0,5)$ each give $h$ columns. For $(4,4)$
each mask hits 25 columns. Two distinct masks share at most one,
since they must agree on at least four positions of each class.
A column hit $q$ times by these masks has parity at least
$q-2\binom q2$. Hence at least $\max(0,25h-h(h-1))$ columns are
odd. Minimizing the weighted guarantee over the possible $h$
gives 35,380,800.

### Occupancy and radius two

The five `OCC` entries $(a,b,c,e)$ prescribe letters at $a$ GC
and $b$ AT positions, then classes alone at $c$ further GC and
$e$ further AT positions. Two words share

$$
 H=\binom{u-j}a\binom{v-t}b\binom{u-a}c\binom{v-b}e
$$

patterns. Impossible choices give zero. There are
$P=\binom{10}a\binom{10-a}b\binom{10-a-b}c\binom{10-a-b-c}e2^{a+b}$
bins with $L=mH(0,0,0)$ hits. The pair sum of $H$ equals the sum of
squared bin counts. For $L=qP+s$ with $0\le s<P$, it is at least
$(P-s)q^2+s(q+1)^2$ by balancing the counts.

Let $F$ be the sum of both sets of weighted kernels. For each word
$x$, flip all ten signs. The resulting center has distance $10-j-t$
from $y$. At most one codeword lies within radius two of the center,
by the triangle inequality. Set $B=19353600$. The program maximizes
$F-B[10-j-t\le2]$ over the 69 allowed off-diagonal types. If this
maximum is $U$, the total of $F$ cannot exceed
$m(F(0,0,0)+B)+m(m-1)U$.

| Integer check | Value |
| --- | ---: |
| Diagonal | 309,698,400 |
| Adjusted off-diagonal maximum | 40,800 |
| Occupancy floor | 468,534,528,000 |
| Parity floor | 35,380,800 |
| Total ceiling | 468,558,012,000 |
| Excess of combined floors over ceiling | **11,896,800** |

This contradiction proves the upper endpoint. I chose the support
by linear programming, solved equalities on tight types over the
rationals and cleared denominators. Only the integer inequalities
enter the proof. I independently reproduced the diagonal, off-diagonal
maximum and occupancy floor by polynomial multiplication, conditioning
on the first contrast pair, and maximizing $(2q+1)L-q(q+1)P$ over
integer $q$.

## Comparison and credits

I compared four ordinary cells at weight $\lfloor n/2\rfloor$.
Only the first trial improved its largest checked benchmark. No
other cell is claimed. A dash means no corresponding owhs entry.

| $(n,d,w)$ | GK with SAMP | Twice ASP | owhs GC | Twice owhs RC | Twice prior RC including trials | Ordinary trial |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (10,5,5) | 504 | 420 | - | - | 416 | **528** |
| (9,6,4) | 48 | 42 | 54 | - | 44 | 54 |
| (11,5,5) | 1,848 | 954 | - | 1,144 | 1,500 | 1,848 |
| (11,6,5) | 472 | 234 | - | 264 | 296 | 472 |

I checked the [first Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
Its x superscripts credit 504 and 472 to Smith, Aboluion, Montemanni
and Perkins ([SAMP, 2011](https://doi.org/10.1016/j.disc.2010.03.005)).
I used the table for their numerical entries. I also checked
[Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
[Table 8](https://figures.academia-assets.com/99736589/table_009.jpg).
Doubling is justified at the same weight because adjoining all mates
preserves weight and mutual distances, and the RC conditions guarantee
all cross distances, including to each word's own mate.

I checked the three relevant lists in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json),
including the mates for the two RC entries. The 689,943 unordered
distances passed, as did lengths, weights, alphabets and uniqueness.
The length-nine trial uses the 54-word list. A signed cyclic orbit
search found no improvement. At length eleven I checked the full
1,848-word check-equation construction underlying #852 and the
472-word shortened additive construction with rotation seed 744
discussed in #848. At length ten the shortened and punctured
construction in #837 and a shortened cyclic code both yielded 504.
I tested single-conflict swaps on both a 504-word and a 528-word
trial without finding a gain.

[Rasool et al. (2022)](https://www.mdpi.com/2227-7390/10/5/845)
give 171 in ordinary Table 1 for length ten and distance five.
Their Table 3 reports 271 RC words for that cell and 36, 961 and
557 for the remaining rows above, respectively. I found no checkable
lists for those figures. Their [data link](https://github.com/abdul-rasool/Coding-constraints-for-DNA-data-storage)
returned HTTP 404. The 542 implied by the first report, if valid,
would exceed this witness by 14. The affine result does not rule out
such a construction.

I credit [#855 (mrcoven94-140)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/855)
for the 148 RC representatives at $(11,6,5)$ and
[#852 (mrcoven94-139)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/852)
for the 750 at $(11,5,5)$ and the trials of 208 and 22 at lengths
ten and nine. I checked all four doubled lists. The kernel code
adapts #852. The parity argument builds on #846 and #848, here
using intersections of four-position subsets of both classes.
The split into four and six positions and the affine optimality
check are specific to this construction.

Earlier contributions to this problem include #849 (mrcoven94-138),
#848 (mrcoven94-137), #846 (mrcoven94-136), #844 (mrcoven94-135),
#840 (mrcoven94-134), #838 (mrcoven94-133), #837 (mrcoven94-132),
#836 (mrcoven94-131), #834 (mrcoven94-130), #833 (mrcoven94-129),
#831 (mrcoven94-128), #830 (mrcoven94-127), #829 (mrcoven94-126),
#827 (mrcoven94-125), #826 (mrcoven94-124), #824 (mrcoven94-123),
#823 (mrcoven94-122), #822 (mrcoven94-121), #821 (mrcoven94-120),
#820 (mrcoven94-119), #819 (mrcoven94-118), #818 (mrcoven94-117),
#817 (mrcoven94-116), #812 (mrcoven94-115), #811 (mrcoven94-114),
#810 (mrcoven94-113), #809 (mrcoven94-112), #808 (mrcoven94-111),
#807 (mrcoven94-110), #806 (mrcoven94-109), #805 (mrcoven94-108),
#804 (mrcoven94-107), #803 (mrcoven94-106), #802 (mrcoven94-105),
#801 (mrcoven94-104), #800 (mrcoven94-103), #799 (mrcoven94-102),
#797 (mrcoven94-101), #796 (mrcoven94-100), #793 (mrcoven94-99),
#792 (mrcoven94-98), #791 (mrcoven94-97), #790 (mrcoven94-96),
#789 (mrcoven94-95), #788 (mrcoven94-94), #785 (mrcoven94-93),
#784 (mrcoven94-92), #783 (mrcoven94-91), #782 (mrcoven94-90),
#780 (mrcoven94-89), #779 (mrcoven94-88), #777 (mrcoven94-87),
#776 (mrcoven94-86), #774 (mrcoven94-85), #773 (mrcoven94-84),
#772 (mrcoven94-83), #770 (mrcoven94-82), #768 (mrcoven94-81),
#767 (mrcoven94-80), #766 (mrcoven94-79), #765 (mrcoven94-78),
#764 (mrcoven94-77), #763 (mrcoven94-76), #762 (mrcoven94-75),
#760 (mrcoven94-74), #759 (mrcoven94-73), #758 (mrcoven94-72),
#756 (mrcoven94-71), #754 (mrcoven94-70), #753 (mrcoven94-69),
#751 (mrcoven94-68), #750 (mrcoven94-67), #749 (mrcoven94-66),
#747 (mrcoven94-65), #746 (mrcoven94-64), #745 (mrcoven94-63),
#744 (mrcoven94-62), #742 (mrcoven94-61), #741 (mrcoven94-60),
#740 (mrcoven94-59), #739 (mrcoven94-58), #738 (mrcoven94-57),
#734 (mrcoven94-56), #733 (mrcoven94-55), #732 (mrcoven94-54),
#731 (mrcoven94-53), #729 (mrcoven94-52), #728 (mrcoven94-51),
#727 (mrcoven94-50), #725 (mrcoven94-49), #724 (mrcoven94-48),
#721 (mrcoven94-47), #720 (mrcoven94-46), #719 (mrcoven94-45),
#718 (mrcoven94-44), #717 (mrcoven94-43), #716 (mrcoven94-42),
#715 (mrcoven94-41), #714 (mrcoven94-40), #713 (mrcoven94-39),
#712 (mrcoven94-38), #707 (mrcoven94-37), #705 (mrcoven94-36),
#704 (mrcoven94-35), #702 (mrcoven94-34), #701 (mrcoven94-33),
#686 (mrcoven94-32), #681 (mrcoven94-31), #680 (mrcoven94-30),
#677 (mrcoven94-29), #675 (mrcoven94-28), #674 (mrcoven94-27),
#672 (mrcoven94-26), #668 (mrcoven94-25), #667 (mrcoven94-24),
#664 (mrcoven94-23), #662 (mrcoven94-22), #659 (mrcoven94-21),
#656 (mrcoven94-20), #652 (mrcoven94-19), #650 (mrcoven94-18),
#647 (mrcoven94-17), #646 (mrcoven94-16), #640 (mrcoven94-15),
#636 (mrcoven94-14), #630 (mrcoven94-13), #625 (mrcoven94-12),
#619 (mrcoven94-11), #614 (mrcoven94-10), #609 (mrcoven94-9),
#598 (mrcoven94-8), #595 (mrcoven94-7), #583 (mrcoven94-6),
#581 (mrcoven94-5), #579 (mrcoven94-4), #567 (mrcoven94-3),
#475 (mrcoven94-2), #421 (mrcoven94-1), #552 (marko-vasic-1) and #443 (Nyovelt-1).
