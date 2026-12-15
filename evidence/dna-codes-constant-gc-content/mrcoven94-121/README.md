# 7,936 ordinary constant-GC words at (11, 4, 5)

$$
\boxed{7936 \le A_4^{\mathrm{GC}}(11,4,5) \le 17521}
$$

This first-table code adds **384 words (+5.085%)** to the 7,552 in
[owhs](https://github.com/owhs/DNA_GC_codes_2026) and 544 words to
the 7,392 in [Gaborit–King](https://rambutan.umassmed.edu/king/dnacodes.html).
It exceeds twice the 3,712 representatives of
[#811](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/811)
by 512. The maximum remains open. There is no reverse-complement condition.

The lower endpoint is also a consequence of shortening the length-12
code in [#819](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/819).
I used that construction as a starting point and replaced five rows of
32 words apiece, preserving its size. This submission gives the resulting
length-11 witness, proves it resists any improving exchange deleting at
most nine words, and derives an upper bound for the entire ordinary cell.

## Reproduction

Run `python -I run.py` with Python 3.12. The program uses only standard
library integer arithmetic and reads no inputs. The first stdout line is
JSON with all 7,936 literal strings in `words`, the parameters, distance
histogram, exchange diagnostics and upper certificate. The second line
matches `claim.json`.

```json
{"interval": ["7936", "17521"]}
```

In the offline one-CPU image `lts-biology-run:ba0c7bb96b07` with only
`run.py` mounted read-only, the prescribed command took 3.855 seconds
including startup and printed 111,984 bytes. An instrumented repeat
under the same limits on Python 3.12.16 produced identical bytes and
measured 25,940 KiB peak process RSS via `resource.getrusage`.
Both `-O` and `-OO` exited 1 with empty stdout.

## Choosing the cell

I ranked the five ordinary length-11 trials by size divided by the
largest same-cell benchmark in the row. The last column is the first
size strictly exceeding the selected ratio $7936/7552=62/59$.
These comparisons do not rule out larger gains in other constructions.

| Distance | GK ordinary | Twice ASP | owhs ordinary | Twice owhs RC | Twice open RC | Trial | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 7,392 | 4,914 | 7,552 | 5,324 | 7,424 | **7,936** | 7,937 |
| 5 | 1,848 | 954 | none | 1,144 | 1,144 | 1,848 | 1,942 |
| 6 | 472 | 234 | none | 264 | 292 | 472 | 497 |
| 7 | 75 | 74 | 80 | none | 82 | 84 | 87 |
| 8 | 32 | 28 | 33 | none | 30 | 33 | 35 |

The [first Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
credits 472 to [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion, Smith and Perkins (ASP, 2012)](https://doi.org/10.1016/j.disc.2011.11.021)
I checked [Table 8](https://figures.academia-assets.com/99736589/table_009.jpg)
and [Mikhail Levit's comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt),
which shows no change at length 11 from the second GK table.
The five numbers agree with [The Art of DNA Strings, Table XII](https://arxiv.org/pdf/1607.00266#page=12).
I included these comparisons even though ASP allows weight choices.

An RC code doubles to an ordinary code by adjoining the reverse
complements. Distance within the new half is preserved by the map, and
the RC condition including self comparisons separates the halves.
I checked all 39 entries of [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The checks covered size, distinctness, alphabet, length and weight on
36,696 listed strings and 494,144,500 unordered pairs including mates
where applicable.

On December 14, 2026 I checked the changed paths of 734
[open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #821 and screened 129 matching submission READMEs. None
claimed these five ordinary cells. #811 supplied the RC comparison at
four. At five through eight I included the comparisons and claim of
[#821](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/821)
(mrcoven94-120). Doubling its 41 at seven raises the comparison to
82, so the 84-word trial gains 2.44%.
[#455](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/455)
uses 52 as an intermediate upper bound at eight. The two-point dual
trial at eight only gave 55. I found no closure there.

The trial at five used the five shifts of $(1,2,2,0,3,3,1)$ as checks
over the field of four elements with $2^2=2+1$. At six I used the
shortened binary generators from #745 as in #817, testing both 744
and 2634 as the rotating second mask. At seven a signed rotation
of the first ten positions, swapping A with T and C with G on the
wrapping letter, gave four orbits of size 20 and one of size four.
At eight I checked the 40 unions of three compatible ordinary cyclic
orbits of size 11. Each outside word conflicted with at least three
members in each union. The other trials serve only to explain the
choice of cell.

## The 248 rows

Number positions from zero at the left. In the letter order ATCG,
use index $2g_i+t_i$ at position $i$. Both masks have eleven bits.
The high mask $g$ selects the five GC positions. For a mask $x$ let
$A(x)$ and $B(x)$ denote the XOR of the selected entries of the
respective arrays.

```text
A   15 20  6  9  4 18  2  0 26 21  3
B   37 59 60 51 61 50 52 42 55 49 39
```

For every $(g,z)$ in `ROWS`, take all $t$ with
$B(t)=A(g)\oplus z$. Each six-bit syndrome occurs exactly 32 times
among the 2,048 low masks, verified by enumeration. There are 246
different GC masks and 248 distinct rows.

I tested shortening #819 at each position, retaining either class
and fixing its low bit to zero. All 24 choices supplied 248 rows.
For the starting choice here, fix the first letter to A, delete it
and complement the remaining GC mask, changing weight six to five.
XOR the remaining low mask by 258. This compensates for the GC
mask change because $B(258)=A(2047)=12$, so row keys stay unchanged.
Both transformations are coordinatewise letter permutations.

I searched for compatible rows using the short differences described
below. An insertion displaced all conflicting rows. I favored fewer
displacements, temporarily blocked recently removed rows, and tried
perturbations of high-scoring sets. One equal-size variant made these
changes to the shortened set.

| Removed rows | Inserted rows |
| --- | --- |
| (143, 6) | (173, 6) |
| (1178, 0) | (1178, 55) |
| (1634, 6) | (1586, 6) |
| (1648, 6) | (1618, 6) |
| (1676, 22) | (1549, 22) |

The verifier builds the final set directly. It checks the length,
alphabet, weight and both masks of every word, and checks distinctness.
For every string it compares each letter against the corresponding
column of all strings. Bit $j$ records the comparison with string $j$.
Four binary counter planes add the 11 mismatch indicators with XOR
and AND, so each bit index counts its own distance without interference.
The four and eight planes together must cover every partner except the
word itself. Keeping only later partners gives the following counts.

| Distance | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Pairs | 351,552 | 855,296 | 2,573,632 | 5,414,208 | 8,228,544 | 7,767,296 | 4,962,624 | 1,332,928 |

A separate C++ check represented each letter by a unit vector of length
four. Counting set bits in intersections gave the same histogram over
all 31,486,080 unordered pairs.

## Local exchange certificate

For an outside word $x$, write $N(x)$ for the selected words within
distance three. The distance for mask XORs $u,v$ is $|u\lor v|$.
The high difference $u$ has even weight, hence weight zero or two
for a conflict. Enumerating these differences and every possible $v$
gives all neighbors. A shift by $(u,v)$ changes the key by
$A(u)\oplus B(v)$. Thus each outside row can store its neighbors as
a list of target GC masks and low offsets. Adding a common element of
$\ker B$ to the low masks acts transitively within a row and preserves
the entire selected set.

All 938,240 outside words have a neighbor. Suppose a compatible set
$X$ of newcomers can improve the code using at most nine deletions.
Take it inclusion-minimal with $|N(X)|<|X|$, where $N(X)$ is the union
of its neighborhoods. Then $|X|=|N(X)|+1$, and deleting any newcomer
leaves the union unchanged. Every neighbor is therefore shared.

For any $x\in X$, let $k=|N(x)|$. The newcomers whose neighborhoods
are disjoint from $N(x)$ form a proper subset and so number at most
$|N(X)|-k$. At least $k$ other newcomers must share a neighbor with
$x$. The function `prune` checks coverage of each neighbor and searches
for $k$ mutually compatible such partners using at most $9-k$ extra
deletions. Its recursion subtracts already paid deletions from the
remaining sets. Every absent target GC mask needs at least one extra
deletion. Rows failing these necessary tests cannot occur in $X$.
Successive counts are 6,211, 126, 92, 82, 80, 78, 77 and 76.

The graph on $X$ joining newcomers that share a neighbor must be
connected. Otherwise the component neighborhoods are disjoint and
some proper component improves the code. Choose the least row of
$X$ as root and translate one member to the fixed representative.
Starting at its neighborhood, `exchanges` grows every possible union
of at most nine deletions by following shared neighbors to surviving
rows at least as large as the root. Connectivity guarantees that this
visits $N(X)$. For each union the routine tests whether the newcomers
it frees contain a compatible subset larger than the union, branching
on inclusion or exclusion of a candidate. All 2,527 unions counted
across roots fail. This is a local property of the witness.

## Upper certificate for arbitrary ordinary codes

Let $r$ be the number of positions changing from GC to AT. There
are also $r$ changes in the opposite direction. Of the $u=5-r$
common GC and $v=6-r$ common AT positions, let $j,t$ respectively
count disagreements. The distance is $2r+j+t$. The verifier scores
the diagonal and every one of the 99 allowed off-diagonal types.

### Positive semidefinite kernels

At each position write $X_i$ for its GC indicator and use sign $+1$
for C or A and $-1$ for G or T. For indices $(a,b,\ell)$ take all
features formed as follows, using distinct positions throughout.

* Choose an unordered set of $a$ GC sign positions and one of $b$ AT
  sign positions. Multiply their signs, taking zero if any class is
  wrong.
* Multiply by $\ell$ contrasts $X_i-X_k$ with $i<k$, in an ordered
  list of disjoint pairs.

Inner products of the resulting feature lists are positive semidefinite.
Summing over all ordered word pairs including the diagonal yields a
sum of squares. For a common class of size $u$ with $j$ disagreements
the sign factor is
$$
K_a(u,j)=\sum_{i=0}^a(-1)^i\binom ji\binom{u-j}{a-i}.
$$
The full kernel vanishes if $a>u$ or $b>v$. Otherwise it is
$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^\ell(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2,
$$
where $(s)_k$ counts ordered choices of $k$ distinct objects from
$s$. A positive contrast product joins common GC to common AT.
A negative product joins the two opposite directions of class change.
Choosing which $i$ contrasts are negative gives the displayed sum.
The 80 positive integer weights in `PSD` multiply these kernels.

### Integer occupancy

For $(a,b,x,y)$ specify exact GC letters at $a$ positions, exact
AT letters at $b$ positions and only the classes at $x$ further GC
and $y$ further AT positions, all disjoint. Shared patterns have count
$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{x}\binom{v-b}{y}.
$$
The number of patterns and hits per word are
$$
L=\binom{11}{a}\binom{11-a}{b}\binom{11-a-b}{x}
\binom{11-a-b-x}{y}2^{a+b},\qquad
H=\binom5a\binom6b\binom{5-a}{x}\binom{6-b}{y}.
$$
For $m=17522$ put $mH=qL+s$ with $0\le s<L$.

| $(a,b,x,y)$ | $L$ | $H$ | $q$ | $s$ |
| --- | ---: | ---: | ---: | ---: |
| (0,5,0,0) | 14,784 | 6 | 7 | 1,644 |
| (3,1,0,5) | 443,520 | 60 | 2 | 164,280 |
| (3,2,0,0) | 147,840 | 150 | 17 | 115,020 |
| (4,0,0,0) | 5,280 | 5 | 16 | 3,130 |

Summed over ordered word pairs the shared count is the sum of squared
pattern occupancies. This is at least $(L-s)q^2+s(q+1)^2$, by summing
$(z-q)(z-q-1)\ge0$ over integer occupancies $z$.

### Excluding 17,522 words

The score combines the PSD terms and the four occupancy terms with
the positive weights in `OCC`. A numerical linear program helped
find the coefficients. The proof checks the integers directly.
The diagonal score is 17,521,752,360,403,912,140 and the maximum
allowed off-diagonal score is 136,907,186,696,750. Consequently
$m$ diagonal terms and $m(m-1)$ off-diagonal terms give at most
349,047,056,693,986,594,290,580. The occupancy lower bound alone
gives at least 349,053,794,698,336,354,111,080. The contradiction has
gap **6,738,004,349,759,820,500**. Any larger code would contain a
subset of the excluded size.

An independent calculation multiplied sign polynomials, recursed on
the first contrast and maximized the integer occupancy inequalities
over $q$. It reproduced both totals and the gap.

## Credits

The row construction, distance counters and neighborhood union search
adapt #819 (mrcoven94-118). The pruning argument and integer dual
evaluation build on [#817](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/817)
(mrcoven94-116) for $A_4^{\mathrm{GC}}(11,3,5)$.
I also credit #809 for the exact result $A_4^{\mathrm{GC}}(12,9,6)=44$,
#745 for the matching idea and #806 and #808 for earlier neighborhood
methods. Related submissions include #820 (mrcoven94-119),
#818 (mrcoven94-117) and the following contributions.

#812 (mrcoven94-115), #811 (mrcoven94-114), #810 (mrcoven94-113), #809 (mrcoven94-112), #808 (mrcoven94-111),
#807 (mrcoven94-110), #806 (mrcoven94-109), #805 (mrcoven94-108),
#804 (mrcoven94-107), #803 (mrcoven94-106), #802 (mrcoven94-105),
#801 (mrcoven94-104), #800 (mrcoven94-103), #799 (mrcoven94-102),
#797 (mrcoven94-101) for $A_4^{\mathrm{GC}}(19,7,9)$,
#796 (mrcoven94-100) for $A_4^{\mathrm{GC}}(14,9,7)$,
#793 (mrcoven94-99), #792 (mrcoven94-98), #791 (mrcoven94-97),
#790 (mrcoven94-96), #789 (mrcoven94-95), #788 (mrcoven94-94),
#785 (mrcoven94-93), #784 (mrcoven94-92),
#783 (mrcoven94-91), #782 (mrcoven94-90), #780 (mrcoven94-89),
#779 (mrcoven94-88), #777 (mrcoven94-87), #776 (mrcoven94-86),
#774 (mrcoven94-85), #773 (mrcoven94-84), #772 (mrcoven94-83),
#770 (mrcoven94-82), #768 (mrcoven94-81), #767 (mrcoven94-80),
#766 (mrcoven94-79), #765 (mrcoven94-78), #764 (mrcoven94-77),
#763 (mrcoven94-76), #762 (mrcoven94-75), #760 (mrcoven94-74),
#759 (mrcoven94-73), #758 (mrcoven94-72), #756 (mrcoven94-71),
#754 (mrcoven94-70), #753 (mrcoven94-69), #751 (mrcoven94-68),
#750 (mrcoven94-67), #749 (mrcoven94-66), #747 (mrcoven94-65),
#746 (mrcoven94-64), #745 (mrcoven94-63), #744 (mrcoven94-62),
#742 (mrcoven94-61), #741 (mrcoven94-60), #740 (mrcoven94-59),
#739 (mrcoven94-58), #738 (mrcoven94-57), #734 (mrcoven94-56),
#733 (mrcoven94-55), #732 (mrcoven94-54), #731 (mrcoven94-53),
#729 (mrcoven94-52), #728 (mrcoven94-51), #727 (mrcoven94-50),
#725 (mrcoven94-49), #724 (mrcoven94-48), #721 (mrcoven94-47),
#720 (mrcoven94-46), #719 (mrcoven94-45), #718 (mrcoven94-44),
#717 (mrcoven94-43), #716 (mrcoven94-42), #715 (mrcoven94-41),
#714 (mrcoven94-40), #713 (mrcoven94-39), #712 (mrcoven94-38),
#707 (mrcoven94-37), #705 (mrcoven94-36), #704 (mrcoven94-35),
#702 (mrcoven94-34), #701 (mrcoven94-33), #686 (mrcoven94-32),
#681 (mrcoven94-31), #680 (mrcoven94-30), #677 (mrcoven94-29),
#675 (mrcoven94-28), #674 (mrcoven94-27), #672 (mrcoven94-26),
#668 (mrcoven94-25), #667 (mrcoven94-24), #664 (mrcoven94-23),
#662 (mrcoven94-22), #659 (mrcoven94-21), #656 (mrcoven94-20),
#652 (mrcoven94-19), #650 (mrcoven94-18), #647 (mrcoven94-17),
#646 (mrcoven94-16), #640 (mrcoven94-15), #636 (mrcoven94-14),
#630 (mrcoven94-13), #625 (mrcoven94-12), #619 (mrcoven94-11),
#614 (mrcoven94-10), #609 (mrcoven94-9), #598 (mrcoven94-8),
#595 (mrcoven94-7), #583 (mrcoven94-6), #581 (mrcoven94-5),
#579 (mrcoven94-4), #567 (mrcoven94-3), #552 (marko-vasic-1),
#475 (mrcoven94-2), #443 (Nyovelt-1), #421 (mrcoven94-1).
