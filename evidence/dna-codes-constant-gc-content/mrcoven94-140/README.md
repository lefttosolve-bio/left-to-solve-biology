# 148 reverse-complement representatives at length 11 and distance 6

$$
\boxed{148\le A_4^{\mathrm{GC,RC}}(11,6,5)\le592}
$$

The lower certificate gives 16 more representatives than the 132 in
the owhs collection (+12.12%) and 31 more than the 117 in the second
Gaborit–King table (+26.50%). The exact maximum remains open.

[#852](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/852)
already mentioned 148 as an exploratory result while claiming distance
five. Here I certify that trial at distance six. I found no larger
construction. Two further results describe the 148 pairs.

* Keeping the 88 pairs in `CORE` fixes the maximum at **148**. There
  are exactly **576** maximum completions, counting sets of pairs on
  labeled coordinates.
* Starting with the displayed 148, no exchange that removes at most
  seven arbitrary pairs can increase the size.

Rasool et al. report 557 for this cell. I could not verify their
figure, and the upper certificate leaves it possible. The comparisons
below are limited to the named tables and checked word lists.

## Reproduction

Run `python -I run.py` with Python 3.12. The verifier uses integer
arithmetic and the standard library. It takes no inputs. The first
JSON line gives the parameters, all representatives in `words`,
distance counts indexed from zero, completion and exchange statistics,
and upper certificate totals. The second line matches `claim.json`.

```json
{"interval": ["148", "592"]}
```

The prescribed offline, single-CPU Docker command in
`lts-biology-run:ba0c7bb96b07` mounted only `run.py`. It took
16.307 seconds including startup and emitted 2,883 bytes. A repeat
on Python 3.12.16 took 14.794 seconds and produced identical output.
Peak process RSS was 25,220 KiB by `resource.getrusage`. The cgroup
reported 21,037,056 bytes in `memory.peak`. Both `-O` and `-OO`
exited 1 with empty stdout.

## Construction and distances

Each word specifies one pair consisting of itself and its Watson–Crick
reverse complement, called its mate. The verifier stores the 88 fixed
representatives followed by 60 additions. It reconstructs all mates,
checks the alphabet, length, weight and mate involution on all 296
strings, and requires all 296 to be distinct. It compares the literal
letters in every unordered pair, including all $148^2$ comparisons
between the representatives and mates.

| Distance | Unordered pairs | Own mates |
| ---: | ---: | ---: |
| 6 | 7,804 | 0 |
| 7 | 3,357 | 63 |
| 8 | 15,356 | 0 |
| 9 | 6,442 | 0 |
| 10 | 8,894 | 0 |
| 11 | 1,807 | 85 |
| Total | 43,660 | 148 |

### Origin of the witness

The earlier trial came from a family of 144 pairs built from two
blocks of five letters and a middle letter. Write $B(x)$ by reading
five two-bit digits from least significant to most significant, using
ACTG in order. Take the binary span of 362, 548, 1000 and 340.
For each row $(v,p,c)$ and span member $h$, set $x=p\oplus h$.
Concatenate $B(x)$, the letter at zero-based index $c$ of ATCG,
and the mate of $B(x\oplus v)$. Keep words with five GC letters.

```text
  21 64 0     383 64 1     561 77 2     859 77 3
1021 74 0     663 74 1     473 71 2     179 71 3
 321 11 0      43 11 1     869  6 2     527  6 3
 681  1 0     963  1 1     141 12 2     487 12 3
```

The submitted set retains 123 of these 144 pairs and replaces 21
with 25 others. I compared 246 distinct variants of size 148 from the earlier
search. They shared 134 pairs, of which 114 occurred in the 144-pair
family. I reduced that intersection to 88, testing whether the
available additions could still be colored with one color per
selected addition. The verifier needs only the final words and
coloring.

### Maximum completions of the fixed core

Encode a word in two eleven-bit masks. The low mask marks GC letters
and the high mask marks G or T. Bit zero in either mask is the first
letter. Distance counts the set bits in the OR of the two mask
differences. Reversing both masks and inverting the high mask gives
the mate.

Enumerate all weight-five masks and all high masks. Take the orientation
with smaller GC mask, breaking ties by smaller packed integer. Discard
pairs with self-distance below six. For each surviving pair compute
its hits, the selected pairs with which it conflicts. One orientation
against both selected orientations suffices since mating is an
involutive isometry.

For speed the program tabulates bit sets of the 296 words within
each block distance from zero to five. On appending a position,
matching letters retain the old radius and a mismatch consumes one.
Intersecting the five-position and six-position results for all
splits of radius five and taking their union finds every conflict.
Combining the two orientations gives a bit per selected pair.

Excluding the core itself, 297 pairs avoid all 88 core pairs. Sort
them by the smaller packed integer of each pair. The entries of
`COLORS` partition them into 60 groups. The verifier checks that
two members of the same group always conflict and that each selected
addition lies in its assigned group. Hence at most one per group
can be added, and the exhibited code attains this limit.

A maximum completion takes one pair from each group. Branch on the
group with fewest remaining options. After each choice intersect
the available vertices with its compatible neighbors and drop the
chosen group. Each completion follows one branch at each step, so
summing the leaf counts gives exactly 576. An independent enumeration
with a different vertex ordering gave the same count.

### Exchanges with no fixed core

There are 433,260 eligible pairs outside the displayed set. None
has zero hits. A larger code obtained by removing at most seven
pairs would supply a mutually compatible outside family with at
most seven hits in total and more members than hits.

In a smallest such family every hit occurs at least twice. Removing
a unique attacker would lose at least one hit and leave a smaller
improvement. Also the family is connected by shared hits, since
different components have disjoint hits and some component would
already improve the code.

For each hit of a candidate with hit set $U$, require a second
compatible candidate hitting it with hit set $V$ satisfying
$|U\cap V|\ge |U|+|V|-7$. The program accumulates bit sets of
candidates sharing at least each possible number of hits. Starting
with the 36,753 candidates hitting at most seven pairs, repeated
filtering leaves 3,660, then 3,615, then 3,614.

Start at the least indexed member of a prospective improvement.
If some hit occurs once, branch over possible second witnesses for
one such hit. Otherwise connectivity supplies an extension sharing
a hit whenever the current subset is proper. Each branch checks
compatibility and the seven-hit limit. The chosen subset determines
its hits and singly covered hits, so the verifier can skip repeated
subsets. It visits 34,868 subsets and finds no improvement.

## Integer upper certificate

If 593 representatives existed, adjoining their mates would give
$m=1186$ distinct words at distance at least six. A larger family
could first be restricted to 593. All kernel sums below use ordered
pairs of the doubled code, including the diagonal.

For $x,y$ let $r$ count positions going from GC to AT. Exactly $r$
go the other way. Let $j,t$ count unequal letters among the
$u=5-r$ common GC and $v=6-r$ common AT positions, respectively.
The distance is $2r+j+t$. There are 78 off-diagonal types with
distance at least six.

### Association-scheme kernels

Put $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and use $(x)_i$ for a
falling factorial. Each of the 44 indices in `PSD` gives a kernel

$$
 K_a(u,j) K_b(v,t)
 \sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
 (u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2,
$$

zero when $a>u$ or $b>v$. To see positivity, choose disjoint
position sets of sizes $a,b$ and an ordered list of $\ell$ ordered
pairs of further positions, all distinct. The feature is zero
unless the sets have classes GC and AT respectively. Otherwise
multiply the signs of their letters (positive for C and A, negative
for G and T) and the contrasts $g_p-g_q$ for the ordered pairs,
where $g$ is the word's GC indicator.

In the Gram matrix, summing sign products over the sets gives the
two polynomial coefficients. A positive contrast product uses one
common GC and one common AT position. A negative one uses one class
change each way. Choose the $i$ negative slots and assign unused
positions in order. Each orientation contributes equally, so the
Gram matrix is $2^\ell$ times the kernel. Its total is nonnegative.

### Occupancy floors

Each of the four indices $(a,b,c,e)$ in `OCC` specifies exact
letters at $a$ GC and $b$ AT positions and just the classes at
another $c$ GC and $e$ AT positions, all disjoint. Two words share

$$
 H=\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{e}
$$

patterns, with impossible choices contributing zero. There are

$$
 P=2^{a+b}\binom{11}{a}\binom{11-a}{b}
 \binom{11-a-b}{c}\binom{11-a-b-c}{e}
$$

bins and $L=mH(0,0,0)$ incidences. The ordered-pair sum of $H$
equals the sum of squared occupancies. Write $L=qP+s$ with
$0\le s<P$. Summing $(h-q)(h-q-1)\ge0$ over integer bin counts
$h$ gives the lower bound $(P-s)q^2+s(q+1)^2$.

### Disjoint balls after deleting a coordinate

Delete the same coordinate in every word. Distance drops by at
most one, so the radius-two balls in ten positions are disjoint.
For each reference word $x$ and deletion, classify centers by
$(a,b,p,q,z)$. Here $z$ is the deleted GC indicator in $x$.
Among its $g=5-z$ surviving GC positions, $a$ change letter within
class and $b$ change class. The remaining $h=5+z$ AT positions
give the analogous counts $p,q$. Use the five weights in `BALL`,
with all unlisted weights zero. For each deletion the count is

$$
 \binom ga\binom{g-a}b\binom hp\binom{h-p}q2^{b+q}.
$$

There are five choices of deletion for $z=1$ and six for $z=0$.
Let $B_0$ be the weighted total of all these centers for one $x$,
and $B(x,y)$ the weighted count within radius two of the shortened
$y$, summed over corresponding deletions. Disjointness gives
$\sum_{y\ne x}B(x,y)\le B_0$.

Coordinate permutations and independent within-class letter swaps
preserve these counts. Thus $x$ can be CCCCCAAAAAA, and the positions
of each difference type can be grouped together. The program groups
deletions by these six position types. For each resulting type it
enumerates all $1+30+405=436$ centers within radius two of the
shortened $y$ and looks up their weights relative to the shortened
$x$.

### Contradiction

Let $F$ be the weighted sum of the PSD and occupancy kernels.
Its total is at least the weighted occupancy floor. Let $A$ be
its diagonal and $U$ the maximum of $F-B$ over the 78 allowed
off-diagonal types. Then the total is at most
$m(A+B_0)+m(m-1)U$.

| Quantity | Integer |
| --- | ---: |
| $A$ | 9625683133265840610 |
| $B_0$ | 374316866734173250 |
| $U$ | 1702335703602912 |
| Weighted floor | 14257371822227819428000 |
| Total ceiling | 14252479621200584991880 |
| Contradiction | 4892201027234436120 |

A numerical linear program suggested the weights. The verifier
checks the final positive integers directly. I independently
reproduced the totals by multiplying sign polynomials, recursing
on the first contrast, maximizing $(2q+1)L-q(q+1)P$ over integer
$q$ and counting centers one position at a time.

## Comparison and scope

All rows below use the reverse-complement constraint and
$w=\lfloor n/2\rfloor$. A blank owhs entry means absent.
Only the first row is claimed.

| n | d | GK 2010 | ASP 2012 | Survey XII | owhs | Checked trial | Rasool 2022 report |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 11 | 6 | 117 | 117 | 117 | 132 | 148 | 557 |
| 11 | 8 | 14 | 14 | 14 | | 15 | 23 |
| 10 | 5 | 176 | 210 | 210 | | 208 | 271 |
| 10 | 7 | 17 | 17 | 17 | 20 | 20 | 27 |
| 9 | 6 | 21 | 21 | 19 | | 22 | 36 |

I checked the doubled trial lists for all five cells. Taking the
largest of GK, ASP, Survey XII and owhs as each baseline, the gain
of 16/132 is the largest among these trials. The other positive
gains are 1/14 and 1/21. This ranks the witnesses checked here
and leaves open improvements by other constructions.

I checked the second [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html),
[Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
[Table 8](https://figures.academia-assets.com/99736589/table_009.jpg)
and [Limbachiya, Rao and Gupta, The Art of DNA Strings](https://arxiv.org/pdf/1607.00266#page=12).
Survey Table XII covers these distances. Table XIII begins at ten.
Earlier work includes Smith, Aboluion, Montemanni and Perkins
([SAMP, 2011](https://doi.org/10.1016/j.disc.2010.03.005)).

I checked all 39 entries of
[owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The 36,696 listed words passed checks for size, length, alphabet,
weight and distinctness. Including mates in the 22 RC entries gave
494,144,500 unordered distance checks across the collection.

[Rasool et al. (2022), Tables 3 and 4](https://mdpi-res.com/d_attachment/mathematics/mathematics-10-00845/article_deploy/mathematics-10-00845.pdf)
give the last column and a separate example at length ten and
distance seven. Of those 27 words, 14 have GC weight four and 13
have weight five. TGTAGCTACA is its own mate. CACTACTGAC and
GACTCATGAC differ at just three positions. That example fails the
constraints here. This does not settle the separate claim of 557.
The [linked repository](https://github.com/abdul-rasool/Coding-constraints-for-DNA-data-storage)
returned HTTP 404 and I found no witness for 557.

## Overlap and credits

I checked the changed paths of 764 [open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #853 and screened the 148 matching submission READMEs.
I found no competing claim for these five cells. The length-eleven
RC claims in #818, #811, #852 and #821 concern distances three,
four, five and seven respectively.

I credit #852 (mrcoven94-139) for the distance-five result at
$(11,5,5)$, the earlier comparison and the bit-set exchange method.
The present verifier adapts the direct distance check and kernels
from #838 and the block search from #852. The 88-pair completion
certificate and punctured-ball dual here are specific to distance
six. I also credit #849 (mrcoven94-138) and the following earlier
contributions to this problem.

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
