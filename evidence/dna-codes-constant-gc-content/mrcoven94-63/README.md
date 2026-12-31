# 65,256 reverse-complement representatives at (12, 3, 6)

$$
65{,}256 \le A_4^{\mathrm{GC,RC}}(12,3,6) \le 114{,}372.
$$

The construction adds **6,120 representatives (+10.35%)** to the
59,136 in Aboluion–Smith–Perkins and survey Table XII. It adds 6,280
to the Gaborit–King entry. The exact maximum remains open. This
submission claims only this secondary cell.

The 130,512 distinct words obtained by adjoining all reverse complements
have 4,811,584 unordered pairs at distance three. The least distance
to a word's own mate is four, attained by 1,736 representatives.
No further representative can be added while retaining the current set.

## Reproduction

Run `python -I run.py > result.txt` under Python 3.12. The first line
contains JSON with every literal representative, separated by single
spaces in the field `words`. Each string has 12 letters. The final line
matches `claim.json`. Both histograms use distance as the index.

```python
import json

with open("result.txt") as f:
    record = json.loads(f.readline())
    claim = json.loads(f.readline())
words = record["words"].split(record["separator"])
assert len(words) == record["size"] == 65256
assert sum(record["self_distances"]) == 65256
assert sum(record["unordered_distances"]) == 8516625816
assert claim == {"interval": ["65256", "114372"]}
```

The official one-CPU offline Docker command with only `run.py` mounted
read-only in `lts-biology-run:ba0c7bb96b07` took 6.32 seconds including
startup and wrote 848,653 bytes. A second run under the same limits
on Python 3.12.16 took 9.23 seconds, measured peak process RSS of
45,052 KiB by `resource.getrusage` and returned identical bytes.
Both `-O` and `-OO` exited 1 with empty stdout.

A separate C++ audit read the emitted words, encoded them in ACGT
order, constructed their mates and checked membership, weight, length
and uniqueness. It evaluated all 8,516,625,816 unordered distances
directly and matched both histograms. A separate Python check used
polynomial multiplication, unordered matchings and explicit changes
of quaternary symbols at the two endpoints. It reproduced the four
off-diagonal scores with their multiplicities and the exact dual gap.

## Choice of cell

The benchmark is the largest lower bound found for each RC cell with
length 12 and GC weight six. The last column is the first size that
would beat the selected ratio, $\lfloor65256 B/59136\rfloor+1$ for
benchmark $B$. The comparison ranks the trials described below. Other
constructions could change the ranking.

| Distance | 2010 | 2012 | Table XII | owhs 2026 | Trial or family ceiling | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 58,976 | 59,136 | 59,136 | absent | 65,256 verified | 65,257 |
| 4 | 14,624 | 14,784 | 14,784 | absent | 15,104 | 16,315 |
| 5 | 1,381 | 1,848 | 1,848 | absent | 1,984 | 2,040 |
| 6 | 924 | 924 | 924 | absent | 944 | 1,020 |
| 7 | 87 | 87 | 87 | 100 | 64 in the paired family | 111 |

I read the second [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
[Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
allows a choice of weight. The [accessible article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
contains its caption but omits the numbers. I used
[Mikhail Levit's comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt),
which records 137 ties and 33 increases in 170 cells. The changes at
length 12 are at three, four and five. All five 2012 values agree
with [The Art of DNA Strings, Table XII, page 12](https://arxiv.org/pdf/1607.00266#page=12).

I checked all 39 records in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
and confirmed their sizes against the distinct word counts. The
length-12 entries are RC at seven (100) and eight (62), and ordinary
GC at nine (28). Distance eight lies outside this comparison.

On December 14, 2026 I checked the changed paths of all 656
[open pull requests](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #741 and inspected the 69 matching submission READMEs.
They comprise the 62 credited below plus #60, #98, #302, #371,
#396, #455 and #480. None claimed these five RC cells.

### Comparison trials

These figures for the other four distances apply only to the stated
families, before discarding any fixed words or enforcing mate closure.
They do not enter the interval proof.

At four I tested rows of low masks with six-bit XOR checksums.
One trial used the following high and low labels, respectively.

```text
 1 12 60 50 53 59 49 63 57 55 18 30
52 55 17 16 49 50 47 45 20 21 40 42
```

For a GC mask require the XOR of its high labels to equal the XOR of
the low labels selected by the low mask. Each low row has 64 elements
and minimum distance four. Two GC masks can conflict only by swapping
positions. A swap conflicts exactly when the XOR of the two high
labels, adjusted by any subset of the two low labels, can equal zero
or one low label. Testing these choices gives the matching
(0,4), (1,5), (2,8), (3,9), (6,11), (7,10). Among 924 GC masks,
20 consist of three full pairs. For the others, flipping the first
singly occupied pair partitions the masks into conflicting pairs.
Thus at most $20+904/2=472$ whole rows can coexist, or 15,104
representatives.

At five I deleted the center coordinate from both check arrays of
#718, taking the kernel of the remaining columns. At six I tried
binary generator rows $(e_i,R_i)$ with $R_i$ the cyclic shifts by
$i$ of either 744 or 2634 in twelve bits. In both trials I read the
two masks as two bits per symbol and paired positions $i,i+6$ after
reversing the second half in the distance-five trial. I enumerated the
spans, confirming dimensions 13 and 12 and minimum symbol distances
five and six, respectively. For each of the $3^6$ choices of a nonzero
binary GC form per pair, I kept projections with all weights even
and tested every translation flipping both class bits on selected
pairs. The largest weight-six counts were 3,968 and 1,888. Each
representative needs two words.

At seven I tested affine projections with opposite GC bits on each
of six adjacent pairs. The fixed low kernel in this trial was
$U=\{0,255,3855,4080\}$. A projection of dimension at most five gives
at most $32\cdot4/2=64$ representatives. A full projection would need
six lifts of the six pair flips. For flip $i$ set $g_i=3\cdot 4^i$
and choose a low mask $t_i$ minimal in its XOR coset modulo $U$.
For every nonempty subset of the lifts inserted so far, take their
XOR $(g,t)$ and require $|g\lor(t\oplus u)|\ge7$ for every $u\in U$.
Trying all 1,024 cosets at each step in pair order gives 72, 2,304,
6,144 and zero surviving prefixes at depths one through four.

## Lower certificate

Number positions from zero on the left. Mask $g$ marks GC positions,
and low mask $t$ marks T or G. Use entry $2g_i+t_i$ of ATCG, starting
at zero. A row $(g,z)$ includes all low masks whose selected labels
in `B` XOR to $z$. The program enumerates all 4,096 masks and checks
that every checksum has 256 preimages. The reversal of a mask is $R$.
For every low mask the checksum of $Rt\oplus4095$ is
$T(z)=z\oplus(z\gg2)$. Thus rows transform by $(g,z)\mapsto(Rg,T(z))$.

I adapted the row search of #731 to even length. A search vertex is
a row together with its reflected row. At a common GC mask distinct
checksums conflict. For masks differing by a swap of $i,j$ the
forbidden checksum differences are $0,B_i,B_j,B_i\oplus B_j$.
Other distinct masks differ in at least four positions. I used
randomized exchanges of vertices, favoring insertions displacing one
vertex and temporarily discouraging reinsertion of removed vertices.
I restarted from the best sets with small perturbations. Each paired
vertex contributes 256 representatives. A reflection-invariant row
contributes 120 after deletion of 16 self-complementary strings under
reversal. The row list in the program suffices to reproduce the result.

Of 265 vertices, 246 have two rows and 19 have one. The verifier
expands 511 rows and removes precisely the 304 strings equal to their
own reverse complements. It checks literal strings, both masks and
global distinctness. Keeping the lexicographically smaller word in
each orbit yields $246\cdot256+19\cdot120=65{,}256$ representatives.
The verifier constructs their mates, checks equality with the whole
surviving set and measures each self-distance character by character.

### All distances and maximality

For an ordered pair of rows put $u=g\oplus h$. Every low difference
$v$ with checksum $z\oplus w$ occurs exactly 256 times, since the
first low mask determines the second. The distance is $|u\lor v|$.
The verifier groups row pairs by $(u,z\oplus w)$, tests every possible
$v$ and counts distances. To remove fixed words it subtracts twice
the ordered counts from fixed words to the full set and adds back
the counts between fixed words. For each fixed first word the low
differences to a full row traverse the indicated fiber exactly once.
The remaining diagonal has size 130,512. Halving the off-diagonal
counts gives the unordered histogram.

The maximality test enumerates 79 displacements changing only low
bits and 264 changing two GC bits with arbitrary low differences on
those positions. These exhaust distances zero through two at constant
weight. Every mask and checksum has a neighbor in the full rows.
The program then subtracts all hits lost to the 304 removals, checking
that every word left without a neighbor violates its own mate distance.

## Integer upper certificate

Suppose 114,373 representatives exist. A larger code could be
restricted to that many. Adjoining the mates gives $m=228746$
distinct words of GC weight six and minimum distance three. Write
$V_k=\binom{12}k 2^{12}$. All pair counts below are ordered.

For words $x,y$ in the weight-six layer let $r$ count positions
changing from GC to AT, equal to the number changing from AT to GC.
The common GC and common AT sets each have size $u=6-r$. Let $j,t$
count disagreements on these sets. Distance is $2r+j+t$. A coordinate
permutation and independent within-class letter exchanges at each
position map any ordered pair of this type to the canonical pair in
`upper_bound`. These maps preserve all relation counts used below.

### Positive semidefinite kernels

Put $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(x)_k$ be the
falling factorial. For each triple $(a,b,l)$ in `PSD` use

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^{l}(-1)^i\binom li
(u-a)_{l-i}(u-b)_{l-i}(r)_i^2,
$$

taken as zero if $a>u$ or $b>u$. To see positivity, choose disjoint
sets of $a$ required GC and $b$ required AT positions. A feature is
zero on a class mismatch. Otherwise it is the product of the signs
of the selected low bits, with sign $(-1)^v$ for bit $v$, times the
product of $g_p-g_q$ over an ordered list of $l$ directed pairs of
remaining positions, all endpoints distinct.

Sum products of two words' features over these choices and divide by
$2^l$. The signs give the two polynomial coefficients. A positive
endpoint product joins common GC to common AT. A negative one joins
the two opposite kinds of class change. Choose the $i$ negative slots
and assign distinct endpoints. The two orientations per slot cancel
the divisor and yield the displayed kernel. Its total is a sum of
squares divided by $2^l$. The verifier sums each kernel and its
version with $a,b$ exchanged, with 74 positive integer weights.

### Local counts at weight six

For a center outside the doubled code in the weight-six layer count
codewords in the following six relations, in order.

| Count | Changes from the center |
| --- | --- |
| $g$ | One low bit at GC |
| $a$ | One low bit at AT |
| $i$ | Two low bits at GC |
| $j$ | Two low bits at AT |
| $b$ | One low bit in each class |
| $s$ | One GC to AT and one AT to GC |

The first two counts sum to at most one. The two-low-bit changes
must have disjoint supports, since sharing a position leaves distance
at most two. They must avoid the single flip if present. Thus
$2i+b+g\le6$ and $2j+b+a\le6$. Two swaps using the same GC position
and the same new letter there would differ in at most two positions.
So each GC position admits at most two swaps, and the same holds for
AT. A swap cannot touch a single flip's position. Hence
$s\le12-2(g+a)$.

With $c=(g,a,i,j,b,s)$ let $L$ be `LINEAR` and take the symmetric
matrix $Q$ from the upper triangle `QUAD` in row order. The verifier
checks all 1,320 nonnegative integer tuples obeying these inequalities.
Every one satisfies

$$
72+L\cdot c+\sum_{p,q}Q_{pq}c_p(c_q-[p=q])\ge0.
$$

Sum over the $V_6-m$ centers outside the code. A codeword has
$(6,6,15,15,36,144)$ centers of these types. None is a codeword.
The linear contribution therefore equals $m$ times the dot product
with $L$. The quadratic contribution sums over ordered distinct
codeword pairs. For each pair, enumerate the 222 centers near the
first word and add $Q_{pq}$ when the second is also near, where
$p,q$ are the respective relation indices.

### An inequality from weights five and seven

For a center of weight five write $A$ for the number of codewords
at distance one. Write $C$ for the number reached by changing one
AT position to GC and flipping the low bit of a different AT
position. Then $A\le1$ and $C\le7$. Two words using the same low
flip in $C$ would differ in at most two places. Consequently
$(1-A)(7-C)\ge0$.

Every codeword contributes to $A$ at 12 centers (six GC positions
and two replacement letters), and to $C$ at 72 centers (also choose
one of six AT positions to flip). In $AC$ the two codewords must
differ at three positions. The single class change must avoid both
changes of the other word. Their relation in this order is $(1,0,1)$.
Conversely, such an ordered pair determines a unique center. At the
first word's GC to AT change take the second word's letter, and keep
the first word at every other position. This gives precisely the
required two paths from the center. If $N_{rjt}$ counts ordered
codeword pairs of the given type, summing gives

$$
7V_5-156m+N_{101}\ge0.
$$

Exchange the roles of the classes and use $V_7=V_5$ to get the same
inequality with $N_{110}$. Add both with multiplier 3,144. This
explains the constant $44016 V_5$, the term $-156\cdot6288m$ and
the bonus of 3,144 on those two off-diagonal relations.

### Dual contradiction

I used a numerical linear program to look for weights, combining
the association-scheme kernels with quadratic polynomials on local
counts. For a trial size the constraints require nonnegative local
values and bound every off-diagonal score by a common variable.
I minimized the resulting upper estimate, then converted the
coefficients to integers. Only the integer check enters the proof.

Add the Gram total to 6,812,467,200 times the sum of the weight-six
inequality and the weighted pair of other inequalities. This total
is nonnegative. The program computes the constant $H$, diagonal
coefficient $D_0$ and largest off-diagonal coefficient $U$ over all
133 triples with $0\le r\le6$, $0\le j,t\le6-r$, $2r+j+t\ge3$.

```text
H                    974603896372592640000
D0                   -4611902509555200
U                    1535500800
H + m D0 + m(m-1) U  -6037679683123200
```

The last expression is an upper estimate for the nonnegative total,
a contradiction. Thus there are at most 114,372 representatives.

## Credits

The grouped checksum search builds on #731, with the center-free
reversal and fixed-word exclusions adapted to length 12. The signed
contrast kernels and paired checks draw on #718 and #716. I used the
Gaborit–King (2010), Aboluion–Smith–Perkins (2012) and
owhs/DNA_GC_codes_2026 benchmarks linked above.

Related submissions and prior certificates include #744 (mrcoven94-62), #742 (mrcoven94-61), #741 (mrcoven94-60),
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
#475 (mrcoven94-2), #421 (mrcoven94-1), #552 (marko-vasic-1),
and #443 (Nyovelt-1).
