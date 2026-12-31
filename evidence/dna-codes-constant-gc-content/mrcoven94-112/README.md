# Exactly 44 ordinary constant-GC words at (12, 9, 6)

$$
\boxed{A_4^{\mathrm{GC}}(12,9,6)=44}
$$

This closes one first-table cell. The construction adds **16 words
(+57.14%)** to the 28 in [owhs](https://github.com/owhs/DNA_GC_codes_2026)
and 20 to the 24 in the [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html).
The upper certificate excludes 45 words. Both arguments use ordinary
Hamming distance and weight six. There is no reverse-complement constraint.

## Reproduction

Run `python -I run.py` in Python 3.12. The first line is a JSON record
with all 44 literal strings, the unordered distance histogram indexed by
distance and the dual totals. The last line matches `claim.json`.

```json
{"interval": ["44", "44"]}
```

The verifier takes no input and uses only standard library integer
operations. In the offline one-CPU Docker image
`lts-biology-run:ba0c7bb96b07` with only `run.py` mounted, the run took
0.624 seconds including startup and printed 1,100 bytes. An instrumented
repeat on Python 3.12.16 measured 11,392 KiB peak process RSS with
`resource.getrusage` and produced identical bytes. Both `-O` and `-OO`
exited 1 with empty stdout.

## Construction

The starting point is the generalized Hadamard construction of
[Mackenzie and Seberry, Maximal q-ary Codes and Plotkin's Bound](https://documents.uow.edu.au/~jennie/WEBPDF/120_1988.pdf)
for unrestricted quaternary codes, also listed in
[Brouwer's table](https://aeb.win.tue.nl/codes/quaternary-1.html).
[Milenkovic and Kashyap, section 5.2](https://ece.iisc.ac.in/~nkashyap/Papers/lncs_dna.final.pdf)
use generalized Hadamard matrices for related cyclic DNA constructions.
Here the key step is to keep the full width and discard just the four
constant words of a normalized 48-word code. Every remaining word
has exactly three copies of each letter.

Use $\mathbb F_2^2$ in the order $00,01,10,11$ for A, T, C, G.
Build a matrix with twelve columns and twelve rows including the
zero row. Each pair of rows must differ by each group element
exactly three times. The program constructs the matrix from scratch.

* Label the first eleven coordinates modulo 11. For row $i$ from
  0 through 10, the high bits are the indicator of the complement
  of $i+\{1,3,4,5,9\}$ there. The last bit is zero.
* Try low-bit masks in increasing order from 0 through 2047, taking
  bit zero at the left. Require the low mask and its XOR with the
  high mask each to have weight six and distance six from all earlier
  masks in the corresponding plane. Backtrack to the first solution.
* Check all 66 matrix row differences directly, including those from
  the zero row. For each nonzero row, add each of the four constant
  group elements to all twelve positions.

Translations of a single row differ everywhere. For different rows
the translation just permutes the four possible differences, so
exactly three coordinates agree. The verifier also checks the length,
alphabet and GC weight of every resulting string, checks distinctness
and compares all 946 unordered pairs letter by letter. There are
880 pairs at distance nine and 66 at distance twelve.

## Upper bound

The certificate combines six positive semidefinite (PSD) kernels
of the constant-GC association scheme with three exact-letter
occupancy counts. Its weighted score depends only on distance, but
the separate occupancy bounds use the fixed composition by class.

For two words let $r$ count positions changing from GC to AT.
The reverse change also occurs $r$ times. There are $u=6-r$ common
positions of each class. Let $j,t$ count the disagreements within
common GC and common AT respectively. Set

$$
h=2r+j+t,\qquad g=u-2j,\qquad a=u-2t,\qquad B=u(u-1)-r^2,
$$
$$
E=[u(u-1)]^2-2u^2r^2+[r(r-1)]^2.
$$

### Gram features

Write $X_i$ for the GC indicator of one word, and use sign $+1$
for C or A and $-1$ for G or T. A GC sign feature at a position
equals its sign if it is GC and zero otherwise. Define an AT sign
feature the same way. A contrast on $i<k$ is $X_i-X_k$.

Each kernel below is the inner product of two lists of features.
Within a feature all indices must be distinct. Sum over all permitted
choices, ordering the two contrasts when there are two.

| Feature of one word | Kernel | Weight |
| --- | ---: | ---: |
| Product of two contrasts | $E$ | 1 |
| GC sign | $g$ | 30 |
| AT sign | $a$ | 30 |
| GC sign times a contrast | $gB$ | 10 |
| AT sign times a contrast | $aB$ | 10 |
| GC sign times AT sign | $ga$ | 110 |

Indeed a contrast contributes positively on a pair joining common GC
to common AT and negatively on a pair joining opposite class changes.
After fixing a common sign position this leaves $u(u-1)$ positive
and $r^2$ negative choices. For two contrasts, two positive choices
have $[u(u-1)]^2$ assignments of disjoint endpoints. Two negative
choices give $[r(r-1)]^2$. Mixed choices give $2u^2r^2$ with a minus
sign. The two sign sums factor because the classes are disjoint.
Summing each kernel over all ordered pairs of words, including the
diagonal, gives a sum of squares and hence a nonnegative number.

### Occupancy counts

Specify exact letters at two distinct positions. For equal classes
use increasing position order. For a mixed pattern specify GC first.
Each shared pattern contributes one to the corresponding kernel.

| Classes | Shared patterns | Weight | Patterns $L$ | Hits per word $b$ |
| --- | ---: | ---: | ---: | ---: |
| GC, GC | $\binom{u-j}{2}$ | 660 | 264 | 15 |
| AT, AT | $\binom{u-t}{2}$ | 660 | 264 | 15 |
| GC, AT | $(u-j)(u-t)$ | 220 | 528 | 36 |

There are four letter choices per position pair. The numbers of hits
are $\binom62$ and $6^2$. For $m$ words write $mb=qL+s$ with
$0\le s<L$. Summing the kernel over ordered word pairs gives the sum
of squared occupancies of the patterns. This is at least

$$
F(L,b,m)=(L-s)q^2+s(q+1)^2
$$

because $(z-q)(z-q-1)\ge0$ for every integer occupancy $z$.

### Contradiction at 45

Let $S$ be the sum of all nine weighted kernels. The program checks
the formulas against explicit feature products on a representative of
each of the 140 types $0\le r\le6$, $0\le j,t\le6-r$. It also checks

$$
S=900+330(h-9)(h-12).
$$

The diagonal is 36,540. Of the 53 allowed off-diagonal types,
25 score 900 and 28 score 240. Thus at $m=45$ the total must satisfy

$$
\begin{aligned}
3{,}465{,}000
&=1320\cdot1791+220\cdot5004\\
&\le \sum_{x,y}S(x,y)\\
&\le45\cdot36540+45\cdot44\cdot900=3{,}426{,}300.
\end{aligned}
$$

The lower estimate uses $675=2\cdot264+147$ and
$1620=3\cdot528+36$. The gap of 38,700 excludes 45 and hence
every larger size by taking a subset. A numerical LP helped find
the weights. Only the integer certificate enters the proof.

At 44 both totals are 3,310,560. Equality forces every optimal code
to have distances only nine and twelve, each mixed pattern exactly
three times, and each same-class pattern two or three times. Fixing
one letter in one column gives 22 mixed patterns containing it.
Each word with that letter contributes six of these hits, so each
letter occurs $22\cdot3/6=11$ times per column. Each word therefore
has $12\cdot10=120$ agreements with the other words, hence 40
neighbors at distance nine and three at distance twelve. A separate
check on the emitted strings reproduced all these counts.

## Selection among the seven ordinary cells

I compared each trial with the largest benchmark $B$ in its row.
The last column gives the smallest size that would beat the ratio
$44/28$, namely $\lfloor 11B/7\rfloor+1$. The trial column includes
available doubled codes. This ranks the trials I checked. It does
not rule out future improvements of more than 57.14% in other cells.

| Distance | GK ordinary | Twice ASP | owhs ordinary or doubled | Twice open RC | Trial | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 118,272 | 118,272 | none | 130,512 (#745) | 130,512 | 205,091 |
| 4 | 29,568 | 29,568 | none | none | 30,208 | 46,465 |
| 5 | 3,696 | 3,696 | none | none | 3,968 | 5,809 |
| 6 | 1,888 | 1,848 | none | none | 1,888 | 2,967 |
| 7 | 183 | 174 | 200 | none | 200 | 315 |
| 8 | 118 | 58 | 124 | none | 124 | 195 |
| 9 | 24 | 24 | 28 | none | **44** | 45 |

The [Gaborit–King tables of June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
credit the entries at five and six to
[Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion–Smith–Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison with the second GK table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
and checked all seven values against
[The Art of DNA Strings, Table XII](https://arxiv.org/pdf/1607.00266#page=12).
I included the ASP numbers even though the weight can vary by cell.

Adjoining reverse complements to an RC code doubles its size while
preserving GC weight and minimum distance. The RC condition includes
self comparisons and separates the two halves. I verified sizes,
lengths, alphabets, weights and distinctness for all 39 records
(36,696 listed strings) in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
Including mates for RC entries, the distance checks covered 494,144,500
unordered pairs. At length twelve the records are 100 RC at seven,
62 RC at eight and 28 ordinary at nine.

On December 14, 2026 I checked changed paths across 716
[open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #803 and screened the 115 matching READMEs. None claimed
these seven ordinary cells. [#745](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/745)
reports 65,256 RC representatives at three. #455 uses an intermediate
upper bound at eight in a proof for length thirteen.

### Other trials

At distances three to five I tried syndrome classes. At three the
two binary labels at position $i$ were $32+i$ and $16\oplus i\oplus xi$
where $xi$ means multiplication by $x$ modulo $x^4+x+1$.
At four and five I deleted each possible single column from #716
and #718 respectively, adding the parity bit 128 to every high label
at four. In each case no sum of nonzero plane elements at one through
$d-1$ different positions vanished. For each binary functional nonzero
on every plane, assign the unique nonzero element it kills to the low
bit and either other one to GC membership. Count weight-six masks by
syndrome modulo the low span and multiply the largest count by the
low kernel size. The maxima were 118,272, 30,208 and 3,968.

At six I used the two length-twelve parents from #745 with identity
columns and rotations of 744 or 2634. At seven I shortened the linear
parent of mrcoven94-103 at each possible coordinate, fixing both
bits to zero there. I verified the parent distances by enumeration.
I tested the three nonzero binary forms per position as GC bits,
retaining choices whose XOR vanished, and maximized the weight-six
layer over translations by the character sum of mrcoven94-103.
Both distance-six parents yielded 1,888. The best shortened parent
at seven yielded 160. At eight I tested all $924\cdot4096$ candidates
against the doubled owhs code. Each outside word was at distance
below eight from at least two members, precluding a gain by one deletion.

## Credits

The projection trials and the association-scheme PSD and occupancy
method build on mrcoven94-109 for ordinary GC at (13,6,6) and
#800 (mrcoven94-103) for ordinary GC at (13,7,6). I also credit
mrcoven94-108 for GC with RC at (16,9,8), mrcoven94-107 for
ordinary GC at (14,7,7), #803 (mrcoven94-106) for GC with RC at (15,7,7),
#802 (mrcoven94-105) for GC with RC at (16,10,8),
#801 (mrcoven94-104) for ordinary GC at (14,3,7) and
#799 (mrcoven94-102) for ordinary GC at (20,13,10).
The earlier submissions and contributors are listed below.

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
