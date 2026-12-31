# 72 reverse-complement representatives at length 16 and distance 11

$$
72 \le A_4^{\mathrm{GC,RC}}(16,11,8) \le 142.
$$

This improves the second-table lower bound of 68 by four representatives
(**5.88%**). The 72 words and their reverse complements form 144 distinct
words of GC weight eight. Their minimum distance is eleven. The minimum
distance between a representative and its own mate is twelve. This
submission claims only this RC cell. Its exact maximum remains open.

## Reproduction

Run `python -I run.py` in Python 3.12. The verifier uses only standard
library integer arithmetic and takes no input. The first JSON line gives
the parameters, all 72 literal strings in `words`, distance histograms
indexed from zero and the upper certificate totals. The last line matches
`claim.json`.

```json
{"interval": ["72", "142"]}
```

With only `run.py` mounted in the one-CPU, offline
`lts-biology-run:ba0c7bb96b07` container, a run took 0.814 seconds
including startup and emitted 1,746 bytes. A repeat on Python 3.12.16
measured 11,392 KiB peak process RSS and produced identical output.
Both `-O` and `-OO` exited 1 with empty stdout. An independent check
used one-hot letter masks, polynomial multiplication for the sign
coefficients and a recurrence on the first contrast pair. It reproduced
both histograms and the dual totals.

## Letter maps compatible with reversal

Use the punctured ovoid from
[#742](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/742).
Write $0,1,\omega,1+\omega$ as $0,1,2,3$, with $\omega^2=1+\omega$.
Addition is XOR. For each of the 256 tuples $(a,b,u,v)$ over this field,
evaluate

$$
f(x,y)=a+b(x^2+xy+\omega y^2)+ux+vy.
$$

For $h=0,1$ let $B_h$ visit $x=h,h+2$ in integer encoding and, for
each such $x$, visit $y=0,1,2,3$ in order. Map each value of $f$ to a
letter by the following table.

| $y$ |  $f=0$ | $f=1$ | $f=2$ | $f=3$ |
| --- | --- | --- | --- | --- |
| 0 or 1 | A | T | C | G |
| 2 or 3 | A | C | T | G |

Use the word $B_0\,\mathrm{rc}(B_1)$. The two rows select different
bits for GC membership. Each row is a permutation of the alphabet, so
the encoding preserves Hamming distances. Reverse complementation
exchanges the blocks before encoding the second one. This amounts to
replacing $x$ by $x+1$ in field arithmetic. Since the quadratic changes
by $1+y$, the new tuple is $(a+b+u,b,u,v+b)$. This involution keeps
the family closed under RC.

Exactly 150 tuples give weight eight. Of these, six give fixed words
and must be discarded. The verifier takes the lexicographically smaller
word in each remaining pair, regenerates all mates, and checks length,
alphabet, GC weight and distinctness for the entire union. It compares
the actual letters for all $\binom{144}{2}$ unordered pairs. This
includes all representative pairs, mate pairs and cross pairs. The last
column is a subset of the middle column.

| Distance | All pairs | Representative with own mate |
| ---: | ---: | ---: |
| 11 | 5,184 | 0 |
| 12 | 3,200 | 48 |
| 15 | 1,728 | 0 |
| 16 | 184 | 24 |
| Total | 10,296 | 72 |

## Why 143 representatives are impossible

Adjoining all mates to 143 representatives gives $m=286$ distinct
words of weight eight and distance at least eleven. This follows from
the cross constraints including self and the fact that RC is an
isometry preserving GC weight. The verifier uses the ordinary
association-scheme PSD and integer occupancy dual weights of #742
to exclude exactly this size. A larger family would contain a subset
of 143 representatives.

For an ordered pair let $r$ count GC-to-AT changes. There are equally
many AT-to-GC changes. The pair has $u=8-r$ common GC positions and
$u$ common AT positions. Let $j,t$ count disagreements within them,
respectively. The verifier scores the diagonal separately and tests all
132 triples with $0\le r\le8$, $0\le j,t\le u$ and $2r+j+t\ge11$.

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and use falling factorials
$(x)_k$. For a positive entry at index $\ell$ in row $(a,b)$ of
`PSD`, the kernel is zero if $a>u$ or $b>u$. Otherwise it is

$$
K_a(u,j)K_b(u,t)\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

To see positive semidefiniteness, select disjoint sets of $a$ GC and
$b$ AT positions. Let $g_p$ indicate GC membership at position $p$.
A word gets value zero if any selected class fails.
Otherwise multiply its selected letter signs (A and C positive, T and
G negative) by $g_p-g_q$ for each of an ordered list of $\ell$ disjoint
ordered pairs of unused positions. Summing products of these features
over all choices gives the two sign coefficients and the contrast sum
above, up to the factor $2^\ell$ for orientations. A positive contrast
uses common GC and common AT endpoints. A negative contrast uses the
two opposite class changes. The falling factorials count endpoints
without replacement. The total over all ordered word pairs is therefore
a positive scaling of a sum of squares.

For each $(a,b)$ in `OCC`, the number of shared exact-letter patterns
is $\binom{u-j}{a}\binom{u-t}{b}$. There are
$P=2^{a+b}\binom{16}{a}\binom{16-a}{b}$ patterns and
$L=m\binom8a\binom8b$ incidences. Their ordered-pair sum is the sum
of squared occupancies. Write $L=qP+e$, $0\le e<P$. Every integer
occupancy $h$ satisfies $(h-q)(h-q-1)\ge0$, giving the lower bound
$(P-e)q^2+e(q+1)^2$.

Each term is added in both class orders with the same nonnegative
weight. This doubles the occupancy floor because both classes have
size eight. Let $F$ be that weighted floor, $S$ the diagonal score and
$U$ the largest allowed off-diagonal score. The sum of scores must
satisfy $F\le mS+m(m-1)U$. The verifier obtains

```text
F                   175370436421401088
S                      325140479982840
U                        1010275966668
F - mS - m(m-1)U        32665103200168
```

The positive gap is a contradiction. Hence $2M\le285$ and $M\le142$.

## Benchmarks and search

The comparison uses the largest recorded RC lower bound in each row.
The final column gives the smallest integer that would exceed the
ratio $72/68$.

| Distance | Gaborit–King 2010 | ASP 2012 | Survey XII/XIII | To exceed ratio |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 13,174,400 | 13,174,400 | 13,174,400 | 13,949,365 |
| 7 | 12,864 | 13,856 | 13,856 | 14,672 |
| 11 | 52 | 68 | 68 | 73 |

The [Gaborit–King (2010) second table](https://rambutan.umassmed.edu/king/dnacodes.html)
includes results by Smith, Aboluion, Montemanni and Perkins
[SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005).
I checked [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
via [Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It records increases at seven and eleven and a tie at three.
The survey values come from Limbachiya, Rao and Gupta,
[The Art of DNA Strings, Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12).
I checked the parameters and word lists of all 39 entries (36,696 words)
in [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The only length-16 entry has distance twelve and 26 representatives.

At distance three, within one fixed GC mask the binary kernel of an
affine binary code has disjoint radius-one balls of size 17. Its size
is a power of two at most $65536/17$, hence at most 2,048. This caps
an RC-closed slice of such a code at $\binom{16}{8}2048/2=13{,}178{,}880$
representatives. At seven, I counted weight-eight masks in all 32
cosets of the binary $\mathrm{RM}(2,4)$ projection. The largest count
was 870. With 32 words per mask, this yields at most 13,920
representatives before discarding fixed words. See also #707.

At eleven, I tried all $6^8$ choices of two GC symbols per paired
coordinate in the ovoid construction. The maximum after removing
fixed words was 144 words. As a separate extension test I enumerated
all 302,780,160 weight-eight RC pairs with self-distance at least eleven,
using one orientation per pair. Every pair outside the witness conflicted
with at least six of the 72 existing pairs. These searches compare
the families tested. The two certificates do not depend on them.

## Prior submissions

The [open PR review](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
covered the changed paths of 715 open PRs through #802 and 114 matching
submission READMEs. No other submission claimed this RC cell. The ordinary
result #742 supplied the ovoid and upper dual. The position-dependent
letter maps and block ordering here produce the RC witness.

The verifier and proof adapt mrcoven94-108 (GC,RC at 16,9,8) and
#802 (mrcoven94-105, GC,RC at 16,10,8). Related work includes mrcoven94-107
(GC at 14,7,7), mrcoven94-106 (GC,RC at 15,7,7), #801
(mrcoven94-104, GC at 14,3,7), #800 (mrcoven94-103, GC at 13,7,6) and #799
(mrcoven94-102, GC at 20,13,10).

Related submissions on this problem include
#797 (mrcoven94-101), #796 (mrcoven94-100), #793 (mrcoven94-99),
#792 (mrcoven94-98), #791 (mrcoven94-97), #790 (mrcoven94-96),
#789 (mrcoven94-95), #788 (mrcoven94-94),
#785 (mrcoven94-93), #784 (mrcoven94-92), #783 (mrcoven94-91),
#782 (mrcoven94-90), #780 (mrcoven94-89), #779 (mrcoven94-88),
#777 (mrcoven94-87), #776 (mrcoven94-86), #774 (mrcoven94-85),
#773 (mrcoven94-84), #772 (mrcoven94-83), #770 (mrcoven94-82),
#768 (mrcoven94-81), #767 (mrcoven94-80), #766 (mrcoven94-79),
#765 (mrcoven94-78), #764 (mrcoven94-77), #763 (mrcoven94-76),
#762 (mrcoven94-75), #760 (mrcoven94-74), #759 (mrcoven94-73),
#758 (mrcoven94-72), #756 (mrcoven94-71), #754 (mrcoven94-70),
#753 (mrcoven94-69), #751 (mrcoven94-68), #750 (mrcoven94-67),
#749 (mrcoven94-66), #747 (mrcoven94-65), #746 (mrcoven94-64),
#745 (mrcoven94-63), #744 (mrcoven94-62), #742 (mrcoven94-61),
#741 (mrcoven94-60), #740 (mrcoven94-59), #739 (mrcoven94-58),
#738 (mrcoven94-57), #734 (mrcoven94-56), #733 (mrcoven94-55),
#732 (mrcoven94-54), #731 (mrcoven94-53), #729 (mrcoven94-52),
#728 (mrcoven94-51), #727 (mrcoven94-50), #725 (mrcoven94-49),
#724 (mrcoven94-48), #721 (mrcoven94-47), #720 (mrcoven94-46),
#719 (mrcoven94-45), #718 (mrcoven94-44), #717 (mrcoven94-43),
#716 (mrcoven94-42), #715 (mrcoven94-41), #714 (mrcoven94-40),
#713 (mrcoven94-39), #712 (mrcoven94-38), #707 (mrcoven94-37),
#705 (mrcoven94-36), #704 (mrcoven94-35), #702 (mrcoven94-34),
#701 (mrcoven94-33), #686 (mrcoven94-32), #681 (mrcoven94-31),
#680 (mrcoven94-30), #677 (mrcoven94-29), #675 (mrcoven94-28),
#674 (mrcoven94-27), #672 (mrcoven94-26), #668 (mrcoven94-25),
#667 (mrcoven94-24), #664 (mrcoven94-23), #662 (mrcoven94-22),
#659 (mrcoven94-21), #656 (mrcoven94-20), #652 (mrcoven94-19),
#650 (mrcoven94-18), #647 (mrcoven94-17), #646 (mrcoven94-16),
#640 (mrcoven94-15), #636 (mrcoven94-14), #630 (mrcoven94-13),
#625 (mrcoven94-12), #619 (mrcoven94-11), #614 (mrcoven94-10),
#609 (mrcoven94-9), #598 (mrcoven94-8), #595 (mrcoven94-7),
#583 (mrcoven94-6), #581 (mrcoven94-5), #579 (mrcoven94-4),
#567 (mrcoven94-3), #475 (mrcoven94-2), #421 (mrcoven94-1),
#552 (marko-vasic-1) and #443 (Nyovelt-1).
