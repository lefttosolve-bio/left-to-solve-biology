# 3,712 reverse-complement representatives at length 11 and distance 4

$$
\boxed{3712 \le A_4^{\mathrm{GC,RC}}(11,4,5) \le 8760}
$$

The construction adds **1,050 representatives (+39.44%)** to the
2,662 in [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
It adds 1,255 to the 2010 table value of 2,457. This submission claims
one secondary cell in the second table. Its exact maximum remains open.

## Reproduction

Run `python -I run.py` with Python 3.12. The verifier uses standard
library integer arithmetic, reads no input and requires no companion
files. Its first JSON line gives the parameters, all 3,712 literal
representatives in `words`, both distance histograms indexed from zero
and the upper certificate totals. The last line matches `claim.json`.

```json
{"interval": ["3712", "8760"]}
```

In the offline, single-CPU `lts-biology-run:ba0c7bb96b07` Docker image
with only `run.py` mounted read-only, the run took 5.696 seconds
including startup and emitted 52,371 bytes. A repeat on Python 3.12.16
measured 13,568 KiB peak RSS with `resource.getrusage` and reproduced
stdout byte for byte. Both `-O` and `-OO` exited 1 with empty stdout.

## Two syndromes

At position $i$ use digit $2g_i+t_i$ in the alphabet ATCG, starting
at zero. The leftmost position is bit zero in each 11-bit mask.
Complementation flips $t_i$ and preserves $g_i$. For each word compute
the eight-bit syndrome

$$
H(g,t)=\bigoplus_{i:g_i=1} G_i \ \oplus\!
       \bigoplus_{i:t_i=1} L_i.
$$

| Position | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $G$ | 145 | 176 | 173 | 155 | 175 | 128 | 170 | 152 | 168 | 182 | 147 |
| $L$ | 122 | 80 | 114 | 98 | 89 | 1 | 90 | 102 | 116 | 82 | 125 |

For every weight-five mask $g$, take all $t$ with $H(g,t)=168$.
For $g=151$ and $1864$, also take all $t$ with $H(g,t)=239$.
The low columns give each seven-bit value exactly 16 times as $t$
varies. The high bit of the syndrome is the parity of the weight of
$g$. Thus the two steps give $462\cdot16+2\cdot16=7424$ words.

To find the columns I fixed the central pair $(G_5,L_5)=(128,1)$
and paired the other columns by the binary linear involution
$J(x)=x\mathbin{\mathrm{XOR}}(\lfloor x/8\rfloor\bmod 8)$.
I used backtracking to enforce that no choice of one nonzero element
from each of one, two or three distinct spaces
$\langle G_i,L_i\rangle$ sums to zero. This prevents distances below
four within a syndrome. To extend a candidate, I tested which mask
and syndrome combinations could avoid all words at distance at most
three from the first layer. A change of this size preserving weight
can flip either zero or two GC bits. Checking the possible low-bit
changes revealed the two extra masks with syndrome difference 71.

The XOR of all $L_i$ is 5, so reverse complementation sends syndrome
$h$ to $J(h)\mathbin{\mathrm{XOR}}5$. This fixes both 168 and 239.
Reversal interchanges 151 and 1864. The program verifies closure
directly and takes the lexicographically smaller word of each pair.

## Direct distance check

The verifier rebuilds the mates from the representatives, checks the
alphabet, length and GC weight of every word, and requires 7,424
distinct strings. It compares each representative with its own mate
letter by letter. It also checks all 27,554,176 unordered pairs in the
doubled set. A coordinate differs precisely when the GC bit or the
low bit differs, so one bit count on the OR of the two XORs gives
the exact Hamming distance. This covers every representative pair,
all $3712^2$ cross pairs and every mate pair.

| Distance | Unordered pairs | Of which own mates |
| ---: | ---: | ---: |
| 4 | 291,120 | 0 |
| 5 | 749,712 | 432 |
| 6 | 2,279,984 | 0 |
| 7 | 4,765,584 | 656 |
| 8 | 7,025,232 | 0 |
| 9 | 7,051,504 | 1,584 |
| 10 | 4,192,720 | 0 |
| 11 | 1,198,320 | 1,040 |

A separate check encoded each letter by one of four unit vectors
and counted agreements by bitwise intersection. Both histograms
agreed. I also enumerated all 463,616 outside RC pairs of weight
five with self-distance at least four. Each conflicts with at least
two existing pairs. The 16 outsiders with exactly two conflicts
have distinct conflict sets, so removing at most two existing pairs
cannot increase the count.

## Integer upper certificate

Suppose there are at least 8,761 representatives. Choose that many
and adjoin their reverse complements. The RC condition, including
the self comparisons, and invariance of distance under RC give
$m=17522$ distinct ordinary words of minimum distance four. The
following association-scheme dual excludes this size.

For two words write $r$ for the number of GC positions that become
AT. Exactly $r$ change in the opposite direction. Among the $u=5-r$
common GC and $v=6-r$ common AT positions, let $j,t$ count the
respective letter disagreements. The distance is $2r+j+t$.

### Positive semidefinite kernels

For a triple $(a,b,\ell)$ in `COEFF`, define
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$. The kernel is zero if $a>u$
or $b>v$. Otherwise, writing $(x)_k$ for the falling factorial, it is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^\ell(-1)^i\binom\ell i
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

To see positivity, choose disjoint sets of $a$ GC and $b$ AT positions.
Give each word a feature equal to zero if these class tests fail.
Otherwise multiply its low-bit signs on those positions and multiply
by $g_p-g_q$ for each of an ordered list of $\ell$ disjoint ordered
pairs of unused positions. Sum products of the two words' features
over all choices. The selected signs give the two polynomial
coefficients. Each positive contrast joins common GC to common AT.
Each negative contrast joins a GC-to-AT change to an AT-to-GC change.
Choosing which $i$ contrasts are negative and counting positions
without replacement gives the sum above, after dividing by
$2^\ell$ for orientations. The kernel is a scaled Gram matrix.
Its sum over ordered pairs is nonnegative.

### Integer occupancies

A quadruple $(a,b,c,d)$ specifies disjoint sets of positions for
$a$ exact GC letters, $b$ exact AT letters, $c$ further GC classes
and $d$ further AT classes. A pair shares

$$
\binom{u-j}a\binom{v-t}b\binom{u-a}c\binom{v-b}d
$$

patterns. There are
$P=2^{a+b}\binom{11}a\binom{11-a}b\binom{11-a-b}c\binom{11-a-b-c}d$
possible patterns and
$L=m\binom5a\binom6b\binom{5-a}c\binom{6-b}d$
incidences. The ordered-pair kernel sum is the sum of squared
occupancies. Write $L=qP+e$ with $0\le e<P$. Summing
$(h-q)(h-q-1)\ge0$ over the integer occupancies $h$ gives the lower
bound $(P-e)q^2+e(q+1)^2$.

### Contradiction

I used linear programming to select the coefficients, then rounded
and tested them as integers. The verifier needs only the resulting
79 positive semidefinite kernel weights and four occupancy weights.
Let $S$ be the weighted sum of the kernels. Its ordered-pair sum
has lower bound $F$ from the four occupancy terms. On the other
hand, the diagonal is constant and the 99 allowed off-diagonal
classes all have $S\le B$. The program evaluates every such class.

| Quantity | Integer |
| --- | ---: |
| $S(0,0,0)$ | 99,999,999,989,884 |
| $B$ | 781,399,859 |
| $F$ | 1,992,116,927,128,524,066 |
| $F-mS(0,0,0)-m(m-1)B$ | 24,856,086,394,260 |

The positive difference contradicts the upper estimate for the same
sum. Thus at most 17,521 ordinary words can coexist, so the RC
maximum is at most $\lfloor 17521/2\rfloor=8760$. A second calculation
multiplied the sign polynomials, recursed on the first contrast
and maximized $(2q+1)L-q(q+1)P$ over $0\le q\le m$ for each
occupancy type. It gave the same four integers.

## Comparison of the six RC cells

The table uses length 11 and GC weight five throughout. The last
column is the smallest count that would exceed the selected relative
gain, $\lfloor 3712B_d/2662\rfloor+1$, where $B_d$ is the largest
baseline in that row. A blank indicates no matching entry.

| Distance | Gaborit–King | ASP Table 8 | Survey XII/XIII | owhs | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 14,405 | 14,405 | 14,405 | 14,784 | 20,616 |
| 4 | 2,457 | 2,457 | 2,457 | 2,662 | 3,713 |
| 5 | 477 | 477 | 477 | 572 | 798 |
| 6 | 117 | 117 | 117 | 132 | 185 |
| 7 | 37 | 37 | 37 | | 52 |
| 8 | 14 | 14 | 14 | | 20 |

I used the [Gaborit–King (2010) second table](https://rambutan.umassmed.edu/king/dnacodes.html)
and its references, including Smith, Aboluion, Montemanni and Perkins
[SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It reports 137 ties and 33 increases, with no increase at length 11.
[Limbachiya, Rao and Gupta, The Art of DNA Strings, Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12)
give the same row, with distances through nine in XII.
I checked the parameters and lists of all 39 entries in
[owhs at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json),
covering 36,696 listed words. I verified sizes, distinctness,
alphabets, weights and pair distances, adjoining mates for RC entries.
Of seven length-11 entries, four are RC.

### How I compared candidate constructions

Distance four gave the largest relative improvement I found. These
screens apply only to the searches described here. They play no
role in the certificate.

* At distance three I considered weight slices of binary affine
  codes whose entire parent has minimum distance three. The 33
  distinct nonzero single-letter error syndromes require at least
  six check bits, so the parent has dimension at most 16. With a
  full GC projection the weight-five layer then has at most
  $462\cdot32$ words. For a smaller projection, each mask has at
  most 128 words since the binary kernel has power-of-two size at
  most $2048/12$ by the radius-one ball bound. If the projection
  satisfies a parity check on $k$ coordinates with $1\le k\le10$,
  at most 252 weight-five masks satisfy it, by summing
  $\binom{k}{j}\binom{11-k}{5-j}$ over the specified parity of $j$.
  If its only check is total parity, its dimension is ten and each
  mask has at most 64 words. Thus these slices give at most 16,128
  RC pairs.
* At distance five I punctured coordinate zero of the circulant
  [dodecacode](https://www.codetables.de/larsed/mscthesis.pdf#page=43)
  with first row $\omega00101110100$. I tested reflection about
  coordinates zero and six followed by translation by a symmetric
  codeword nonzero at six. For each of 96 translations I tried the
  six choices of GC letter pair at each of the first five positions,
  transporting each choice to its reflected position. The central
  GC pair was invariant under the central translation. The largest
  weight-five layer had 1,008 words, or 504 pairs.
* At six I checked all eligible outside pairs against the 132-pair
  owhs code. None could be appended. The 50 pairs that conflicted
  with only one existing pair each hit a different pair, so a
  one-for-two exchange also failed.
* At seven and eight I tested unions of full orbits under a ten-cycle
  fixing the center, with reversal acting as its fifth power. I added
  complements within each orbit. At seven the compatibility graph of
  8,672 full orbits of size 20 had maximum clique size four by
  enumeration. At eight there were no admissible full orbits.

## Prior submissions

I checked changed paths for 722 [open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #809 and reviewed the 121 matching submission READMEs.
None claimed any of these six second-table entries. The calculation
in #455 for length 11 and distance eight concerns the ordinary table.

The verifier and upper proof adapt #803 (mrcoven94-106), with the
doubled-code check also informed by #807 (mrcoven94-110). Related
submissions include #809 (mrcoven94-112), #808 (mrcoven94-111),
#806 (mrcoven94-109), #805 (mrcoven94-108), #804 (mrcoven94-107),
#802 (mrcoven94-105), #801 (mrcoven94-104), #800 (mrcoven94-103),
#799 (mrcoven94-102),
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
