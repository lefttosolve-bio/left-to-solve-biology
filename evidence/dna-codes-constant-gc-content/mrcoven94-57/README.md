# 512 reverse-complement representatives at (15, 8, 7)

$$
512 \le A_4^{\mathrm{GC,RC}}(15,8,7) \le 5{,}550.
$$

This improves 410 by **102 representatives (+24.88%)**. The gains over
347 in Gaborit–King and 395 in owhs are 47.55% and 29.62%, respectively.
This submission claims one secondary table entry. Its exact maximum
remains open.

Adjoining the reverse complements gives 1,024 distinct words. Of their
523,776 unordered pairs, 45,696 attain distance eight. The smallest
distance to a word's own reverse complement is nine, attained by 92
representatives.

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The first line
contains all 512 literal representatives and distance counts indexed
from zero. The last line matches `claim.json`. The verifier uses only
standard-library modules and integer arithmetic.

```python
import json

with open("result.txt") as f:
    record, claim = map(json.loads, f)
assert (record["table"], record["n"], record["d"], record["w"]) == ("GC,RC", 15, 8, 7)
assert len(set(record["words"])) == record["size"] == 512
assert sum(record["self_distances"]) == 512
assert sum(record["unordered_distances"]) == 523776
assert claim == {"interval": ["512", "5550"]}
```

The prescribed offline Docker run in `lts-biology-run:ba0c7bb96b07`
mounted only `run.py` read-only and took 0.949 seconds including startup.
It emitted 9,469 bytes. A second run under the same limits took 0.684
seconds and measured 11,776 KiB peak process RSS using `resource.getrusage`
on Python 3.12.16. The two outputs matched byte for byte. Both `-O` and
`-OO` exited 1 with empty stdout.

I separately reconstructed the mates from the emitted strings, checked
the alphabet, lengths, weights and distinctness and compared literal
letters for every pair. Both histograms agreed. An independent integer
calculation using polynomial multiplication and counts of unordered
matchings reproduced the dual gap below.

## Benchmarks and scope

I used the largest reported lower bound $B$ for each cell. The last
column is $\lfloor 512B/410\rfloor+1$, the size needed to beat the
selected ratio. The comparison ranks the trials I found. It does not
establish which cell has the greatest possible improvement.

| RC parameters | 2010 | 2012 | Table XII | owhs 2026 | Trial | Needed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (13, 6, 6) | 924 | 924 | 924 | absent | 1,144 | 1,154 |
| (13, 7, 6) | 206 | 206 | 206 | 209 | no improvement | 261 |
| (15, 7, 7) | 1,600 | 1,600 | 1,600 | absent | 1,888 | 1,999 |
| (15, 8, 7) | 347 | 410 | 410 | 395 | 512 | 513 |

I checked the second [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
Table 8 of [Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
takes a maximum over GC weights. The [available article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
gives the caption but omits the numerical cells. I used
[Mikhail Levit's comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt),
which records 137 ties and 33 increases. Only (15, 8) changed in these
four rows. I cross-checked the numbers against [The Art of DNA Strings,
Table XII, page 12](https://arxiv.org/pdf/1607.00266#page=12).

I inspected all 39 entries of [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
For each entry I checked the listed size against the number of distinct
words, and checked lengths, alphabets and GC weights. The matching
records are `GCRC_n13_d7` with 209 and `GCRC_n15_d8` with 395.

On December 14, 2026 I checked changed paths for 650
[open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #735 and examined the 65 corresponding submission READMEs for
this problem. They comprise the 58 credited below plus #60, #98, #302,
#371, #396, #455 and #480. None claims any of the four RC cells.
The four rows discussed in #731 are comparisons for its distance-three
result. The more recent #732, #733 and #734 concern other lengths.

## Construction

The verifier numbers positions from zero at the left. Each integer
$z=2^{15}g+t$ represents the letters at indices $2g_i+t_i$ in
`ATCG`, using the bits at position $i$ of the two masks. Starting with
`OFFSET`, take all XOR combinations of the eleven `ROWS` in `run.py`.
The resulting affine space has 2,048 words, with this GC distribution.

| GC weight | 3 | 5 | 7 | 9 | 11 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Count | 64 | 256 | 1,024 | 512 | 192 |

The projection to GC masks has 512 values with four preimages each.
Exactly 256 masks have weight seven. Keep their words and take the
lexicographically smaller member of each reverse-complement pair.

For certification, the program computes the mates directly on strings
and checks that the doubled list has no duplicates and equals the layer.
It checks length, alphabet and weight on every string, recomputes its
two masks, and compares each representative with its own mate letter
by letter. For every unordered pair of the doubled list it counts set
bits in $(g_1\oplus g_2)\lor(t_1\oplus t_2)$. A position contributes
exactly when one or both bits differ. Thus the distance test covers
both orientations and all cross pairs.

### Finding the eleven rows

The search used triples $(x,y,c)$ with two aligned seven-symbol blocks
and one central symbol. Each block packs digit $i$ in bits $2i,2i+1$,
starting with digit zero. All sums of blocks and symbols below are XOR.
For a block $p$ write $|p|$ for its number of nonzero digits.

I sampled systematic binary bases of length seven over two-bit symbols.
For the selected space $P$ the six basis blocks in order are

```text
13569  4418  16132  13512  7696  10592
```

Let $h$ take the coefficient of the last basis block. Start with the
six rows $(p,p,h(p))$ on this basis. Use the five-dimensional
$\ker h$ as the space of block sums. For each basis element $a$ of that
space, choose a lift $(x,x\oplus a,c)$ as follows.

| $a$ | $x$ | $c$ |
| ---: | ---: | ---: |
| 7696 | 9600 | 0 |
| 16132 | 2368 | 0 |
| 13569 | 6720 | 2 |
| 13512 | 5888 | 3 |
| 4418 | 6272 | 3 |

I enumerated lifts modulo the first six rows. For each nonzero block
sum I kept the lifts satisfying

$$
\min_{p\in P}\bigl(|x\oplus p|+|x\oplus p\oplus a|
   +[c\ne h(p)]\bigr)\ge8.
$$

At each search step I tested all new sums against those lists before
extending the partial basis. This uses a smaller fixed space than the
seven-dimensional cyclic trial in #731. In two runs I sampled 1,500
and 3,500 six-dimensional spaces, allowing repeats and bounding the
number of search nodes per sample. Both runs reached 512.

Translate the span by $(0,625,2)$. On each block use the seven
two-bit forms $f=(3,2,2,3,2,3,1)$. For digit $q$ take the parity of
$q\mathbin{\&} f_i$ as the GC bit. The low bit is bit zero of $q$
unless $f_i=1$, when it is bit one. Flip the low bits in the second
block. Read the first block in increasing order, the center as digit
$c$ in `ATCG`, and the second block in decreasing order.

This translation makes reverse complement act on triples by exchanging
the two blocks and flipping the center low bit. Exchanging the blocks
of a lift adds $(a,a,0)$, already in the span. The offset changes by
$(625,625,1)$, also in the span since
$625=13569\oplus7696\oplus10592$ and $h(625)=1$.
The converted origin and the eleven differences from it are precisely
`OFFSET` and `ROWS`.

### Other trials

At (15, 7, 7) I used seven fixed generators and six lifts. At
(13, 7, 6) I tried 150 systematic six-dimensional fixed spaces with
four lifts and found no complete assignment. For (13, 6, 6) I recovered
the 1,088 pairs from the preliminary search in #731. I enumerated
additional reverse-complement pairs meeting the self-distance test and
conflicting with at most three current pairs. I tried exchanges by
adding a candidate and removing its conflicts, favoring candidates
with zero or one conflict. The best trial had 1,144 representatives.
Only (15, 8, 7) is submitted here.

## Exact upper certificate

If there are at least 5,551 representatives, select exactly that many
and adjoin their mates. Reverse complementation preserves GC weight
and Hamming distance. The cross-distance condition excludes every
overlap, including a fixed point. We would obtain $m=11102$ ordinary
words of weight seven and minimum distance eight.

For two such words let $r$ count positions changing from GC to AT.
The same number change from AT to GC. The common sets have sizes
$u=7-r$ and $v=8-r$. Let $j,t$ count letter disagreements on the
common GC and AT sets, respectively. Then $d_H=2r+j+t$. All totals
in the proof are over ordered pairs including the diagonal.

### Positive semidefinite terms

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and $(s)_k$ for the falling
factorial, zero for $k>s$. For a triple $(a,b,\ell)$ the kernel is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

Both kinds of kernels are zero when $a>u$ or $b>v$.
For the triple, choose disjoint sets of $a$ GC and $b$ AT positions.
Give a word feature zero if any required class is wrong. Otherwise
multiply its low-bit signs $(-1)^{t_i}$ on those positions, and
multiply by $g_p-g_q$ for each of a list of $\ell$ ordered pairs of
unused positions, all endpoints distinct.

Sum the products of two words' features over these choices. The
selected signs sum to the two polynomial coefficients. A nonzero
pair factor joins a common GC and a common AT for sign $+1$, or
opposite class changes for sign $-1$. Choose which $i$ pairs are
negative. Assigning distinct endpoints gives the falling factorials.
Each pair has two orientations. Dividing by $2^\ell$ gives the
displayed kernel. Thus its total over the code is a sum of squares
divided by $2^\ell$, hence nonnegative.

### Occupancy terms

The quadruples used here are $(a,b,0,0)$. Fix letters on $a$ GC
and $b$ AT positions. Two words share

$$
\binom{u-j}{a}\binom{v-t}{b}
$$

such patterns. The total of this kernel is the sum of the squares
of the pattern occupancies. There are
$P=2^{a+b}\binom{15}{a}\binom{15-a}{b}$ patterns and
$Q=m\binom7a\binom8b$ incidences. Write $Q=qP+e$, with $0\le e<P$.
Each integer occupancy $s$ satisfies $(s-q)(s-q-1)\ge0$, so summing
gives the guaranteed total $(P-e)q^2+e(q+1)^2$.

| $(a,b)$ | $P$ | $Q$ | $q$ |
| --- | ---: | ---: | ---: |
| (2, 4) | 4,804,800 | 16,319,940 | 3 |
| (3, 3) | 6,406,400 | 21,759,920 | 3 |
| (5, 0) | 96,096 | 233,142 | 2 |

### Dual inequality

I found the multipliers with a numerical linear program. I subtracted
each term's guaranteed average over the $m^2$ pairs, normalized its
diagonal to one, and minimized the sum of nonnegative multipliers with
every allowed off-diagonal score at most $-1$. I updated the trial
size, undid the normalization, scaled by $10^{36}$ and rounded.
Only the resulting integers enter the proof.

The verifier checks the indices and positive weights in `COEFF` for
90 Gram kernels and three occupancy kernels. Write $H$ for their
weighted guaranteed total and $S_0$ for the combined diagonal score.
The program computes the maximum score $U$ on all 170 triples
with $0\le r\le7$, $0\le j\le7-r$, $0\le t\le8-r$ and
$2r+j+t\ge8$.

```text
S0                   11101747705869283169693926872372779941888
U                    365725049061016458121087324038103040
H                    168331626949793851984547479194491386899464192
H - m S0 - m(m-1) U  6861248841402459417985412608991518785536
```

The positive gap contradicts the upper estimate $mS_0+m(m-1)U$ on
the same total. This excludes 5,551 representatives for every
construction in the cell.

## Credits

The search adapts the paired-block method and comparison trials
in #731 (mrcoven94-53, (13,3,6) RC), #727 (mrcoven94-50, (15,4,7) RC),
#721 (mrcoven94-47) and #720 (mrcoven94-46). The integer kernels
and occupancy argument build on #718 (mrcoven94-44) and #731.
The sources for the records are Gaborit–King (2010),
Aboluion–Smith–Perkins (2012), Levit's comparison, Table XII and
owhs/DNA_GC_codes_2026, linked above.

Related submissions include #734 (mrcoven94-56), #733 (mrcoven94-55),
#732 (mrcoven94-54), #729 (mrcoven94-52), #728 (mrcoven94-51),
#725 (mrcoven94-49), #724 (mrcoven94-48), #719 (mrcoven94-45),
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
#579 (mrcoven94-4), #567 (mrcoven94-3), #475 (mrcoven94-2),
#421 (mrcoven94-1), #552 (marko-vasic-1) and #443 (Nyovelt-1).
