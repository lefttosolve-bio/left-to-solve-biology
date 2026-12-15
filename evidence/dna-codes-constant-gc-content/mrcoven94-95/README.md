# 140,864 ordinary constant-GC words at (19, 8, 9)

$$
\boxed{140{,}864 \le A_4^{\mathrm{GC}}(19,8,9) \le 1{,}378{,}823}
$$

Every word has length 19 and exactly nine C or G letters. The minimum
Hamming distance is eight. This is a single ordinary first-table claim
with no reverse-complement (RC) constraint. The exact maximum remains open.

| Comparison | Baseline | Extra words | Gain |
| --- | ---: | ---: | ---: |
| Gaborit-King (2010), first table | 92,378 | 48,486 | 52.49% |
| Twice Aboluion-Smith-Perkins (2012), Table 8 | 23,084 | 117,780 | 510.22% |
| Twice [#609](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/609) | 72,644 | 68,220 | 93.91% |

The construction replaces one symbol of a length-18 code with two
letters. Their classes balance the GC count. Their choices within those
classes preserve both bits of the removed symbol. This lets us use
three different prefix weights without losing distance.

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The verifier uses
standard-library integer arithmetic and reads no external data. Its
first JSON line gives the parameters, all words as compressed columns,
the unordered pair counts indexed by distance and the dual totals.
The last line matches `claim.json`.

```json
{"interval": ["140864", "1378823"]}
```

To recover the individual words in verifier order, decode each column
and read across the columns at each index.

```python
import base64, json, zlib

with open("result.txt") as f:
    result, claim = map(json.loads, f)
columns = [zlib.decompress(base64.b64decode(x, validate=True))
           for x in result["words"]]
assert len(columns) == 19 and all(len(c) == 140864 for c in columns)
for row in zip(*columns, strict=True):
    print(bytes(row).decode("ascii"))
```

The offline one-CPU run in `lts-biology-run:ba0c7bb96b07` with only
`run.py` mounted read-only took 2.158 seconds including startup and
printed 24,612 bytes. A repeat with Python 3.12.16 under the same
limits gave identical output and measured 27,392 KiB peak process
RSS via `resource.getrusage`. Both `-O` and `-OO` exited 1 with empty stdout.

## Constructing the code

Use the nine rows in `ROWS` from the [length-18 quaternary code in
Grassl's tables](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=9)
of MacWilliams, Odlyzko, Sloane and Ward, also used in
[#777](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/777).
The field digits 0, 1, 2, 3 represent $0,1,u,u+1$ with $u^2=u+1$.
Addition is XOR. Take all binary sums of the rows and their multiples
by $u$. Retain the first digit as a label $a$ and multiply the other
17 digits by the corresponding nonzero digits of `011112222233333133`.
The initial zero marks the label position.

Read each scaled digit $2g_i+t_i$ in zero-based ATCG order. Thus the
number of ones in the high mask $g$ is the GC count $k$ of the prefix.
The suffix uses the low bit of $a$ first and the high bit second as
the within-class choices. Keep just the following layers.

| $k$ | $a=0$ | $a=1$ | $a=2$ | $a=3$ | Masks | Words |
| ---: | --- | --- | --- | --- | ---: | ---: |
| 7 | CC | GC | CG | GG | 531 | 33,984 |
| 8 | AC | TC | AG | TG | 835 | 53,440 |
| 9 | AA | TA | AT | TT | 835 | 53,440 |

The scale came from searching the three possible nonzero field
multipliers per prefix column. For a candidate projection, binary
elimination gives the parity checks on $g$. A Walsh transform of
the weight sums on their span counts eligible masks in each coset.
The chosen scale needs no translation. The proof simply enumerates
the parent and does not depend on the search.

The verifier checks all $2^{18}-1$ nonzero input differences. In the
17 positions plus the label every such difference has weight at least
eight. Nonzero column scaling preserves inequality. Different labels
must differ in at least one suffix bit within a class, so the suffix
contributes at least the original label distance even across layers.
The prefix alone has minimum distance at least seven. Sorting by the
two prefix masks and checking strict increase independently certifies
uniqueness. The verifier also checks every output word's length,
alphabet and GC count and round-trips each compressed column.

## Counting all distances

There are 4,096 distinct high masks, each with exactly 64 preimages
in the parent. Let $e(k)$ be the suffix class mask 3, 2 or 0 for
$k=7,8,9$ respectively. For every ordered pair of eligible masks
$g,f$, increment the count indexed by
$r=g\oplus f$ and $\delta=e(|g|)\oplus e(|f|)$.

Fix a parent difference $x=(r,s,a)$, where $s$ is the low prefix
XOR and $a$ is the label XOR. For each counted mask pair with this
$r$, every one of the 64 first words $y$ has a unique second word
$y\oplus x$ in the parent with mask $f$. Both masks pass the filter.
Conversely, an ordered pair determines its masks, first word and
difference uniquely. Its distance is

$$
\operatorname{wt}(r\mathbin{\mathrm{OR}}s)
+\operatorname{wt}(\delta\mathbin{\mathrm{OR}}a).
$$

The verifier checks this distance for every populated difference
class. It requires exactly $140864^2$ ordered pairs, removes the
140,864 diagonal entries and halves the even counts.

| Distance | Unordered pairs | Distance | Unordered pairs |
| ---: | ---: | ---: | ---: |
| 8 | 47,533,632 | 14 | 1,737,256,960 |
| 9 | 54,062,720 | 15 | 2,400,716,800 |
| 10 | 279,322,240 | 16 | 912,711,072 |
| 11 | 382,708,480 | 17 | 1,146,124,160 |
| 12 | 1,166,432,512 | 18 | 86,983,040 |
| 13 | 1,641,192,960 | 19 | 66,218,240 |

An independent C++ audit read the decoded Docker output, checked
all words and their uniqueness, and packed letters in ACGT order
into two-bit fields. It compared all 9,921,262,816 unordered pairs
directly by XOR, combining the two bits per field before counting
mismatches. Every histogram entry agreed.

## Upper bound for arbitrary ordinary codes

Use the association-scheme PSD and occupancy multipliers from #609.
Its contradiction applies directly to an ordinary code of size
$m=1{,}378{,}824$. Any larger code would contain such a subset.
The argument does not require a field structure or an RC symmetry.

For an ordered pair, let $r$ be the number of GC to AT changes.
There are also $r$ changes in the opposite direction. Write
$u=9-r$ and $v=10-r$ for the numbers of common GC and common AT
positions, and $j,t$ for mismatches within these respective sets.
The distance is $2r+j+t$.

### Positive semidefinite kernels

Choose disjoint position sets of sizes $a,b$ requiring GC and AT,
respectively. A word failing these tests gets feature value zero.
Otherwise take the product of signs on the chosen letters, assigning
opposite signs within each class. On the remaining coordinates take
an ordered list of $\ell$ disjoint ordered pairs $(i,k)$ and multiply
by the product of $g_i-g_k$ over this list, with $g$ the GC indicator.

The sum of feature products for two words over all choices, divided
by $2^\ell$, is a Gram kernel. Its total over all ordered word pairs
including the diagonal is a nonnegative sum of scaled squares.
Put $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(x)_i$ denote the
falling factorial. The kernel value is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(r)_i^2(u-a)_{\ell-i}(v-b)_{\ell-i}.
$$

The first factors sum the sign products. A contrast contributes +1
for a common GC paired with a common AT, and -1 for opposite changes.
All other cases vanish. Choosing the $i$ negative slots and filling
without replacement gives the sum. Both orientations contribute
equally, canceling the normalization. The value is zero if $a>u$ or
$b>v$.

### Integer occupancy kernels

Specify exact letters at $a$ GC and $b$ AT positions and just the
classes at a further $c$ GC and $d$ AT positions, all disjoint.
Two words share

$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d}
$$

such specifications, with zero for impossible choices. The sum over
all ordered pairs is the sum of squared occupancies of the cells.
The cell count $L$ and total number of hits $H$ are

$$
L=2^{a+b}\binom{19}{a}\binom{19-a}{b}\binom{19-a-b}{c}
\binom{19-a-b-c}{d},\qquad
H=m\binom{9}{a}\binom{10}{b}\binom{9-a}{c}\binom{10-b}{d}.
$$

For $H=qL+e$ with $0\le e<L$, every integer occupancy $h$ satisfies
$(h-q)(h-q-1)\ge0$. Summing yields a lower bound
$(L-e)q^2+e(q+1)^2$.

### The contradiction

In `DUAL`, a list at $(a,b)$ is indexed by $\ell$ starting at zero.
`CELLS` uses $(a,b,c,d)$. For each positive stored weight $w$ and
kernel $G$, the multiplier is $1316818944000w/G(0,0,0)$.
The verifier checks exact divisibility and the index ranges.
Let $F$ be the weighted sum of the 257 PSD and eight occupancy kernels.

The diagonal is 26336378880000553063956480000. Among all 370 triples
with $0\le r\le9$, $0\le j\le u$, $0\le t\le v$ and $2r+j+t\ge8$,
the maximum $B$ is 3080866588020574617600.

| Total over ordered pairs | Integer |
| --- | ---: |
| Cap $mF(0,0,0)+m(m-1)B$ | 42170433862319289292804774015795200 |
| Weighted occupancy lower bound | 42170447585101699175258218954752000 |
| Excess | 13722782409882453444938956800 |

The occupancy contribution alone exceeds the cap. Since each other
contribution is nonnegative, this rules out $m$ words. An independent
audit reconstructed the signs by polynomial multiplication and the
contrasts by choosing position sets and counting matchings. It used
multinomial cell counts and the equivalent bound $(2q+1)H-q(q+1)L$
and reproduced all totals.

## Comparisons and credits

The [Gaborit-King (2010) table](https://rambutan.umassmed.edu/king/dnacodes.html),
updated June 23, gives 92,378 in the first table with superscript c
for their linear construction. The tables also include work by
[Smith, Aboluion, Montemanni and Perkins, SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005).

For [Aboluion-Smith-Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021),
the [Table 8 transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
gives 11,542 RC representatives. This numerical comparison uses the
reported maximum across weights. In Limbachiya, Rao and Gupta's
[The Art of DNA Strings, Tables XI to XIII](https://arxiv.org/pdf/1607.00266#page=10),
XI classifies bounds, XII gives the same 11,542 and XIII continues
at distance ten. Doubling an RC code adds all mates, preserving
weight and distance. At this weight #609 gives 36,322 representatives.

The audit of all 39 entries in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/main/codes.json)
checked size, length, alphabet, weight, uniqueness and distances,
including mates for the 22 RC entries. The longest entry has length 16.

The [Biology pull request](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
check covered changed paths in all 777 open and closed PRs numbered
through #785 and the 104 matching submission READMEs. No other PR
claimed ordinary (19, 8, 9). The RC result #609 supplies the dual.
The lower construction builds on the parent and layer method of #777,
with one omitted symbol and a mixed-class middle layer. #783 and
#784 provided related ordinary-code comparisons.

Related submissions and contributors include the following.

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
#552 (marko-vasic-1), #443 (Nyovelt-1).
