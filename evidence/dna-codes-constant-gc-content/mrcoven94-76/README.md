# 430,080 ordinary constant-GC words at (16, 5, 8)

$$
430{,}080 \le A_4^{\mathrm{GC}}(16,5,8) \le 1{,}893{,}767.
$$

Every word has length 16, exactly eight C or G letters and Hamming
distance at least five from every other word. This is a single claim
in the first table. There is no reverse-complement condition.

The construction adds **7,424 words (+1.76%)** to the 422,656 obtained
by doubling [#647](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/647).
It adds **15,360 (+3.70%)** to the ordinary Gaborit–King and SAMP entry
of 414,720. The verifier proves optimality within the fixed binary
check family defined below. The unrestricted maximum remains open.

## Reproduce the list

Run `python -I run.py > result.txt` on Python 3.12. Only the standard
library is needed. The first JSON line stores the 16 columns of the
complete ASCII word list, each compressed with zlib and encoded as
base64. The following reader recovers every word directly from stdout.

```python
import base64
import json
import zlib

with open("result.txt") as f:
    record, claim = map(json.loads, f)
assert claim == {"interval": ["430080", "1893767"]}
assert (record["table"], record["n"], record["d"], record["w"]) == ("GC", 16, 5, 8)
columns = [zlib.decompress(base64.b64decode(s, validate=True))
           for s in record["words"]]
assert len(columns) == 16 and all(len(c) == 430080 for c in columns)
for row in zip(*columns, strict=True):
    print(bytes(row).decode("ascii"))
```

Two offline Docker runs took 3.848 and 6.029 seconds including startup
and each produced 66,546 bytes. The image was `lts-biology-run:ba0c7bb96b07`
with one CPU, no network, read-only filesystem and only `run.py`
mounted. Instrumented repeats on Python 3.12.16 measured 35,852 and
35,840 KiB peak process RSS with `resource.getrusage` and gave
byte-identical output. Both `-O` and `-OO` exited 1 with empty stdout. The last line
matched `claim.json` byte for byte. The verifier uses exact integers.

## Construction

Use bit zero for the first position. Encode a pair of binary masks
$(g,t)$ by taking letter $2g_i+t_i$ in zero-based ATCG order.
For an array $A$, write $A(g)$ for the XOR of its entries selected
by $g$. Use the following decimal columns.

```text
A  2070 3544 2304 2213 2538 3039 3849 3509 3162 3026 2618 3072 2059 2560 3866 2048
B     1    2    4    8   16   32   64  128   57  114  228  241  219  143   39   78
```

Take every pair satisfying

$$
|g|=8,\qquad A(g)\oplus B(t)=1536.
$$

The entries of $B$ are the first 16 powers of $x$, starting at 1,
reduced modulo $x^8+x^5+x^4+x^3+1$ over the binary field. The first
eight form a basis, so each byte has exactly 256 preimages.

The top bit of each $A_i$ is one. The next three bits give labels
0 through 7 with group sizes $(4,2,2,2,2,2,0,2)$. The label XOR must
be six. Of the 12,870 weight-eight masks, exactly 1,680 pass, each
with 256 choices of the low mask. This gives $1{,}680\cdot256=430{,}080$.

I searched by assigning the bottom bytes of $A$ within each label
group first. For every pair of positions in one group, all four
sums of the two high-changing error choices must avoid the syndromes
of zero, one or two low changes. These sums must also be mutually
distinct. After finding compatible groups I translated each group's
bytes by a common XOR. This preserves the pair sums. For each set of
four distinct labels summing to zero, the four translations must
sum to a value missing from the sums of one high-changing error per
group. I enumerated these allowed values and found the displayed
columns by backtracking. The verifier needs no search history.

## Verification of every pair

At position $i$ the three nonidentity changes have syndromes
$A_i,B_i,A_i\oplus B_i$. The verifier checks that all
$1+3\cdot16+9\binom{16}{2}=1{,}129$ syndromes of errors on at most
two positions are distinct. Any nonzero difference on at most four
positions splits into two distinct such errors. Their syndromes
cannot agree. This proves distance at least five even before slicing.

The verifier also decodes every compressed column. It checks each
literal word for length, alphabet and GC count, converts the letters
back to both masks, checks the syndrome and requires strictly
increasing keys. It then computes the entire pair histogram.

For an ordered pair of admitted masks $g,h$, put $u=g\oplus h$.
The low-mask difference $v$ must satisfy $B(v)=A(u)$. For every
such $v$, each of the 256 choices of the first low mask $t$ gives
exactly one second mask $t\oplus v$. The distance is the population
count of $u\mathbin{\mathrm{OR}}v$. The verifier counts all ordered
mask pairs by $u$, tests every possible $v$ for each occurring $u$,
and checks the total against $430{,}080^2$. Removing the diagonal and
halving gives 92,484,188,160 unordered pairs, including 40,129,536
at distance five. The complete histogram is in `unordered_distances`,
indexed from zero.

An independent audit decoded the output using A and C as the low-bit
ones, reversed the bit order, and recovered the common binary subspace
from the first group of words. It checked closure, checked every
other group was a translate, and reproduced the histogram by adding
the within-group and cross-group counts separately.

## Maximum with these low-bit checks

Fix $B$ as displayed. Allow arbitrary 12-bit $A_i$ with top bit one
and any target syndrome. Require distance five or more on the full
additive parent, before restricting to weight eight. The following
finite argument is implemented in `projection_bound`. It does not
restrict the later upper bound on arbitrary codes.

A group consists of positions with the same three-bit label. If the
bottom byte at position $i$ is $x_i$, the two possible errors changing
the GC class have bytes $x_i,x_i\oplus B_i$. Sums from two different
positions in a group have zero upper bits. Their bytes must avoid
the 137 reserved values $0,B_i,B_i\oplus B_j$ for $i<j$, and every
such pair sum must be unique across all groups. Otherwise two errors
of weight at most two have the same syndrome.

Enumerate positions in increasing order. Within a group translate
the first pair to $0,B_i$ and ignore the order within each pair.
Translation by $B_i$ still preserves the first pair, so on the second
pair keep the smallest representative under this translation too.
Later pairs retain both translation choices. The counts for group
sizes zero through five are $1,16,408,392,2,0$. The two groups of
size four cannot coexist because their positions or pair sums
overlap. Thus every group has size at most four and at most one
has size four.

Translating all labels preserves the XOR of eight labels. Put a
largest group at zero and enumerate the other seven counts in
$\{0,1,2,3\}$ with total size 16 including group zero. For each
three-bit vector $j$, let $n_j$ count positions whose label has
binary inner product one with $j$. The number of weight-eight
masks giving label XOR $s$ is

$$
\frac18\sum_{j=0}^7(-1)^{j\cdot s}
[z^8](1-z)^{n_j}(1+z)^{16-n_j}.
$$

Indeed the character sum selects exactly XOR $s$. The program skips
a pattern only when the triangle inequality already gives at most
1,680. Seven patterns can exceed this count, each reaching 1,686.
Each has four triples and four singletons, with the four triple
labels summing to zero.

There are 84 unordered sets of four triples with disjoint positions
and disjoint pair sums. For each, the sums of one high-changing
error byte per triple cover all 256 values. This remains true after
any four group translations. In particular zero occurs, giving a
forbidden weight-four difference because the labels also sum to
zero. This excludes all seven patterns. The displayed witness
therefore attains the family maximum.

## Upper bound for all ordinary codes

Suppose there were $m=1{,}893{,}768$ words, taking a subset if needed.
In an ordered pair let $r$ positions change from GC to AT. The same
number change back. There are $u=v=8-r$ common GC and common AT
positions respectively. Write $j,t$ for the mismatch counts in those
parts. There are 263 triples with $2r+j+t\ge5$.

### Positive semidefinite kernels

Put $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(x)_h$ denote the
falling factorial. Each three-index entry of `COEFF` multiplies

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
 (u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

Both kernel families give zero if $a>u$ or $b>v$. To see positivity,
select disjoint sets of $a$ GC and $b$ AT positions. Give a word
feature zero if it fails the classes. Otherwise use the product of
the low-bit signs on these positions. Multiply by $g_p-g_q$ for each
of an ordered list of $\ell$ oriented pairs of distinct unused
positions, with no repeated endpoints.

Sum the products of the two word features over all choices and
divide by $2^\ell$. The sign sums give the two $K$ factors. Positive
endpoint products pair common GC with common AT, and negative ones
pair opposite class changes. Selecting the $i$ negative pairs and
assigning distinct endpoints gives the displayed falling factorials.
Each pair has two orientations. This proves the formula, and its sum
over all ordered word pairs is a sum of squares divided by $2^\ell$.

### Integer occupancy

Each four-index entry $(a,b,c,d)$ fixes exact letters at $a$ GC and
$b$ AT positions, then only the classes at $c$ further GC and $d$
further AT positions. Two words share

$$
\binom{u-j}a\binom{v-t}b\binom{u-a}c\binom{v-b}d
$$

patterns. This is the second kernel. The number of patterns $P$
and total number of incidences $H$ are

$$
P=2^{a+b}\binom{16}a\binom{16-a}b\binom{16-a-b}c\binom{16-a-b-c}d,
\qquad H=m\binom8a\binom8b\binom{8-a}c\binom{8-b}d.
$$

Its ordered-pair sum is the sum of squared pattern occupancies.
Write $H=qP+e$ with $0\le e<P$. Moving a hit from a larger to a
smaller occupancy when they differ by at least two decreases the
sum of squares. Hence the sum is at least $(P-e)q^2+e(q+1)^2$.

### Contradiction

The program validates the indices and positive integer multipliers,
then evaluates the weighted kernel on the diagonal and every allowed
off-diagonal type. The 219 PSD terms contribute a nonnegative sum.
The six occupancy terms supply the floor below. The cap uses $m$
diagonal scores and $m(m-1)$ copies of the largest off-diagonal score.

```text
diagonal                  9999999999999887493067200
largest off-diagonal            1447497717435440704
floor               24128926771785251863161389711360
cap                 24128921174433241553932792065024
floor minus cap            5597352010309228597646336
```

The positive difference excludes $m$. A separate check used polynomial
multiplication for the sign factors, recursion on the first endpoint
pair for the contrasts, and the equivalent floor
$(2q+1)H-q(q+1)P$. It reproduced the same gap.

## Comparison across the six candidate cells

When the RC condition includes self-distance, adjoining every mate
doubles the size and preserves minimum distance. I used the largest
ordinary or doubled lower bound in each row. The last column reports
the best size attained in the constructions screened here.

| Distance | Ordinary GK with SAMP | Twice ASP | Twice owhs RC | Twice open RC | Comparison | Screen |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 26,357,760 | 26,348,800 | None | None | 26,357,760 | 26,357,760 |
| 4 | 6,589,440 | 6,587,200 | None | 6,589,440 (#707) | 6,589,440 | 6,589,440 |
| 5 | 414,720 | 110,752 | None | 422,656 (#647) | 422,656 | **430,080** |
| 7 | 27,840 | 27,712 | None | None | 27,840 | 27,840 |
| 8 | 6,680 | 7,552 | None | 7,680 (#667) | 7,680 | 7,680 |
| 12 | 60 | 48 | 52 | None | 60 | 60 |

The [Gaborit–King first table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
marks the entries at five and seven with `x`, crediting
[Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion, Smith and Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of all 170 cells](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
Of these six positions, the changes to the second GK table are
13,856 at seven and 3,776 at eight. Twice ASP at five is 110,752,
so the gain there is 319,328 words (+288.33%).

I checked the sizes, letters, GC counts, distinctness and distances
of all 39 records in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json),
including the mates of the RC entries. The only length-16 record is
`GCRC_n16_d12` with 26 representatives.

On December 14, 2026 I checked the changed paths of 676
[open biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #762 and examined the 84 matching submission READMEs.
The three RC submissions in the table are the only matching claims
in these six cells. No open PR claimed any of the six ordinary cells.

At three I used binary checks $B_i=(1,i)$ and $A_i$ with a separate
GC parity bit and low nibble $xi$ in the field modulo $x^4+x+1$.
At four I used the affine ovoid checks of #707. I tested short
differences and counted the translated slices for both. At seven and
eight I used the length-16 extended quaternary BCH checks with
exponents $0,1,2,3,5$ and $0,1,2,3,5,10$ respectively, with exponent
zero denoting overall parity. I tested the three nonzero binary forms
per coordinate subject to their XOR vanishing, then counted translated
weight-eight slices by character sums. There were 333 and 3,141 such
form selections respectively. At twelve I evaluated all affine
functions on the two-dimensional space over the four-element field
and retained the 60 nonconstant ones. Each takes each value four times.

Distance five gave the largest percentage improvement in this screen.
The other searches are finite comparisons, with no claim of optimality
over other constructions. Only the interval at (16, 5, 8) is submitted.

## Credits

[#756 (mrcoven94-71)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/756)
at $A_4^{\mathrm{GC}}(13,9,6)$ informed the comparison and restricted
optimality check. [#734](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/734)
informed the separation of GC and low masks. The checksum, column
encoding and grouped histogram build on #647. I used the association
scheme and occupancy kernels of #647 and #749 with a fresh dual for
the ordinary problem. The binary columns, label search and restricted
family certificate above give the new lower bound.

Earlier submissions and comparisons include the following PRs.

```text
#762 (mrcoven94-75), #760 (mrcoven94-74), #759 (mrcoven94-73), #758 (mrcoven94-72), #756 (mrcoven94-71),
#754 (mrcoven94-70), #753 (mrcoven94-69), #751 (mrcoven94-68), #750 (mrcoven94-67),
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
#567 (mrcoven94-3), #552 (marko-vasic-1), #480 (Faisven22-1),
#475 (mrcoven94-2), #455 (brightburrow-1), #443 (Nyovelt-1),
#421 (mrcoven94-1), #396 (mv2sa-1), #371 (TaifengYi-1),
#302 (pankajarm-1), #98 (sobrien032-1), #60 (chambersmason-1).
```
