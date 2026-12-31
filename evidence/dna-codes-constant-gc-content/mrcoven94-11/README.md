# 9,698,816 reverse-complement words at (19, 5, 9)

$$
9{,}698{,}816 \le A_4^{\mathrm{GC,RC}}(19,5,9) \le 40{,}996{,}720.
$$

Every word has length 19 and exactly nine C or G letters. The minimum
Hamming distance among all 19,397,632 words in the code and its reverse
complement is five. This improves a secondary cell of the table. The
exact maximum remains open.

| Source for length 19 and distance 5 | Lower bound | Increase |
| --- | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 698,592 | 1,288.3% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 1,477,796 | 556.3% |

The 2012 table reports the maximum over GC weights. Its numerical entry
comes from [Mikhail Levit's transcription](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
The [available paper text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
includes the Table 8 caption but omits the cells. [Table XII of The Art of DNA Strings](https://www.researchgate.net/publication/304759600_The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory)
lists 738,772 for this position. I used the larger benchmark and rounded
the increases to one decimal place.

## Reproduce and decode the code

Run `python -I run.py > result.txt` with Python 3.12. The program uses
standard-library integer arithmetic, takes no input, and rejects optimized
execution. The last line matches `claim.json`.

The first JSON line gives the table, parameters and complete word list.
The 19 entries in `words` are columns in left-to-right order. Each is
Base64 of a zlib stream of packed letters. Each byte holds four letters,
least significant pair first, with A, T, C, G numbered 0 through 3.
This decoder needs no generator matrix or search results.

```python
import base64, json, zlib
with open("result.txt") as f:
    record = json.loads(f.readline())
cols = [zlib.decompress(base64.b64decode(s, validate=True))
        for s in record["words"]]
assert len(cols) == 19 and all(4*len(c) == record["size"] for c in cols)
for i in range(record["size"]):
    j, k = divmod(i, 4)
    print("".join("ATCG"[(c[j] >> (2*k)) & 3] for c in cols))
```

The official offline Docker run with only `run.py` mounted took 7.016
seconds and emitted 587,494 bytes. A second run produced identical
output and measured 105,640 KiB peak process RSS. Both `-O` and `-OO`
exited with status 1. An independent check decoded the packed columns,
verified all representatives and mates, and reproduced the full distance
histogram using a 20-bit projection that splits every group in half.

## Parent code and reflection

Use digits 0, 1, 2, 3 for $0,1,u,u+1$ with $u^2=u+1$ over the binary
field. Addition is XOR. Start from the length-21 constacyclic parent
in [Grassl's entry for the quaternary 19, 13, 5 code](https://www.codetables.de/BKLC/BKLC.php?q=4&n=19&k=13).
Take the 15 shifts of `3130131` padded with zeros to length 21.
In their span require zeros at positions 1 and 19, counting from zero,
then delete those positions. Multiply the remaining coordinates in
order by the digits of `3233133121312212232`. Reduction to systematic
form on the last 13 digits gives `ROWS`.

The checker works directly with the binary span $P$ of these rows
and their multiples by $u$. The systematic suffix identifies each of
the $2^{26}$ words uniquely. Every generator has even high-bit parity.
The verifier checks on this basis that reversing and squaring all digits
preserves $P$. This map $T$ is a binary linear involution. Squaring fixes
0 and 1 and exchanges 2 and 3.

The syndrome of a vector is its XOR with the unique parent word having
the same suffix. All $1+3(19)+9\binom{19}{2}=1597$ errors of weight at
most two have distinct syndromes. A nonzero parent word of weight at
most four would split into two distinct such errors with equal syndrome.
Thus every pair of distinct parent words has distance at least five.

## Middle letters and the selected groups

Outside the middle, use A, T, C, G for digits 0 through 3 on the left
and T, A, C, G on the right. These bijections make $T$ act as Watson–Crick
reverse complement on the outer positions. Use the following assignments
in the middle.

| Representative digit | Letter | Mate digit | Mate letter | Representatives |
| ---: | --- | ---: | --- | ---: |
| 2 | A | 3 | T | 6,223,360 |
| 1 | C | 1 | G | 2,790,144 |
| 0 | C | 0 | G | 685,312 |

Project a parent word onto its 18 outer high bits, leftmost first
and least significant first, followed by the middle low bit. Even
parity determines the missing high bit. Binary elimination checks rank
19 and produces a linear section $s$ and a kernel $B$ of size 128.
Each group has the form $s(i)+B$. An outer mask of weight nine
requires middle digit 2 or 3. Weight eight requires 0 or 1.

Take every digit-2 group. For digit 0 take all 128 lifts of each of
the 5,354 masks in `EXTRA`. These masks are disjoint from their reversals.
I found them by searching over orientations of reversal pairs, first
requiring a digit-1 choice on every nonsymmetric mask pair, then
allowing omissions when they freed enough digit-0 groups.

The only possible decrease below five is a parent pair at distance
five whose middle digits 0 and 1 receive the same letter. The checker
finds all 81 possible differences by matching syndromes of two outer
errors of weight two against the syndrome of middle digit 1. Every
such difference occurs because its four outer positions can be split
into two pairs. There are 79 different projections.

XOR these projections with every extra mask. Among weight-eight
masks, 21,682 are forbidden for digit-1 representatives. For each
nonsymmetric reversal pair use its smaller allowed member, omitting
the pair if both are forbidden. Of the 126 symmetric masks, 84 are
allowed. For each of those take $s(i)+f$ for the 64 elements $f\in B$
with $L(f)=0$, where $L$ is the XOR of the low bits at positions 12
and 13. The checker verifies that $T$ takes these 64 words onto the
other half. All remaining occupied groups are full. It checks the
forbidden differences on both the representative and mate sides.

## Exhaustive verification

Each selected parent group and its reflection occupy distinct projection
keys except at the verified half splits. Within a group all lifts are
distinct. Coincident final words would agree in every outer digit,
forcing parent distance at most one. Thus all final words are distinct.

For each column and base digit, the checker tabulates the literal
letters for all 128 lifts and computes their Watson–Crick mates. It
checks the reflected digit mapping, alphabet, uniform GC membership
and round-trip packing. Each emitted group uses either the full block
or its first 64 entries. The checker requires 19 columns and GC weight
nine on both sides. A 128-bit comparison mask per mirror pair checks
every self-mate distance. The middle always differs and each unequal
mirror pair contributes two, so two unequal pairs suffice.

### Counting all 188,134,053,904,896 unordered pairs

The verifier independently computes the ordered distance histogram.
For each occupied group set $a_i=1$. Let $b_i=1$ for representatives,
$-1$ for mates and zero for a split group. Both arrays vanish on empty
groups. For each array $v$ the Walsh transform computes

$$
R_v(k)=2^{-19}H((Hv)^2)(k)=\sum_i v_i v_{i\mathbin{\mathrm{XOR}}k}.
$$

This follows by summing binary characters, which cancel at every
nonzero argument. The checker verifies exact division. For each group
pair at difference $k$, each of the 128 differences $s(k)+f$ occurs
128 times, once for each first word.

When the middle high bit of the difference is one, the middle letters
always differ. Otherwise the letters agree precisely for equal signs.
For a full group paired with a split group the sign products sum to
zero at every lift. For two split groups their product is always
$(-1)^{L(f)}$ by linearity of $s$ and $L$. If $p(k)$ counts ordered
split-group pairs at difference $k$, the number of equal-middle
pairs for this lift in the same-class case is therefore

$$
64\big(R_a(k)+R_b(k)+(-1)^{L(f)}p(k)\big).
$$

Subtract that count from $128R_a(k)$ to obtain the unequal count.
For each lift the checker adds the equal count at the outer distance
and the unequal count one distance higher. Six tables count mismatches
on three outer positions apiece. Their integer sum stores one byte
per lift, with no carries since the maximum is 18. This also checks
the minimum weight across every nonzero parent difference.

The histogram has 19,397,632 diagonal entries, zero at distances
one through four and 6,451,223,040 ordered pairs at distance five.
The checker verifies every bin, parity and total.

## Integer upper certificate

Any code of size 40,996,721 would double to $m=81{,}993{,}442$ distinct
words at distance at least five. Reverse complement preserves distance
and weight, and all cross distances are positive. A larger code would
contain a subset of that size. The following argument applies to every
such doubled code, without assuming any construction or linearity.

In an ordered pair let $r$ positions change from GC to AT. Exactly
$r$ change in the opposite direction. There are $u=9-r$ common GC
positions and $v=10-r$ common AT positions. Write $j,t$ for mismatches
in these two sets, giving distance $2r+j+t$.

### Nonnegative kernel totals

Select $a$ GC and $b$ AT positions, disjointly. A word's feature is
zero if any required class fails. Otherwise multiply signs of the
selected letters, with opposite signs within each class. On the
remaining positions choose an ordered list of $\ell$ disjoint ordered
pairs $(i,k)$ and multiply the feature by $g_i-g_k$ for each, with
$g_i$ the word's GC indicator.

Sum the products of the two words' features over all choices and
divide by $2^\ell$. Summed over all ordered word pairs, including
the diagonal, this is a positive multiple of a sum of squares.
Define $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and use $(x)_i$ for a
falling factorial. The kernel is zero if $a>u$ or $b>v$, and otherwise
equals

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^\ell(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

The Krawtchouk factors sum the signs. Each remaining position pair
contributes $+1$ for common GC paired with common AT, $-1$ for
opposite changes, and zero otherwise. Either order gives the same
product, accounting for the normalization. Choosing the $i$ negative
pairs and assigning distinct positions yields the sum.

### Integer occupancies

Fix letters on $a$ GC and $b$ AT positions, then only classes on
$c$ further GC and $d$ further AT positions. The number of such
specifications shared by two words is

$$
G_{abcd}=\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d},
$$

with zero for impossible choices. Its total is the sum of squared
occupancies. The number of specifications $L$ and total hits $Q$ are

$$
L=\binom{19}a\binom{19-a}b\binom{19-a-b}c\binom{19-a-b-c}d2^{a+b},
\qquad Q=m\binom9a\binom{10}b\binom{9-a}c\binom{10-b}d.
$$

Write $Q=qL+e$ with $0\le e<L$. Each integer occupancy $h$ satisfies
$(h-q)(h-q-1)\ge0$. Summing yields a lower bound of
$(L-e)q^2+e(q+1)^2$ on the kernel total.

### Dual inequality

Numerical linear programming suggested the weights. The checker
uses only integers. For each pair $(a,b)$ in `DUAL` the list starts
at $\ell=0$. The keys in `CELLS` are $(a,b,c,d)$. Each positive
entry $s$ for a kernel $G$ gives multiplier $1316818944000s/G(0,0,0)$.
The verifier checks divisibility and the allowed indices.

Let $F$ be the weighted sum of the 384 active kernels. Its diagonal
value is 2633637888000001104771589447680000. The maximum over all 418
triples with $0\le r\le9$, $0\le j\le u$, $0\le t\le v$ and
$2r+j+t\ge5$ is 2597382350954496000. Hence the total is at most
$mF(0,0,0)+m(m-1)\max F$ using this off-diagonal maximum.
The weighted occupancy bounds alone exceed that cap by
4957684869690591463828772683776000. The other totals are nonnegative,
a contradiction.

## Credits and overlap

The construction builds on Gaborit and King's linear methods and
the involution searches of Aboluion, Smith and Perkins. The parent
construction and middle-letter assignment build on
[#614 (mrcoven94-10)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/614).
The signed correlation above accounts for the two halves of a split
group without listing individual pairs. The occupancy kernels come from
[#609 (mrcoven94-9)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/609).
The Walsh and integer certificate methods also build on
[#598 (mrcoven94-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/598),
[#595 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/595)
and [#583 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/583).

Related counting and construction work includes
[#581 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/581),
[#579 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/579),
[#567 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/567),
[#552 (marko-vasic-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/552),
[#475 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/475)
and [#421 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421).

The final open-PR check covered #60, #98, #302, #371, #396, #421,
#443, #455, #475, #480, #552, #567, #579, #581, #583, #595, #598,
#609 and #614. I also checked all 39 entries in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
None claimed this reverse-complement cell.
