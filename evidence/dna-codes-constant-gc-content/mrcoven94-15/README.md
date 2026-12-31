# 2,354,416 reverse-complement representatives at (19, 6, 9)

$$
2{,}354{,}416 \le A_4^{\mathrm{GC,RC}}(19,6,9) \le 11{,}905{,}569.
$$

Every word has length 19 with nine C or G letters. The 4,708,832 words
obtained by adjoining all reverse complements are distinct and have
minimum Hamming distance six. This improves one secondary table cell.
The exact maximum remains open.

| Source for length 19 and distance 6 | Previous lower bound | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 698,592 | 1,655,824 | 237.0% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 738,772 | 1,615,644 | 218.7% |

The 2012 comparison uses [Mikhail Levit's numerical transcription](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
The [accessible article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
gives the caption but omits the numerical cells. The 2012 benchmark
takes the best weight for each length and distance. This construction
uses weight nine throughout.

## Reproduce the explicit word list

Run `python -I run.py > result.txt` using Python 3.12. The program
uses standard-library integer arithmetic and rejects optimized execution.
The last JSON line matches `claim.json`. The first line gives the table,
parameters, list of representatives and ordered distance histogram for
the doubled code.

Each of the 19 strings in `words` stores one column of the list,
left to right. A byte contains four successive letters, low pair first,
numbered 0 through 3 in ATCG order. This decoder uses the output alone.

```python
import base64
import json
import zlib

with open("result.txt") as f:
    record = json.loads(f.readline())
cols = [zlib.decompress(base64.b64decode(s, validate=True))
        for s in record["words"]]
assert len(cols) == 19 and all(4*len(c) == record["size"] for c in cols)
for i in range(record["size"]):
    j, k = divmod(i, 4)
    print("".join("ATCG"[(c[j] >> (2*k)) & 3] for c in cols))
```

With only `run.py` mounted, the official offline Docker command took
9.598 seconds and emitted 324,473 bytes. A second run of the same
verifier under the same limits measured 98,288 KiB peak process RSS
and returned byte-identical output. Both `-O` and `-OO` exited with
status 1 and empty stdout. An independent check decoded the columns,
reconstructed both halves, verified the systematic suffix of every
parent and checked all self-distances. It reproduced every histogram
bin using a 20-bit projection that subdivides each group by one low bit.

## A shortened quaternary code

Use digits 0, 1, 2, 3 for the elements $0,1,u,u+1$ of the field
with $u^2=u+1$. Addition is XOR. Start from the
[length-20, dimension-13, distance-six code in Grassl's table](https://www.codetables.de/BKLC/BKLC.php?q=4&n=19&k=12).
Require zero at position 1, indexing from zero. Take the remaining
positions in this order and multiply them by the corresponding digits.

```text
positions   0  2  4  5  6 10 11 13 16 18 17 15 12 14  8 19  7  9  3
factors     1  2  1  1  1  3  3  1  1  1  1  2  3  3  3  3  1  1  3
```

Reduction to systematic form on the last 12 coordinates gives `ROWS`.
I searched involutions of the parent coordinates and scalings from
the dual code. This choice makes reversal followed by squaring a
symmetry and gives a full set of outer GC masks.

The verifier starts from the displayed generator rows in `run.py`.
Their binary span together with their multiples by $u$ is $P$.
Its 24 binary generators have a systematic suffix, so all $2^{24}$
words are distinct. Each generator has even high-bit parity. The
checker verifies that reversing and squaring each generator preserves
membership. This operation $T$ is a binary linear involution. Squaring
fixes 0 and 1 and exchanges 2 and 3.

The syndrome of $x$ is its XOR with the unique member of $P$ having
the same suffix. The checker finds 1,597 distinct syndromes among all
errors of weight at most two. It then checks that all 26,163 errors
of weight three avoid these syndromes. A nonzero member of weight
at most five would split into two distinct errors of the tested types
with the same syndrome. Thus the minimum distance in $P$ is at least six.

## Encoding the middle position

To the left of the middle use ATCG in digit order. To the right use
TACG. With these bijections, $T$ acts as reverse complement outside
the middle. Use this table at the middle position.

| Digit | Representative letter | Reflected digit | Mate letter | Representatives |
| ---: | --- | ---: | --- | ---: |
| 2 | A | 3 | T | 1,555,840 |
| 1 | C | 1 | G | 699,024 |
| 0 | C | 0 | G | 99,552 |

The projection key is the 18 outer high bits in positions 0 through
17, leftmost first, followed by the middle low bit in position 18.
Even parity recovers the middle high bit. Binary elimination checks
rank 19 and constructs a linear section $s$ with a five-dimensional
kernel $B$. The 32 parent words of key $i$ are $s(i)+f$ for $f\in B$.

This particular encoding can supply at most
$32(\binom{18}{9}+\binom{18}{8})=2{,}956{,}096$ representatives.
Each eligible outer mask has two possible middle low bits, each with
32 lifts, and the doubled code uses two distinct parent words per
representative. This limitation applies only to this construction.

Take every group with nine outer GC letters and middle digit 2.
Their mates have middle digit 3. A group with eight outer GC letters
has middle digit 0 or 1. The search added digit-0 groups while counting
how many digit-1 groups they excluded. It started from orientations of
mask reversal pairs and improved the count by inserting and deleting
masks. The 3,111 selected digit-0 masks in `EXTRA` are disjoint from
their reversals. The verifier needs no search trace.

Only one change can reduce the distance below six. Two parent words
at distance six with middle digits 0 and 1 may receive the same
middle letter. Their XOR has middle digit 1 and five nonzero outer
digits. The checker finds every such difference by matching each
outer triple plus the middle against all errors of weight at most
two. It obtains 210 differences with 192 distinct projected keys.

XOR those keys with the selected digit-0 keys. This forbids 21,548
digit-1 keys of outer weight eight. For each nonsymmetric reversal pair
use the smaller allowed member, skipping the pair if both are forbidden.
For 103 allowed symmetric masks, take the 16 lifts with $L(f)=0$, where
$L$ is the low bit of digit 2 of $f$ with zero-based indexing. In each
case the checker verifies that $T$ takes this half exactly onto the
other half. In total 69 of the 43,758 digit-1 keys are absent from
the doubled code. The checker tests the forbidden differences on both
sides, including these split groups.

Each occupied key therefore accounts for 32 distinct parent words,
with disjoint assignments to representatives and mates. Two different
parent words cannot give the same final word since they would agree
outside the middle and have distance at most one.

## Checking every pair

For every coordinate and base digit the verifier tabulates the actual
letters of all 32 lifts and their Watson–Crick complements. It checks
the reflected mapping, alphabet, GC membership and round-trip packing.
Each group contributes either all 32 letters to a column or its first
16. The verifier checks 19 columns and weight nine on both sides.
A comparison mask for each pair of mirror positions tests each word
against its own reverse complement. The middle always differs. At
least three unequal mirror pairs give self-distance at least seven.

The verifier also checks the entire ordered distance distribution,
covering all 11,086,547,047,696 unordered pairs off the diagonal.
For each occupied key $i$ put $a_i=1$ and let $b_i$ be 1 for
representatives, $-1$ for mates and zero for split groups. Both
arrays vanish at empty keys. For either array $v$ the Walsh transform
$H$ computes the correlation

$$
R_v(k)=2^{-19}H((Hv)^2)(k)=\sum_i v_i v_{i\mathbin{\mathrm{XOR}}k}.
$$

This follows by expanding the square and summing binary characters.
The verifier checks exact division. It packs independent entries
into 32-bit lanes for the first transform and 64-bit lanes for the
second. A lane holds its value plus $2^{w-3}$ for lane width $w$.
The magnitudes are at most $2^{19}$ and $2^{57}$ respectively, since
each pass adds or subtracts at most $2^{19}$ inputs. The bias keeps
the intermediate sums and differences in the same lanes.

For each ordered pair of keys at XOR $k$, any fixed difference
$s(k)+f$ occurs 32 times, once per starting lift. If the middle high
bit changes, all middle letters differ. Otherwise equal signs mean
equal middle letters. A full group paired with a split group has
zero total sign product for each difference. Two split groups give
sign product $(-1)^{L(f)}$ by linearity. If $p(k)$ counts the ordered
pairs of split groups at XOR $k$, the number of equal middle letters
for this difference in the same-class case is

$$
16\big(R_a(k)+R_b(k)+(-1)^{L(f)}p(k)\big).
$$

Subtract that number from $32R_a(k)$ to get the unequal count.
The checker adds these counts to the bins for the outer distance
and one more, respectively. Six lookup tables each cover three
outer positions. One byte per lift suffices because the outer
distance never exceeds 18. The calculation also checks the minimum
over every nonzero parent difference.

The histogram has 4,708,832 diagonal entries, zero at distances one
through five and 3,670,767,424 ordered pairs at distance six. The
checker verifies all bins, their parity and the total.

## Integer association-scheme LP dual

Any code of size 11,905,570 would double to $m=23{,}811{,}140$ distinct
words at distance at least six. Reverse complement preserves distance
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

Let $F$ be the weighted sum of the 346 active kernels. Its diagonal
value is 263363788799999571882409021440000. The maximum over all 406
triples with $0\le r\le9$, $0\le j\le u$, $0\le t\le v$ and
$2r+j+t\ge6$ is 1705593631462909267968000. Hence the total is at most
$mF(0,0,0)+m(m-1)\max F$ using this off-diagonal maximum.
The weighted occupancy bounds alone exceed that cap by
265646343498310483040900284416000. The other totals are nonnegative,
a contradiction.

## Credits and overlap

Gaborit–King (2010) and Aboluion–Smith–Perkins (2012) provide the
benchmarks and earlier linear and involution methods. I adapted the
middle-letter construction, verification code, signed Walsh calculation
and integer LP proof from [#619 (mrcoven94-11)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/619).
Here the parent, symmetry, group selection and certificate weights
change for distance six. The triple syndrome test covers differences
of weight five. The packed Walsh transform evaluates many sums at once.

Related verification and construction work includes
[#636 (mrcoven94-14)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/636),
[#630 (mrcoven94-13)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/630),
[#625 (mrcoven94-12)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/625)
and [#614 (mrcoven94-10)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/614).
Earlier symmetry, counting and occupancy methods include
[#609 (mrcoven94-9)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/609),
[#598 (mrcoven94-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/598),
[#595 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/595)
and [#583 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/583).
Related contributions include
[#581 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/581),
[#579 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/579),
[#567 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/567),
[#552 (marko-vasic-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/552),
[#475 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/475)
and [#421 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421).
[#443 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/443)
addresses (20, 16, 10).

I checked all 39 entries of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
and the 23 matching open PRs #60, #98, #302, #371, #396, #421, #443,
#455, #475, #480, #552, #567, #579, #581, #583, #595, #598, #609,
#614, #619, #625, #630 and #636. None claimed the reverse-complement cell
(19, 6, 9).
