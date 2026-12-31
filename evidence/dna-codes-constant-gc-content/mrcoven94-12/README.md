# 506,107,008 reverse-complement words at (19, 3, 9)

$$
506{,}107{,}008 \le A_4^{\mathrm{GC,RC}}(19,3,9)
\le 1{,}041{,}804{,}737.
$$

This certificate improves one secondary cell. Every word has nine C or G
letters. The 1,012,214,016 words in the code and its reverse complement
are distinct and have minimum Hamming distance three. The exact maximum
remains open.

| Benchmark | Previous lower bound | Increase |
| --- | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 47,102,080 | 974.5% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 47,102,080 | 974.5% |

The increase is 459,004,928 words. The 2012 comparison uses
[Mikhail Levit's transcription](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It covers all 170 entries and places (19, 3) among the unchanged cells.
[Table XII of The Art of DNA Strings](https://www.researchgate.net/publication/304759600_The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory)
independently reports 47,102,080 there. The accessible version of the
[2012 article](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
did not expose the numerical cells of Table 8.

## Reproduction and explicit list

Run `python -I run.py > result.txt` with Python 3.12. Only the standard
library is needed. The checker uses integer arithmetic throughout and
exits with status 1 under either `-O` or `-OO`. The last line matches
`claim.json`. The first line includes the parameters, a lossless dictionary
encoding of every representative and the ordered distance histogram of
the doubled code.

Each four-byte group record holds a three-byte GC mask and a one-byte
index into the dictionary. Each dictionary entry is a sorted list of
low masks, stored by differences starting at zero. The numbers are
little-endian. Bit zero denotes the leftmost position. The decoder
below needs only the first output line, with no checksums or search.

```python
import base64
import json
import zlib
from itertools import accumulate

def raw(s):
    return zlib.decompress(base64.b64decode(s, validate=True))

def read24(b, i):
    return int.from_bytes(b[i:i+3], "little")

def decode(record):
    words = record["words"]
    blocks = []
    for s in words["low_blocks"]:
        b = raw(s)
        assert len(b) % 3 == 0
        blocks.append(list(accumulate(read24(b, j) for j in range(0, len(b), 3))))
    rows = raw(words["groups"])
    assert len(rows) == 4 * 92378
    assert sum(len(blocks[i]) for i in rows[3::4]) == record["size"]
    for j in range(0, len(rows), 4):
        g = read24(rows, j)
        for t in blocks[rows[j+3]]:
            yield "".join("ATCG"[2*((g >> i) & 1) + ((t >> i) & 1)]
                          for i in range(19))

with open("result.txt") as f:
    record = json.loads(f.readline())
for word in decode(record):
    print(word)
```

The official offline Docker run with only `run.py` mounted took 3.450 s
and emitted 545,308 bytes. A separate run in the same sandbox measured
37,372 KiB peak process RSS and produced identical bytes. Both optimized
runs exited with status 1. As an independent check I decoded the output,
tested every self-mate and checked the low-mask XORs of weight at most
two within and between compatible GC groups. This reproduced the minimum
distance and the count of 51,968 self-mates at distance three.

## Construction

Number coordinates 0 through 18. The digit $2g_i+t_i$ indexes ATCG
from zero. Thus $g$ indicates GC and complement toggles $t$. Put
$X=\{0,1,2,3,15,16,17,18\}$ and $Y=\{4,\ldots,14\}$.
For each word require $|g|=9$ and a four-bit checksum of zero,

$$
\bigoplus_{i:g_i=1} A_i = \bigoplus_{i:t_i=1} B_i,
$$

using the two arrays in `run.py`. For $w=|g_Y|$ and $q=|t_X|$ require

$$
e(g)=\sum_{i=5}^8 g_i-\sum_{i=10}^{13}g_i
\equiv f_w(q)\pmod 3.
$$

| $w$ | $q=0$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1, 4, 7 | 2 | 1 | 2 | 1 | 0 | 2 | 1 | 2 | 1 |
| 2, 3, 5, 6, 8, 9 | 0 | 1 | 0 | 1 | 0 | 2 | 0 | 2 | 0 |

I searched for pairs of labels $A_i,A_i\oplus B_i$ in a 16-point
binary space. A shared label identifies a possible two-position
class exchange. I separated those exchanges into two sets. In $X$
they must flip one low bit, and in $Y$ they must change the residue.
This leaves freedom to choose the table above. Adjacent colors must
differ and reflection requires $f_w(8-q)=-f_w(q)$ modulo three.
Varying the colors with $w$ favors the larger residue classes.

Take all words satisfying the rules as the doubled code. Representatives
have $t_9=0$. The label involution $z\mapsto z\oplus\lfloor z/4\rfloor$
reverses each array and the XOR of all $B_i$ is zero. Hence reversing
both planes and flipping the low plane preserves the checksum. This
operation negates $e$, preserves $w$ and sends $q$ to $8-q$. It exchanges
representatives and mates.

The checker enumerates all $2^{19}$ low masks. For each checksum,
middle bit and $q$ it finds $64\binom{8}{q}$ masks. For every one of the
92,378 GC masks, it takes the appropriate low lists and checks that
reversing and complementing gives exactly the required opposite lists.
There are 96 distinct representative blocks. The checker tests the
alphabet and GC membership in each column, the length, the two weights,
the uniqueness of masks and low entries, and the packed data round trip.
Different high masks cannot share a word. The middle bit separates the
two sides.

### Short distances and self-mates

A single low flip changes the checksum since every $B_i$ is nonzero.
Two low flips can cancel only for equal $B_i,B_j$. These occur only
between $X$ and $Y$, so $q$ changes by one and $e,w$ stay fixed.
The adjacent colors differ.

Every remaining possibility at distance at most two must exchange a
GC and an AT position $i,j$. The checker tries all four choices of
low flips $u,v$ and tests

$$
A_i\oplus A_j\oplus u B_i\oplus v B_j=0.
$$

Every cancellation either lies in $X$ with $u+v=1$, or lies in $Y$
with different residue coefficients at the two positions. In the
first case only $q$ changes among $q,e,w$. In the second case only
$e$ changes. Both violate the color rule.

The checker also tests every word against its own mate with packed
column comparisons. The middle contributes one. A mirror pair adds
two exactly when the high bits differ or the low bits agree. For
palindromic high masks the checker requires a low agreement somewhere.
For one unequal high pair it counts low agreements outside that pair.
Two or more unequal high pairs already give distance at least five.

## Counting all 512,288,606,587,317,120 unordered pairs

The program independently computes all 20 bins of the ordered distance
histogram, including the diagonal. Give a pair at distance $d$ weight
$z^d$. To impose checksum zero on each word, use the identity
$[s=0]=\frac1{16}\sum_p(-1)^{p\cdot s}$ on four-bit vectors.

Only equal characters on the two words survive. Indeed the $B_i$ in
$Y$ span the binary space, as checked. For unequal characters some
$i\in Y$ gives different signs. Flipping both low bits there preserves
distance and the color conditions while reversing the product sign.
The surviving terms still carry the original divisor $16^2$.

For each common character $p$, the recurrence on $X$ tries all 16
ordered digit pairs at each position. It tracks both GC counts and
both low weights in four base-nine digits. Each side with $a$ GC
positions in $X$ needs type $(9-a,f_{9-a}(q))$ in $Y$. The verifier
sums the resulting polynomials by these two types.

For every XOR $\delta$ of two high masks on $Y$, the checker counts
all ordered high pairs by type. Let $r$ count positions where
$(-1)^{p\cdot B_i}=-1$. At an unequal high position the four low pairs
give zero in total if that sign is negative, and $4z$ otherwise. At
an equal high position they give $2-2z$ or $2+2z$ respectively. Thus
unless the term vanishes, the remaining multiplier for $d=|\delta|$ is

$$
(-1)^{p\cdot A(\delta)}(4z)^d(2-2z)^r(2+2z)^{11-r-d},
$$

where $A(\delta)$ denotes the XOR of labels selected by $\delta$ on $Y$.
Evaluation at $z=2^{96}$ uses signed integers. After exact division the
coefficients count pairs and are each at most $(2M)^2<2^{96}$, so
base-$2^{96}$ extraction recovers them exactly. The histogram has
1,012,214,016 diagonal entries, zeros at one and two, and
171,439,815,936 ordered pairs at three. Its sum is $(2M)^2$.

## Upper bound for arbitrary codes

Suppose there were 1,041,804,738 representatives. Reverse complement
is an isometry preserving GC weight, and all cross distances are at
least three. Doubling gives $m=2{,}083{,}609{,}476$ distinct words.
A larger code would contain a subset of the assumed size.

For an ordered pair, let $r$ positions change from GC to AT. Exactly
$r$ change back. There are $u=9-r$ common GC and $v=10-r$ common AT
positions. Let $j,t$ count disagreements in these respective sets.
The Hamming distance is $2r+j+t$.

### Association scheme kernels

Choose $a$ GC and $b$ AT coordinates disjointly. Give a word feature
zero if the requirements fail. Otherwise multiply the low-bit signs
$(-1)^{t_i}$ there. From the unused coordinates choose an ordered
list of $\ell$ disjoint ordered pairs $(i,k)$ and multiply the feature
by $g_i-g_k$ for each. Sum the products of the two words' features
over all choices and divide by $2^\ell$. The total over ordered word
pairs, diagonal included, is a sum of squares divided by $2^\ell$.

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and $(x)_i$ for a falling
factorial. The resulting kernel vanishes for $a>u$ or $b>v$. Otherwise
it is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^\ell(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

The first two factors sum the signs. A position pair contributes
$+1$ when it joins common GC to common AT and $-1$ when it joins
opposite changes. Both orders contribute equally. Choosing which
$i$ pairs are negative and assigning distinct coordinates gives the sum.

### Integer occupancy inequalities

Fix letters on $a$ GC and $b$ AT positions. The number of such patterns
shared by the two words is $G_{ab}=\binom{u-j}{a}\binom{v-t}{b}$.
The two entries of `CELLS` use $(a,b)=(8,0),(8,5)$, with the two
additional class-only counts both zero. There are
$L=\binom{19}{a}\binom{19-a}{b}2^{a+b}$ patterns with a total of
$Q=m\binom9a\binom{10}b$ hits. The kernel total is the sum of squared
pattern occupancies. Write $Q=qL+e$ with $0\le e<L$. Each occupancy
$h$ satisfies $(h-q)(h-q-1)\ge0$, so the total is at least
$(L-e)q^2+e(q+1)^2$.

### Exact dual check

Numerical linear programming supplied candidate coefficients. Only
integer inequalities enter the proof. Each row in `DUAL` is indexed
by $(a,b)$ and starts at $\ell=0$. For every active kernel $G$ with
stored value $s$, the multiplier is $1316818944000s/G(0,0,0)$.
The checker verifies the ranges, positivity and exact divisibility.

For the sum $F$ of the 419 weighted kernels, the checker computes

$$
F(0,0,0)=274373642760782822713023200165707776000,
\qquad \max_{2r+j+t\ge3}F(r,j,t)=19752284160000.
$$

The maximum covers all 433 allowed off-diagonal types. The total over
the doubled code is at most $mF(0,0,0)+m(m-1)\max F$ using this
off-diagonal maximum. The two weighted occupancy lower bounds alone
exceed that cap by 476497464250193938844621948145106944000.
The remaining kernel totals are nonnegative. This contradiction
proves the stated upper bound.

## Credits and overlap

The checksum search builds on the linear and involution methods of
Gaborit–King (2010) and Aboluion–Smith–Perkins (2012). The packed
witness and dual verification build on
[#619 (mrcoven94-11)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/619)
and [#614 (mrcoven94-10)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/614).
The integer occupancy and Walsh methods draw on
[#609 (mrcoven94-9)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/609),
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

The open-PR check covered #60, #98, #302, #371, #396, #421, #443,
#455, #475, #480, #552, #567, #579, #581, #583, #595, #598, #609,
#614 and #619. I also checked all 39 entries of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
None claimed the (19, 3, 9) reverse-complement cell.
