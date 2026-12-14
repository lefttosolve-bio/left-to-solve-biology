# 638,112 reverse-complement words at (17, 5, 8)

$$
638{,}112 \le A_4^{\mathrm{GC,RC}}(17,5,8) \le 3{,}266{,}701.
$$

Each word contains exactly eight C or G letters. The minimum distance
among all 1,276,224 words in the code and its reverse complement is
five. This improves a secondary cell in the table. The exact maximum
remains open.

| Source for length 17, distance 5 | Lower bound | Increase |
| --- | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 97,450 | 554.8% |
| [Aboluion, Smith and Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 97,520 | 554.3% |

The second comparison uses the reported maximum over GC weights.
I checked the number in [Mikhail Levit's transcription](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
and [Table XII of The Art of DNA Strings](https://www.academia.edu/75932456/The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory).
Both percentages are rounded to one decimal place.

## Checking the result and reading the list

Run `python -I run.py > result.txt` with Python 3.12. The verifier
reads no files, uses the standard library with integer arithmetic and
rejects both optimization flags. Its last line matches `claim.json`.

The first JSON line contains the parameters and the complete codeword
list in compressed form. The 10,847,904 ASCII letters are stored by
column to keep stdout below the limit. Field `words` contains Base64
of a zlib stream. After decompression, byte $jM+i$ is letter $j$ of
word $i$, starting at zero. The verifier decompresses the stream and
checks every column against the verified words. To print the list
without running the construction again, use the following Python code.

```python
import base64, json, zlib
with open("result.txt") as f:
    record = json.loads(f.readline())
m = record["size"]
data = zlib.decompress(base64.b64decode(record["words"], validate=True))
assert len(data) == m * record["n"]
for i in range(m):
    print(data[i::m].decode("ascii"))
```

The official offline Docker command with only `run.py` mounted took
9.02 seconds and printed 200,987 bytes. A separate run measured 65,272
KiB peak process RSS and produced identical output. Both `-O` and
`-OO` exited with status 1.

## The parent code

I used the Kschischang–Pasupathy length-21 construction listed in
[Grassl's entry for the quaternary 17, 11, 5 code](https://www.codetables.de/BKLC/BKLC.php?q=4&n=17&k=11).
The shortening positions and column scalings were chosen to preserve
a reflection and impose even GC parity.

The digits 0, 1, 2, 3 denote $0,1,u,u+1$ with $u^2=u+1$. Addition
is XOR. Starting at position zero, take the 15 shifts of the coefficient
string `3130131` padded with zeros to length 21. Shorten their span at
positions 0, 2, 18, 20 by requiring zeros there and deleting those
positions. Multiply the surviving columns in order by the digits
of `32212331112231332`. Systematic reduction on the last eleven
positions gives `ROWS`.

The verifier uses the resulting binary span $P$ directly. Its 22
generators are the rows and their multiples by $u$. The systematic
suffix proves injectivity. The checker enumerates all $2^{22}$ possible
differences and finds minimum nonzero weight five. It also checks on
each generator that reversing and squaring the digits preserves $P$.
Call this binary linear involution $T$. Squaring fixes 0 and 1 and
exchanges 2 and 3.

GC membership is the high bit. Projection onto the 17 high bits and
the central low bit has binary rank 17. Every high-bit pattern has
even weight, since the scaled columns sum to zero in every row.
Thus each even pattern and choice of central low bit occurs 32 times.
The checker obtains these groups of 32 by binary elimination. We use
only words with eight high bits set.

## Assigning the middle letter

For the first eight positions map digits 0 through 3 to A, T, C, G.
For the last eight use T, A, C, G. Under these maps $T$ acts as
reverse complement on all 16 outer positions.

| Middle digit | Middle letter in the list | Number of representatives |
| --- | --- | ---: |
| 2 | C | 366,080 |
| 1 | A | 205,920 |
| 0 | A | 66,112 |

Take every eligible digit-2 word. Its image under $T$ gets G at
the center. For digits 1 and 0 the member we choose gets A and its
image gets T. This is the only position where two different digits
can receive the same letter. A violation would require a digit-0
and a digit-1 word at original distance five, both assigned A or
both assigned T.

Write the 16 outer high bits as a mask, starting at the left with
the least significant bit. The 2,066 masks in `EXTRA` specify the
digit-0 representatives. Each supplies all 32 words. The set is
disjoint from its reversal. I found the masks by orienting reversal
pairs of weight-eight masks, then changing orientations to increase
the number of digit-0 masks whose distance-five neighbors all fit
on the other side. The certificate needs only the final masks.

There are 42 weight-five differences with central digit 1. Project
them onto the outer masks, retaining multiplicity in an array $g$.
Let $f$ indicate `EXTRA`. The unnormalized Walsh transform $H$ gives

$$
H((Hf)(Hg))(z)=2^{16}\sum_x f(x)g(x\mathbin{\mathrm{XOR}}z).
$$

This follows by summing the characters $(-1)^{a\cdot b}$ over $a$,
which gives zero unless $b=0$. The positive entries of weight eight
identify 6,336 forbidden masks for digit-1 representatives. The
checker verifies that no forbidden mask has a forbidden reversal.

For digit 1 choose the allowed side of each mask pair, preferring
the smaller integer if both are allowed. At the 70 palindromic masks
choose the smaller packed word in each orbit of $T$, with the
leftmost digit least significant. The checker verifies that these
orbits have size two. This gives half of all digit-1 words. The
same-letter conflicts on the T side are reflections of conflicts
on the A side.

## Exhaustive distance verification

The verifier builds Watson–Crick mates directly and checks them
against the encoded reflections. It checks the length, alphabet
and GC weight of every word and mate. A bitmap of systematic suffixes
checks that all parent words used are distinct. Equal final words
would have equal outer digits and hence parent distance at most one,
which is impossible. The verifier checks all 638,112 self-mate
distances directly. Exactly 1,120 equal five.

For every included digit-0 word on either side the checker tests
all 42 possible dangerous differences against the digit-1 bitmap.
These 5,553,408 lookups rule out every possible loss below five.
The other pairs are covered by the exhaustive parent difference check.

A second calculation counts all 814,373,210,976 unordered pairs by
their final distance. Project onto the outer high bits and central
low bit. Even parity recovers the missing high bit, so each projected
value has 32 lifts. For two groups with at least one full group,
each lift of the projected difference occurs equally often. In fact
for a fixed member on the other side, XOR with the full group is a
bijection onto the 32 lifts.

The function `spectrum` uses Walsh autocorrelation of the projected
counts to count ordered pairs at each projected difference. It
does this once for all words and separately for equal middle letters.
The all-word groups are full. For each middle letter the checker
subtracts the autocorrelation of its partial groups, then restores
those partial-to-partial pairs by direct enumeration. Each remaining
count is divided equally among the 32 lifts to tally outer distances.
Pairs with unequal middle letters add one to the outer distance.
The histogram includes 1,276,224 diagonal pairs, zero at distances
one through four, and 223,887,296 ordered pairs at distance five.
The checker verifies the full histogram and its total.

## Integer upper certificate

Any code of size 3,266,702 would double to $m=6{,}533{,}404$ distinct
words at distance at least five. Reverse complement preserves distance
and weight, and all cross distances are positive. A larger code would
contain a subset of that size. The following argument applies to every
such doubled code, without assuming any construction or linearity.

In an ordered pair let $r$ positions change from GC to AT. Exactly
$r$ change in the opposite direction. There are $u=8-r$ common GC
positions and $v=9-r$ common AT positions. Write $j,t$ for mismatches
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
L=\binom{17}a\binom{17-a}b\binom{17-a-b}c\binom{17-a-b-c}d2^{a+b},
\qquad Q=m\binom8a\binom9b\binom{8-a}c\binom{9-b}d.
$$

Write $Q=qL+e$ with $0\le e<L$. Each integer occupancy $h$ satisfies
$(h-q)(h-q-1)\ge0$. Summing yields a lower bound of
$(L-e)q^2+e(q+1)^2$ on the kernel total.

### Dual inequality

Numerical linear programming suggested the weights. The checker
uses only integers. For each pair $(a,b)$ in `DUAL` the list starts
at $\ell=0$. The keys in `CELLS` are $(a,b,c,d)$. Each positive
entry $s$ for a kernel $G$ gives multiplier $14631321600s/G(0,0,0)$.
The verifier checks divisibility and the allowed indices.

Let $F$ be the weighted sum of the 277 active kernels. Its diagonal
value is 2926264320000001255001610240000. The maximum over all 308
triples with $0\le r\le8$, $0\le j\le u$, $0\le t\le v$ and
$2r+j+t\ge5$ is 86285803748265780019200. Hence the total is at most
$mF(0,0,0)+m(m-1)\max F$ using this off-diagonal maximum.
The weighted occupancy bounds alone exceed that cap by
5532906429638453073698109849600. The other totals are nonnegative,
a contradiction.

## Credits and overlap

The construction builds on Gaborit and King's linear methods and
the involution searches of Aboluion, Smith and Perkins. The middle
letter assignment and partially specified occupancy kernels extend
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
#443, #455, #475, #480, #552, #567, #579, #581, #583, #595, #598
and #609. I also checked all 39 entries in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
None claimed this reverse-complement cell.
