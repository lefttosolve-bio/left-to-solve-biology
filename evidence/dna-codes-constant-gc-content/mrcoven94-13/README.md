# 94,752,768 reverse-complement representatives at (19, 4, 9)

$$
94{,}752{,}768 \le A_4^{\mathrm{GC,RC}}(19,4,9)
\le 286{,}706{,}721.
$$

The code adds 71,105,008 representatives to the previous lower bound.
Each word has length 19 and nine letters in C or G. Together with their
reverse complements, the representatives form a set of 189,505,536
distinct words of minimum Hamming distance four. This result improves
one secondary cell. The exact maximum remains open.

| Benchmark | Lower bound | Increase |
| --- | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 23,647,760 | 300.7% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 23,647,760 | 300.7% |

For 2012 I used [Mikhail Levit's comparison of the two tables](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It covers all 170 reverse-complement entries and lists 33 increases,
no decreases and 137 unchanged entries. Row 19, distance four is
unchanged. The [accessible article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
omits the numerical cells of Table 8.

## Run the certificate and read the list

Run `python -I run.py > result.txt` with Python 3.12. The verifier
uses standard-library integers, takes no input and exits with status
1 under either optimization flag. The final JSON line matches
`claim.json`. The first line contains the table, parameters, complete
list of representatives and ordered distance histogram of the doubled
code.

The list uses dictionary compression. Each four-byte record contains
a three-byte GC mask and a one-byte index into 128 lists of low masks.
The lists store successive differences in three bytes each, starting
from zero. Integers are little-endian. Position zero is the leftmost
letter and the least significant bit. The following decoder reads only
the output. It needs no generator or checksum labels.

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
        assert len(b) == 3 * 2048
        blocks.append(list(accumulate(read24(b, j) for j in range(0, len(b), 3))))
    rows = raw(words["groups"])
    assert len(blocks) == 128 and len(rows) == 4 * 46266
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

The official offline Docker run with only `run.py` mounted took 2.933 s
and emitted 395,343 bytes. A separate run under the same resource
limits measured 30,772 KiB peak process RSS and gave byte-identical
output. Both `-O` and `-OO` exited with status 1 and empty stdout.

I also decoded the output independently and checked all representatives
against their mates. The minimum self-distance was five, attained by
123,520 representatives. The independent check indexed the low lists
and their reverse complements, then tested all low XORs that could
give distance below four for each compatible pair of high masks.
All 4,336,332 block comparisons passed.

## Construction

Write a word as two 19-bit masks $g,t$. At position $i$, use the
zero-based entry $2g_i+t_i$ of ATCG. The GC mask is exactly $g$, and
complement flips $t$. For a label array $L$ define
$L(x)=\bigoplus_{i:x_i=1}L_i$. Use the arrays `A` and `B` in `run.py`.
The doubled code consists of all solutions of

$$
|g|=9,\qquad A(g)\mathbin{\mathrm{XOR}}B(t)=112.
$$

The representatives have $t_9=0$. I searched for labels in mirror
pairs, keeping the low labels distinct and excluding zero sums of
three low labels. For each pair of positions I counted the choices
of endpoint labels from $\{A_i,A_i\oplus B_i\}$ whose XOR lay in
$\{0,B_0,\ldots,B_{18}\}$. Simulated annealing changed one mirror
pair at a time until this count vanished. The search is unnecessary
for verification.

The top bit of $A_i$ is one on positions 0 through 5 and 13 through
18. All $B_i$ are below 128. Thus a GC mask must have an even number
of ones on those twelve outer positions. This split leaves

$$
\sum_{k\text{ even},\ 2\le k\le 8}
\binom{12}k\binom7{9-k}=46{,}266
$$

GC masks. Enumerating the low masks with middle bit zero gives
2,048 distinct masks for each of the 128 possible seven-bit checksums.
Hence the number of representatives is $46{,}266\cdot 2{,}048$.

Let $R$ reverse 19 bits and let $T(s)=s\oplus\lfloor s/16\rfloor$.
The verifier checks $T(A_i)=A_{18-i}$ and $T(B_i)=B_{18-i}$. This
map is linear over the binary field. The XOR of all low labels is 7
and $T(112)\oplus 7=112$. Consequently $(Rg,\mathbf1\oplus Rt)$
satisfies the same equation and has the opposite middle low bit.
This operation is exactly Watson–Crick reverse complement.

For each low list the verifier forms its entire image, checks the
opposite middle bit and verifies its checksum. The image contains
2,048 distinct masks and covers its opposite bucket by bijectivity.
The verifier checks every GC mask and its image, and tests the
alphabet and GC membership of each of 19 columns for both values of
the high bit. The two masks recover every letter uniquely. Distinct
groups differ in their GC masks and the low masks in each group are
strictly increasing. The middle bit separates the two halves. The
verifier checks both the list encoding and the compression round trip.

## Exhaustion of short differences

Every two solutions have zero checksum difference. If the GC masks
agree, distance one through three would require a nonempty XOR of
at most three low labels to vanish. The checker rules out all
$19+171+969=1{,}159$ choices.

Otherwise the equal GC counts force at least two class changes, and
below distance four there must be exactly two, say $i,j$. Either low
bit there may change. The remaining positions allow at most one
additional low flip. For each of the four choices $u,v$ the checker
tests that

$$
A_i\oplus A_j\oplus uB_i\oplus vB_j
$$

is nonzero and differs from every $B_k$ with $k\notin\{i,j\}$.
These $171\cdot4\cdot18=12{,}312$ cases complete the check for every
pair, including comparisons across halves.

The self-comparison is also tested directly. Position nine contributes
one. Each mirror pair contributes two exactly when the class bits
differ or the low bits agree. Two unequal class pairs suffice. In the
remaining cases the program sums these tests for all 2,048 low masks
in parallel, one count per byte. Each byte is at most nine, so the
addition is exact.

## Counting all distances independently

The histogram counts ordered pairs and includes the diagonal. Give
a pair at distance $d$ weight $z^d$. After imposing even outer GC
parity on both words, the remaining syndrome equation uses seven bits.
For each word impose that equation by the character identity
$[s=0]=128^{-1}\sum_p(-1)^{p\cdot s}$ over binary seven-vectors.

The low labels span the seven-bit space, as checked by enumeration.
For two different characters, some $B_i$ has different signs. Flipping
both low bits at that position preserves distance and negates the
contribution, so the sum vanishes. For a common character $p$, the
two target signs multiply to one. Write $b=(-1)^{p\cdot B_i}$ and
$a=(-1)^{p\cdot (A_i\bmod128)}$. Summing over the four low-bit pairs
at position $i$ gives $2+2bz$ for equal high bits and
$2a(1+b)z$ for different high bits.

The recurrence tries all four high-bit pairs, tracking both GC counts
and both outer parities. It adds the weight-nine, even-parity states
over common characters and divides exactly by $128^2$. Evaluation
at $z=2^{64}$ preserves all final coefficients since each is bounded
by $(2M)^2=35{,}912{,}348{,}174{,}647{,}296<2^{64}$. The 20 bins
sum to this square. They begin with 189,505,536 diagonal pairs, three
zeros and 83,115,778,048 ordered pairs at distance four.

## Upper bound for any code in the cell

A code with at least 286,706,722 representatives contains a subset
of that size. Doubling the subset gives $m=573{,}413{,}444$ distinct
words of minimum distance four, since reverse complement is a
weight-preserving isometry and the cross distances are at least four.

For an ordered pair let $r$ count changes from GC to AT. There are
also $r$ changes from AT to GC. Write $u=9-r$, $v=10-r$ and let $j,t$
count disagreements among common GC and common AT positions,
respectively. The distance is $2r+j+t$.

### Association scheme inequalities

Select disjoint sets of $a$ GC and $b$ AT positions. A word's feature
is zero if its classes disagree with the selection. Otherwise multiply
its low-bit signs on those positions. On the remaining positions
choose a list of $\ell$ ordered pairs of coordinates, all distinct,
and multiply the feature by $g_i-g_k$ for each pair $(i,k)$.
Sum products of the two words' features over all choices and divide
by $2^\ell$. Summing this kernel over the code including the diagonal
gives a sum of squares divided by $2^\ell$, hence a nonnegative total.

Write $K_a(u,j)=[x^a](1-x)^j(1+x)^{u-j}$ and use falling factorials
$(x)_i$. The kernel is zero if $a>u$ or $b>v$. Otherwise it is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^\ell(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

The first factors count signed selections. Each additional pair
contributes positively when joining common GC to common AT and
negatively when joining opposite changes. Both orientations give the
same product. Choosing the negative pairs and assigning their distinct
coordinates yields the sum.

### Integer occupancy inequalities

A pattern specifies exact letters on $a$ GC and $b$ AT positions
and just the classes on $c$ further GC and $d$ further AT positions,
all disjoint. The number of shared patterns is

$$
G_{abcd}=\binom{u-j}a\binom{v-t}b\binom{u-a}c\binom{v-b}d.
$$

There are $L=\binom{19}a\binom{19-a}b\binom{19-a-b}c
\binom{19-a-b-c}d2^{a+b}$ patterns and
$Q=m\binom9a\binom{10}b\binom{9-a}c\binom{10-b}d$ hits.
The total of $G$ over ordered pairs is the sum of squared occupancies.
Write $Q=qL+e$ with $0\le e<L$. Every integer occupancy $h$ satisfies
$(h-q)(h-q-1)\ge0$, giving a total of at least
$(L-e)q^2+e(q+1)^2$. The certificate uses $(1,7,0,3)$ and $(6,5,1,0)$.

### Checking the dual with integers

Numerical optimization suggested the multipliers. The certificate
checks them with integers. Each row of `DUAL` starts at $\ell=0$ for
its key $(a,b)$. The two occupancy entries are in `CELLS`. For a
kernel $G$ with nonzero stored value $s$, the multiplier is
$1316818944000s/G(0,0,0)$. The program checks the index ranges,
positivity and exact divisions.

For the weighted sum $F$ of the 415 active kernels the checker obtains

$$
F(0,0,0)=75508168344886705573289102171738112000,
$$

$$
U=\max_{2r+j+t\ge4} F(r,j,t)=17999962840363714041013862400.
$$

The maximum covers all 427 allowed off-diagonal types. The total
is at most $mF(0,0,0)+m(m-1)U$. The two weighted occupancy lower
bounds alone exceed this by 145338270262405558746178784837006131200.
All remaining totals are nonnegative. This contradiction gives the
claimed upper endpoint.

## Credits and overlap

The linear and reverse-complement constructions of Gaborit–King (2010)
and Aboluion–Smith–Perkins (2012) motivated the search. The two-plane
list, character sum and dual verifier build on
[#625 (mrcoven94-12)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/625),
[#619 (mrcoven94-11)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/619)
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

I checked all 39 entries of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
and open PRs #60, #98, #302, #371, #396, #421, #443, #455, #475, #480,
#552, #567, #579, #581, #583, #595, #598, #609, #614, #619 and #625.
None claimed the reverse-complement cell (19, 4, 9).
