# 781,440 reverse-complement representatives at (18, 6, 9)

$$
781{,}440 \le A_4^{\mathrm{GC,RC}}(18,6,9) \le 3{,}376{,}728.
$$

The doubled code has 1,562,880 distinct words. Every word has length
18 and nine letters from {C, G}. The minimum Hamming distance is six,
attained already by 5,600 representatives paired with their own
reverse complements. This is a lower-bound improvement for one
secondary table entry. Its exact maximum remains open.

| RC benchmark | Earlier size | Added representatives | Increase |
| --- | ---: | ---: | ---: |
| Gaborit–King (2010) | 698,592 | 82,848 | 11.86% |
| Aboluion–Smith–Perkins (2012) | 699,624 | 81,816 | 11.69% |

## Comparison

I checked the [second Gaborit–King table, June 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
For [Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of Tables 8 and 9](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It reports 137 ties, 33 increases, no decreases and no missing cells.
The length-17 entry below is a tie. I use the reported figures even
where the authors allowed a choice of weight.

| RC cell screened | 2010 | 2012 | Needed to beat this gain against 2010 | Against 2012 |
| --- | ---: | ---: | ---: | ---: |
| (17, 4, 8) | 6,587,200 | 6,587,200 | 7,368,395 | 7,357,526 |
| (18, 6, 9) | 698,592 | 699,624 | 781,441 | 781,441 |

For each table the threshold is $\lfloor781440 B/B_*\rfloor+1$,
where $B$ is the benchmark for that row and $B_*$ the length-18
benchmark. Length 18 gave the largest percentage improvement I
could certify against both tables. The length-17 screen below
explains its limitation. Only the length-18 interval is claimed.

I checked all 39 records of [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
For lengths 7 through 16 their counts were respectively
3, 5, 7, 5, 7, 3, 5, 2, 1 and 1. Neither target length occurs.

On December 14, 2026 I checked all 36 [matching open pull requests](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+dna-codes-constant-gc-content)
and their submission summaries. They were #60, #98, #302, #371,
#396, #421, #443, #455, #475, #480, #552, #567, #579, #581, #583,
#595, #598, #609, #614, #619, #625, #630, #636, #640, #646, #647,
#650, #652, #656, #659, #662, #664, #667, #668, #672 and #674.
None claimed either cell. In particular #672 screened both and
claimed a different distance.

## Reproducing the explicit list

Run `python -I run.py > result.txt` under Python 3.12. The last line
matches `claim.json`. The first JSON line gives the table, parameters,
size, self-distance histogram, number of unordered doubled pairs,
and the explicit word list in dictionary form. This decoder needs
only that line and streams the representatives in stored order.

```python
import base64
import json
import zlib

def raw(text):
    return zlib.decompress(base64.b64decode(text, validate=True))

def decode(record):
    data = raw(record["words"]["blocks"])
    groups = raw(record["words"]["groups"])
    assert len(data) == 4096*64*3 and len(groups) == 12210*5
    rows = []
    for start in range(0, len(data), 192):
        row = []
        t = 0
        for i in range(start, start+192, 3):
            t ^= int.from_bytes(data[i:i+3], "little")
            row.append(t)
        rows.append(row)
    for i in range(0, len(groups), 5):
        g = int.from_bytes(groups[i:i+3], "little")
        key = int.from_bytes(groups[i+3:i+5], "little")
        for t in rows[key]:
            yield "".join("ATCG"[2*((g >> j) & 1)+((t >> j) & 1)]
                          for j in range(18))

with open("result.txt") as f:
    record = json.loads(f.readline())
for word in decode(record):
    print(word)
```

Each group stores a three-byte GC mask followed by a two-byte row
index. Each row stores 64 three-byte low masks as successive XOR
differences starting at zero. All integers are little-endian. Bit
zero gives the first letter. Both streams are compressed with zlib
and encoded in base64. The verifier checks both round trips.

The prescribed run in `lts-biology-run:ba0c7bb96b07` with only
`run.py` mounted took 4.640 seconds including startup and printed
76,472 bytes. A repeat under the same limits measured 52,224 KiB
peak process RSS via `resource.getrusage` and produced identical
bytes. Both `-O` and `-OO` exited with status 1 and empty stdout.
I also decoded the output separately, checked the syndrome of each
word and mate, counted 1,562,880 distinct packed words, reproduced
the histogram and tested all 2,353,347 nonzero differences of
weight at most five directly against the matrix.

## Construction

Represent the letters ATCG by digits $0,1,2,3$, respectively.
Use these digits for $0,1,u,u+1$ in the field with $u^2=u+1$.
Addition is XOR. Multiplication by $u$ takes the digits in order
to $0,2,3,1$. Write $x_i=2g_i+t_i$ in ordinary binary notation.
Then $g$ marks GC and complementation toggles $t$.

The doubled set consists of all words satisfying

$$
|g|=9,\qquad Hx=H\sigma,\qquad \sigma=330200000111111111.
$$

Here $H$ is the seven-row parity-check matrix in `run.py`. I used
the [Edel–Bierbrauer parent listed by Grassl](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=11).
Starting with its length-20 systematic generator, I shortened at
positions 0 and 19, numbering from zero. The following are the
remaining positions and their multipliers in corresponding order.

```text
positions    1  2  3  4  7  9 10 15 17 18 16 14 13 11  5 12  8  6
multipliers  1  2  1  2  1  2  2  3  1  3  2  2  1  1  1  3  3  2
```

Dividing the check columns by these multipliers and reducing the
rows gives $H$. I searched pairs of shortened positions, coordinate
involutions and full-support dual vectors for a scaling that makes
reversal preserve the linear code. The full-support check forces
even GC parity before translation. To reach weight nine, I looked
for a symmetric codeword whose first half has odd GC parity.
The first nine digits of $\sigma$ followed by their reversal give
such a word. The nine ones in the second half of $\sigma$ account
for Watson–Crick complementation. The verification below checks
closure directly and needs no assumptions about the search or parent.

### All words and their mates

For each column let $A_i=uH_i$ and $B_i=H_i$, packed using two
bits per check, first row in the lowest bits. For an array $L$,
let $L(z)$ XOR the labels at positions set in $z$. Thus
$A(g)\oplus B(t)=H\sigma$, with packed target 14,173.

The program partitions all $2^{18}$ low masks by $B(t)$, finding
4,096 nonempty rows of 64 distinct masks. Exactly 24,420 weight-nine
masks $g$ have a matching row $k=H\sigma\oplus A(g)$. These masks
are dictionary keys, so no group is repeated. The two masks are
uniquely recoverable from the letters. This proves distinctness
both within and across groups.

For bit reversal $R$, reverse complement takes $(g,t)$ to
$(Rg,\mathbf1\oplus Rt)$. The verifier maps every low row onto
its full image and checks the matching row for every $Rg$.
No weight-nine mask of even length equals its reversal. Keeping
$g<Rg$ gives exactly 12,210 groups, hence $12210\cdot64=781440$
representatives. The program checks the disjoint group pairs cover
the doubled dictionary. It decodes both words of every pair in
six-letter chunks, tests length, alphabet and GC count, compares
with string reverse complement and checks both syndromes.

| Distance to own mate | 6 | 8 | 10 | 12 | 14 | 16 | 18 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Representatives | 5,600 | 22,240 | 95,520 | 146,528 | 255,296 | 170,240 | 86,016 |

### Checking every pair by its difference

Each nonzero coordinate of a difference contributes one of
$A_i,B_i,A_i\oplus B_i$. The program verifies distinct syndromes
for the $1+18\cdot3+\binom{18}2 3^2=1432$ errors of weights zero
through two. It then tests that all $\binom{18}3 3^3=22032$
weight-three errors avoid those syndromes.

If a difference of weight one through four had zero syndrome,
splitting its support into two sets of size at most two would yield
two distinct short errors of equal syndrome. At weight five the
split into three and two contradicts the second test. Every two
distinct doubled words have nonzero difference and equal syndrome.
This checks all 1,221,296,165,760 unordered pairs, including pairs
from opposite halves. The program also calculates this count by
adding within-group and across-group totals. The direct mate test
counts set bits in $(g\oplus Rg)\mathbin{\mathrm{OR}}
(t\oplus\mathbf1\oplus Rt)$.

## Integer association-scheme LP dual

Suppose there were 3,376,729 representatives. Adjoining their reverse
complements gives $m=6{,}753{,}458$ distinct words. The cross-distance
condition makes the two halves disjoint, and the isometry gives
minimum distance six within the second half. A larger code would
contain a subset of the assumed size. The following argument uses
only weight and distance in the doubled set.

For a pair of words let $r$ count GC-to-AT changes. There are $r$
AT-to-GC changes as well. Write $s=9-r$ for the size of each common
class. Let $j,t$ count mismatches on the common GC and common AT
positions, respectively. The distance is $2r+j+t$.

### Kernels with nonnegative total

Select disjoint sets of $a$ and $b$ coordinates and require GC on the
first and AT on the second. A feature vanishes if these requirements
fail. Otherwise its value starts as the product of the selected
letter signs, using opposite signs within each class. From the
remaining coordinates choose an ordered list of $\ell$ disjoint
ordered pairs $(i,k)$. Multiply the feature by $g_i-g_k$ for each
pair, with $g_i$ the GC indicator.

Sum the products of corresponding features of two words over all
choices and divide by $2^\ell$. The total of this kernel over all
ordered word pairs, diagonal included, is nonnegative because it
is a positive multiple of a sum of squares. With $(x)_i$ the falling
factorial and $K_a(s,j)=[z^a](1-z)^j(1+z)^{s-j}$, the kernel is

$$
F_{ab\ell}=K_a(s,j)K_b(s,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(s-a)_{\ell-i}(s-b)_{\ell-i}(r)_i^2.
$$

It is zero if $a>s$ or $b>s$. The two polynomial coefficients
sum the letter signs. The remaining coordinate pairs contribute
positively when joining common GC to common AT, negatively when
joining changes in opposite directions, and zero otherwise.
Both orientations give the same product. Choosing the $i$ negative
pairs and assigning distinct positions yields the displayed sum.

### Occupancy inequalities

Specify exact letters on $a$ GC and $b$ AT positions and classes
alone on another $c$ GC and $d$ AT positions. All sets are disjoint.
Two words share the following number of specifications, counting
impossible choices as zero.

$$
G_{abcd}=\binom{s-j}a\binom{s-t}b\binom{s-a}c\binom{s-b}d.
$$

The number $L$ of specifications and total number $Q$ of hits are

$$
L=2^{a+b}\binom{18}a\binom{18-a}b
\binom{18-a-b}c\binom{18-a-b-c}d,
\qquad
Q=m\binom9a\binom9b\binom{9-a}c\binom{9-b}d.
$$

The ordered-pair sum of $G$ equals the sum of squared occupancies.
Write $Q=qL+e$, with $0\le e<L$. For each integer occupancy $h$,
$(h-q)(h-q-1)\ge0$. Summing gives a lower bound of
$(L-e)q^2+e(q+1)^2$.

### Exact evaluation

I used numerical LP to locate active constraints and solved the
resulting system over the rationals. Clearing denominators gave
the integer weights in the verifier. Each row of `DUAL` fixes
$(a,b)$ and lists weights starting at $\ell=0$. The keys in
`CELLS` are $(a,b,c,d)$. The verifier checks the ranges and positivity
of all 168 nonzero feature weights and three occupancy weights.
It adds each kernel to its version with $j,t$ interchanged. Exchanging
the two classes preserves the bounds because both classes have size
nine.

Let $P$ be this weighted sum, $P_0$ its diagonal value and $B$ its
largest value over all 351 triples with $2r+j+t\ge6$. The ordered-pair
sum is at most $mP_0+m(m-1)B$. Let $L_0$ be twice the sum of the
three weighted occupancy lower bounds. The feature terms have
nonnegative totals, so the same ordered-pair sum is at least $L_0$.
The verifier obtains the following integers.

```text
P0                    5535848092927567262005138202969245728768000
B                     185795240656320187200012387336192000
L0 - mP0 - m(m-1)B    5784275759850230246193940109048543772672000
```

The positive excess contradicts the assumed doubled size. Hence
there are at most 3,376,728 representatives.

## Why the length-17 screen fell short

At (17, 4, 8) I tested a family with an unrestricted middle letter
and 16 outer positions. The following bound allows arbitrary
additions with a GC middle, even before checking those additions
against each other. It applies only when retaining the specified
base rows.

Number the outer positions so reversal exchanges $i$ and
$i\oplus1$. Use the following seven-bit XOR columns, independent
of the length-18 matrix above.

```text
A   0 10 13  7 35 43 45 37 50  59  62  55  17  26  30  21
B  64 69 75 78 82 86 91 95 97 102 105 110 115 117 121 127
```

For each weight-eight outer mask $g$ and middle A or T with low
bit $c$, keep every outer low mask $t$ with
$A(g)\oplus B(t)=16\oplus c$. Enumerating all 65,536 masks gives
512 per low syndrome. The base thus has
$\binom{16}8\cdot512=6{,}589{,}440$ representatives after halving.

For checks on this screen let $E_i=\{A_i,A_i\oplus B_i\}$.
No one, two or three distinct entries of the list $B$ extended
by 1 XOR to zero. For distinct $i,j$, all four XORs from
$E_i,E_j$ avoid $\{0,1\}\cup B$. These tests rule out short
differences at equal outer masks and at a single swap respectively.
The linear map
$T(z)=z\oplus((z\mathbin{\mathrm{div}}16)\bmod4)
\oplus(5\lfloor z/64\rfloor)$
takes $B_i$ to $B_{i\oplus1}$ and $A_i$ to
$A_{i\oplus1}\oplus10$. The latter offset cancels at even weight.
The XOR of all $B_i$ is zero and $T(16)=17$, so the two middle
choices are exchanged under reverse complement.

An addition with GC in the middle has seven outer GC letters.
Put $z=16\oplus A(g)\oplus B(t)$ for its outer masks. Compute

$$
F_z=\{i:\exists e\in E_i,\ c\in\{0,1\},\quad
z\oplus e\oplus c\in\{0\}\cup B\}.
$$

Every position in $F_z$ must already be GC. Otherwise change the
middle to the indicated AT letter and change that outer position
to GC, choosing the low bit change corresponding to $e$. The
residual syndrome is zero or one low column, so at most one
additional low flip reaches a retained word within distance three.
This also works when that flip falls on the position just changed.

The following small calculation reproduces the counts with the
arrays above.

```python
from collections import Counter
forbidden = {0, *B}
sizes = Counter()
for z in range(128):
    forced = {i for i in range(16)
              for e in (A[i], A[i] ^ B[i]) for c in (0, 1)
              if z ^ e ^ c in forbidden}
    sizes[len(forced)] += 1
assert sizes == {6: 64, 10: 64}
```

Only 64 syndromes remain, each permitting ten weight-seven masks.
Each has two choices of GC middle and 512 low masks. Thus even
allowing all such additions gives at most
$6{,}589{,}440+64\cdot10\cdot2\cdot512/2=6{,}917{,}120$
representatives. This falls below both comparison thresholds.
Other families could change the ranking.

## Credits

Gaborit–King (2010), Aboluion–Smith–Perkins (2012) and
owhs/DNA_GC_codes_2026 supplied the benchmarks. I used the
Edel–Bierbrauer parent also used in #640, the row dictionary
approach of #659 and the feature and occupancy proof of #672.
The shortening, coordinate order, scaling, translation and dual
weights here apply to this distance-six entry. The length-17
comparison builds on the checksum screens in #664, #668 and #672.

Related submissions include
[#674 (mrcoven94-27)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/674),
[#672 (mrcoven94-26)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/672),
[#668 (mrcoven94-25)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/668),
[#667 (mrcoven94-24)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/667),
[#664 (mrcoven94-23)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/664),
[#662 (mrcoven94-22)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/662),
[#659 (mrcoven94-21)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/659),
[#656 (mrcoven94-20)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/656),
[#652 (mrcoven94-19)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/652),
[#650 (mrcoven94-18)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/650),
[#647 (mrcoven94-17)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/647),
[#646 (mrcoven94-16)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/646),
[#640 (mrcoven94-15)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/640),
[#636 (mrcoven94-14)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/636),
[#630 (mrcoven94-13)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/630),
[#625 (mrcoven94-12)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/625),
[#619 (mrcoven94-11)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/619),
[#614 (mrcoven94-10)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/614),
[#609 (mrcoven94-9)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/609),
[#598 (mrcoven94-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/598),
[#595 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/595),
[#583 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/583),
[#581 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/581),
[#579 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/579),
[#567 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/567),
[#552 (marko-vasic-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/552),
[#475 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/475),
[#443 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/443)
and [#421 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421).
