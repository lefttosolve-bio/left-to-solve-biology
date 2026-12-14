# 25,006,080 reverse-complement representatives at (18, 4, 9)

$$
25{,}006{,}080 \le A_4^{\mathrm{GC,RC}}(18,4,9)
\le 83{,}094{,}610.
$$

The lower endpoint counts one representative per reverse-complement
pair. The full code has 50,012,160 distinct length-18 words, each
with nine GC letters. Its minimum distance is exactly four. The
maximum possible number of representatives remains open.

| RC benchmark | Previous size | Added representatives | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 11,202,048 | 13,804,032 | 123.23% |
| [Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021) | 11,266,112 | 13,739,968 | 121.96% |

I read the 2010 row directly. The 2012 figures are from
[Mikhail Levit's comparison covering Tables 8 and 9](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
I used the reported best values even where the comparison allows
a choice of GC weight. Here the weight is fixed at nine.

## Selection and overlap

I considered only the three RC cells below, all at length 18 and
weight nine. The last two columns show what it would take to beat
the distance-four percentage gain in each respective table.
The thresholds use integer cross products before rounding down
and adding one.

| Distance | 2010 | 2012 | Needed against 2010 | Needed against 2012 |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 11,202,048 | 11,266,112 | 25,006,081 | 25,006,081 |
| 6 | 698,592 | 699,624 | 1,559,452 | 1,552,875 |
| 7 | 41,784 | 43,632 | 93,274 | 96,845 |

Distance four gave the largest gain I could certify against both
tables. For distances six and seven I screened weight-nine slices
of quaternary linear codes and their cosets. The family limits
derived below are 1,464,320 and 92,664 representatives respectively.
These limits guide the choice of cell. Other constructions might do
better. I claim only the distance-four interval.

I checked all 39 entries of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
None had length 18. On 14 December 2026 I also checked the
[open PRs matching the problem](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+dna-codes-constant-gc-content).
The 29 matches were #60, #98, #302, #371, #396, #421, #443, #455,
#475, #480, #552, #567, #579, #581, #583, #595, #598, #609, #614,
#619, #625, #630, #636, #640, #646, #647, #650, #652 and #656.
None claimed one of these three cells. In particular, #656
reported a preliminary count for distance four while claiming
a different distance. This submission certifies that count,
provides the word list and proves the upper endpoint.

## Reproduction and explicit word list

Run `python -I run.py > result.txt` with Python 3.12. The program
uses only the standard library. Its last line matches `claim.json`.
The first line is a JSON record containing the parameters and a
losslessly compressed list of representatives. The following decoder
uses only that record. It streams the list in the order stored.

```python
import base64
import json
import zlib

def raw(text):
    return zlib.decompress(base64.b64decode(text, validate=True))

def read24(data, i):
    return int.from_bytes(data[i:i+3], "little")

def decode(record):
    data = raw(record["words"]["blocks"])
    groups = raw(record["words"]["groups"])
    assert len(data) == 128*2048*3 and len(groups) == 12210*4
    rows = []
    for start in range(0, len(data), 2048*3):
        t = 0
        row = []
        for j in range(start, start+2048*3, 3):
            t ^= read24(data, j)
            row.append(t)
        rows.append(row)
    for i in range(0, len(groups), 4):
        g = read24(groups, i)
        for t in rows[groups[i+3]]:
            yield "".join("ATCG"[2*((g >> j) & 1) + ((t >> j) & 1)]
                          for j in range(18))

with open("result.txt") as f:
    record = json.loads(f.readline())
for word in decode(record):
    print(word)
```

Each four-byte group gives a little-endian 24-bit GC mask and a
one-byte dictionary index. The dictionary lists all 128 rows in index
order. Each row contains 2,048 little-endian 24-bit XOR differences
starting from zero. The first letter of a word is at bit zero.
The verifier checks both compression round trips before printing.

In the offline image `lts-biology-run:ba0c7bb96b07` with only
`run.py` mounted, the prescribed run took 3.680 seconds including
startup and printed 59,446 bytes. A repeat with the same container
limits measured 28,808 KiB peak process RSS using `resource.getrusage`
and produced identical bytes. Both `-O` and `-OO` exited with
status 1 and empty stdout.

## Construction

Use two masks $g,t$ and the alphabet ATCG. The zero-based index
at coordinate $i$ is $2g_i+t_i$. Thus $g$ marks the GC positions.
Complement toggles $t$ and leaves $g$ fixed. For a column array
$L$ write $L(x)$ for the XOR of its entries at the set bits of $x$.

I used the 18 outer columns from #630, as suggested by the screen
in #656. Removing the high bit of the original class check leaves
a separate even-parity condition on the twelve outer positions.
I also replaced each remaining $A_i$ with bit 6 set by
$A_i\oplus B_i$. This swaps the two endpoints at that position.
The verifier checks the resulting arrays directly.

The doubled code consists of all solutions of

$$
|g|=9,\qquad \sum_{i=6}^{11}g_i\equiv 1\pmod 2,\qquad
A(g)\oplus B(t)=96.
$$

The middle six positions contain one, three or five GC letters.
There are $6\binom{12}{8}+20\binom{12}{6}+6\binom{12}{4}
=24{,}420$ eligible masks. The verifier partitions all $2^{18}$
low masks by $B(t)$ and finds exactly 2,048 distinct masks in
each of the 128 rows. One row per eligible $g$ gives 50,012,160 words.

For bit reversal $R$, reverse complement is
$(Rg,\mathbf 1\oplus Rt)$. The code checks this mapping on all
four letters at every coordinate. It checks the 18 letter columns
of every possible dictionary row for each class bit and verifies
the class count on every selected block. Distinct class masks
separate blocks, and each row is strictly increasing. The two bits
are recoverable from each letter.

The low-mask involution maps each row bijectively onto its mate.
The program checks the image key on every entry, verifies the
induced permutation and checks that the reflected class mask uses
the mate key. No odd-weight mask of even length is a palindrome.
Taking $g<Rg$ therefore selects exactly one entire block per pair.

### Distances in the full code

For a difference $(u,v)$ on the two planes, Hamming distance is
the popcount of the bitwise OR of $u$ and $v$. The checker
enumerates every nonzero change of weight at most three, trying
all three nonzero changes at each affected coordinate. It groups
the $54+1{,}377+22{,}032=23{,}463$ changes by $u$, recording
the forbidden key differences $B(v)$. This works because the XOR
of any two row keys equals $B$ of their low-mask difference.

* Within one block, no nonzero short change with $u=0$ has key zero.
* The checker tests all 525,690 unordered block pairs whose GC masks
  differ in two positions. None has a forbidden key difference.
* The other 297,630,300 unordered pairs of distinct blocks have GC
  distance at least four since both masks have weight nine.

These tests account for all 1,250,608,048,926,720 unordered pairs
of distinct words, including the two orientations of each
representative. The checker additionally compares each word with
its own mate directly whenever the GC distance alone is insufficient.
The number of mismatched mirror pairs of class bits is odd, so the
class distance to the mate is two or at least six. Exactly 15,360
representatives have self-distance four.

As a separate check I decoded the two streams, recovered the low
labels from the singleton masks and checked the row of every entry.
I then used the character sum method of #630 to compute the ordered
distance histogram. The first five bins, starting at distance zero,
were 50,012,160, 0, 0, 0 and 18,290,466,816. All 19 bins summed to
$50{,}012{,}160^2$. The short-change test in the program suffices
without that separate calculation.

## Exact upper bound

Suppose 83,094,611 representatives exist. Doubling gives
$m=166{,}189{,}222$ distinct words of weight nine and minimum
distance four. Reverse complement is an isometry and the cross
condition makes the halves disjoint. A larger code contains such
a subset. The following association-scheme LP dual applies to any
such doubled code.

For an ordered pair let $r$ count GC-to-AT changes. There are also
$r$ AT-to-GC changes. Let $u=v=9-r$ be the common GC and AT counts.
Let $j,t$ count letter mismatches within those common GC and AT
positions, respectively. Their distance is $2r+j+t$.

### Positive semidefinite terms

Choose disjoint sets of $a$ GC and $b$ AT positions. On a word
with the wrong classes give the feature value zero. Otherwise
multiply the signs of its chosen letters, assigning opposite signs
within each class. On unused positions choose an ordered sequence
of $\ell$ disjoint ordered pairs $(i,k)$ and multiply the feature
by $g_i-g_k$ for every pair.

Sum products of two words' features over these choices and divide
by $2^\ell$. The total over all ordered word pairs, including the
diagonal, is a nonnegative sum of squares with that normalization.
Put $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and use $(x)_i$ for falling
factorials. The kernel vanishes if $a>u$ or $b>v$. Otherwise it is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

The first factors sum the signs on the common classes. A pair of
positions contributes positively between common GC and common AT
positions and negatively between opposite changes. All other pairs
give zero. Both orientations have the same product. Choosing the
negative pairs and assigning distinct positions yields the sum.

### Integer occupancies

Specify exact letters at $a$ GC and $b$ AT positions and classes only
at another $c$ GC and $d$ AT positions, all disjoint. Two words
share the following number of specifications, with impossible
choices counted as zero.

$$
G_{abcd}=\binom{u-j}a\binom{v-t}b\binom{u-a}c\binom{v-b}d.
$$

The number $L$ of specifications and total number $Q$ of hits are

$$
L=\binom{18}a\binom{18-a}b\binom{18-a-b}c
\binom{18-a-b-c}d2^{a+b},\qquad
Q=m\binom9a\binom9b\binom{9-a}c\binom{9-b}d.
$$

Summing $G$ over ordered pairs counts the sum of squares of the
occupancies. Write $Q=qL+e$ with $0\le e<L$. For each integer
occupancy $h$, $(h-q)(h-q-1)\ge0$. Summing gives a lower bound of
$(L-e)q^2+e(q+1)^2$ for the sum of squares.

### Dual contradiction

Numerical linear programming suggested a set of active constraints.
Solving the corresponding system over the rationals and clearing
denominators gave the integers in the verifier. The certificate
depends only on the integer inequalities. Each row of DUAL fixes
$(a,b)$ and starts at $\ell=0$. The keys of CELLS are $(a,b,c,d)$.
The checker verifies all indices and signs. It adds each term and
the term with $j,t$ interchanged. Exchanging the two classes preserves
all bounds because each class has nine positions.

Let $P$ denote the sum of the 199 nonzero sign and contrast terms
and two occupancy terms with their interchanges and multipliers.
The program evaluates all 372 allowed off-diagonal triples. It finds

$$
P(0,0,0)=2{,}091{,}864{,}440{,}156{,}632{,}438{,}413{,}312{,}000,
\qquad
\max_{2r+j+t\ge4}P(r,j,t)=1{,}602{,}654{,}906{,}488{,}832{,}000.
$$

The total over ordered pairs is at most
$mP(0,0,0)+m(m-1)\max P$, where the maximum excludes the diagonal.
The weighted occupancy bounds alone, including their interchanges,
exceed this cap by 3,979,953,604,150,382,119,919,616,000.
The other terms have nonnegative totals. This contradiction excludes
83,094,611 representatives.

## How I screened the other two distances

This comparison concerns a single quaternary linear code or its
translate containing the entire doubled code. The parent must
already have the target minimum distance. It may use any coordinate
permutations and letter bijections. The dimension $k$ is at most
11 for distance six and 9 for distance seven by Grassl's entries for
[dimension 12](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=12)
and [dimension 10](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=10).
Smaller dimensions than 11 and 9 give at most $4^{10}/2$ and
$4^8/2$ representatives respectively, even before filtering.

A two-letter class in the four-element field is a binary affine
line. Scale each coordinate so that the GC indicator is the high
bit plus a constant. Let $H$ be the binary projection onto the high
bits of the linear parent before translation. Write $U=H^\perp$,
$r=\dim U$. The low-only subcode $L$ is binary of dimension
$2k-18+r$ and minimum distance at least the parent distance.
Also $L\subseteq H$ by multiplying a low-only vector by a field
element of high bit one.

The high masks are uniform on a translate of $H$. Expanding its
indicator in binary characters shows that the fraction of words
at weight nine is at most

$$
\frac{48{,}620}{2^{18}}
\sum_{u\in U}\frac{|[z^{|u|}](1-z^2)^9|}{\binom{18}{|u|}}.
$$

Indeed the normalized sum of a character on the weight-nine layer
is the same as averaging over all supports of the character at a
fixed weight-nine mask, by permutation symmetry. Translation can
only change its sign. The absolute factors are 1 at weights 0
and 18, $1/17$ at 2 and 16, zero at odd weights and at most $1/85$
otherwise. Multiply by $4^k/2$ to bound representatives.

Here are details of the binary dimension checks. For dimension $s$
and distance $d$ the binary Griesmer bound requires length at least
$\sum_{i=0}^{s-1}\lceil d/2^i\rceil$. To see the recursion, delete
the support of a minimum word. The kernel is spanned by that word
and the residual distance is at least $\lceil d/2\rceil$, by comparing
a lift with its sum with the minimum word.

* At distance six, $L$ has dimension at most nine. A binary
  dimension-ten subcode would have distance exactly six by Griesmer.
  The residual would have length 12, dimension nine and distance
  at least three, impossible since $13\cdot 2^9>2^{12}$ by disjoint
  radius-one balls. Thus $r\le5$ for $k=11$.
* At distance seven, $L$ has dimension at most seven. For dimension
  eight, Griesmer forces distance seven. The residual has length 11,
  dimension seven and distance at least four. Puncturing once gives
  $11\cdot 2^7>2^{10}$, again impossible. Thus $r\le7$ for $k=9$.

For $r\le5$ the sum is at most $2+30/17$, giving at most 1,464,320
representatives for distance six or 91,520 for distance seven.
For the remaining distance-seven cases $\dim L=r$.

If $U$ omits the all-ones vector, adjoin it. Weight-two vectors of
this enlarged space form the edges of disjoint cliques, because
adding two incident edges supplies the third. The edge span has
dimension at most seven. Otherwise a basis of at most eight edges
would span the all-ones vector, which has support 18. A clique on
$q$ vertices uses $q-1$ dimensions, so there are at most
$\binom82=28$ edges. Each corresponds to at most one vector of
weight two or sixteen in $U$. The sum is at most
$1+28/17+99/85$, giving at most 92,664 representatives.

If $U$ contains the all-ones vector, $L$ is even and has distance
at least eight. Dimension seven would force distance eight by
Griesmer, with a residual of length ten, dimension six and distance
at least four. Puncturing gives $10\cdot2^6>2^9$, impossible.
For dimension six, no three coordinates can always agree on $L$.
Setting them to zero and deleting them would leave length 15,
dimension at least five and distance at least eight, contradicting
Griesmer. Hence weight-two vectors in $U$ are disjoint edges.
There are at most five because six such vectors would span $U$
without covering all 18 positions. With their complements the sum
is at most $2+10/17+52/85$, giving at most 77,792 representatives.
This finishes the family comparison.

## Credits

Gaborit–King (2010), Aboluion–Smith–Perkins (2012) and
owhs/DNA_GC_codes_2026 supplied the benchmark context. I adapted
the block dictionary, short-change test and integer LP framework
from [#656 (mrcoven94-20)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/656).
That contribution identified the outer-column construction from
#630 and the target checksum. I recomputed the dual multipliers
for distance four and checked the resulting word list independently.

Related contributions include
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
[#421 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421)
and [#443 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/443).
