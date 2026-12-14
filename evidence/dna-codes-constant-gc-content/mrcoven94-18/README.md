# 28,639,744 reverse-complement representatives at (20, 5, 10)

$$
28{,}639{,}744 \le A_4^{\mathrm{GC,RC}}(20,5,10) \le 148{,}615{,}134.
$$

Every word has exactly ten C or G letters. Adjoining every reverse
complement gives 57,279,488 distinct words with minimum Hamming
distance five. The smallest distance from a representative to its
own mate is six, attained by 56,640 representatives. The exact
maximum remains open. This submission improves one secondary cell.

| Published RC comparison | Previous lower bound | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 11,806,240 | 16,833,504 | 142.58% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 11,822,368 | 16,817,376 | 142.25% |

I used the larger published number when comparing percentage gains.
The [accessible article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
omits the numerical cells. [Mikhail Levit's comparison of all 170 entries](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
reports both numbers for length 20, distance five. The 2012 benchmark
allows the best GC weight. This witness fixes the weight at ten.

## Reproduce and decode the list

Run `python -I run.py > result.txt` with Python 3.12. The first JSON
line contains the parameters, the compressed list and the counts by
self-distance starting at zero. The last line matches `claim.json`.
The verifier uses only standard-library integer arithmetic. It needs
no input, search program or solver.

The list uses one shared dictionary of 512 three-byte offsets. Each
seven-byte record specifies a three-byte GC mask, a three-byte low
mask and a flag. All integers are little-endian. The flag selects
one member of each pair when both mates belong to the same record.
The following decoder reads the list from stdout alone.

```python
import base64
import json
import zlib

def decode(record):
    def raw(key):
        return zlib.decompress(base64.b64decode(record["words"][key], validate=True))

    def read(data, i):
        return int.from_bytes(data[i:i+3], "little")

    table, rows = raw("offsets"), raw("groups")
    assert len(table) == 3*512 and len(rows) == 7*55970
    offsets = [read(table, i) for i in range(0, len(table), 3)]
    for i in range(0, len(rows), 7):
        g, root, half = read(rows, i), read(rows, i+3), rows[i+6]
        for offset in offsets:
            t = root ^ offset
            if half and t >= ((1 << 20)-1) ^ int(f"{t:020b}"[::-1], 2):
                continue
            yield "".join("ATCG"[2*((g >> j) & 1) + ((t >> j) & 1)]
                          for j in range(20))

with open("result.txt") as f:
    record = json.loads(f.readline())
for word in decode(record):
    print(word)
```

## Construction

Number positions from zero on the left. The letter at position $i$
is entry $2g_i+t_i$ of ATCG, indexed from zero. Bit zero of a mask
is its leftmost position. For an array $L$, let $L(x)$ be the XOR of
all labels $L_i$ for set bits of $x$. A block $(g,k)$ has fixed GC
mask $g$ of weight ten and contains every low mask $t$ satisfying

$$
A(g)\oplus B(t) = 285\oplus k.
$$

The checker uses the two arrays in `run.py` directly. The following
describes how I found them. I started with the [quaternary length-20
code in Grassl's table](https://www.codetables.de/BKLC/BKLC.php?q=4&n=20&k=14).
Use digits 0, 1, 2, 3 for $0,1,u,u+1$ with $u^2=u+1$. The checks
orthogonal to the fourteen shifts of 3130131 are determined by
their first six digits. Taking the six unit prefixes gives six
checks. Pack the six digits at each position into twelve bits,
first digit low. A nonzero change at that position contributes one
of the three nonzero field multiples of this column.

I looked for a binary linear functional separating changes within a
letter class from those between classes. No quaternary check had
full support. The functional given by the parity of the bits selected
by 2710 vanished on the columns at positions 6 and 13. I replaced
the three contributions at position 6 by 2879, 697 and 2438, and
those at position 13 by their images under the map in `MIRROR`.
Now each position has one nonzero contribution with functional zero.
This is $B_i$. The other two are $A_i$ and $A_i\oplus B_i$.
I chose their order consistently under reversal. The replacement
introduces eight forbidden GC differences, handled below.

### Selecting the blocks

For a pair of words write $u=g\oplus g'$ and $v=t\oplus t'$.
Their distance is the population count of $u\mathbin{\rm OR}v$.
For each syndrome $s$, form the set $F_s$ of all $u$ for which there
is a $v$ at distance one through four with $A(u)\oplus B(v)=s$.
The verifier tries all $\sum_{i=1}^4\binom{20}{i}3^i=424{,}995$
differences by choosing positions and a nonzero two-bit change at
each. In particular it finds

```text
F_0 = {1218, 9346, 32841, 40969, 266816, 274944, 589904, 598032}.
```

Start with $k=0$. Join two weight-ten masks when their XOR belongs
to this set. Each edge toggles exactly one of bits 6 and 13.
Consequently the parity on these two bits gives a bipartition.
Keep the larger side in each connected component. For ties take
the even side unless the least mask of the component and its
reversal together belongs to `SWAP`. This retains 111,802 masks.

In the search I held the choices on unequal components fixed.
For a proposed additional block and its mate, a conflict with one
side of a tied component forces the opposite side. I selected
mutually compatible proposals with consistent choices, giving the
76 tie changes in `SWAP` and 36 entries in `EXTRA`. Each entry
contributes two blocks including its mate. Verification needs only
the selected blocks.

For blocks $(g,k)$ and $(h,s)$, any violation requires
$g\oplus h\in F_{k\oplus s}$. The checker rules this out for every
pair. For each initial mask it tests all eight forbidden neighbors.
For each additional block it tests the corresponding forbidden
neighbors in the initial set, then compares directly with all 72
additional blocks. This includes each block against itself, where
a nonzero short difference would require $0\in F_0$. The offsets
0 and 458 in a full block actually give distance five.

### Distinct words and reverse complements

The checker enumerates all $2^{20}$ low masks. Each of the 2,048
attained checksums has 512 preimages. XOR of the least preimage
with the 512 different zero-checksum offsets gives the whole bucket.
The checker verifies every such XOR and the image of every low mask
under reverse complement. Each block has 20 columns of 512 letters.
The checker constructs all possible columns, tests their alphabet,
class membership and Watson–Crick complements, then checks the length
and GC count of all rows by their columns. Each column has constant
class. Block identifiers increase strictly. Different GC masks
distinguish blocks, and different checksums at fixed GC mask give
disjoint low lists. The two masks recover the word uniquely.

Write $R$ for reversal of 20 bits and $T$ for the binary linear map
with the twelve images in `MIRROR`. The verifier checks that $T$ is
an involution, fixes 285 and sends both labels at each position to
their mirror labels. Also $B(2^{20}-1)=0$. Reverse complement sends
$(g,t)$ to $(Rg,\mathbf1\oplus Rt)$ and therefore sends the block
$(g,k)$ to $(Rg,T(k))$. The initial masks are checked for closure,
and each additional block comes with its mate.

For $t=b\oplus x$ with root $b$ and offset $x$, the low difference
from its mate is

$$
\mathbf1\oplus b\oplus Rb\oplus x\oplus Rx.
$$

The last two terms together take 16 values, each 32 times. For each
emitted block the checker takes the population count after OR with
$g\oplus Rg$ for every such value. It requires all distances to be
at least five. Both words in a pair have the same self-distance.
For a block mapped to itself the checker also compares all 512
entries directly to their mates and takes the 256 smaller low masks.
Otherwise it emits the lexicographically smaller block identifier
in full. Thus there are $55{,}904\cdot512+66\cdot256=28{,}639{,}744$
representatives. The verifier checks the compression round trip.

## Integer association-scheme LP dual

Suppose there were 148,615,135 representatives. A larger code would
contain a subset of that size. Reverse complement is an isometry and
preserves GC weight. The cross-distance condition separates the two
halves, so doubling gives $m=297{,}230{,}270$ distinct words.

For an ordered pair, let $r$ be the number of GC-to-AT changes. The
same number change from AT to GC. Let $u=10-r$. There are $u$ common
GC positions and $u$ common AT positions. Write $j,t$ for the
respective numbers of letter disagreements in these two sets.
The distance is $2r+j+t$.

### Kernels with nonnegative totals

Choose disjoint sets of $a$ GC and $b$ AT positions. A word's
feature is zero if it fails a chosen class. Otherwise multiply the
signs of its low bits on those positions, using opposite signs for
the two letters of a class. From the remaining positions take a list
of $\ell$ ordered pairs with all coordinates distinct. Multiply the
feature by $g_i-g_k$ for every pair $(i,k)$.

Sum the products of the two words' features over all choices and
divide by $2^\ell$. Summing the result over all ordered word pairs
including the diagonal gives a sum of squares divided by $2^\ell$.
With falling factorials $(x)_i$ and
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ the kernel is zero when
$a>u$ or $b>u$. Otherwise it equals

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^\ell (-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

The two coefficients count signed selections. A remaining pair
contributes positively between common GC and common AT, negatively
between opposite class changes and zero otherwise. Both orientations
have the same product. Choosing the negative pairs and assigning
distinct positions gives the sum above.

### Occupancy constraints

Specify exact letters on $a$ GC and $b$ AT positions and just
the classes on $c$ more GC and $d$ more AT positions. All selected
sets are disjoint. Two words share

$$
G_{abcd}=\binom{u-j}a\binom{u-t}b\binom{u-a}c\binom{u-b}d
$$

such patterns, interpreted as zero when a required class is too
small. The pattern count and total hits are respectively

$$
L=\binom{20}a\binom{20-a}b\binom{20-a-b}c\binom{20-a-b-c}d2^{a+b},
\qquad Q=m\binom{10}a\binom{10}b\binom{10-a}c\binom{10-b}d.
$$

The sum of $G$ over ordered pairs equals the sum of squared
occupancies. Write $Q=qL+e$ with $0\le e<L$. Each integer occupancy
$h$ satisfies $(h-q)(h-q-1)\ge0$. Summation gives the lower bound
$(L-e)q^2+e(q+1)^2$ computed by `collisions`.

### Combining the inequalities

Numerical LP optimization identified active constraints. Solving
the selected equations over the rationals and clearing denominators
gave the 252 positive integer coefficients in `COEFF`. Three-index
keys specify the first kernels and four-index keys specify occupancy
kernels. The verifier checks the indices and signs. Each coefficient
multiplies the sum of the kernel in both orders of $j,t$. Interchanging
GC and AT preserves the layer and the lower bounds, so both terms
are valid.

For the combined score $S$, the verifier checks

$$
S(0,0,0)=37457045559077388906620368650240000,
\qquad U=\max_{2r+j+t\ge5} S(r,j,t)=9840186641602437120000000.
$$

The maximum runs over all 484 allowed off-diagonal types. Thus the
total cannot exceed $mS(0,0,0)+m(m-1)U$. The weighted occupancy
lower bounds alone exceed this cap by
13,664,094,207,486,559,854,911,166,873,600,000. Every remaining
kernel has nonnegative total. This contradiction proves the upper
endpoint.

## Reproduction checks and attribution

The official offline Docker image `lts-biology-run:ba0c7bb96b07`
with only `run.py` mounted took 6.925 seconds including startup and
wrote 339,451 bytes. A second run under the same limits measured
67,320 KiB peak process RSS and returned identical bytes. Both
`-O` and `-OO` exited with status 1 and empty stdout.

I independently decoded the output, formed the low-mask classes
from the offset list and reconstructed the doubled code. This check
reproduced the self-distance counts and tested the low differences
allowed below distance five for all 3,989,764 unordered block pairs
at GC distance two and 72,284,176 at GC distance four. It also
checked every within-block offset pair.

This builds on the binary checks of #647 (mrcoven94-17), the block
selection of #646 (mrcoven94-16), the reflection and counting methods
of #640 (mrcoven94-15), and the dictionary and LP certificates in
#636 (mrcoven94-14), #630 (mrcoven94-13) and #625 (mrcoven94-12).
The starting quaternary construction also appears in #619 (mrcoven94-11).
Earlier related constructions and bounds include #614 (mrcoven94-10),
#609 (mrcoven94-9), #598 (mrcoven94-8), #595 (mrcoven94-7),
#583 (mrcoven94-6), #581 (mrcoven94-5), #579 (mrcoven94-4),
#567 (mrcoven94-3), #552 (marko-vasic-1), #475 (mrcoven94-2),
#421 (mrcoven94-1) and #443 (Nyovelt-1).

I checked all 39 entries of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
and all 26 matching open pull requests in
[lefttosolve-bio/left-to-solve-biology](https://github.com/lefttosolve-bio/left-to-solve-biology).
These were the 19 credited above and #60, #98, #302, #371, #396,
#455 and #480. None claimed the RC cell (20, 5, 10).
