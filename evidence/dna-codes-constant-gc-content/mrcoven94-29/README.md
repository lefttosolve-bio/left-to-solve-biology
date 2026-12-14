# 739,024 reverse-complement representatives at (20, 7, 10)

$$
739{,}024 \le A_4^{\mathrm{GC,RC}}(20,7,10) \le 8{,}639{,}121.
$$

The construction gives four representatives for every choice of ten GC
positions. Adjoining their reverse complements gives 1,478,048 distinct
words of minimum Hamming distance seven. Exactly 14,800 representatives
attain the minimum distance of eight to their own reverse complements.
This improves one secondary cell. The exact maximum is open.

## Benchmark and selection

| RC cell | Gaborit–King (2010) | Aboluion–Smith–Perkins (2012) | Comparison with the larger bound |
| --- | ---: | ---: | --- |
| (20, 6, 10) | 11,806,240 | 11,806,240 | At most 0.33% gain in the family screened |
| (20, 7, 10) | 184,756 | 369,008 | 739,024 representatives, up 100.27% |
| (20, 8, 10) | 184,756 | 184,756 | 4.55% gain in a preliminary trial |

At distance seven the increases are 554,268 (300%) over 2010 and
370,016 (100.27%) over 2012. I ranked the trials by the smaller of
the two percentage gains. Only distance seven is submitted here.

I read the second [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html)
dated June 23, 2010. For [Aboluion, Smith and Perkins, Discrete Mathematics
312 (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021), I used
[Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
Of 170 compared cells, it lists 33 improvements and no decreases.
Only distance seven changes among the three entries here. The 2012
comparison allows the best GC weight. This certificate fixes it at ten.

For the distance-six screen I used the [quaternary linear code of
dimension 13](https://www.codetables.de/BKLC/BKLC.php?q=4&n=20&k=13).
For each of the 51 full-support dual words normalized at the first
coordinate, I multiplied the code by that word coordinatewise and
projected each symbol to its high bit in the basis $1,\omega$.
I counted the weight-ten layer in every translated projection.
Equivalently, take the binary masks $U$ selecting subsets of that
dual word which are themselves dual words when zeroed elsewhere.
These are exactly the checks on the projection, by field linearity.
For a shift $s$, half the layer size including multiplicity is
$32\sum_{u\in U}(-1)^{u\cdot s}K_{10}(20,|u|)$ by binary character
orthogonality. The largest value was 11,844,096 before any RC losses.
At distance eight, I tested two blocks of ten coordinates with
circulant binary maps. One trial gave 386,816 weight-ten words,
including 480 fixed by the chosen involution. These screens give
no global upper bounds on the other cells.

I checked all 39 entries of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
All have length at most 16. I checked the file paths of all 590 open
pull requests through #675 in
[lefttosolve-bio/left-to-solve-biology](https://github.com/lefttosolve-bio/left-to-solve-biology)
and inspected the 37 submissions for this problem. They comprise the
30 credited below plus #60, #98, #302, #371, #396, #455 and #480.
None claimed any of these three RC cells.

## Reproducing the explicit list

Run `python -I run.py > result.txt` with Python 3.12. The first JSON
line contains the parameters, size, 20 compressed ASCII columns and two
histograms indexed from distance zero. The last line matches
`claim.json`. The columns contain the actual letters of the
representatives in display order. Decode them from stdout alone with

```python
import base64
import json
import zlib

with open("result.txt") as f:
    record = json.loads(f.readline())
columns = [zlib.decompress(base64.b64decode(c, validate=True))
           for c in record["words"]]
assert len(columns) == 20 and all(len(c) == 739024 for c in columns)
for row in zip(*columns, strict=True):
    print(bytes(row).decode("ascii"))
```

## A circulant code with two extra binary generators

Work with 20-bit masks, numbering from the least significant bit.
Write $R$ for cyclic left rotation by one, $J=R^{10}$, $F=2^{20}-1$
and $B=2^{10}-1$. All mask additions are XOR. Put

$$
L(x)=\bigoplus_{i:x_i=1} R^i(3046),\qquad
E=\{0,F/3,2F/3,F\}.
$$

The bits set in 3046 are 1, 2, 5, 6, 7, 8, 9 and 11.
For $0\le x<2^{20}$ and $e\in E$, define two masks

$$
g=L(x)\oplus e\oplus B,\qquad t=x\oplus B.
$$

At internal position $i$ take letter $2g_i+t_i$ of ATCG, indexed
from zero. Display the positions in order $0,1,\ldots,9,19,18,\ldots,10$.
Keep exactly the words with $|g|=10$.

The starting idea is the circulant graph representation of additive
codes, as in [Danielsen and Parker](https://arxiv.org/abs/0902.3883).
I scanned binary circulant first rows with zero diagonal. For distance
seven it suffices to test first-mask differences of weight at most
six. I first allowed the all-ones second-mask difference, then tested
both alternating differences. The latter two, together with zero and
the all-ones mask, give the two-dimensional space $E$. I selected
3046 for its distance and even-parity image. The verifier tests every
difference without needing the search.

### Counting and reverse complement

The checker constructs $L$ by doubling its value table once per input
bit. It checks that the nullspace consists of $0,F$, that every image
has even weight and that exactly half the masks occur. Thus every
even mask occurs twice. Every tag and $B$ have even weight. Each of
the $\binom{20}{10}$ GC masks therefore has two preimages for each
of four tags. Conversely the letters recover $g,t$ and hence $x,e$
uniquely. The checker marks each input in a bitmap and checks that
each GC mask occurs eight times in the doubled code.

Reversal in display order is $J$ in internal coordinates. Complement
flips the low bit. Since $JB=B\oplus F$, $JL=LJ$ and $Je=e$, the mate
of $(x,e)$ is $(Jx,e\oplus F)$. Taking tags $0,F/3$ selects exactly
one member of each pair. This gives $4\binom{20}{10}=739{,}024$
representatives. Within each tag the checker lists the least preimages
in increasing GC mask order, then their XOR translates by $F$.

The verifier checks all five-letter lookup blocks and both bits of
every letter in them. For every representative it constructs both
words, checks their lengths, alphabets and GC counts, and compares
the mate with the directly reversed and complemented string.
It tests the distance to that mate using both masks and records
`self_distances`. It checks the compression round trip column by column.

### Exhaustive pair verification

For any two inputs put $z=x\oplus x'$ and $f=e\oplus e'$. The
difference of their low masks is $z$ and that of their GC masks is
$u=L(z)\oplus f$. The letters differ exactly where either bit differs.
The Hamming distance is therefore

$$
\operatorname{popcount}(z\mathbin{\rm OR}u).
$$

The checker tests all $4\cdot2^{20}-1$ nonzero differences and requires
this value to be at least seven. This covers every pair in the doubled
code. In particular, it covers all cross-distances.

For each difference, write $h=|u|$. To preserve weight ten a starting
GC mask must have $h/2$ ones among the changed positions. There are
eight starting words for each qualifying mask and the difference
determines the endpoint. The checker consequently adds

$$
8\binom{h}{h/2}\binom{20-h}{10-h/2}
$$

to the corresponding bin of `ordered_distances`. All $h$ are even.
The sum is $1{,}478{,}048^2$, including 1,478,048 diagonal entries
and 505,190,400 ordered pairs at distance seven.

## Integer association-scheme LP dual

Suppose there are 8,639,122 representatives. Any larger code contains
a subset of that size. Reverse complement preserves distance and GC
weight, and the cross-distance requirement separates the two halves.
Thus we have $m=17{,}278{,}244$ distinct words of weight ten.

For an ordered pair let $r$ count changes from GC to AT. The reverse
direction also has $r$ changes. There are $u=10-r$ common positions of
each class. Let $j$ and $t$ count differing letters within common GC
and common AT positions respectively. The distance is $2r+j+t$.

### Three-index kernels

Select disjoint sets of $a$ GC and $b$ AT positions. A word failing a
specified class has feature zero. Otherwise multiply the signs
$(-1)^{t_i}$ of the selected low bits. From the remaining coordinates
take a list of $\ell$ ordered pairs with all $2\ell$ positions distinct.
For each pair $(i,k)$ multiply the feature by $g_i-g_k$.

Sum the products of two words' features over all choices, dividing by
$2^\ell$. The total over ordered word pairs is a sum of squares divided
by $2^\ell$, hence nonnegative. With falling factorials $(x)_i$ and
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$, the resulting kernel is

$$
K_a(u,j)K_b(u,t)\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

Use zero when $a>u$ or $b>u$. The two coefficients enumerate signed
selections. A positive pair joins a common GC position to a common AT
position. A negative pair joins changes in opposite directions. Each
has two orientations. Choosing the $i$ negative pairs and filling
distinct coordinates yields the displayed sum.

### Four-index occupancy kernels

Specify exact letters on $a$ GC and $b$ AT positions and just the
classes on $c$ further GC and $d$ further AT positions, all disjoint.
Two words share this many patterns, with the same zero convention,

$$
G_{abcd}=\binom{u-j}a\binom{u-t}b\binom{u-a}c\binom{u-b}d.
$$

The number of possible patterns and the total hits are

$$
P=\binom{20}a\binom{20-a}b\binom{20-a-b}c\binom{20-a-b-c}d2^{a+b},
\qquad Q=m\binom{10}a\binom{10}b\binom{10-a}c\binom{10-b}d.
$$

Summing $G$ over ordered pairs gives the sum of squared pattern counts.
Write $Q=qP+e$ with $0\le e<P$. Each integer count $v$ satisfies
$(v-q)(v-q-1)\ge0$. Summing proves the lower bound
$(P-e)q^2+e(q+1)^2$ used by `collisions`.

### Checking the inequality

I used a numerical LP to find weights, normalizing by the diagonal
and centering each occupancy kernel by subtracting $G(0,0,0)^2/P$.
I updated the occupancy bounds at the trial size, undid the diagonal
scaling and rounded the positive multipliers after multiplying by
$10^{36}$. Verification uses only the resulting integers and the
original uncentered kernels.

The checker validates all 209 three-index and five four-index entries
in `COEFF`. Each positive coefficient multiplies the sum of its kernel
at $(r,j,t)$ and $(r,t,j)$. Exchanging the two classes preserves weight
ten, so the bounds apply to both summands. For the combined score $S$,
the verifier evaluates the diagonal and all 456 permitted off-diagonal
types. It obtains

```text
S(0,0,0)                          34560433560597524145525421912634181285838848
U = max S(r,j,t) for 2r+j+t >= 7  88334200673242344764479652770086912
occupancy lower bound minus cap   130361376995101403728232988284775882031104
```

The total is at most $mS(0,0,0)+m(m-1)U$. The weighted occupancy
lower bound alone exceeds that cap by the positive integer shown.
All remaining totals are nonnegative, proving the contradiction.

## Checks and credits

With only `run.py` mounted, the official offline Docker command in
`lts-biology-run:ba0c7bb96b07` ran Python 3.12.16 in 7.085 seconds
including startup and wrote 416,298 bytes. A second run under the
same limits measured 44,344 KiB peak process RSS and produced identical
bytes. Both `-O` and `-OO` exited with status 1 and empty stdout.
The checker uses only Python standard-library integer arithmetic.

As an independent check, I decoded stdout, packed letters in ACGT
order and reconstructed all mates. Binary elimination on differences
from the first word gave rank 22. I computed the XOR autocorrelation
of the doubled set in this basis with an integer Walsh transform and
converted each difference back to letter distance. Every bin matched
the verifier's ordered-pair histogram. Direct comparisons with the
mates also matched every self-distance bin.

The column encoding follows #674 (mrcoven94-27). The binary mask
checks and symmetric LP dual adapt #650 (mrcoven94-18). The
independent transform check builds on #640 (mrcoven94-15).

Related certificates in the same repository include #675 (mrcoven94-28),
#672 (mrcoven94-26), #668 (mrcoven94-25), #667 (mrcoven94-24),
#664 (mrcoven94-23), #662 (mrcoven94-22), #659 (mrcoven94-21),
#656 (mrcoven94-20), #652 (mrcoven94-19), #647 (mrcoven94-17),
#646 (mrcoven94-16), #636 (mrcoven94-14), #630 (mrcoven94-13),
#625 (mrcoven94-12), #619 (mrcoven94-11), #614 (mrcoven94-10),
#609 (mrcoven94-9), #598 (mrcoven94-8), #595 (mrcoven94-7),
#583 (mrcoven94-6), #581 (mrcoven94-5), #579 (mrcoven94-4),
#567 (mrcoven94-3), #475 (mrcoven94-2), #421 (mrcoven94-1),
#552 (marko-vasic-1) and #443 (Nyovelt-1).
