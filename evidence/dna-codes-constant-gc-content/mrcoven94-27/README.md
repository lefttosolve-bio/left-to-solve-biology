# 150,325 reverse-complement representatives at (19, 7, 9)

$$
150{,}325 \le A_4^{\mathrm{GC,RC}}(19,7,9) \le 2{,}438{,}188.
$$

Each word has nine C or G letters. Adjoining the reverse complements
gives 300,650 distinct words with minimum Hamming distance seven.
The closest a representative comes to its own mate is nine, attained
by 7,914 representatives. The exact maximum remains open.

## Choosing the cell

| RC cell | Gaborit–King 2010 | Aboluion–Smith–Perkins 2012 | Gain over 2010 | Gain over 2012 |
| --- | ---: | ---: | ---: | ---: |
| (19, 7, 9) | 46,838 | 92,252 | 103,487 (220.95%) | 58,073 (62.95%) |
| (20, 7, 10) | 184,756 | 369,008 | | |
| (20, 8, 10) | 184,756 | 184,756 | | |

The first comparison uses the [Gaborit–King RC table](https://rambutan.umassmed.edu/king/dnacodes.html)
dated June 23, 2010. The second uses [Aboluion, Smith and Perkins,
Discrete Mathematics 312 (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021),
which takes the best GC weight. The [available article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
gives the caption but omits the cells. I used [Mikhail Levit's
170-cell comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
for the numerical comparison. It lists both distance-seven changes
and reports no change at length 20 and distance eight.

I ranked the trials by the smaller percentage gain. At length 20,
extending the quadratic-residue parent by its field sum gives
distance eight. I used the involution taking $i$ to $-1/i$ modulo
19, exchanging zero and infinity. Among 21 normalized full-support
invariant dual scalings, the largest weight-ten layer gave 184,756
pairs. That ties the distance-eight benchmark and falls short at
distance seven. For the [shortened constacyclic distance-seven
parent](https://www.codetables.de/BKLC/BKLC.php?q=4&n=20&k=11),
the incidence graph of its 54 minimum dual supports had a cyclic
coordinate group of order six. Its only involution fixes six
positions, so it cannot implement the ten swaps of reversal.
Only length 19 improved both columns in these trials. This submission
claims just that cell. The comparisons do not bound what other
constructions could achieve.

I checked all 39 entries in [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
They have lengths at most 16. I also checked the files of the 35
matching open pull requests in [lefttosolve-bio/left-to-solve-biology](https://github.com/lefttosolve-bio/left-to-solve-biology)
through #672. They were the 28 credited below plus #60, #98, #302,
#371, #396, #455 and #480. None claimed any of the three RC cells.

## Reproducing the words

Run `python -I run.py > result.txt` with Python 3.12. The first JSON
line contains the table, parameters, size, explicit list in column
order and two histograms indexed by distance from zero. The last
line matches `claim.json`. Each of the 19 strings in `words` expands
to one column of 150,325 ASCII letters, with the first column on
the left. This decoder needs only stdout.

```python
import base64
import json
import zlib

with open("result.txt") as f:
    record = json.loads(f.readline())
columns = [zlib.decompress(base64.b64decode(s, validate=True))
           for s in record["words"]]
assert len(columns) == 19 and all(len(c) == 150325 for c in columns)
for row in zip(*columns, strict=True):
    print(bytes(row).decode("ascii"))
```

## Constructing the doubled code

Write the elements of the four-element field as 0, 1, 2, 3 for
$0,1,u,u+1$, with $u^2=u+1$. Addition is XOR. Start with the
[quaternary quadratic-residue code](https://www.codetables.de/BKLC/BKLC.php?q=4&n=19&k=10).
In coordinates $0,\ldots,18$ take a vector with digit 2 at zero,
digit 1 at each nonzero square modulo 19 and zeros elsewhere.
Reducing its cyclic shifts over the field gives the ten systematic
rows in `ROWS`. Multiply each column by its digit in `SCALE`.
I searched the 19 full-support dual scalings fixed by negating
the coordinate and squaring its digit.

The verifier starts from those rows and the selected scale.
A message uses two bits per coefficient with row zero in the
least significant pair. The parent map $P$ is binary linear.
Two tables give the contributions of the lower and upper ten bits.
The checker tests all $2^{20}-1$ nonzero messages and finds
$\mathrm{wt}(P(i))\ge7$. Every pairwise difference is one of these
images, proving both injectivity and the distance condition.

Let $T(x)_j=x_{-j}^2$ with subscripts modulo 19. Squaring exchanges
2 and 3 and fixes 0 and 1. For each of the 20 binary generators,
the checker undoes the scaling on the first ten digits of its
image under $T$, recovers the message and verifies the entire image.
This proves that $T$ preserves the parent. The function `reflect`
implements it on messages.

Read columns in the order $-9,\ldots,-1,0,1,\ldots,9$. On the left
translate digits 0 through 3 by ATCG. On the right use TACG.
Under these bijections $T$ acts as reverse complement outside the
center. At the center use the following assignments.

| Parent center | Letter | Center after reflection | Mate letter | Representatives |
| ---: | --- | ---: | --- | ---: |
| 2 | A | 3 | T | 97,240 |
| 1 | C | 1 | G | 43,758 |
| 0 | C | 0 | G | 9,327 |

Take every message with center 2 and nine outer high bits set.
For center 0 or 1 the outer weight must be eight. Since the first
scale factor is one, the low two message bits are the center digit.

### Choosing which fixed digits to keep

A pair can lose distance only when its two different center digits
0 and 1 receive the same letter. Thus the only dangerous message
differences have parent weight seven and center digit 1. There are
exactly 42. Write $E$ for that set.

A proposed center-zero representative $i$ rules out all center-one
representatives in $i\mathbin{\mathrm{XOR}}E$. I joined two proposals
if they were reflections of one another or if together they blocked
both orientations of a center-one orbit. I discarded proposals
incompatible with themselves. Starting with a greedy independent set,
I inserted proposals while removing conflicting choices, then filled
the available gaps. The selected 9,327 messages are stored as a
compressed bit vector in `PICKS`, bit $i\bmod8$ of byte $\lfloor i/8\rfloor$.

The verifier marks the exclusions again. From each eligible center-one
pair it takes the smaller message if allowed and otherwise the larger,
checking that this succeeds. It then constructs every word and its
mate, checks their literal reverse-complement relation, lengths,
alphabet, GC weights and self-distances, and marks both parent
messages in a single array rejecting any repetition. For every
retained center-zero message on either side it checks all 42
differences. No retained neighbor has the same center letter.
Distinct parent messages therefore still give distinct words at
distance at least seven. The column encoding is round-trip checked.

### Counting all distances

For the indicator $f$ of the retained parent messages, the number
of ordered pairs with XOR $z$ is
$H((Hf)^2)(z)/2^{20}$, with $H_{xy}=(-1)^{x\cdot y}$. This follows
by summing the characters over the frequency index. Accumulate these
counts by the weight of $P(z)$. For all messages with center
digit 0 or 1 the second lowest message bit is zero. Delete that bit
and repeat in dimension 19, first for this whole subset and then
for the part with center C. Restore the deleted bit in each XOR to
look up the parent distance. Within each distance bin and each
parity of the XOR, the number of G/G pairs equals the C/C count
by reflection.

For an odd XOR the digits differ. Move twice the C/C count down
one distance bin because the letters coincide. For an even XOR the
digits agree. Subtract twice the C/C count from the whole subset
count and move that remainder up one bin because C and G differ.
No other pair changes distance. The final histogram sums to
$300650^2$, with 300,650 diagonal pairs, zero at distances one
through six and 35,521,888 ordered pairs at distance seven.

The Walsh transform uses 1,024 biased integer lanes per block.
The first transform has magnitudes at most $2^{20}$. After squaring,
the second has magnitudes at most $2^{60}$. Offsets $2^{29}$ and
$2^{61}$ in 32-bit and 64-bit lanes keep sums and differences
within each lane. Every division by the transform size is checked
for zero remainder.

## Integer LP dual for the upper endpoint

Suppose there are at least 2,438,189 representatives. Keep exactly
that many and adjoin their mates. Minimum distance, including the
self-mate constraint, gives $m=4{,}876{,}378$ distinct words.
We exclude even an ordinary code of this size on the layer.

For two words let $r$ be the number of GC-to-AT changes. There are
also $r$ AT-to-GC changes. The words share $u=9-r$ GC positions
and $v=10-r$ AT positions. Let $j,t$ count letter disagreements
within these two sets. The distance is $2r+j+t$. These triples
index the relations of the constant-GC association scheme.

### Positive semidefinite kernels

A three-index coefficient in `COEFF` uses the kernel below, with
$(x)_s$ the falling factorial and
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$. It is zero for $a>u$ or $b>v$.
Otherwise it is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^\ell (-1)^i\binom\ell i
 (u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

To see positivity, specify disjoint sets of $a$ GC and $b$ AT
coordinates. Give a word feature zero if it fails a class requirement,
and otherwise take the product of signs of its selected letters,
using opposite signs within each class. Multiply by $g_p-g_q$ for
each of an ordered list of $\ell$ ordered coordinate pairs outside
these sets, using distinct coordinates throughout. Here $g_p$ is
the GC indicator at $p$.

Sum the two words' feature products over all such choices and divide
by $2^\ell$. The signed selections give the two Krawtchouk factors.
A coordinate pair contributes positively between common GC and common
AT, negatively between changes in opposite directions, and zero
otherwise. Its two orientations give equal contributions. Choosing
the negative pairs and filling the positions gives the displayed
sum. Summing over all ordered word pairs including the diagonal
now gives a sum of squares divided by $2^\ell$, hence a nonnegative
total.

### Integer occupancy constraints

A four-index key $(a,b,c,d)$ specifies exact letters on $a$ GC and
$b$ AT coordinates and only class membership on $c$ further GC
and $d$ further AT coordinates. All sets are disjoint. Two words
share this many patterns, with impossible selections counted as zero,

$$
G_{abcd}=\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d}.
$$

The number of patterns and the total number of hits are

$$
L=\binom{19}a\binom{19-a}b\binom{19-a-b}c\binom{19-a-b-c}d 2^{a+b},
\qquad Q=m\binom9a\binom{10}b\binom{9-a}c\binom{10-b}d.
$$

Write $Q=qL+e$ with $0\le e<L$. The sum of $G$ over ordered
word pairs equals the sum of squared pattern occupancies. Each
integer occupancy $h$ satisfies $(h-q)(h-q-1)\ge0$. Summing gives
a lower bound of $(L-e)q^2+e(q+1)^2$, evaluated by `collisions`.

### Checking the contradiction

I solved a numerical LP on the pair distribution, normalizing
kernels by their diagonals. I centered the occupancy kernels by
subtracting the constant $G(0,0,0)^2/L$ and updated the occupancy
bounds at the trial size. I rescaled the positive dual multipliers
to the original kernels and rounded to integers after multiplying
by $10^{36}$. Only the resulting integer inequalities enter the proof.

The verifier checks all 308 three-index and four four-index
coefficients for valid indices and positivity. For their weighted
sum $S$ it evaluates the diagonal and all 390 admissible off-diagonal
types. The resulting values are

```text
S(0,0,0)                         4881034253808302809771875313571223966842880
U = max S(r,j,t) for 2r+j+t >= 7 244544011516757299901240173572128768
occupancy floor minus cap         7133158014560466570319010005867115424251904
```

The sum over the code is at most $mS(0,0,0)+m(m-1)U$. Even the
weighted occupancy lower bounds alone exceed this cap by the
positive integer above. The other kernels have nonnegative totals,
which proves the contradiction.

## Verification and credits

With only `run.py` mounted, the official offline Docker command in
`lts-biology-run:ba0c7bb96b07` ran Python 3.12.16 in 10.065 seconds
including startup and wrote 705,984 bytes. A second run under the
same limits measured 66,608 KiB peak process RSS and gave identical
stdout. Both `-O` and `-OO` exited with status 1 and empty stdout.
The verifier uses only Python standard-library integer arithmetic.

I independently decoded the columns, packed the letters in ACGT
order, and reconstructed the mates. For each representative I
directly compared all 300,650 words by XOR and population count.
Reflecting both arguments preserves distance, so doubling the
result covers every ordered pair. This check caught an omitted
upward correction for equal parent center digits assigned different
letters. The corrected output has the identical word columns and
matches every independently computed bin of both histograms.

The quadratic-residue reflection and conflict search build on
#609 (mrcoven94-9). The center assignment and packed Walsh method
adapt #640 (mrcoven94-15). The integer dual uses the kernel and
occupancy checks from #640 and #650 (mrcoven94-18).

Related certificates and constructions in the same repository include
#672 (mrcoven94-26), #668 (mrcoven94-25), #667 (mrcoven94-24),
#664 (mrcoven94-23), #662 (mrcoven94-22), #659 (mrcoven94-21),
#656 (mrcoven94-20), #652 (mrcoven94-19), #647 (mrcoven94-17),
#646 (mrcoven94-16), #636 (mrcoven94-14), #630 (mrcoven94-13),
#625 (mrcoven94-12), #619 (mrcoven94-11), #614 (mrcoven94-10),
#598 (mrcoven94-8), #595 (mrcoven94-7), #583 (mrcoven94-6),
#581 (mrcoven94-5), #579 (mrcoven94-4), #567 (mrcoven94-3),
#475 (mrcoven94-2), #421 (mrcoven94-1), #552 (marko-vasic-1)
and #443 (Nyovelt-1).
