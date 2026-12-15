# 373,376 ordinary constant-GC words at (19, 7, 9)

$$
\boxed{373{,}376\le A_4^{\mathrm{GC}}(19,7,9)\le 4{,}876{,}376}
$$

This claims one first-table cell. Every word has length 19 and nine C or G
letters. The minimum Hamming distance is seven. There is no reverse-complement
(RC) condition. The exact maximum remains open.

The construction adds 3,248 words to the first table (0.878%). It also
exceeds twice the matching RC submission by 72,726 words. The parent
is a binary linear code on pairs of bits. A choice of which pairs count
as GC gives 11,668 distinct GC masks, each with 32 words. The verifier
proves that no independent permutations of the four letters at the
19 positions of this parent give a larger weight-nine layer.

## Comparison

| Distance | First table | Twice ASP | Twice survey XII | Twice open RC | Best trial |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 5,922,048 | 1,477,544 | 1,477,544 | 4,708,832 (#640) | 5,922,048 |
| 7 | 370,128 | 184,504 | 184,504 | 300,650 (#674) | 373,376 |

I compared gains against the largest benchmark in each row. Only
distance seven improved it. At distance six I tried the parent in
[#640](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/640)
and all single shortenings of the [Edel and Bierbrauer code](https://www.codetables.de/BKLC/BKLC.php?q=4&n=19&k=11).
The screen used full-support field dual multipliers up to a common
factor and every translation of the resulting binary projection.
At distance seven the [shortened constacyclic code](https://www.codetables.de/BKLC/BKLC.php?q=4&n=19&k=10)
tied the table, and shortening the additive construction of
[#677](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/677)
gave 370,240. The best trial came from two blocks of nine positions
and a fixed position. These comparisons rank the trials only.

The [Gaborit and King table](https://rambutan.umassmed.edu/king/dnacodes.html),
updated June 23, 2010, marks both ordinary entries with c for their
linear construction. It includes results marked x from [Smith, Aboluion,
Montemanni and Perkins, SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005).
The numerical comparison for [Aboluion, Smith and Perkins (2012),
Table 8](https://doi.org/10.1016/j.disc.2011.11.021) uses [Mikhail
Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt),
which allows their choice of weight. In [The Art of DNA Strings](https://arxiv.org/pdf/1607.00266#page=12)
by Limbachiya, Rao and Gupta, Table XI classifies bounds, XII gives
738,772 and 92,252 RC words, and XIII starts at distance ten.
Adjoining all reverse complements doubles an RC code. The operation
preserves GC count and distance, and the cross-distance tests,
including self comparisons, separate the halves.

I checked all 39 [owhs/DNA_GC_codes_2026 entries](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, alphabet, length, weight, uniqueness and pair distances,
including mates for the 22 RC codes. None exceeds length 16.
The [open PR review](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
covered changed paths for 708 open PRs through #795 and the
108 matching submission READMEs. Neither ordinary cell was claimed.
The matching RC entries are #640 and [#674](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/674).

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The program uses
integer arithmetic and the standard library with no external input.
The first line contains the parameters, explicit codeword list stored by
column, unordered distance histogram, relabeling bound and upper-bound
totals. The second line matches `claim.json`.

```json
{"interval": ["373376", "4876376"]}
```

This recovers the list from stdout alone.

```python
import base64, json, zlib
with open("result.txt") as f:
    record, claim = map(json.loads, f)
cols = [zlib.decompress(base64.b64decode(s, validate=True))
        for s in record["words"]]
assert len(cols) == 19 and all(len(c) == 373376 for c in cols)
for row in zip(*cols, strict=True):
    print(bytes(row).decode("ascii"))
```

In `lts-biology-run:ba0c7bb96b07`, the one-CPU offline command with only
`run.py` mounted read-only took 2.981 seconds including startup and
printed 100,303 bytes. A final run of the same command took 3.587 seconds
and gave identical output. A repeat under the same limits gave identical
output with Python 3.12.16 and 32,244 KiB peak process RSS measured
by `resource.getrusage`. Both `-O` and `-OO` exited 1 with empty stdout.

## Construction and verification

Each row of `ROWS` gives two 19-bit masks $(g,t)$, least significant
bit first. Generate the XOR span of these 20 rows, toggle bit 9 of $g$,
and retain the vectors whose new $g$ has weight nine. At position $i$
take the letter at zero-based index $2g_i+t_i$ in ATCG.

### How I found the rows

The following recipe describes the search result before changing the
letter maps. It is optional for verification. Write $R$ for rotation
one place toward more significant bits in a nine-bit block, and
$P(a)=a\oplus(a\ll3)$. For each of the two rows below, take shifts
$R^i$ for $0\le i<6$ simultaneously in all four blocks. The first
two blocks are the low nine and next nine bits of $x$, the other two
are those of $y$. Both final bits are zero.

| $x_0$ | $x_1$ | $y_0$ | $y_1$ |
| --- | --- | --- | --- |
| $P(1)$ | $P(1)$ | 0 | $P(14)$ |
| 0 | $P(28)$ | $P(1)$ | $P(51)$ |

I fixed the first right-block coefficient at one in the final
screen, varied the other three and screened the 4,095
nonzero combinations for distance. For extensions, I tested patterns
of period three in both blocks and retained subspaces whose nonzero
cosets had distance at least seven from the initial span.

The final screen tested 5,148 candidate generators, counting
equivalent presentations separately. I enumerated full-support
binary dual vectors to choose the GC forms. For each, a Walsh
transform over the mask checks evaluated all offset choices by the
character formula below. The top count appeared 180 times. Only the
listed generator is needed for the certificate.

For the eight extra rows, read the low 12 bits of an integer as
four successive three-bit chunks, least significant first. Repeat
each chunk three times in the corresponding block. Bits 12 and 13
supply bit 18 of $x$ and $y$, respectively. Use 222 and 1584, each
followed by its rotation within every three-bit chunk, then 63,
448, 4103 and 11776.

To get the displayed generator from these rows, let $h=365$,
$k=524214$. Use bitwise AND, XOR and OR to form
$g=(x\mathbin{\&}h)\oplus(y\mathbin{\&}k)$.
For $t$ take the bit of $y$ where $h$ is one and the bit of $x$
elsewhere. Since $h$ OR $k$ is all ones, this is invertible locally.

### Counting every pair

Binary elimination gives 15 independent GC masks and five rows
whose GC masks vanish. The first span gives 32,768 distinct blocks
indexed by 15-bit messages. The second gives 32 distinct low masks.
Translation preserves distinctness of the high masks, so blocks
are disjoint. Within a block the verifier checks every word for
uniqueness, length, alphabet and weight.

Write $f(i)$ for the indicator that block $i$ is retained. Exactly
11,668 blocks survive. For each block difference $a$, the number of
ordered block pairs is

$$
C(a)=\sum_i f(i)f(i\oplus a).
$$

The unnormalized binary Walsh transform $H$ has entries
$(-1)^{i\cdot a}$. By character orthogonality,
$C=H((Hf)^2)/32768$ with pointwise squaring. The program checks
each division. Each low-mask difference has exactly 32 ordered
realizations for each block pair. The common translation cancels.
Thus each of the $2^{20}$ differences $(g,t)$ contributes $32C(a)$
ordered pairs at distance $|g\mathbin{\mathrm{OR}}t|$.

The verifier checks every nonzero difference for distance at least
seven, counts exactly $M$ diagonal pairs and $M^2$ total pairs,
then removes the diagonal and halves each bin. Exactly 41,289,408
unordered pairs have distance seven. I independently decoded the
stdout columns, packed the letters in two bits each in ACGT order,
and directly compared all 69,704,632,000 unordered pairs. Every bin agreed.

### Optimality for this parent under letter permutations

Any choice of two letters to count as GC is a nonzero binary linear
form on the two local bits, plus an offset. These give all six choices.
Write $L$ for the resulting linear map from 20 message bits to 19
mask bits and $s$ for the offset. Put $B=\ker L^T$. Summing binary
characters over all messages and all masks of weight nine gives
the layer size

$$
2^{20-19}\sum_{v\in B}(-1)^{v\cdot s} K_9(19,|v|),
\qquad K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}.
$$

Characters outside $B$ cancel on the messages. Each $v\in B$ lifts
to a binary dual vector by using the local form wherever $v_i=1$
and zero elsewhere. The verifier enumerates the full binary dual,
checking that every nonzero vector occupies at least seven positions.
Hence the binary code $B$ has distance at least seven.

If $B$ omits the all-ones mask, disjoint radius-three balls imply
$|B|<512$, hence $|B|\le256$. Two supports of size at least 15 have
disjoint complements, since otherwise their distance would be at
most six. At most one has size at least 16. So there are at most
four of size 15. Using absolute values for all terms and allowing
an overcount gives at most
$2(92378+255\cdot286+4\cdot858+4862)=347204$ words.

Otherwise the lift of the all-ones mask specifies every local form.
The program checks all 986 full-support vectors of the dual, computes
$B$ for each and maximizes the absolute-value sum. The resulting
upper bound is attained by the listed construction.

## Upper bound for arbitrary ordinary codes

I used the integer kernel coefficients from #674 at the odd test
size $m=4{,}876{,}377$. Every larger ordinary code has a subset of
this size. The argument uses no symmetry or linearity of the code.
The kernel formulas and proof below follow #674 and #793.

For an ordered pair, let $r$ be the number of GC to AT changes.
There are also $r$ changes in the opposite direction. Write
$u=9-r$ and $v=10-r$ for the numbers of common GC and common AT
positions, and $j,t$ for mismatches within these respective sets.
The distance is $2r+j+t$.

### Positive semidefinite kernels

Choose disjoint position sets of sizes $a,b$ requiring GC and AT,
respectively. A word failing these tests gets feature value zero.
Otherwise take the product of signs on the chosen letters, assigning
opposite signs within each class. On the remaining coordinates take
an ordered list of $\ell$ disjoint ordered pairs $(i,k)$ and multiply
by the product of $g_i-g_k$ over this list, with $g$ the GC indicator.

The sum of feature products for two words over all choices, divided
by $2^\ell$, is a Gram kernel. Its total over all ordered word pairs
including the diagonal is a nonnegative sum of scaled squares.
Put $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(x)_i$ denote the
falling factorial. The kernel value is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(r)_i^2(u-a)_{\ell-i}(v-b)_{\ell-i}.
$$

The first factors sum the sign products. A contrast contributes +1
for a common GC paired with a common AT, and -1 for opposite changes.
All other cases vanish. Choosing the $i$ negative slots and filling
without replacement gives the sum. Both orientations contribute
equally, canceling the normalization. The value is zero if $a>u$ or
$b>v$.

### Integer occupancy kernels

Specify exact letters at $a$ GC and $b$ AT positions and just the
classes at a further $c$ GC and $d$ AT positions, all disjoint.
Two words share

$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d}
$$

such specifications, with zero for impossible choices. The sum over
all ordered pairs is the sum of squared occupancies of the cells.
The cell count $L$ and total number of hits $H$ are

$$
L=2^{a+b}\binom{19}{a}\binom{19-a}{b}\binom{19-a-b}{c}
\binom{19-a-b-c}{d},\qquad
H=m\binom{9}{a}\binom{10}{b}\binom{9-a}{c}\binom{10-b}{d}.
$$

For $H=qL+e$ with $0\le e<L$, every integer occupancy $h$ satisfies
$(h-q)(h-q-1)\ge0$. Summing yields a lower bound
$(L-e)q^2+e(q+1)^2$.

### Integer contradiction

The dictionary `COEFF` contains 308 positive integer weights with
three indices for the PSD kernels and four with four indices for the
occupancy kernels. The program verifies their signs and index ranges.
Let $F$ be the weighted sum of these kernels and $B$ its maximum
over all 390 possible off-diagonal types with $2r+j+t\ge7$,
$0\le r\le9$, $0\le j\le u$ and $0\le t\le v$.

The ordered sum of $F$ is at most $mF(0,0,0)+m(m-1)B$. The PSD terms
have nonnegative sums and the weighted integer occupancy bounds alone
give a strictly greater lower bound.

| Quantity | Integer |
| --- | ---: |
| Diagonal | 4881034253808302809771875313571223966842880 |
| Maximum off diagonal | 244544011516757299901240173572128768 |
| Cap | 29616786903146725305598598585205738365578742071296 |
| Occupancy floor | 29616789186060672634687798042804380760871559757824 |
| Excess | 2282913947329089199457598642395292817686528 |

This excludes $m$. I checked the same totals independently with
polynomial multiplication for the sign factors, set choices and
matchings for the contrasts, and $(2q+1)H-q(q+1)L$ for each
occupancy bound.

## Credits

The comparison and verification build on #793 (mrcoven94-99,
ordinary GC at (19,5,9)), #792 (mrcoven94-98, GC with RC at (20,6,10)),
#791 (mrcoven94-97), #790 (mrcoven94-96), #789 (mrcoven94-95)
and #788 (mrcoven94-94). The search drew on the additive approach
of #677 and the two-block approach of the concurrent length-18
worker. The distance transform and upper bound draw on #640 and
#674. Earlier contributions in this series include the following.

#785 (mrcoven94-93), #784 (mrcoven94-92), #783 (mrcoven94-91),
#782 (mrcoven94-90), #780 (mrcoven94-89), #779 (mrcoven94-88),
#777 (mrcoven94-87), #776 (mrcoven94-86), #774 (mrcoven94-85),
#773 (mrcoven94-84), #772 (mrcoven94-83), #770 (mrcoven94-82),
#768 (mrcoven94-81), #767 (mrcoven94-80), #766 (mrcoven94-79),
#765 (mrcoven94-78), #764 (mrcoven94-77), #763 (mrcoven94-76),
#762 (mrcoven94-75), #760 (mrcoven94-74), #759 (mrcoven94-73),
#758 (mrcoven94-72), #756 (mrcoven94-71), #754 (mrcoven94-70),
#753 (mrcoven94-69), #751 (mrcoven94-68), #750 (mrcoven94-67),
#749 (mrcoven94-66), #747 (mrcoven94-65), #746 (mrcoven94-64),
#745 (mrcoven94-63), #744 (mrcoven94-62), #742 (mrcoven94-61),
#741 (mrcoven94-60), #740 (mrcoven94-59), #739 (mrcoven94-58),
#738 (mrcoven94-57), #734 (mrcoven94-56), #733 (mrcoven94-55),
#732 (mrcoven94-54), #731 (mrcoven94-53), #729 (mrcoven94-52),
#728 (mrcoven94-51), #727 (mrcoven94-50), #725 (mrcoven94-49),
#724 (mrcoven94-48), #721 (mrcoven94-47), #720 (mrcoven94-46),
#719 (mrcoven94-45), #718 (mrcoven94-44), #717 (mrcoven94-43),
#716 (mrcoven94-42), #715 (mrcoven94-41), #714 (mrcoven94-40),
#713 (mrcoven94-39), #712 (mrcoven94-38), #707 (mrcoven94-37),
#705 (mrcoven94-36), #704 (mrcoven94-35), #702 (mrcoven94-34),
#701 (mrcoven94-33), #686 (mrcoven94-32), #681 (mrcoven94-31),
#680 (mrcoven94-30), #677 (mrcoven94-29), #675 (mrcoven94-28),
#674 (mrcoven94-27), #672 (mrcoven94-26), #668 (mrcoven94-25),
#667 (mrcoven94-24), #664 (mrcoven94-23), #662 (mrcoven94-22),
#659 (mrcoven94-21), #656 (mrcoven94-20), #652 (mrcoven94-19),
#650 (mrcoven94-18), #647 (mrcoven94-17), #646 (mrcoven94-16),
#640 (mrcoven94-15), #636 (mrcoven94-14), #630 (mrcoven94-13),
#625 (mrcoven94-12), #619 (mrcoven94-11), #614 (mrcoven94-10),
#609 (mrcoven94-9), #598 (mrcoven94-8), #595 (mrcoven94-7),
#583 (mrcoven94-6), #581 (mrcoven94-5), #579 (mrcoven94-4),
#567 (mrcoven94-3), #475 (mrcoven94-2), #421 (mrcoven94-1),
#552 (marko-vasic-1), #443 (Nyovelt-1).
