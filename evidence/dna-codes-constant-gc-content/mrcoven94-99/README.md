# 23,648,768 ordinary constant-GC words at (19, 5, 9)

$$
\boxed{23{,}648{,}768\ \le\ A_4^{\mathrm{GC}}(19,5,9)\ \le\ 81{,}993{,}440}
$$

This submission claims one ordinary first-table cell. Every word has
length 19 with nine C or G letters. The minimum Hamming distance is
five. There is no reverse-complement (RC) condition.

The construction adds 1,244,672 words to the first-table bound,
an increase of exactly $1/18$ (5.56%). It exceeds twice the matching
RC submission by 4,251,136 words (21.92%). No single word can be
added, and the construction attains the largest possible selection
in the punctured family described below. The exact maximum over
all codes remains open.

## Comparison and choice of cell

| Distance | First table | Twice ASP | Twice survey XII | Twice open RC | Best trial |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 22,404,096 | 2,955,592 | 1,477,544 | 19,397,632 (#619) | 23,648,768 |
| 6 | 5,922,048 | 1,477,544 | 1,477,544 | 4,708,832 (#640) | 5,922,048 |
| 7 | 370,128 | 184,504 | 184,504 | 300,650 (#674) | 370,128 |

I ranked trials by percentage gain over the largest comparator
in each row. Only distance five improved it. For all three distances
I searched the scaled parent codes from #619, #640 and #674.
I also tried all single punctures and single shortenings of the
[Edel and Bierbrauer parent](https://www.codetables.de/BKLC/BKLC.php?q=4&n=19&k=12)
for distances five and six respectively, and two-position shortenings
of the [constacyclic distance-seven parent](https://www.codetables.de/BKLC/BKLC.php?q=4&n=20&k=11)
with one position fixed and separations 1 through 10. I used
full-support field dual words as column multipliers, normalized at
the first position, and counted weight-nine masks in every translate
of the binary projection. This search ranks the tested constructions
only. The verifier needs no search output.

The [Gaborit-King first table](https://rambutan.umassmed.edu/king/dnacodes.html),
updated June 23, 2010, includes
[Smith, Aboluion, Montemanni and Perkins, SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005).
All three entries have superscript c for the Gaborit-King linear
construction. The table uses x for SAMP.

Adjoining all mates doubles an RC code. The operation preserves
weight and distances, and the cross-distance condition separates
the two halves even for a word and its own mate. For
[Aboluion, Smith and Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
the numerical comparison uses [Mikhail Levit's transcription](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
including maxima over weights. In Limbachiya, Rao and Gupta's
[The Art of DNA Strings](https://arxiv.org/pdf/1607.00266#page=10),
Table XI classifies bounds, XII lists 738,772, 738,772 and 92,252
RC words respectively and XIII starts at distance ten. At distance
five the ASP comparison uses the larger figure of 1,477,796.

I checked all 39 [owhs/DNA_GC_codes_2026 entries](https://github.com/owhs/DNA_GC_codes_2026/blob/main/codes.json)
for size, alphabet, length, weight, uniqueness and pair distances,
including mates for the 22 RC entries. None exceeds length 16.

The [Biology PR](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
audit covered changed paths for all 704 open PRs through #791
and the 106 matching submission READMEs. No other submission
claimed this ordinary cell. The size has precedent. [#767](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/767),
#772 and #784 reported 23,648,768 as a comparison trial using
the parent from [#619](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/619).
Here the parent comes from puncturing a distance-six code. The
certificate gives the full list, distance distribution, covering
proof, family maximum and an ordinary dual exclusion.

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The script needs
only the standard library. All arithmetic in the certificate is
integer. The last JSON line agrees byte for byte with claim.json.

    {"interval": ["23648768", "81993440"]}

The first JSON line includes the parameters, the explicit list
of words, unordered pair counts indexed by distance, covering
and family results, and dual totals. The 19 columns each pack
four consecutive letters per byte, least significant pair first.
This decoder reads only the output.

~~~python
import base64, json, zlib
with open("result.txt") as f:
    record, claim = map(json.loads, f)
cols = [zlib.decompress(base64.b64decode(s, validate=True))
        for s in record["words"]]
assert len(cols) == 19 and all(4*len(c) == 23648768 for c in cols)
for i in range(record["size"]):
    j, k = divmod(i, 4)
    print("".join("ATCG"[(c[j] >> (2*k)) & 3] for c in cols))
~~~

The specified one-CPU offline Docker run in lts-biology-run:ba0c7bb96b07
mounted only run.py and took 3.305 seconds including startup.
Stdout was 707,303 bytes. A repeat under the same restrictions
using Python 3.12.16 and resource.getrusage gave identical output
and measured 37,824 KiB peak process RSS. Both -O and -OO exited
1 with empty stdout.

## Construction and distinctness

Use digits 0, 1, 2, 3 for $0,1,u,u+1$ with $u^2=u+1$. Addition is
bitwise XOR. The length-20 systematic matrix $[I_{13}\mid P]$ uses
the seven-digit rows of CHECK for $P$. Delete its final column
and multiply the remaining columns, in order, by the digits of
1232311231313321212. Restore the identity by scaling each row and
move the six check columns to the front. The verifier checks that
this gives ROWS. Generate the binary span of each row and its
multiple by $u$. The last 26 bits form an identity matrix.

Map digits in ATCG order so the high bit indicates GC. All 26
generators have even high-bit parity. Elimination on these high bits
gives rank 18. Thus every even mask occurs. The eight remaining
independent generators give a kernel of 256 distinct words with
all high bits zero. Translate by toggling the first high bit and
retain weight nine. Every weight-nine mask occurs exactly 256 times,
giving $256\binom{19}{9}=23{,}648{,}768$ words.

The verifier requires the unshifted masks in strictly increasing
order. Translation preserves their distinctness. For each selected
mask the 256 additions of the kernel are distinct. Each column
uses a checked block for each possible starting digit. The program
decodes each block to check every letter and its class. These
checks cover every word because each block has one class throughout.
All 19 columns have the required length and compress losslessly.

## Verifying all pair distances

Let $S$ be the binary syndrome map. It XORs the first 12 bits with
the check bits predicted from the last 26. Its kernel is the parent.
Every pair difference lies in this kernel since the translation
cancels. The verifier finds $1+3(19)+9\binom{19}{2}=1597$ distinct
syndromes for all errors of weight at most two. A nonzero kernel
element of weight at most four could be split into two distinct
such errors with the same syndrome. Hence every distinct pair
has distance at least five.

The verifier also counts every pair by distance. For each of the
4096 binary characters $z$ of the syndrome, weight a difference $x$
by $(-1)^{z\cdot S(x)}$. Averaging gives one for kernel elements
and zero otherwise, by cancellation. Mark a changed symbol by $X$
and a changed high bit by $Y$. At each coordinate let $l,h$ be the
two syndrome columns for the low and high bits. The four choices
of difference give a factor

$$
1+(-1)^{z\cdot l}X+
(-1)^{z\cdot h}(1+(-1)^{z\cdot l})XY.
$$

If $c$ factors are $1-X$ and $b$ are $1+X-2XY$, the others are
$1+X+2XY$. Write $K_a(n,j)=[t^a](1-t)^j(1+t)^{n-j}$.
Choosing $r$ class changes, the coefficient of $X^sY^r$ is
$2^r K_r(19-c,b)K_{s-r}(19-r,c)$ for $r\le19-c$ and zero otherwise.
The character average counts exactly the parent differences of
that type. The counts sum to $2^{26}$.

For each fixed difference the starting mask must have exactly
$r/2$ ones among the changed positions. All differences have even
$r$. Each eligible mask has 256 starting words, each with a unique
endpoint obtained by XOR. The multiplicity is therefore

$$
256\binom{r}{r/2}\binom{19-r}{9-r/2}.
$$

The ordered counts sum to $M^2$. Removing $M$ identical pairs
and halving gives 279,632,102,134,528 unordered pairs, including
4,928,901,120 at distance five and none below five. An independent
C++ check decoded the Docker list, checked every word against its
systematic message and marked all distinct messages. It enumerated
all nonzero parent differences directly and counted eligible masks
by enumeration for each class-change count. All histogram bins agreed.

## Why no word can be inserted

Undo the shift on any proposed weight-nine word. Its syndrome has
even high parity since its high parity is now even and so is that
of every parent word. Of the 2048 possible syndromes, 1792 can
be canceled by flipping at most four low bits, preserving weight.

For each remaining syndrome build a graph on positions. Add an edge
if flipping the two high bits, with arbitrary low changes there
and at most two other low flips, cancels that syndrome. Such an
error costs at most four symbols. If the endpoints differ in the
proposed word's original GC mask, the error preserves weight after
restoring the shift. A word with no usable edge would therefore have
a weight-nine mask constant on every connected component. The verifier
computes all subset sums of component sizes for each graph. None
contains nine. Every proposed word is within four of the list.

## Maximum in the punctured family

Consider any one of the 20 deletions and arbitrary independent
permutations of the letters in the remaining positions. Each GC
indicator is a nonzero binary linear form on its two bits plus a
constant, since these six functions realize all two-element subsets.
Write the resulting mask as $Lm+t$ on 26-bit messages $m$. Let
$B=\ker L^T$. Summing binary characters of the mask over all messages
and the weight-nine layer gives the count

$$
2^{26-19}\sum_{v\in B}(-1)^{v\cdot t} K_9(19,\mathrm{wt}(v)).
$$

Indeed characters outside $B$ cancel on the messages. The zero
character contributes $\binom{19}{9}$ inside the sum.

The full matrix has 14 independent binary syndrome rows. A nonzero
$v$ in $B$ gives a unique nonzero syndrome character $z$ whose
local coefficients are zero on the deleted coordinate and, elsewhere,
either zero or the chosen linear form according to $v$. This follows
because the resulting functional vanishes on the full parent and the
syndrome row space is its annihilator. This embedding of $B$ is linear
and injective. For a fixed $z$, every other embedded character must
vanish on the deleted coordinate and be proportional to the local
coefficients $(a,b)$ of $z$ wherever these are nonzero. With local
syndrome columns $l,h$, this last condition is orthogonality to
$a h+b l$ over the binary field.

The verifier enumerates all 4095 nonzero eligible characters for
each deletion. For each one, subtracting the rank of these equations
from 14 gives an upper bound $q$ on $\dim B$. If any character
has support 19, the check gives $q=1$, so the nonzero contribution
has magnitude at most $\binom{19}{9}$. Otherwise choose a nonzero
member maximizing $|K_9(19,\mathrm{wt}(v))|$ if one exists.
The largest checked partial-support value of
$(2^q-1)|K_9(19,\mathrm{wt}(v))|$ is only 4862. This bounds the
sum of all nonzero contributions in that case. Thus no selection
in this family exceeds $2^{26-19}\cdot2\binom{19}{9}=M$.

## Upper bound for arbitrary ordinary codes

Use the integer PSD and occupancy weights from #619. Exclude
$m=81{,}993{,}441$ words directly. Every larger ordinary code
would contain a subset of that size. No linearity, symmetry or
reverse-complement constraint is needed.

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

### The contradiction

In `DUAL`, a list at $(a,b)$ is indexed by $\ell$ starting at zero.
`CELLS` uses $(a,b,c,d)$. For each positive stored weight $w$ and
kernel $G$, the multiplier is $1316818944000w/G(0,0,0)$.
The verifier checks exact divisibility and the index ranges.

Let $F$ be the sum of the 377 PSD and seven occupancy kernels with
these multipliers. Among all 418 triples with $0\le r\le9$,
$0\le j\le u$, $0\le t\le v$ and $2r+j+t\ge5$, let $B$ be the
maximum value of $F$. The ordered sum over the hypothetical code
is at most $mF(0,0,0)+m(m-1)B$. The weighted occupancy lower bounds
alone exceed this cap.

| Quantity | Integer |
| --- | ---: |
| Diagonal | 2633637888000001104771589447680000 |
| Maximum off diagonal | 2597382350954496000 |
| Cap | 215941050247097583316631444959742238720000 |
| Occupancy floor | 215941052558224296286705804270773731328000 |
| Excess | 2311126712970074359311031492608000 |

The PSD contributions are nonnegative, so this is a contradiction.
An independent check used polynomial multiplication for signs,
set choices and matchings for contrasts, multinomials for the
cell counts and $(2q+1)H-q(q+1)L$ for the occupancy bound. It
reproduced all five values.

## Credits

The grouped output and exact verification build on #619, #640,
#674, #777 and #789. The comparison method follows #767, #772,
#783 and #784. Related submissions include #791 (mrcoven94-97),
#790 (mrcoven94-96), #789 (mrcoven94-95, ordinary GC at (19,8,9)),
#788 (mrcoven94-94, GC with RC at (19,11,9)) and the following
earlier contributions.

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
