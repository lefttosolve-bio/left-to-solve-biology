# 868,064 reverse-complement representatives at (14, 3, 7)

$$
868{,}064 \le A_4^{\mathrm{GC,RC}}(14,3,7) \le 1{,}547{,}820.
$$

The construction adds 99,296 representatives to the 2012 lower bound
of 768,768, a **12.92% increase**. Against the 2010 value of 430,080
the increase is 437,984, or **101.84%**. The doubled code contains
1,736,128 distinct words of minimum distance three. The smallest
distance to a word's own reverse complement is four, attained by
6,368 representatives. This submission claims only the secondary
entry (14, 3, 7) in the RC table. Its exact maximum remains open.

## Reproduce the word list

Run `python -I run.py > result.txt` under Python 3.12. The first JSON
line gives the parameters, size, upper bound, self-distance histogram
indexed from zero and a lossless dictionary encoding of the explicit
list. The last line matches `claim.json`. This decoder uses only the
output. Each group contains the twelve outer GC bits, two literal
center letters, a row index and a bitmap selecting entries of the row.
All integer fields are little-endian. Row entries are twelve-bit low
masks stored in sixteen bits.

```python
import base64
import json
import struct

def decode(record):
    def raw(name):
        return base64.b64decode(record["words"][name], validate=True)
    rows = list(struct.iter_unpack("<128H", raw("rows")))
    for g, center, i, selection in struct.iter_unpack("<H2sB16s", raw("groups")):
        flags = int.from_bytes(selection, "little")
        for j, t in enumerate(rows[i]):
            if (flags >> j) & 1:
                x = "".join("ATCG"[2*((g >> k) & 1) + ((t >> k) & 1)]
                            for k in range(12))
                yield x[::2] + center.decode("ascii") + x[::-2]

with open("result.txt") as f:
    record = json.loads(f.readline())
    claim = json.loads(f.readline())
assert sum(1 for word in decode(record)) == record["size"] == 868064
assert claim == {"interval": ["868064", "1547820"]}
```

The offline Docker run in `lts-biology-run:ba0c7bb96b07` with just
`run.py` mounted took 14.334 seconds including startup and printed
247,685 bytes. An instrumented repeat under the same limits ran
Python 3.12.16, printed identical bytes and measured 44,724 KiB peak
process RSS using `resource.getrusage`. Both `-O` and `-OO` exited
with status 1 and empty stdout.

A separate C++ checker used the two decoded binary fields from stdout.
It encoded the letters in ACGT order, formed the mates, checked GC
weight and recovered the same self-distance histogram. For each of
the 91 pairs of positions, it deleted those positions from every
doubled word and verified that all 1,736,128 results were distinct.
Any pair differing in at most two positions would collide in one of
these tests.

## Choice of distance

I compared trials at length 14 and weight seven by the smaller of the
two percentage gains. For the larger benchmark $B$, the last column is
$\lfloor 868064 B/768768\rfloor+1$. These are comparisons of the
constructions tested. They do not bound other possible constructions.

| Distance | 2010 | 2012 | Trial size | Needed to beat selected gain |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 430,080 | 768,768 | 868,064 | 868,065 |
| 4 | 192,192 | 192,192 | 153,600 | 217,017 |
| 6 | 2,963 | 3,712 | 3,712 | 4,192 |
| 7 | 749 | 796 | 448 | 899 |
| 8 | 180 | 208 | 216 | 235 |

I checked the [Gaborit and King RC table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
[Aboluion, Smith and Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
allows the best GC weight. The [accessible article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
omits the numerical table. I used [Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
which reports 137 ties and 33 increases across 170 entries. Distance
four was a tie. I cross-checked all five numbers in
[The Art of DNA Strings, Table XII](https://www.academia.edu/164756305/The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory).

I checked all 39 records of [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The two length-14 records are RC distances nine and ten, with 52 and
26 representatives. On December 14, 2026 I checked changed paths for
629 [open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #714 and reviewed the 49 matching submissions. These were the
42 credited below plus #60, #98, #302, #371, #396, #455 and #480.
None claims any of the five cells. The length-14 claims in #567 and
#713 concern distances eleven and five.

At distance four I removed a mirror pair of columns from the
16-column checksum used in #680. For each weight-seven mask and
its reflection I tried both orientations of a checksum and its
reflected value, rejecting conflicts from displacements of weight
below four. The best trial used 1,200 groups of size 128. At six
I reproduced the two-block cyclic trial of #713. At seven I used
two seven-bit blocks exchanged by reversal and greedily packed low
mask cosets of the binary space generated by 10965, 13158 and 15480,
testing both orientations together. At eight I used the shortened
[quaternary dimension-five code](https://www.codetables.de/BKLC/BKLC.php?q=4&n=14&k=5).
I tried mirror pairings from the dual supports, three possible GC
projections on each pair and affine shifts. I verified the minimum
distance and mate closure of the resulting 432-word slice.

## Construction at distance three

The two central positions split twelve outer positions into halves.
Read the outer indices in the order 0, 2, 4, 6, 8, 10 on the left
and 11, 9, 7, 5, 3, 1 on the right. Reversal $R$ exchanges adjacent
indices $i$ and $i\oplus1$. At index $i$ use the letter numbered
$2g_i+t_i$ in ATCG, starting at zero. Reverse complement maps
$(g,t)$ to $(Rg,Rt\oplus4095)$ and takes the reverse complement
of the center.

Write $(A_i,Y_i)$ for edge $i$ of `EDGES` and $B_i=A_i\oplus Y_i$.
Write $A(g)$ and $B(t)$ for the XORs of the labels selected by the
corresponding masks. The outer key is $A(g)\oplus B(t)$. Every
low checksum has a row of 128 masks. The 24 endpoints are the
integers 8 through 31 exactly once. The twelve $B_i$ are distinct
and at least eight. For $T(s)=s\oplus\lfloor s/8\rfloor$, reflection
applies $T$ to both labels and $B(4095)=0$. Thus reverse complement
flips the bottom key bit for all keys used here.

| Representative center | Outer GC count | Key | Number per center |
| --- | ---: | ---: | ---: |
| AA, CC | 7, 5 respectively | 14 | 101,376 |
| AC, AG, TC, TG | 6 | 8, 10, 12, 14 respectively | 118,272 |
| AT, TA | 7 | 8, 10 respectively | 48,056 |
| CG, GC | 5 | 8, 10 respectively | 48,056 |

The first two rows use all outer masks at the indicated weight and all
128 low masks in the required row. Their centers change under reverse
complement. The last four centers are fixed under reverse complement.
They require choosing a subset that can coexist with its mates. The
total is $2(792)(128)+4(924)(128)+4(48056)=868064$.

### Choosing the subset

I started with the 101,376 possible words of center AT and key eight.
I connected two candidates if one lay within distance two of the
other's mate, including loops for self-conflicts. All such conflicts
use one of 14 outer displacements of key difference one. For each
bipartite component I kept a larger color class. For the others I
excluded looped vertices, inserted a candidate with few selected
neighbors, removed those neighbors and temporarily barred their
reinsertion. I also tried translations of the low masks by
reversal-invariant masks of checksum zero, keeping the better
selection separately in each component. The final subset has 48,056
vertices. The search is unnecessary for verification.

The bit string `PICKS` records this subset in increasing $g$, then
in increasing $t$ within the row. XORing the low mask with 3 changes
the key by two and commutes with reversal. Complementing all twelve
outer GC bits changes weight seven to five and leaves the key unchanged.
These two operations give the other three subsets.

### Verification of all pairs

The verifier decodes the emitted dictionary, checks that the rows
partition the low masks and verifies injectivity of the six-letter
half encoding. The tag (outer GC mask, literal center, row) is unique
among all groups and their mates. Within each group the selected
indices are distinct. The verifier constructs every representative
and mate, checks the literal reverse complement, length, alphabet
and GC weight of both, and checks the self-distance using the bit
masks. The self-distance counts at 4, 6, 8, 10, 12 and 14 are
6,368, 40,188, 132,468, 256,500, 286,364 and 146,176.

For outer XOR differences $(u,v)$ the distance is the population
count of $u\lor v$. The checker enumerates all
$1+12\cdot3+\binom{12}{2}9=631$ displacements of distance at most
two. For every ordered pair of centers it adds the center distance
and tests every displacement that could violate the bound. Its
checksum must equal the XOR of two actual keys for those centers.
The size of $u$ must have the parity of the difference in center GC
counts and be at least the absolute difference. Zero displacement
with identical center is the diagonal, by uniqueness.

Only the four fixed centers survive these tests, each paired with
itself. For each of the 14 remaining displacements per center the
checker tests every member of that doubled subset by direct XOR and
set lookup. This exhausts the possible violations among all
1,507,069,348,128 unordered pairs. Distance three occurs, for example,
by toggling low mask 265 of checksum zero within any AA group.

## Integer upper certificate

Suppose 1,547,821 representatives exist. Adding the mates gives
$m=3{,}095{,}642$ distinct words. Any larger witness could be
restricted to that many representatives before doubling. We sum
over all ordered pairs of doubled words, including the diagonal.

For a pair let $r$ count GC positions of the first word that become
AT in the second. The opposite change occurs equally often. Each
class has $u=7-r$ common positions. Let $j,t$ count disagreements
within common GC and common AT positions, respectively. The distance
is $2r+j+t$.

### Positive semidefinite terms

Put $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(x)_h$ denote
the falling factorial. For index $(a,b,\ell)$ use zero when either
$a$ or $b$ exceeds $u$. Otherwise use

$$
K_a(u,j) K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

To see positivity, designate disjoint sets of $a$ GC and $b$ AT
positions. A word has feature zero if any designation fails.
Otherwise multiply the low-bit signs on the selected positions.
Also choose a list of $\ell$ ordered pairs of unused positions, all
endpoints distinct, and multiply the feature by $g_p-g_q$ for every
pair $(p,q)$.

Sum products of the two words' features over all these choices and
divide by $2^\ell$. The designated sets supply the two sign
polynomials' coefficients. A positive pair product uses one common
GC and one common AT position. A negative product uses one change
in each direction. Choosing which $i$ products are negative and
assigning the endpoints gives the displayed sum, since the two
orientations per pair cancel the divisor. The kernel total over the
code is therefore a sum of squares divided by $2^\ell$.

### Occupancies

For index $(a,b,c,d)$ specify exact letters on $a$ GC and $b$ AT
positions and only classes on $c$ further GC and $d$ further AT
positions. The number of patterns shared by a word pair is zero
when $a>u$ or $b>u$. Otherwise it equals

$$
\binom{u-j}{a}\binom{u-t}{b}\binom{u-a}{c}\binom{u-b}{d}.
$$

There are $P$ patterns and $Q$ incidences in total, where

$$
P=2^{a+b}\binom{14}{a}\binom{14-a}{b}
\binom{14-a-b}{c}\binom{14-a-b-c}{d},\qquad
Q=m\binom7a\binom7b\binom{7-a}{c}\binom{7-b}{d}.
$$

Summing this kernel over the code gives the sum of squared pattern
occupancies. Write $Q=qP+e$ with $0\le e<P$. For each integer
occupancy $v$ we have $(v-q)(v-q-1)\ge0$. Adding these inequalities
gives a lower bound of $(P-e)q^2+e(q+1)^2$ for the sum of squares.

### Contradiction

At weight seven we can exchange GC and AT without changing the
parameters. For each index add its values at $(r,j,t)$ and $(r,t,j)$,
then multiply by the corresponding positive integer in `COEFF`.
The 109 terms consist of 106 positive semidefinite kernels and the
three occupancy kernels $(4,4,0,0)$, $(5,1,2,0)$ and $(5,2,1,0)$.

To find coefficients I centered each symmetrized column by its
guaranteed total divided by $m^2$, normalized its diagonal to one
and minimized the sum of nonnegative multipliers subject to all
allowed off-diagonal scores being at most $-1$. I updated the trial
size, removed the normalization, scaled by $10^{36}$ and rounded.
Only the resulting integers enter the proof.

The verifier checks all indices, the diagonal score $S$, and the
maximum $U$ over all 197 triples with $0\le r\le7$,
$0\le j,t\le7-r$ and $2r+j+t\ge3$. The total must be at least
the weighted occupancy guarantee $H$, and at most $mS+m(m-1)U$.

```text
S                 3095641033784380694024319098599972857200640
U                 1476962800538616723828391936
H                 9582999392166000632860746553175178668054497198080
H - mS - m(m-1)U  2976905923764787589878854668700281503940608
```

The positive gap excludes 1,547,821 representatives. I independently
recomputed the gap by multiplying the sign polynomials, counting
unoriented endpoint matchings before ordering the pairs and summing
occupancy increments.

## Credits

The two-letter center construction builds on the outer labels and
dictionary method in #705 (mrcoven94-36). The distance and dual
checks adapt #713 (mrcoven94-39, (14, 5, 7) RC) and #712
(mrcoven94-38, (19, 9, 9) RC). Related submissions include
#714 (mrcoven94-40), #707 (mrcoven94-37), #704 (mrcoven94-35),
#702 (mrcoven94-34), #701 (mrcoven94-33), #686 (mrcoven94-32),
#681 (mrcoven94-31), #680 (mrcoven94-30), #677 (mrcoven94-29),
#675 (mrcoven94-28), #674 (mrcoven94-27), #672 (mrcoven94-26),
#668 (mrcoven94-25), #667 (mrcoven94-24), #664 (mrcoven94-23),
#662 (mrcoven94-22), #659 (mrcoven94-21), #656 (mrcoven94-20),
#652 (mrcoven94-19), #650 (mrcoven94-18), #647 (mrcoven94-17),
#646 (mrcoven94-16), #640 (mrcoven94-15), #636 (mrcoven94-14),
#630 (mrcoven94-13), #625 (mrcoven94-12), #619 (mrcoven94-11),
#614 (mrcoven94-10), #609 (mrcoven94-9), #598 (mrcoven94-8),
#595 (mrcoven94-7), #583 (mrcoven94-6), #581 (mrcoven94-5),
#579 (mrcoven94-4), #567 (mrcoven94-3), #475 (mrcoven94-2),
#421 (mrcoven94-1), #552 (marko-vasic-1) and #443 (Nyovelt-1).
