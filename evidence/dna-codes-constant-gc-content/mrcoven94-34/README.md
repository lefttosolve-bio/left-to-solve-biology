# 55,984 reverse-complement representatives at (15, 5, 7)

$$
55{,}984 \le A_4^{\mathrm{GC,RC}}(15,5,7) \le 270{,}848.
$$

The lower endpoint adds 30,314 representatives to the 25,670 in
both historical tables, an increase of 118.09%. Adjoining the reverse
complements gives 111,968 distinct words with minimum Hamming distance
five. Exactly 400 representatives have distance five to their own
reverse complements. Only this secondary cell is claimed. Its exact
maximum remains open.

## Reproduction

Run `python -I run.py > result.txt` in Python 3.12. The first line is
a JSON record with the complete sorted list of representatives as
space-separated strings in `words`. Both histograms start at index
zero. The last line matches `claim.json`. This reads the list directly.

```python
import json

with open("result.txt") as stream:
    record = json.loads(stream.readline())
    claim = json.loads(stream.readline())
words = record["words"].split(" ")
assert len(words) == record["size"] == 55984
assert claim == {"interval": ["55984", "270848"]}
```

With only `run.py` mounted, the prescribed offline Docker command
using `lts-biology-run:ba0c7bb96b07` took 7.874 seconds including
startup and emitted 896,109 bytes. A second run with the same limits
and Python 3.12.16 produced identical bytes and measured 34,812 KiB
peak process RSS using `resource.getrusage`. Both `-O` and `-OO`
exited with status 1 and empty stdout.

I also read only the emitted representatives into a separate C++
checker. It encoded the letters in ACGT order, reconstructed every
mate and checked all 6,268,360,528 unordered pairs directly. The
8,669,312 pairs at distance five and all other bins agreed with the
Python counts after accounting for order and the diagonal.

## Choosing the cell

I ranked trials by the smaller percentage increase over the two
tables. The last column is the first size that would beat the chosen
ratio, computed as $\lfloor 55984 B/25670\rfloor+1$ with $B$ the
larger benchmark. The screens below compare specific families.
They do not establish optimality across all possible constructions.

| Distance at length 15 and GC weight 7 | Gaborit–King 2010 | Aboluion–Smith–Perkins 2012 | Trial or family screen | Needed |
| ---: | ---: | ---: | --- | ---: |
| 3 | 1,646,240 | 1,646,240 | 3,294,720 | 3,590,304 |
| 4 | 411,821 | 411,821 | At most 823,680 | 898,146 |
| 5 | 25,670 | 25,670 | 55,984 verified | 55,985 |
| 6 | 6,634 | 6,648 | At most 13,140 | 14,499 |
| 7 | 1,600 | 1,600 | At most 3,480 | 3,490 |
| 8 | 347 | 410 | Excluded, owhs lists 395 | 895 |

I read the second [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
For [Aboluion, Smith and Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of Tables 8 and 9](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It covers 170 cells and lists changes at distances six and eight in
this range. I cross-checked all six figures against [The Art of DNA
Strings, Table XII](https://www.researchgate.net/publication/304759600_The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory).
I kept the published benchmarks even where a choice of weight was allowed.

I checked all 39 entries in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The only length-15 entry was `GCRC_n15_d8`. On December 14, 2026
I checked the submission READMEs for all 41 [matching open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+dna-codes-constant-gc-content).
They were #60, #98, #302, #371, #396, #421, #443, #455, #475,
#480, #552, #567, #579, #581, #583, #595, #598, #609, #614,
#619, #625, #630, #636, #640, #646, #647, #650, #652, #656,
#659, #662, #664, #667, #668, #672, #674, #675, #677, #680,
#681 and #686. None claimed a length-15 RC cell at distances
three through eight. The length-15 results #371 and #480 use distance 12.

## Construction at distance five

Index positions from the left starting at zero. For two 15-bit masks
$g,t$ use letter $2g_i+t_i$ of ATCG, indexed from zero. Then $g$ marks
the GC letters. Write $R$ for bit reversal and $F=32767$. The mate has
masks $(Rg,Rt\oplus F)$. For the label arrays in `run.py`, define
$A(g)$ to be the XOR of the labels selected by $g$ and similarly for
$B(t)$. A full group $(g,k)$ consists of the words with GC mask $g$
and $B(t)=k$.

### The initial 54,912 representatives

Start with all words satisfying

$$
|g|=7,\qquad A(g)\oplus B(t)=111.
$$

The map $B$ has exactly the 1,024 values having bits 5 and 6 zero,
with 32 preimages each. Every $A_i$ has bit 5 set, and bit 6 is set
only at the two ends. Thus exactly one end must be GC. There are
$2\binom{13}{6}=3432$ groups, giving $3432\cdot32/2=54912$ pairs.

To find the labels I adapted the binary checksum search of #647.
Let $T(x)=x\oplus((x\mathbin{\&}31)\ll7)$. The labels in mirror
positions are exchanged by $T$. Both middle labels are fixed.
The XOR of all $B_i$ is $T(111)\oplus111$. These identities carry
the checksum equation to itself under reverse complement.

For each of seven positions I started with a binary plane spanned
by two five-bit vectors, with the three nonzero vectors disjoint
from those of the other planes. I added the two parity bits described
above, chose the middle labels 32 and 2048, and varied the top five
bits of the seven pairs of labels. I tracked zero sums using at most
four distinct positions, with one of $A_i,B_i,A_i\oplus B_i$ at each.
The search changed labels involved in a zero sum and temporarily
discouraged changing the same label again. The resulting difference
check is exhaustive in `run.py`.

### Adding 1,072 representatives

For an additional group $(g,k)$, a difference $(u,v)$ to an initial
word must satisfy $A(u)\oplus B(v)=A(g)\oplus k\oplus111$ and
$|g\oplus u|=7$. I enumerated differences with $|u\lor v|<5$ and
considered additions with at most two such conflicts per word.
I paired groups with their mates and used a binary integer program
to choose compatible additions and removals. I then repeated the
search with a smaller set of candidate exchanges near the removed
groups. The verifier uses the resulting lists directly.

Remove the 36 masks in `REMOVE` and their reversals. Add the 138
full groups in `EXTRA`. Two more groups, $(4582,787)$ and
$(13252,3347)$, have a conflict with each other. The only low-mask
XOR causing distance below five between them is 8738. In the first
group keep $t$ when $t<Rt\oplus F\oplus8738$ and in the second
keep exactly the mates of these words. This selects 16 in each.
The resulting count is

$$
\frac{(3432-72+138)32+2\cdot16}{2}=55984.
$$

### Checking the doubled code

The verifier constructs every string and recovers both masks from
its letters. It tests length, alphabet, GC count, uniqueness,
membership of the literal reverse complement and direct self-distance.
It emits the lexicographically smaller word of each pair.

For masks differing by $(u,v)$, Hamming distance is $|u\lor v|$.
Within the initial checksum code all differences satisfy $A(u)=B(v)$.
The verifier checks all $2^{18}$ solutions including zero. It also
counts every ordered pair in the final set by distance.

* For retained initial groups, count ordered GC-mask pairs by XOR
  $u$. For each $v$ with $B(v)=A(u)$, every one of 32 starting low
  masks determines exactly one ending mask by XOR with $v$.
* For a new group $(g,k)$ and an earlier full group $(h,l)$, each
  fixed new word sees precisely the 32 low differences satisfying
  $B(v)=k\oplus l$. Multiply by the new group size and by two for
  both orientations. Within a new full group use $B(v)=0$, with 32
  starting words per difference.
* Compare all ordered pairs in the two half groups directly.

The histogram sums to $111968^2$. It has 111,968 diagonal terms,
no pairs at distances one through four and 17,338,624 ordered
pairs at distance five.

## Integer upper certificate

If 270,849 representatives exist, adjoining their mates gives
$m=541698$ distinct words of weight seven and minimum distance five.
A larger code also contains that many representatives. In an ordered
pair of doubled words, let $r$ count GC to AT changes, which equal
the AT to GC changes. Write $u=7-r$, $v=8-r$ for the common GC and
AT counts. Let $j,t$ count letter disagreements in the respective
common parts. The distance is $2r+j+t$.

### Positive semidefinite kernels

Select disjoint sets of $a$ GC and $b$ AT positions. A feature is
zero on a word failing any specified class. Otherwise take the product
of signs $(-1)^{t_i}$ of its low bits on the selected positions.
On unused positions choose an ordered list of $\ell$ ordered pairs
with all endpoints distinct. Multiply the feature by $g_i-g_k$ for
each pair $(i,k)$. Sum products of two words' features over all these
choices and divide by $2^\ell$. Summing the resulting kernel over
ordered word pairs gives a nonnegative sum of squares divided by
$2^\ell$.

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and $(x)_s$ for the
falling factorial. The kernel is zero when $a>u$ or $b>v$. Otherwise
it equals

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

The first two factors count signed selections from each common
part. A positive endpoint product uses one common GC and one
common AT. A negative product uses two opposite class changes.
Choosing the $i$ negative pairs and filling the endpoints gives
the displayed sum. Each pair has two orientations, accounting
for the divisor.

### Integer counts of shared patterns

For a four-index term, specify exact letters on $a$ GC and $b$ AT
positions and only classes on $c$ further GC and $d$ further AT
positions. The kernel counts patterns shared by two words. It is
zero for $a>u$ or $b>v$ and otherwise equals

$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d}.
$$

The number of patterns and the total number of their occurrences are

$$
P=2^{a+b}\binom{15}{a}\binom{15-a}{b}
\binom{15-a-b}{c}\binom{15-a-b-c}{d},
\qquad
Q=m\binom7a\binom8b\binom{7-a}{c}\binom{8-b}{d}.
$$

The kernel sum is the sum of squared multiplicities. Write
$Q=qP+e$ with $0\le e<P$. Each integer multiplicity $z$ satisfies
$(z-q)(z-q-1)\ge0$. Summing yields the lower bound
$(P-e)q^2+e(q+1)^2$ used by `collisions`.

### Contradiction

I used a numerical LP to find multipliers. For each trial $m$ I
subtracted each kernel's guaranteed average over $m^2$ pairs and
normalized by its centered diagonal. I minimized the weighted diagonal
with every permitted off-diagonal score at most $-1$. I updated $m$,
undid the normalization, scaled by $10^{36}$ and rounded. Verification
uses only the resulting positive integers.

Let $S$ be the weighted sum of the original kernels and $H$ the
weighted lower bound on its total. The checker validates 186
three-index terms and three pattern terms. It evaluates the diagonal
and all 218 allowed off-diagonal types, without interchanging GC
and AT. For $U=\max_{2r+j+t\ge5}S(r,j,t)$ it obtains

```text
S(0,0,0)                   541696880676788693344256035710786902949888
U                          213786431468380127481227283141754880
H - m S(0,0,0) - m(m-1) U  722124177271835134044934955666757554012160
```

The positive gap means the required total exceeds its largest
possible value. This rules out 270,849 representatives.

## Other family screens

At distance three I split off the middle letter, using the method
of #668. For the first seven outer positions take endpoint pairs

```text
(0,10) (1,16) (2,23) (3,24) (11,25) (18,26) (19,28)
```

Reflect each pair in reverse order by applying $x\mapsto x\oplus
(x\gg3)\oplus4$ to both entries. The first endpoint is the high
label and the XOR of endpoints is the low label. Require the outer
checksum to be $0,4,8,9$ for centers A,T,C,G respectively. The low
labels are distinct and nonzero, and all 28 endpoints are distinct.
The low labels exclude 4 and 1, the two differences between center
keys within a class. The endpoints exclude all four cross-class
key differences. This precludes every distance below three. The low
labels XOR to zero, so reversal with complement sends the key $z$
to $z\oplus(z\gg3)\oplus4(|g|\bmod2)$ using the outer weight.
This exchanges the correct keys. Each low checksum has 512 preimages,
giving $512(\binom{14}7+\binom{14}6)=3294720$ representatives.

For distances four, six and seven I screened weight-seven slices of
quaternary linear codes of dimension $k$ with a GC parity check.
Scale coordinates by a full-support dual vector $v$, take the high
bit, and allow any binary translation of that projection. A binary
mask $h$ is a check on the projection precisely when restricting
$v$ to the support of $h$ and zeroing the rest gives a dual word.
Indeed a nonzero field-linear functional attains all four values.
By binary character orthogonality, an upper bound on half the slice
size before imposing RC is

$$
\frac{4^k}{2^{16}}\sum_{h\text{ a check}} |K_7(15,|h|)|.
$$

This follows by expanding the indicator of the translated projected
space as a sum of characters, counting preimages and dropping the
translation signs.

* At distance four and $k=11$, the four-row parity-check matrix
  has any three columns independent. Any plane in projective
  three-space over the field of four elements contains at most
  six of its points. Through one such point there are five lines
  in the plane and each contains at most one other point. A
  nonzero dual word therefore has weight at least nine. A proper
  nonempty check would split $v$ into two nonzero dual words of
  disjoint support, impossible at length 15. The two remaining
  checks give 823,680.
* For distance six I used the [dimension-eight generator construction](https://www.codetables.de/BKLC/BKLC.php?q=4&n=15&k=8).
  For distance seven I used the [dimension-seven generator construction](https://www.codetables.de/BKLC/BKLC.php?q=4&n=15&k=7).
  I enumerated dual words with all coordinates nonzero and first
  coordinate 1, then counted restrictions by testing
  $|u|+|v-u|=15$ for dual words $u$, where bars count nonzero
  coordinates. There were 98 and 222 normalized choices respectively.
  The largest bounds after rounding down were 13,140 and 3,480.

## Credits

The construction builds on #647 (mrcoven94-17), #680 (mrcoven94-30)
and #701 (mrcoven94-33), #686 (mrcoven94-32). The upper certificate adapts #681 (mrcoven94-31)
and #650 (mrcoven94-18). I used the Gaborit–King (2010) and
Aboluion–Smith–Perkins (2012) tables and owhs/DNA_GC_codes_2026
linked above for the comparison.

Related certificates include #677 (mrcoven94-29), #675 (mrcoven94-28),
#674 (mrcoven94-27), #672 (mrcoven94-26), #668 (mrcoven94-25),
#667 (mrcoven94-24), #664 (mrcoven94-23), #662 (mrcoven94-22),
#659 (mrcoven94-21), #656 (mrcoven94-20), #652 (mrcoven94-19),
#646 (mrcoven94-16), #640 (mrcoven94-15), #636 (mrcoven94-14),
#630 (mrcoven94-13), #625 (mrcoven94-12), #619 (mrcoven94-11),
#614 (mrcoven94-10), #609 (mrcoven94-9), #598 (mrcoven94-8),
#595 (mrcoven94-7), #583 (mrcoven94-6), #581 (mrcoven94-5),
#579 (mrcoven94-4), #567 (mrcoven94-3), #475 (mrcoven94-2),
#421 (mrcoven94-1), #552 (marko-vasic-1) and #443 (Nyovelt-1).
