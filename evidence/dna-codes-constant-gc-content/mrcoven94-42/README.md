# 54,912 reverse-complement representatives at (13, 4, 6)

$$
54{,}912 \le A_4^{\mathrm{GC,RC}}(13,4,6) \le 116{,}631.
$$

The construction adds 27,536 representatives to the historical
27,376, an increase of **100.58%**. The representatives and their
reverse complements form a set of 109,824 words. Exactly 9,220,224
unordered pairs have distance four. The minimum distance to a word's
own reverse complement is five, attained by 2,048 representatives.

This submission claims one secondary table entry. The doubled code
is maximal under inclusion. Every other weight-six word has at least
five neighbors at distances one through three in the code. The exact
maximum remains open.

## Reproduction

Run `python -I run.py > result.txt` in Python 3.12. The program
needs no input files. The first line is a JSON record containing the
table, parameters, size, sorted list of literal strings and two
histograms indexed by distance. The last line matches `claim.json`.

```python
import json

with open("result.txt") as f:
    data = json.loads(f.readline())
    claim = json.loads(f.readline())
words = data["words"]
assert len(words) == data["size"] == 54912
assert sum(data["self_distances"]) == 54912
assert sum(data["unordered_distances"]) == 6030600576
assert claim == {"interval": ["54912", "116631"]}
```

With only `run.py` mounted, the prescribed offline Docker command
using `lts-biology-run:ba0c7bb96b07` took 5.094 seconds including
startup and printed 878,883 bytes. A repeat under the same limits
used Python 3.12.16, printed identical bytes and measured 35,128 KiB
peak process RSS via `resource.getrusage`. Both `-O` and `-OO` exited
with status 1 and empty stdout.

A separate C++ pass encoded the emitted words with ACGT in that
order, formed their mates, checked the letter and weight constraints
and counted the distances of all 6,030,600,576 unordered pairs
directly. Both histograms agreed. An independent integer calculation
using polynomial multiplication and unordered endpoint matchings
reproduced the upper-bound gap.

## Choice of cell

I compared ratios to the largest reported lower bound $B$ for each
distance at length 13 and weight six. A blank 2026 entry means the
repository has no RC record there. The last column is the first
size that would beat the distance-four ratio,
$\lfloor 54912B/27376\rfloor+1$.

| Distance | 2010 | 2012 | 2026 | Construction or family bound | Needed |
| ---: | ---: | ---: | ---: | --- | ---: |
| 3 | 167,263 | 167,263 | | At most 236,544 | 335,504 |
| 4 | 27,376 | 27,376 | | Verified 54,912 | 54,913 |
| 5 | 3,974 | 3,974 | | At most 7,392 | 7,972 |
| 6 | 924 | 924 | | At most 1,848 | 1,854 |
| 7 | 206 | 206 | 209 | At most 384 | 420 |

I used the second [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
For [Aboluion, Smith and Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021),
which permits a choice of weight, I used
[Mikhail Levit's comparison of 170 entries](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It records no changes at length 13. I cross-checked all five values
against [The Art of DNA Strings, Table XII](https://www.researchgate.net/publication/304759600_The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory).

I checked all 39 entries of [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The only length-13 RC entries are `GCRC_n13_d7` with 209 and
`GCRC_n13_d8` with 67. The three ordinary length-13 entries are at
distances eight, nine and ten.

On December 14, 2026 I checked the changed paths of 629
[open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #714 and reviewed all 49 matching submission READMEs.
These were the 42 credited submissions below and #60, #98, #302,
#371, #396, #455 and #480. None claimed these five RC entries.
The length-13 result in #455 is ordinary GC at distance eight.
The secondary length-13 result in #583 is RC at distance ten.

### Scope of the comparison

The bounds in the comparison apply to specific construction families.
Other families may change the ranking. Only the interval at distance
four is claimed and verified by `run.py`.

Consider doubled sets contained in the weight-six layer of a binary
affine space of dimension $k$ on pairs of masks $(g,t)$ as defined
below. Require the entire affine space to have minimum symbol
distance at least the trial distance and all GC masks to have even
weight. For distances three, five and six I screened spaces whose
projection onto $g$ has dimension $p\ge11$. This allows one
additional parity condition beyond even weight.

For $p=12$ the number of possible weight-six masks is 1,716.
For $p=11$ it is at most 924. Indeed, if a parity condition uses
$s$ coordinates, the count for parity $e$ is

$$
\sum_{0\le i\le6,\ i\equiv e\pmod2}
\binom{s}{i}\binom{13-s}{6-i}.
$$

For $s=1,\ldots,6$ the even counts are 924, 792, 840, 876, 868
and 848. The odd counts are their differences from 1,716.
Complementing the selected coordinates covers the other sizes.
Each mask has $2^{k-p}$ preimages. Divide the layer size by two
for representatives.

At distance three disjoint radius-one balls give $40\cdot2^k\le4^{13}$,
so $k\le20$. For distances five, six and seven I used the
length-13 row of [Bierbrauer et al., Short additive quaternary codes,
Table I](https://pages.mtu.edu/~jbierbra/HOMEZEUGS/ShortAddQuatCodes.pdf#page=2).
Translation gives an additive code of quaternary dimension $k/2$.
The respective binary dimension ceilings are 15, 13 and 10, allowing
the unresolved entry in that table at dimension 6.5. Substitution
gives the first three family bounds. At distance four the same table
gives $k\le18$, so the construction attains the limit for $p=12$.

For distance seven allow any projection dimension. If $k\le9$ there
are at most 256 representatives. Otherwise $k=10$. Fixing $g$ leaves
a binary code of size $L=2^{10-p}$ and distance seven. Summing
distances over ordered pairs gives $7L(L-1)\le13L^2/2$, hence
$L\le14$ and $p\ge7$. On the even GC masks the quadratic polynomial
$Q(g)=\sum_{i<j}g_i g_j$ over the binary field has polar form equal
to the dot product. It cannot be constant on the projected affine
space, since its direction space would then be self-orthogonal
with dimension at most six. Weight six requires $Q=1$. A nonconstant
quadratic has at most three quarters of its inputs equal to one.
Fix all variables except those of a nonzero mixed term and at least
one of the four assignments gives zero. A nonconstant linear function
is balanced. Thus at most $3\cdot 2^{10}/8=384$ representatives fit.

## The distance-four construction

Number positions from zero starting on the left. At position $i$
use entry $2g_i+t_i$ of ATCG indexed from zero. The mask $g$ marks
GC positions. Complementation flips every bit of $t$. Write $A(g)$
for the XOR of labels $A_i$ at positions selected by $g$, and
likewise for $B(t)$. Use the two arrays in `run.py`. The doubled
code is exactly

$$
S=\{(g,t): |g|=6,\quad A(g)\oplus B(t)=96\}.
$$

I searched seven-bit labels using the reflection rule from #630.
I set the center labels to 0 and 1 and varied one reflected pair
at a time by simulated annealing. I penalized repeated or zero
low labels, vanishing sums of three low labels and collisions
between the two-element sets $\{A_i,A_i\oplus B_i\}$ at different
positions. A collision means that two endpoints have XOR zero or
one of the low labels. The resulting labels work with no extra
parity restriction on the GC masks. Only the final arrays are
needed for verification.

All 128 values of $B$ have 64 preimages by enumeration of the
8,192 low masks. Thus $|S|=64\binom{13}{6}=109824$. The linear map
$T(x)=x\oplus\lfloor x/16\rfloor$ sends each label to its mirror.
Let $R$ reverse 13 bits and $F=8191$. The reverse complement has
masks $(Rg,Rt\oplus F)$ and checksum $T(96)\oplus B(F)=102\oplus6=96$.
No central letter equals its complement. Taking the lexicographically
smaller string in each orbit yields exactly 54,912 representatives.

### Verifying all distances

The checker builds the strings, forms mates by literal translation
and reversal and requires their disjoint union to equal $S$. It
checks length, alphabet, GC count and the recovered masks of every
word. It measures each distance to the word's own mate directly.

For two words let $u$ be the XOR of the GC masks and $v$ the XOR of
the low masks. Their distance is $|u\lor v|$. They satisfy
$A(u)=B(v)$ and $|u|=2r$ is even. The checker examines all
$2^{12}\cdot64=262144$ such differences. Each nonzero difference
must have distance at least four. For fixed $(u,v)$ a starting
mask must select $r$ bits inside $u$ and $6-r$ outside it. These
conditions suffice since the second word is determined by XOR.
There are exactly

$$
64\binom{2r}{r}\binom{13-2r}{6-r}
$$

ordered pairs with this difference. The checker verifies the
diagonal, the total $109824^2$, the divisibility of each remaining
bin by two and the resulting unordered pair count.

### Maximality under inclusion

For an external word put $s=A(g)\oplus B(t)\oplus96\ne0$.
A neighbor at distance below four corresponds to a difference
$(u,v)$ satisfying

$$
0<|u\lor v|<4,\qquad A(u)\oplus B(v)=s,\qquad |g\oplus u|=6.
$$

Group all such short differences with even $|u|$ by $s$, retaining
one copy of $u$ per $v$. The final weight test uses one byte per
starting mask and sums at most 42 terms, so no carry can cross
bytes. The minimum over all $127\cdot1716$ cases is five. Each case
covers 64 external words.

## Exact upper certificate

If 116,632 representatives existed, adjoining their mates would
give $m=233264$ distinct words of minimum distance four. A larger
family also permits this selection. Use ordered pairs including the
diagonal. Let $r$ count changes from GC to AT, equal to the number
from AT to GC. Write $u=6-r$ and $v=7-r$ for the common GC and AT
counts. Let $j,t$ count disagreements on the two common sets. The
distance is $2r+j+t$.

### Positive semidefinite kernels

Let $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and use $(x)_h$ for falling
factorials. For an index $(a,b,\ell)$ use

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

Both kernel types are zero if $a>u$ or $b>v$. To prove positivity,
choose disjoint sets of $a$ GC and $b$ AT positions. A word's feature
is zero for incorrect classes. Otherwise multiply the low-bit signs
$(-1)^{t_i}$ on the selected positions. Choose a list of $\ell$
ordered pairs of remaining positions with all endpoints distinct,
multiplying the feature by $g_p-g_q$ for each pair $(p,q)$.

Sum products of features of two words over all choices and divide
by $2^\ell$. The selected signs give the two polynomial coefficients.
Each positive endpoint product joins a common GC to a common AT.
Each negative product joins opposite class changes. Choose the $i$
negative pairs and assign distinct endpoints in order. The two
orientations per pair cancel the divisor. This yields the displayed
kernel. Its total is a sum of squares divided by $2^\ell$.

### Integer occupancy bounds

For $(a,b,c,d)$ fix letters on $a$ GC and $b$ AT positions and only
the class on $c$ further GC and $d$ further AT positions. The number
of patterns shared by two words is

$$
\binom{u-j}a\binom{v-t}b\binom{u-a}c\binom{v-b}d.
$$

The number of patterns and total number of incidences are

$$
P=2^{a+b}\binom{13}a\binom{13-a}b\binom{13-a-b}c\binom{13-a-b-c}d,
\qquad Q=m\binom6a\binom7b\binom{6-a}c\binom{7-b}d.
$$

The total kernel value is the sum of squared occupancies. Put
$Q=qP+e$ with $0\le e<P$. Summing $(h-q)(h-q-1)\ge0$ over integer
occupancies $h$ gives the lower bound $(P-e)q^2+e(q+1)^2$.

### Integer contradiction

To find the coefficients I used a numerical LP. I subtracted each
kernel's guaranteed average over $m^2$ pairs, normalized the centered
diagonal to one and minimized the total nonnegative weight subject
to every allowed off-diagonal score being at most $-1$. I updated
the trial size, undid the normalization, scaled by $10^{36}$ and
rounded. Only integers enter the proof.

The verifier checks the indices and positive integer weights of
131 positive semidefinite terms and five occupancy terms. It
computes their weighted guaranteed total $H$, diagonal score $S_0$
and greatest allowed off-diagonal score $U$. It checks all 155
triples satisfying $0\le r\le6$, $0\le j\le6-r$, $0\le t\le7-r$
and $2r+j+t\ge4$.

```text
S0                  233262395522298653063885105579130117010432
U                   587987781305492242090537984
H - m S0 - m(m-1) U 374234893913760259715418242467268238704640
```

The guaranteed total exceeds the largest possible total, excluding
116,632 representatives.

## Credits

The label search adapts #630 (mrcoven94-13). The layer, difference
and maximality checks build on #715 (mrcoven94-41, (14,3,7) RC) and
#713 (mrcoven94-39, (14,5,7) RC). The integer dual adapts #714
(mrcoven94-40, (19,10,9) RC) and #712 (mrcoven94-38, (19,9,9) RC). Related certificates include
#707 (mrcoven94-37), #705 (mrcoven94-36), #704 (mrcoven94-35),
#702 (mrcoven94-34), #701 (mrcoven94-33), #686 (mrcoven94-32),
#681 (mrcoven94-31), #680 (mrcoven94-30), #677 (mrcoven94-29),
#675 (mrcoven94-28), #674 (mrcoven94-27), #672 (mrcoven94-26),
#668 (mrcoven94-25), #667 (mrcoven94-24), #664 (mrcoven94-23),
#662 (mrcoven94-22), #659 (mrcoven94-21), #656 (mrcoven94-20),
#652 (mrcoven94-19), #650 (mrcoven94-18), #647 (mrcoven94-17),
#646 (mrcoven94-16), #640 (mrcoven94-15), #636 (mrcoven94-14),
#625 (mrcoven94-12), #619 (mrcoven94-11), #614 (mrcoven94-10),
#609 (mrcoven94-9), #598 (mrcoven94-8), #595 (mrcoven94-7),
#583 (mrcoven94-6), #581 (mrcoven94-5), #579 (mrcoven94-4),
#567 (mrcoven94-3), #475 (mrcoven94-2), #421 (mrcoven94-1),
#552 (marko-vasic-1) and #443 (Nyovelt-1).
