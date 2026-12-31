# 707,072 reverse-complement representatives at (15, 4, 7)

$$
707{,}072 \le A_4^{\mathrm{GC,RC}}(15,4,7) \le 1{,}545{,}484.
$$

The lower endpoint adds **295,251 representatives (+71.69%)** to
411,821 in both historical tables. This submission claims one secondary
entry. Its exact maximum remains open.

The construction gives 1,414,144 distinct words after adjoining all
reverse complements. Of the 999,900,919,296 unordered pairs, exactly
198,629,888 attain distance four. The least distance from a representative
to its own reverse complement is five, attained 6,240 times. The doubled
set is maximal under inclusion. Every omitted length-15 word of GC weight
seven has at least four neighbors at distances below four.

## Reproduction

Run `python -I run.py > result.txt` under Python 3.12. The first JSON
line contains the parameters, two histograms indexed by distance, the
minimum external neighbor count and the complete word list in a lossless
dictionary encoding. The second line matches `claim.json`. This reader
needs only stdout to recover the literal strings.

```python
import base64
import json
import struct

def decode(record):
    def raw(k):
        return base64.b64decode(record["words"][k], validate=True)
    rows = list(struct.iter_unpack("<128H", raw("rows")))
    assert len(rows) == 128
    for g, c, k in struct.iter_unpack("<HBB", raw("groups")):
        for t in rows[k]:
            outer = "".join("ATCG"[2*((g>>i)&1)+((t>>i)&1)] for i in range(14))
            yield outer[:7] + "ATCG"[c] + outer[7:]

with open("result.txt") as f:
    record = json.loads(f.readline())
    claim = json.loads(f.readline())
assert claim == {"interval": ["707072", "1545484"]}
assert sum(1 for word in decode(record)) == record["size"] == 707072
assert sum(record["unordered_distances"]) == 999900919296
```

Each of 5,524 groups specifies a little-endian 16-bit GC mask, one
center byte and one row index. Each row is a list of 128 little-endian
16-bit low masks. The verifier checks both Base64 round trips.

With only `run.py` mounted read-only, the prescribed offline run in
`lts-biology-run:ba0c7bb96b07` took 13.037 seconds including startup and
emitted 73,559 bytes. A repeat under the same limits took 13.889 seconds,
gave identical output and measured 19,560 KiB peak process RSS using
`resource.getrusage` on Python 3.12.16. Both `-O` and `-OO` exited 1
with empty stdout.

A separate C++ audit read the output dictionary, reconstructed the
strings and their mates in ACGT order, and checked length, alphabet,
weight, uniqueness and self-distances. It enumerated every pair of low
rows to find the low XOR distributions, then combined them with the
outer mask XOR and center comparison for every ordered pair of groups.
Both histograms agreed. A second integer computation using polynomial
multiplication and unordered endpoint matchings reproduced the upper gap.

## Selection and prior results

I ranked trials by their smaller percentage improvement over the two
historical bounds. For the larger denominator $B$, the last column gives
$\lfloor707072 B/411821\rfloor+1$, the size needed to beat the selected
ratio. The search comparison below is restricted to the stated families.

| RC distance at length 15 and weight 7 | 2010 | 2012 | Table XII | owhs 2026 | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 411,821 | 411,821 | 411,821 | absent | 707,073 |
| 7 | 1,600 | 1,600 | 1,600 | absent | 2,748 |
| 8 | 347 | 410 | 410 | 395 | 704 |

I checked the second [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
[Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
allows a choice of weight. The [accessible article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
omits the numerical cells. I used [Mikhail Levit's comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt),
which finds 137 ties and 33 increases in 170 entries. Only distance eight
changed among these three. I cross-checked their values against
[The Art of DNA Strings, Table XII](https://www.researchgate.net/publication/304759600_The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory).

I checked all 39 records in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The sole length-15 entry is `GCRC_n15_d8` with 395 representatives.

On December 14, 2026 I checked changed paths for 637
[open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #722 and reviewed the 56 matching submission READMEs. They
were the submissions credited below plus #60, #98, #302, #371, #396,
#455 and #480. The other length-15 claims were at distance twelve
(#371 and #480), five (#702), three (#705) and six (#720). None
claimed any of the three cells above. The preliminary 629,248 trial
in #720 used a single choice per reversal pair for the outer masks
with six GC positions. Here two checksum values let us keep both
orientations on 1,046 such pairs.

## Construction

Use 14 outer positions indexed from zero, skipping the middle letter.
The outer letter at $i$ is entry $2g_i+t_i$ of ATCG, starting at zero.
Let $A(g)$ and $B(t)$ be the XORs of the columns in the arrays `A` and
`B` in `run.py` selected by the indicated masks. The key is
$A(g)\oplus B(t)$. Put

$$
P=\{1,8,10\},\quad Q=\{3,5,12\},\qquad
s(g)=\sum_{i\in P} g_i-\sum_{i\in Q} g_i.
$$

For each outer GC mask take all low masks with the indicated key.
Centers A and C give representatives. The T and G entries give
the other half of the doubled set at that same outer GC mask. A
representative with positive score has its mate in the negative row,
and conversely.

| Outer GC weight | Sign | Center A or C and key | Center T or G and key |
| ---: | --- | --- | --- |
| 7 | any | A, 96 | T, 104 |
| 6 | positive | C, 96 | G, 104 |
| 6 | negative | C, 104 | G, 96 |

For reversal $R$ of the outer bits define $T(x)=x\oplus(x\gg4)$.
The columns satisfy $B_{13-i}=T(B_i)$ and $A_{13-i}=T(A_i)\oplus8$.
Complement flips all low bits, with $B(16383)=6$. Thus a key $z$
becomes $T(z)\oplus6\oplus8(|g|\bmod 2)$. The first two terms
together fix both keys. Also $s(Rg)=-s(g)$, which explains why the
last two rows exchange under reverse complement.

All 128 low checksums have 128 preimages. The zero-score weight-six
masks number $\sum_{i=0}^3\binom3i^2\binom8{6-2i}=911$. Thus

$$
|C|=128\left(\binom{14}7+\binom{14}6-911\right)=707072.
$$

### Finding the sign rule

I searched reflected column pairs by simulated annealing. Write
$E_i=\{A_i,A_i\oplus B_i\}$ and $J=\{0\}\cup\{B_i\}$. The search
penalized short zero sums among the low columns, short sums equal to
eight, endpoint XORs in $J$ from distinct columns, and single endpoints
in $J$ or $8\oplus J$. For the resulting arrays there are 49 unordered
pairs of positions $i,j$ with an endpoint XOR in $8\oplus J$.

For weight-six masks I searched for a set whose reversal avoids both
the set itself and swaps along those 49 pairs. The frequencies of the
14 positions in a set of size 1,046 suggested the sign rule above.
No pair among the 49 connects $P$ to $Q$. Hence a swap on those edges
can change the score by at most one. Switching from a positive to a
negative score requires a change of at least two. This lets the
construction switch keys between the two signs while keeping distance
four at a common center. The verifier checks all distances independently
of how the rule was found.

### Checking the doubled list

The half-word table maps all pairs of seven-bit masks bijectively to
the $4^7$ seven-letter strings. The checker constructs every literal
representative and its mate, verifies reverse complementation by byte
translation and reversal, checks length, alphabet, weight and distance
to its mate, and counts 256 distinct strings per group with mates.
Across groups it checks that all 11,048 doubled labels $(g,c)$ are
distinct, where $c$ is the center. These labels are read directly from
the outer letter classes and the middle letter.

For two labels write $u=g\oplus g'$, $v=t\oplus t'$ and let $\delta$
be the XOR of the keys. Then

$$
B(v)=A(u)\oplus\delta,\qquad
d_H=|u\lor v|+[c\ne c'].
$$

For each such $v$ there are exactly 128 ordered pairs of low masks.
Each first mask determines the second by XOR and the displayed
equation gives precisely its required key.

Group the outer mask indicators by center and key. For each key XOR
and center equality flag, `pair_counts` sums the corresponding ordered
XOR convolutions. The Walsh transform uses characters
$(-1)^{x\cdot u}$. Orthogonality gives the convolution by transforming
a pointwise product again and dividing by $2^{14}$. The checker tests
exact divisibility, nonnegative counts, the total group count and
every resulting distance with positive multiplicity. It checks the
diagonal and total before converting the ordered counts to unordered
ones by halving.

### Maximality

For each possible outer GC mask and center, the number of neighbors
at distance below four depends on the source low mask only through
its key. Given XORs $(u,v)$ the target mask is $g\oplus u$ and the
key changes by $A(u)\oplus B(v)$. Enumerate all such displacements
of outer distance at most three. A GC XOR of weight three cannot
connect outer weights six and seven within that distance budget.
Equal centers require even GC XOR weight, and different centers
leave at most two outer changes.

The checker counts qualifying neighbors in one 16-bit lane per source
key. Four times the total number of enumerated displacements is below
$2^{16}$, so no carry crosses lanes. Reverse complement covers T and
G from A and C. Every included case has exactly one neighbor counting
itself. For the 209,447,936 excluded words the minimum count is four.

## Integer upper certificate

If 1,545,485 representatives existed, their union with their mates
would give $m=3090970$ words at distance at least four. A larger
family would contain such a subset. Consider ordered pairs, including
the diagonal. Let $r$ be the count of GC to AT changes, also the
count of AT to GC changes. There are $u=7-r$ common GC positions and
$v=8-r$ common AT positions. Let $j,t$ count disagreements in the
two common classes. The distance is $2r+j+t$.

### Positive semidefinite kernels

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and use $(x)_k$ for a
falling factorial. A triple $(a,b,\ell)$ specifies

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}i
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

All kernels vanish if $a>u$ or $b>v$. To see the Gram representation,
select disjoint position sets requiring $a$ GC and $b$ AT letters.
The feature vanishes on a class mismatch. Otherwise multiply the
low-bit signs on the selected positions. On remaining positions choose
a list of $\ell$ ordered pairs with all endpoints distinct and multiply
the feature by $g_p-g_q$ for each pair $(p,q)$, using the full 15-bit
GC mask here.

Sum the products of features of the two words, divided by $2^\ell$.
The low signs give the two polynomial coefficients. Positive endpoint
products connect common GC and common AT positions. Negative products
connect opposite class changes. Choosing the $i$ negative slots and
assigning distinct endpoints yields the falling factorials. Each slot
has two orientations, canceling the divisor. Summation over all word
pairs therefore gives a nonnegative sum of squares with that divisor.

### Occupancies

For a quadruple $(a,b,c,d)$ specify exact letters at $a$ GC and $b$
AT positions and just the class at $c$ additional GC and $d$ additional
AT positions. The kernel counts shared patterns,

$$
\binom{u-j}a\binom{v-t}b\binom{u-a}c\binom{v-b}d.
$$

The number of possible patterns $P$ and total incidences $Q$ are

$$
P=2^{a+b}\binom{15}a\binom{15-a}b\binom{15-a-b}c\binom{15-a-b-c}d,
\qquad Q=m\binom7a\binom8b\binom{7-a}c\binom{8-b}d.
$$

Write $Q=qP+e$ with $0\le e<P$. For each integer occupancy $h$,
$(h-q)(h-q-1)\ge0$. Summing gives a lower bound of
$(P-e)q^2+e(q+1)^2$ on the sum of squared occupancies, which is
exactly the sum of the kernel over ordered word pairs.

### Dual inequality

I used a numerical LP to choose candidate coefficients. At a trial
size I subtracted each kernel's guaranteed mean, normalized its
centered diagonal to one and minimized the total nonnegative weight
subject to every allowed off-diagonal score being at most $-1$.
I updated the size, undid the scaling and rounded after multiplying
by $10^{36}$. Verification uses only integers.

The verifier validates 207 positive semidefinite terms and four
occupancy terms. Let $H$ be the weighted sum of the guaranteed
totals, $S_0$ the weighted diagonal score, and $U$ the largest
off-diagonal score over all 227 triples with $0\le r\le7$,
$0\le j\le7-r$, $0\le t\le8-r$ and $2r+j+t\ge4$.

```text
S0                   3090969403951735398138105506066818646016000
U                    521023348342994463569084416
H                    9554095540896784350297472521600949247490077491200
H - m S0 - m(m-1) U  1837386183548073480765120414957345578680320
```

The positive gap contradicts the upper estimate $m S_0+m(m-1)U$.
This argument applies to every code at these parameters.

## Scope of the comparison at seven and eight

I repeated the paired-block search from #720. The following screens
explain the choice of distance four. Only the interval at distance four
is claimed and checked by `run.py`.

Use triples $(x,y,c)$ of two seven-symbol blocks and one center, with
the right block read in reverse order. Pack a block in seven two-bit
fields starting at the low end and use XOR as addition. Let $E(i)$
be the XOR of cyclic symbol shifts of 89 selected by the seven bits
of $i$. This space has dimension seven and symbol distance four.
For each distance I tested binary linear spaces with the following
fixed subspace under exchange of the blocks.

* At seven take all $(E(i),E(i),0)$ and add the generator
  $(138,138,1)$. Test all 127 six-dimensional subspaces of $E$
  as possible sums $x\oplus y$.
* At eight take $(E(i),E(i),h(i))$ for each nonzero binary linear
  functional $h$. For each $h$ test all 63 five-dimensional
  subspaces of its kernel as sums, giving 8,001 trials.

For each nonzero sum $s$ enumerate $(x,x\oplus s,c)$ modulo the
fixed subspace. Use the least integer in each coset of $E$ for $x$.
At seven take $c=0,2$ since the extra generator toggles its low bit.
At eight use all four center symbols. Keep a coset only if every
element has the required symbol weight. For a basis of the sum space
choose retained cosets recursively, checking at each step every new
combination with the previously chosen cosets. Neither search reached
the target dimension. Any larger sum space would contain one of the
tested subspaces. The corresponding ambient binary dimensions are
therefore at most 13 and 11 within those families.

For projections onto GC masks of dimension $p\ge9$, this gives
ceilings of 2,560 and 640 representatives respectively. To see this,
consider the affine translate used for the weight-seven slice. If GC
parity varies, half the points have the wrong parity. Otherwise the
direction of the projection lies in the even subspace of dimension
14. The dot product is nondegenerate on that subspace since the
all-ones vector has odd weight. The quadratic
$Q(g)=\sum_{i<j}g_i g_j$ over the binary field has polar form equal
to the dot product on even vectors. Restricted to the direction of
dimension $p$, its rank is at least $2p-14\ge4$.

For a quadratic of polar rank $r$, squaring its mean sign and
averaging over shifts kills all shifts outside the radical by
character orthogonality. The squared mean is thus at most $2^{-r}$.
Weight seven requires $Q=1$, so at most $5/8$ of the points qualify.
Every projected point has the same multiplicity. Multiplying the
ambient sizes by $5/8$ and dividing by two gives the stated ceilings.
Other projections, fixed spaces and nonlinear families may change
the ranking.

## Credits

The starting point was #720 (mrcoven94-46), the (15, 6, 7) RC
submission, including its exploratory separate-center trial and
paired-block search. The construction draws on #716 (mrcoven94-42),
#705 (mrcoven94-36), #680 (mrcoven94-30) and #630 (mrcoven94-13).
The dictionary, integer dual and verification routines adapt earlier
work in this series. The benchmark sources are Gaborit–King (2010),
Aboluion–Smith–Perkins (2012) and owhs/DNA_GC_codes_2026 linked above.

Related submissions include #725 (mrcoven94-49), #724 (mrcoven94-48), #721 (mrcoven94-47), #719 (mrcoven94-45),
#718 (mrcoven94-44), #717 (mrcoven94-43), #715 (mrcoven94-41),
#714 (mrcoven94-40), #713 (mrcoven94-39), #712 (mrcoven94-38),
#707 (mrcoven94-37), #704 (mrcoven94-35), #702 (mrcoven94-34),
#701 (mrcoven94-33), #686 (mrcoven94-32), #681 (mrcoven94-31),
#677 (mrcoven94-29), #675 (mrcoven94-28), #674 (mrcoven94-27),
#672 (mrcoven94-26), #668 (mrcoven94-25), #667 (mrcoven94-24),
#664 (mrcoven94-23), #662 (mrcoven94-22), #659 (mrcoven94-21),
#656 (mrcoven94-20), #652 (mrcoven94-19), #650 (mrcoven94-18),
#647 (mrcoven94-17), #646 (mrcoven94-16), #640 (mrcoven94-15),
#636 (mrcoven94-14), #625 (mrcoven94-12), #619 (mrcoven94-11),
#614 (mrcoven94-10), #609 (mrcoven94-9), #598 (mrcoven94-8),
#595 (mrcoven94-7), #583 (mrcoven94-6), #581 (mrcoven94-5),
#579 (mrcoven94-4), #567 (mrcoven94-3), #475 (mrcoven94-2),
#421 (mrcoven94-1), #552 (marko-vasic-1) and #443 (Nyovelt-1).
