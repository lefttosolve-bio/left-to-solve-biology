# 57,138 reverse-complement representatives at (18, 7, 9)

$$
57{,}138\le A_4^{\mathrm{GC,RC}}(18,7,9)\le722{,}517.
$$

Each representative has length 18 and exactly nine C or G letters.
The 114,276 words obtained by adjoining their reverse complements
are distinct and have minimum distance seven. The smallest distance
between a representative and its own reverse complement is eight.
The exact maximum for this secondary table entry remains open.

| RC benchmark | Previous size | Added representatives | Increase |
| --- | ---: | ---: | ---: |
| Gaborit–King (2010) | 41,784 | 15,354 | 36.75% |
| Aboluion–Smith–Perkins (2012) | 43,632 | 13,506 | 30.95% |

## Comparison and scope

I checked the second [Gaborit–King table, June 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
directly. For [Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of Tables 8 and 9](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It reports 137 ties and 33 increases, with no missing or smaller
entries. The length-17 entry below is among the ties. I used the
reported sizes even where the table allows a choice of GC weight.

These are the three RC cells I considered. For each table, the
last two columns give the size needed to beat the percentage gain
of the present construction. For a given row with benchmark $B$
and the chosen row with benchmark $B_*$, the threshold is
$\lfloor 57138B/B_*\rfloor+1$.

| Cell | 2010 | 2012 | Needed against 2010 | Needed against 2012 |
| --- | ---: | ---: | ---: | ---: |
| (17, 4, 8) | 6,587,200 | 6,587,200 | 9,007,741 | 8,626,225 |
| (18, 6, 9) | 698,592 | 699,624 | 955,298 | 916,189 |
| (18, 7, 9) | 41,784 | 43,632 | 57,139 | 57,139 |

Distance seven gave the largest gain I could certify against both
tables. The family comparisons below explain the choice. Other
constructions could change this ranking. Only the last row is claimed.

All 39 entries of [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
have lengths between 7 and 16. On December 14, 2026 I checked all 34
[matching open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+dna-codes-constant-gc-content)
and their submission READMEs. They were #60, #98, #302, #371, #396,
#421, #443, #455, #475, #480, #552, #567, #579, #581, #583, #595,
#598, #609, #614, #619, #625, #630, #636, #640, #646, #647, #650,
#652, #656, #659, #662, #664, #667 and #668. None claimed any of the
three cells. In particular, #598 uses the same parent matrix for a
different distance.

## Reproducing the explicit list

Run `python -I run.py > result.txt` under Python 3.12. The program
takes no input and uses only standard-library integers for the proof.
The first JSON line contains the parameters, check counts and all
57,138 representative strings stored column by column. The second
line matches `claim.json`. This decoder needs only the first line.

```python
import base64
import json
import zlib

with open("result.txt") as f:
    record = json.loads(f.readline())
m = record["size"]
data = zlib.decompress(base64.b64decode(record["words"], validate=True))
assert len(data) == 18*m
for i in range(m):
    print(data[i::m].decode("ascii"))
```

The verifier decodes the list and compares every string to its checked
value. In the offline image `lts-biology-run:ba0c7bb96b07`, with only
`run.py` mounted, the prescribed one-CPU run took 7.382 seconds
including startup and printed 257,263 bytes. A repeat under the same
limits produced identical bytes and measured 37,004 KiB peak process
RSS via `resource.getrusage`. Both `-O` and `-OO` exited with status 1
and empty stdout.

## Lower bound

The main construction uses a distance-eight parent. Deleting one
position leaves distance at least seven. The other middle position
then labels a pair of letters, with the order chosen separately on
each reverse-complement orbit. This freedom lets us add another
1,762 representatives without disturbing the initial 55,376.

### Projecting the parent

I used the systematic matrix in [#598](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/598),
from the [quaternary code of length 18 and dimension 9 in Grassl's tables](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=9).
Use digits 0, 1, 2, 3 for $0,1,u,1+u$, where $u^2=1+u$.
Addition is XOR. The nine rows in `ROWS` and their multiples by
$u$ generate a binary space of dimension 18. The systematic prefix
proves independence. The checker forms all 262,144 sums and tests
the weight of every nonzero difference before and after deleting
position 9. Positions are numbered from zero on the left.

Use positions 0 through 7 and 10 through 17 as the outer word.
I searched mirror-symmetric choices of a nonzero digit $y$ at each
outer position to maximize the number of projections with eight GC
letters. The selected string in position order is
`132113210012311231`, with zeros for the two unused positions.
A digit $x=2h+l$ gets class bit $g=1$ exactly when $x$ is outside
$\{0,y\}$. Use low bit $t=l$ for $y=1$ and $t=h$ otherwise.
These are bijections, checked on all digits. The verifier also
checks the packing of both bits at all 16 positions of every selected
parent. Within each mask the first coordinate is bit zero.

Write $v=2^{16}g+t$ using the two 16-bit masks. Read the symbols
in ATCG order at index $2g_i+t_i$ and complement the last eight
letters. Reversing both masks now gives the reverse complement of
the outer word. The checker finds 111,360 distinct outer records
of GC weight eight. For each record, its reversal is present with
the same label $r$, the original digit at position 8. Discard the
608 fixed records and take the 55,376 remaining pairs.

### Encoding the middle

The initial middle pairs for labels 0, 1, 2, 3 respectively are
`AC`, `TC`, `AG`, `TG`. Their reverse complements are `GT`,
`GA`, `CT`, `CA`. All eight strings are distinct. Insert the
initial pair after the first eight outer letters of the representative
and the reflected pair at the corresponding place in its mate.
Sort the record pairs by smaller $v$. Bit $i$ of the little-endian
integer in `CHOICES` selects the larger record as representative
when set, and the smaller otherwise.

For two parent words the outer coordinates preserve distance.
Different retained labels always give distinct middle pairs, so the
new middle contributes at least the mismatch of the retained digit.
Thus every pair in the initial doubled set has distance at least the
parent distance with position 9 removed. Each order choice preserves
this property. Every initial word has nine GC letters.

### Adding more representatives

Each integer in `EXTRA` uses the same outer packing. The 900 records
of outer weight seven get middle `CC`, and the 862 of weight nine
get `AA`. Their mates get `GG` and `TT`, respectively.

I screened candidates against the initial outer words. Outer distance
below five is impossible to repair. At distance five the middle must
differ in both places. This forces an orientation of the initial pair
because its middle has one letter from each class. At distance six
either orientation works. I grouped candidates by translates of the
low masks at a common class mask, tried candidates with fewer forced
orientations first, then made local exchanges to admit more pairs.
The final lists and orientations are embedded directly. No search
heuristic is needed to verify them.

### Accounting for every pair

For the initial set the checker counts all pairs by binary message
difference. Let $f$ be the indicator of the 110,752 retained messages.
The unnormalized Walsh transform $H$ has entries $(-1)^{i\cdot j}$.
Character orthogonality gives

$$
H((Hf)^2)(z)=2^{18}\sum_i f(i)f(i\mathbin{\mathrm{XOR}} z).
$$

The square is entrywise. For every nonzero $z$, divide the result
by $2\cdot 2^{18}$ to count unordered pairs. The verifier checks
divisibility, nonnegativity, the diagonal and the distance after
puncturing for every occupied difference. These counts total
6,132,947,376 pairs. The checked middle encoding transfers the
distance guarantee to the actual strings.

For every additional representative, the verifier computes distances
to all 114,276 words on the actual letters. Each position supplies
one mismatch bit per word. Three bit planes count modulo eight, and
a fourth records any carry past seven. The carry or three low ones
must occur everywhere except at the representative itself. Applying
reverse complement to both arguments preserves distance, covering
every remaining pair involving a mate. Together the tests cover all
6,529,444,950 unordered pairs. The program checks distinctness,
alphabet, length and weight on both halves and compares each word
directly with its own mate.

An independent check decoded stdout, packed each letter in ACGT
order, and compared every unordered pair by XOR and popcount. It
found no distances below seven and 14,659,660 pairs at seven.
The self-mate counts agreed with the program.

| Self-distance | 8 | 10 | 12 | 14 | 16 | 18 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Representatives | 81 | 8,554 | 380 | 34,345 | 458 | 13,320 |

## Integer association-scheme LP dual

Suppose there were 722,518 representatives. Adjoining their reverse
complements gives $m=1{,}445{,}036$ distinct words. The cross-distance
condition makes the two halves disjoint, and the isometry gives
minimum distance seven within the second half. A larger code would
contain a subset of the assumed size. The following argument uses
only weight and distance in the doubled set.

For a pair of words let $r$ count GC-to-AT changes. There are $r$
AT-to-GC changes as well. Write $s=9-r$ for the size of each common
class. Let $j,t$ count mismatches on the common GC and common AT
positions, respectively. The distance is $2r+j+t$.

### Kernels with nonnegative total

Select disjoint sets of $a$ and $b$ coordinates and require GC on the
first and AT on the second. A feature vanishes if these requirements
fail. Otherwise its value starts as the product of the selected
letter signs, using opposite signs within each class. From the
remaining coordinates choose an ordered list of $\ell$ disjoint
ordered pairs $(i,k)$. Multiply the feature by $g_i-g_k$ for each
pair, with $g_i$ the GC indicator.

Sum the products of corresponding features of two words over all
choices and divide by $2^\ell$. The total of this kernel over all
ordered word pairs, diagonal included, is nonnegative because it
is a positive multiple of a sum of squares. With $(x)_i$ the falling
factorial and $K_a(s,j)=[z^a](1-z)^j(1+z)^{s-j}$, the kernel is

$$
F_{ab\ell}=K_a(s,j)K_b(s,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(s-a)_{\ell-i}(s-b)_{\ell-i}(r)_i^2.
$$

It is zero if $a>s$ or $b>s$. The two polynomial coefficients
sum the letter signs. The remaining coordinate pairs contribute
positively when joining common GC to common AT, negatively when
joining changes in opposite directions, and zero otherwise.
Both orientations give the same product. Choosing the $i$ negative
pairs and assigning distinct positions yields the displayed sum.

### Occupancy inequalities

Specify exact letters on $a$ GC and $b$ AT positions and classes
alone on another $c$ GC and $d$ AT positions. All sets are disjoint.
Two words share the following number of specifications, counting
impossible choices as zero.

$$
G_{abcd}=\binom{s-j}a\binom{s-t}b\binom{s-a}c\binom{s-b}d.
$$

The number $L$ of specifications and total number $Q$ of hits are

$$
L=2^{a+b}\binom{18}a\binom{18-a}b
\binom{18-a-b}c\binom{18-a-b-c}d,
\qquad
Q=m\binom9a\binom9b\binom{9-a}c\binom{9-b}d.
$$

The ordered-pair sum of $G$ equals the sum of squared occupancies.
Write $Q=qL+e$, with $0\le e<L$. For each integer occupancy $h$,
$(h-q)(h-q-1)\ge0$. Summing gives a lower bound of
$(L-e)q^2+e(q+1)^2$.

### Exact evaluation

I used numerical LP to locate active constraints and solved the
resulting system over the rationals. Clearing denominators gave
the integer weights in the verifier. Each row of `DUAL` fixes
$(a,b)$ and lists weights starting at $\ell=0$. The keys in
`CELLS` are $(a,b,c,d)$. The verifier checks the ranges and positivity
of all 144 nonzero feature weights and three occupancy weights.
It adds each kernel to its version with $j,t$ interchanged. Exchanging
the two classes preserves the bounds because both classes have size
nine.

Let $P$ be this weighted sum, $P_0$ its diagonal value and $B$ its
largest value over all 335 triples with $2r+j+t\ge7$. The ordered-pair
sum is at most $mP_0+m(m-1)B$. Let $L_0$ be twice the sum of the
three weighted occupancy lower bounds. The feature terms have
nonnegative totals, so the same ordered-pair sum is at least $L_0$.
The verifier obtains the following integers.

```text
P0                    1985976428094473004785576295255095811385344000
B                     945526400708328795418460908038144000
L0 - mP0 - m(m-1)B    341061057709974094306480041410251352801280000
```

The positive excess contradicts the assumed doubled size. Hence
there are at most 722,517 representatives.

## Screening the other two cells

These comparisons concern particular families. The LP above is
independent of these restrictions.

### Length 17, distance four, weight eight

I considered the fixed binary checksums of #659 and #664, with
one complete low-mask row per included GC mask. If the low check
has rank at least eight, the doubled code has at most 256 words
per mask. This gives at most $\binom{17}8\cdot128=6{,}223{,}360$
representatives.

At rank seven with a common one bit in the low columns, the parity
of the low mask is an affine function of the GC mask. Reverse
complement flips that parity at odd length. Thus each GC mask
must meet the symmetric difference of a fixed coordinate set and
its reversal in an odd number of positions. This difference has
even size $h$. Maximizing
$\sum_{i\text{ odd}}\binom hi\binom{17-h}{8-i}$ for even $h$
between 0 and 16 gives 12,870 masks. This yields at most
$12870\cdot512=6{,}589{,}440$ representatives.

I also searched for seven-bit checks without the common bit, using
the mirror involution $T(v)=v\mathbin{\mathrm{XOR}}\lfloor v/16\rfloor$.
I penalized zero sums of up to three low columns and swaps of GC
bits that can be realized with at most three letter changes. Even
allowing selected pairs of positions to conflict, I found no better
certificate. This search gives no exclusion for arbitrary checks.

### Length 18, distance six, weight nine

I screened a single translate of the quaternary parent in #640
shortened at its center, with arbitrary coordinate and letter
permutations. These seven parity-check rows result from deleting
the center column of the systematic dual. Enumerating their
$4^7$ linear combinations in the same digit convention gives
minimum nonzero weight six, attained six times.

```text
100000002211122032
010000033132320112
001000030133121330
000100021331200332
000010013122232033
000001000332131231
000000122220331231
```

Here is a bound for this entire screen. A two-letter class in the
four-element field is a binary affine line. Scale each column so the
class indicator is the high bit plus a constant. Let $H$ be the binary
high-bit projection before translation, $U=H^\perp$ and $r=\dim U$.
Each nonzero member of $U$ has weight at least six. Indeed, its
binary dot product with the quaternary words has zero high bit.
Multiplication of each word by $u$ forces the low bit of that dot
product to vanish as well, so it is a dual word of the scaled code.

The low-only subspace has dimension $22-(18-r)=4+r$ and distance
at least six. A binary subspace of dimension ten would have minimum
distance exactly six by the Griesmer bound, since distance seven
requires length at least 20. Deleting the support of a word of
weight six leaves dimension nine and distance at least three.
The kernel is spanned by that word, and comparing a lift with its
sum with that word proves the residual distance. Disjoint radius-one
balls would require $13\cdot2^9\le2^{12}$, a contradiction. Thus
$r\le5$.

The high masks are uniform on a translate of $H$. Expanding its
indicator as a sum of binary characters gives at most

$$
\frac{4^{11}}2\frac{\binom{18}9}{2^{18}}
\sum_{v\in U}\frac{|[z^{|v|}](1-z^2)^9|}{\binom{18}{|v|}}
$$

representatives. For a character of weight $k$, averaging its value
on the weight-nine layer equals averaging over all supports of size
$k$ on a single weight-nine mask by symmetry. The coefficient in
the formula counts the signed supports. Translation only changes
the signs.

If the all-ones vector belongs to $U$, all weights except 0 and 18
are between 6 and 12 by complementation, with factors at most
$1/221$. The bound is $388960(2+30/221)=830{,}720$. Otherwise at
most one vector has weight 16, since two would sum to a nonzero
word of weight at most four. Its factor is $1/17$, all odd factors
vanish and the remaining nonconstant factors are at most $1/85$.
This gives a still smaller bound. Neither case reaches the
distance-six thresholds.

## Credits

Gaborit–King (2010), Aboluion–Smith–Perkins (2012) and
owhs/DNA_GC_codes_2026 supplied the benchmarks. I used the parent
matrix from #598, the Walsh method from #598 and #662, the
letter-column encoding from #664 and the integer LP framework
from #659. The projection, middle labels, additional records,
orientation choices and dual multipliers here are specific to this
construction. The comparisons also draw on #640, #664 and #668.

Related submissions include
[#668 (mrcoven94-25)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/668),
[#667 (mrcoven94-24)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/667),
[#664 (mrcoven94-23)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/664),
[#662 (mrcoven94-22)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/662),
[#659 (mrcoven94-21)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/659),
[#656 (mrcoven94-20)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/656),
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
[#443 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/443)
and [#421 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421).
