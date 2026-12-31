# 1,062 reverse-complement representatives at (20, 11, 10)

$$
1062 \le A_4^{\mathrm{GC,RC}}(20,11,10) \le 23929.
$$

The lower bound adds **296 representatives (+38.64%)** to 766 in
both historical tables. Adjoining the reverse complements gives
2,124 distinct words. Of the 2,254,626 unordered pairs, 114,352
have distance eleven. The minimum distance to a word's own reverse
complement is twelve, attained by 350 representatives.

This submission claims one secondary table entry. The upper bound
applies to all codes in the cell. The exact maximum remains open.

## Reproduction and checks

Run `python -I run.py > result.txt` with Python 3.12. Only the standard
library is used. No data files, solver or search are needed. The first
line is JSON with the table, parameters, size, upper bound and a sorted
array of literal representatives. Both histograms start at distance
zero. The last line matches `claim.json`.

```python
import json

with open("result.txt") as stream:
    record, claim = map(json.loads, stream)
assert (record["table"], record["n"], record["d"], record["w"]) == ("GC,RC", 20, 11, 10)
assert len(record["words"]) == record["size"] == 1062
assert sum(record["self_distances"]) == 1062
assert sum(record["unordered_distances"]) == 2254626
assert claim == {"interval": ["1062", "23929"]}
```

The prescribed offline Docker run in `lts-biology-run:ba0c7bb96b07`
with one CPU and only `run.py` mounted took 1.852 seconds including
startup and printed 24,719 bytes. A repeat with the same limits under
Python 3.12.16 used `resource.getrusage` to measure 12,160 KiB peak
process RSS and produced identical stdout. Both `-O` and `-OO` exited
1 with empty stdout.

I also read the printed representatives into a separate C++ checker.
It reconstructed the mates, checked length, alphabet, GC weight and
uniqueness, and compared every unordered pair character by character.
Both histograms matched. I independently recomputed the dual with
polynomial multiplication and a recurrence on the first contrast
pair. It gave the same gap.

## Comparison and selection

I ranked the constructions by the smaller of the two percentage
increases, requiring a strict improvement over the survey as well.
For the larger historical value $B$, the last column gives
$\lfloor 1062 B/766\rfloor+1$, the first count beating the selected
ratio. The comparison covers the families screened here. It does
not determine the best possible improvement across arbitrary codes.

| RC cell | 2010 | 2012 | Survey | Count to beat ratio |
| --- | ---: | ---: | ---: | ---: |
| (20, 6, 10) | 11,806,240 | 11,806,240 | 11,806,240 | 16,368,443 |
| (20, 8, 10) | 184,756 | 184,756 | 368,504 | 256,150 |
| (20, 11, 10) | 766 | 766 | 766 | 1,063 |
| (18, 11, 9) | 133 | 133 | 133 | 185 |
| (19, 11, 9) | 285 | 285 | 285 | 396 |

I used the second [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
For [Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021),
Table 8 compares results across GC weights. The [available article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
omits the numerical rows. I used [Mikhail Levit's comparison of the 2012 transcription with King](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It lists 137 ties, 33 increases and no missing entries or decreases.
All five cells here are ties. I checked [The Art of DNA Strings](https://www.researchgate.net/publication/304759600_The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory),
Table XII for distances six and eight and Table XIII for eleven.
The distance-eight trial of 193,216 in #681 falls below the survey.
Even the raw letters alone in a literal list beating the survey at
six or eight would exceed the 950,000-byte stdout limit.

I checked all 39 entries in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
Their lengths range from seven to sixteen. On December 14, 2026 I
checked the changed paths of 639 [open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #724 and inspected the 57 matching submissions. They comprise
mrcoven94-1 through mrcoven94-48, #443, #552, #60, #98, #302, #371,
#396, #455 and #480. None claims any of the five RC cells. The
comparison trials in #674, #677, #681, #712 and #714 concern PRs
claiming other cells.

## Finding the six rows

I started from the extended quadratic-residue construction in #701
and #714 and [Grassl's length-20 dimension-six construction](https://www.codetables.de/BKLC/BKLC.php?q=4&n=20&k=6).
Use $0,1,2,3$ for $0,1,\omega,\omega+1$ in the field of four
elements, with $\omega^2=\omega+1$. Addition is XOR.

Label the 30 coordinates by the residues modulo 29 and infinity.
For each residue $i$, take a row with 2 at $i$ and infinity, 1 at
each finite $j$ with $j-i$ a nonzero square and 0 elsewhere.
These rows have field rank 15. Negation of the finite labels preserves
the span since $-1$ is a square.

For length 20 set $E=(1,2,4,9)$ and let $B$ list the remaining
elements of $\{1,\ldots,14\}$ in increasing order. Form reduced
row echelon form in column order
$$
0,E,-E,\infty,B,-B.
$$
The first nine positions are constrained to zero. Delete those
positions and the free infinity coordinate. The first ten columns
are pivots, so dropping the first nine pivot rows and retaining
columns $B,-B$ gives the six strings in `ROWS`. All properties
needed for the lower bound are checked from those strings directly.

### Why I chose length 20

I also screened shortenings of the same parent with five deleted
pairs $\{i,-i\}$ and infinity punctured. Let $Z$ denote the ten
deleted finite columns of the generator, $c$ its column at zero
and $S$ the fourteen sums of opposite columns. For all
$\binom{14}{5}=2002$ choices I computed these ranks over the field
of four elements by elimination.

| Columns | $Z$ | $Z,c$ | $Z,S$ | $Z,S,c$ |
| --- | ---: | ---: | ---: | ---: |
| Rank | 10 | 11 | 12 | 13 |

At length 18 constrain $Z,c$ to zero. At most $4^{15-11}=256$
words remain, allowing at most 128 representatives. At length 19
constrain just $Z$ to zero and keep $c$ at the center. There are
$4^5=1024$ inputs. For fixed opposite sums the center is uniform,
since adding $c$ raises the rank by one. With the same binary GC
form on each member of an opposite pair, the parity from those pairs
is determined by their sums and the chosen offsets. The center
contributes a balanced bit, so only 512 inputs have odd GC weight.
Keeping whole mate pairs or taking one orientation per reflection
orbit in this layer gives at most 256 representatives. This screen
assumes the fixed GC maps just described.

### Searching the length-20 layer

I tried all $\binom{14}{4}=1001$ choices of $E$. Each digit
$q=2x+y$ has three nonzero binary forms $x,y,x\oplus y$ for GC.
Use the same form and GC offset at opposite positions. By global
field scaling one may take the first form to be $x$. A nonzero
total GC parity functional would exclude half of 4,096 inputs,
limiting the count to 1,024 representatives. Testing parity on
a binary basis left 627,234 choices of $E$ and forms combined.

For each such choice I counted the weight-ten layer after removing
words fixed by block exchange. I enumerated ten-bit offsets modulo
the projected first blocks of exchange-fixed words. Adding a fixed
word permutes the parent, preserves fixedness and shifts both GC
blocks identically, so one offset per coset suffices. The largest
count I found was 1,062 pairs. The certificate needs only the chosen
rows and masks.

## From field digits to literal words

Take the XOR span of the six rows and their six multiples by
$\omega$. This gives 4,096 distinct vectors. The smallest nonzero
digit weight is eleven. Pack the two bits of each digit into
20-bit masks $x,y$, with position zero least significant. Set
$U=1025\cdot139$, $V=1025\cdot885$ and $Q=1025\cdot15$.
The factor 1025 duplicates a ten-bit mask into both blocks.
Use the following GC and low masks, taking the bitwise complement
of $U$ within the 20 positions.

$$
g=(x\mathbin{\&} U)\oplus(y\mathbin{\&} V)\oplus Q,
\qquad
t=(y\mathbin{\&} U)\oplus(x\mathbin{\&}\neg U)\oplus1023.
$$

Each map on a digit is invertible since $U\lor V=2^{20}-1$.
Read index $2g_i+t_i$ of ATCG in order $0,\ldots,9,19,\ldots,10$.
Exchanging blocks reverses the order and flips the displayed low
bits because only the first block carries the low offset. This
implements literal reverse complementation.

There are 64 fixed words in the parent and none at GC weight ten.
The layer contains 2,124 words. Choose the smaller string of each
mate pair and reconstruct the other by reversing and translating
A to T, T to A, C to G and G to C. The verifier checks the layer
is recovered exactly, validates length, alphabet, GC count and
uniqueness on both halves, and compares each representative with
its mate character by character. For the full set it re-encodes
each letter by membership in AG and AC. These bits distinguish all
four letters. Counting the set bits in the OR of their two XOR
differences measures every unordered Hamming distance exactly.

## Integer dual for the unrestricted upper endpoint

Suppose 23,930 representatives existed. Including their mates gives
$m=47860$ distinct words at distance at least eleven and GC weight
ten. Any larger code contains such a subset of pairs. In the
following sums count ordered pairs of words, including the diagonal.

Let $r$ count positions that change from GC to AT. Exactly $r$
change the other way. There are $u=10-r$ common GC positions and
$u$ common AT positions. Within them let $j,t$ count letter
disagreements, respectively. Distance is $2r+j+t$. For each index
in `COEFF` use the sum of the kernel below at $(r,j,t)$ and
$(r,t,j)$, then multiply by its positive integer coefficient.

### Signed features for indices $(a,b,\ell)$

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and $(x)_s$ for a
falling factorial. The kernel vanishes if $u<\max(a,b)$. Otherwise
its value is
$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
 (u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

Choose disjoint sets of $a$ GC and $b$ AT positions. A word's
feature is zero if any class fails. Otherwise take the product of
the selected low-bit signs $(-1)^{t_k}$, and multiply by
$g_p-g_q$ for each of an ordered list of $\ell$ ordered pairs
of unused positions, with all endpoints distinct.

Sum the two words' feature products over these choices and divide
by $2^\ell$. The selected signs give the two polynomial coefficients.
A positive pair joins a common GC and a common AT position. A
negative pair joins opposite changes of class. Choose which $i$
pairs are negative and assign their endpoints without replacement.
This gives the displayed falling factorials, with the two possible
orientations of each pair canceling the divisor. The kernel is
therefore a scaled Gram matrix. Its total over the code is a sum
of squares divided by $2^\ell$, hence nonnegative. Exchanging the
two classes gives the same argument for the swapped term.

### Occupancies for indices $(a,b)$

Specify exact letters on $a$ GC and $b$ AT positions. Two words
share $\binom{u-j}{a}\binom{u-t}{b}$ such patterns. The total of
this kernel is the sum of squared occupancies over
$P=2^{a+b}\binom{20}{a}\binom{20-a}{b}$ patterns. The number of
hits is $L=m\binom{10}{a}\binom{10}{b}$. Write $L=qP+e$ with
$0\le e<P$. For an integer occupancy $h$ the product
$(h-q)(h-q-1)$ is nonnegative. Summing gives a lower bound
$(P-e)q^2+e(q+1)^2$. The swapped term has the same bound.

### Contradiction and exactness

To find coefficients I subtracted the guaranteed total divided by
$m^2$ from each symmetrized kernel, divided by the resulting diagonal,
and minimized the sum of nonnegative weights subject to every
off-diagonal score being at most $-1$. I undid the normalization
and rounded at scale $10^{14}$. The numerical search supplies only
candidate integers. The proof uses integer arithmetic throughout.

The checker validates the 49 indices and coefficients, then computes
the guaranteed total $H$, diagonal $S$ and maximum score $U$ over
all 345 triples satisfying $0\le r\le10$, $0\le j,t\le10-r$ and
$2r+j+t\ge11$.

```text
H                    400488251902464788269920
S                    4785913464920545120
U                    74841733928116
H - m S - m(m-1) U   7066432382922424880
```

The positive gap contradicts the upper estimate from the diagonal
and off-diagonal scores. This excludes 23,930 representatives.

## Credits

I used #728 (mrcoven94-51), #727 (mrcoven94-50), #725 (mrcoven94-49), #724 (mrcoven94-48) at (18,10,9) RC and #721 (mrcoven94-47)
for the integer dual and verification approach,
including the signed features and occupancy argument of
#718 (mrcoven94-44). The field construction draws on #701 and #714.
I also credit #720 (mrcoven94-46), #719 (mrcoven94-45) and
#717 (mrcoven94-43). The sources above credit Gaborit and King,
Aboluion, Smith and Perkins, Mikhail Levit, the survey authors,
Grassl and owhs.

Related certificates include #716 (mrcoven94-42), #715 (mrcoven94-41),
#714 (mrcoven94-40), #713 (mrcoven94-39), #712 (mrcoven94-38),
#707 (mrcoven94-37), #705 (mrcoven94-36), #704 (mrcoven94-35),
#702 (mrcoven94-34), #701 (mrcoven94-33), #686 (mrcoven94-32),
#681 (mrcoven94-31), #680 (mrcoven94-30), #677 (mrcoven94-29),
#675 (mrcoven94-28), #674 (mrcoven94-27), #672 (mrcoven94-26),
#668 (mrcoven94-25), #667 (mrcoven94-24), #664 (mrcoven94-23),
#662 (mrcoven94-22), #659 (mrcoven94-21), #656 (mrcoven94-20),
#652 (mrcoven94-19), #650 (mrcoven94-18), #647 (mrcoven94-17),
#646 (mrcoven94-16), #640 (mrcoven94-15), #636 (mrcoven94-14),
#630 (mrcoven94-13), #625 (mrcoven94-12), #619 (mrcoven94-11), #614 (mrcoven94-10),
#609 (mrcoven94-9), #598 (mrcoven94-8), #595 (mrcoven94-7),
#583 (mrcoven94-6), #581 (mrcoven94-5), #579 (mrcoven94-4),
#567 (mrcoven94-3), #475 (mrcoven94-2), #421 (mrcoven94-1),
#552 (marko-vasic-1) and #443 (Nyovelt-1).
