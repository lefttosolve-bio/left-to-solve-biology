# Ordinary GC(18,5,9) with 6,223,360 words

$$
6{,}223{,}360 \le A_4^{\mathrm{GC}}(18,5,9) \le 23{,}483{,}224.
$$

Each word contains nine C or G letters and nine A or T letters. The
minimum Hamming distance is five. This is one ordinary GC entry, with
no reverse-complement (RC) condition. The exact maximum remains open.

The list has 128 words for every possible GC mask. No single word can
be added. The size is also best among all three-coordinate shortenings
of the specified length-21 parent with arbitrary coordinatewise letter
permutations and selection at weight nine. The upper endpoint applies
to every ordinary code, including nonlinear codes.

## Comparison and scope

The [Gaborit-King (2010) first table](https://rambutan.umassmed.edu/king/dnacodes.html)
lists 5,601,024 with superscript c for the
[Gaborit and King linear construction](https://doi.org/10.1016/j.tcs.2004.11.004).
The difference is 622,336 words, exactly one ninth of that entry.
[Smith, Aboluion, Montemanni and Perkins, SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005)
also studied symbol mappings, cosets and shortening. The table marks
their entries with x.

An RC code doubles to an ordinary code by adjoining its reverse
complements. The cross distances, including the self comparisons,
ensure disjointness and separation. [Aboluion-Smith-Perkins (2012),
Table 8](https://doi.org/10.1016/j.disc.2011.11.021) reports 699,624
via [Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
That gives 1,399,248 after doubling, allowing their choice of weight.
At weight nine [#646](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/646)
gives 4,292,096 after doubling. All 39 records in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
have lengths 7 through 16. I checked the size, uniqueness, alphabet,
length and GC count of their 36,696 words.

I checked changed paths for all 777 PRs through #785 and read the
submission summaries for all 104 matches (102 open and two closed).
**Zero other PRs claim this ordinary cell.** The lower bound itself
has precedents. [#783](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/783)
reported this size and these two masks as a trial while claiming
ordinary (18,8,9). In [#619](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/619),
the 6,223,360 length-19 representatives with middle A also give this
size by deleting that common letter. The present certificate supplies
the full list, distance counts, covering and family proofs, and an
integer exclusion at the odd size 23,483,225.

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The program
uses only the standard library, with no input files or network.
The last line is byte-identical to `claim.json`.

```json
{"interval": ["6223360", "23483224"]}
```

The first JSON line contains the parameters, list, unordered distance
histogram, coverage count, family maximum and upper certificate.
Each of the 18 columns contains four literal blocks of 128 letters
and 48,620 one-byte block indices. Both streams use zlib then base64.
This decoder needs only stdout.

```python
import base64, json, zlib

def raw(s):
    return zlib.decompress(base64.b64decode(s, validate=True))

with open("result.txt") as f:
    record, claim = map(json.loads, f)
cols = []
for blocks, indices in record["words"]:
    b, i = raw(blocks), raw(indices)
    assert len(b) == 512 and len(i) == 48620 and max(i) < 4
    cols.append(([b[k:k+128] for k in range(0, 512, 128)], i))
assert len(cols) == 18
for k in range(48620):
    group = [blocks[idx[k]] for blocks, idx in cols]
    for word in zip(*group, strict=True):
        print(bytes(word).decode("ascii"))
```

Two offline one-CPU Docker runs in `lts-biology-run:ba0c7bb96b07`
took 4.432 and 7.295 seconds including startup. The only bind mount
was `run.py` read-only at `/work/run.py`. Two instrumented repeats
on Python 3.12.16 took 4.271 and 5.701 seconds with peak process
RSS of 18,960 and 19,092 KiB. All four outputs matched exactly at
17,930 bytes. Both `-O` and `-OO` exited 1 with empty stdout.

## Construction and pair counts

Use [Grassl's quaternary length-18 construction](https://www.codetables.de/BKLC/BKLC.php?q=4&n=18&k=12).
Write $0,1,u,u+1$ as $0,1,2,3$ with $u^2=u+1$. The generator
polynomial has coefficients $(3,1,3,0,1,3,1)$ in ascending order.
Its first 15 shifts span the length-21 parent. Setting the last
three coordinates to zero leaves the first 12 shifts because the
polynomial is monic. Delete the three zeros.

Split each shift into low and high binary planes $(x,y)$, bit zero
first. Include its multiple by $u$, namely $(y,x\oplus y)$.
For $P=32471$, $Q=241144$ and $F=2^{18}-1$, set

$$
g=(x\mathbin{\&}P)\oplus(y\mathbin{\&}Q),\qquad
t=(y\mathbin{\&}P)\lor(x\mathbin{\&}(F\oplus P)).
$$

These maps permute each alphabet since $P\lor Q=F$. If $P_i=1$
then $t_i=y_i$ and $g_i$ determines $x_i$ given $y_i$.
Otherwise the outputs are $y_i,x_i$. Read $2g_i+t_i$ as a
zero-based index in ATCG.

Binary elimination verifies rank 24. The class projection has
basis $e_j+e_0$ for $1\le j\le17$, so it consists of all even masks.
The low masks above zero form a seven-dimensional kernel $S$.
Let $L(i)$ be the low mask from the reduced basis with the 17 free
class bits given by $i$ and zero kernel coefficients. Flip class
bit zero in every word, an isometry. For every weight-nine mask $g$
the selected words are exactly

$$
(g,L(\lfloor g/2\rfloor)\oplus s),\qquad s\in S.
$$

The translation changes only the parity bit, so the free bits stay
unchanged. The verifier reads the compressed columns back, checks
every block and index against this formula and checks each literal
word. Distinct masks separate groups and the 128 words within each
group are distinct. This gives $128\binom{18}{9}=6{,}223{,}360$.

Translation cancels in differences. For every even $h$ and every
$x=L(\lfloor h/2\rfloor)\oplus s$, the distance is $|h\lor x|$.
Writing $r=|h|$, the number of ordered pairs at that difference is

$$
128\binom r{r/2}\binom{18-r}{9-r/2}.
$$

Exactly half the flipped positions must start in GC. Every starting
lift determines one ending lift by XOR. All $2^{24}$ differences
are enumerated, including zero. The counts sum to the square of the
list size. Removing the diagonal and halving gives 19,365,101,733,120
unordered pairs, with 916,591,104 at distance five and none closer.

An independent audit inverted the letter maps and used polynomial
division to check membership in the translated code for every decoded
word. A Walsh transform of the mask indicator, squaring and inverting,
counted mask pairs by XOR. Grouping low masks by polynomial remainder
then reproduced every entry of `unordered_distances`.

## Why no word can be added

For a candidate with mask $g$, subtract its prescribed lift from
its low mask and reduce modulo $S$. The seven positions selected
by `0x3f400` distinguish all kernel elements, so zeroing these
positions gives 2,048 unique representatives $z$. All but 371 are
within four changes of a word over the same mask.

For each remaining $z$, join positions $i,j$ when $h=e_i+e_j$
satisfies

$$
|h\lor(z\oplus L(\lfloor h/2\rfloor)\oplus s)|<5
\quad\text{for some }s\in S.
$$

If $g_i\ne g_j$, then $g\oplus h$ still has weight nine and
linearity gives a neighbor at that distance. Avoiding all such
neighbors forces $g$ constant on every connected component.
In every case a component exceeds nine positions, impossible for
either bit. Independently, for each of the 48,620 masks I took the
union of error syndromes of weight at most four with zero or two
class changes preserving the weight. Each union contained all 2,048
possible syndromes. This covers all 12,745,441,280 candidate words.
Exchanges of several words remain possible in principle.

## Maximum for this shortening family

The six-symbol remainder modulo the generator gives 12 binary
checks on length 21. The constant through fifth powers give the
identity over the quaternary field, so these checks are independent.
Their common kernel consists exactly of the polynomial multiples.
The function `family` computes successive remainder columns by the
generator recurrence and enumerates all 4,096 binary checks.

A support includes a position if either coefficient bit is nonzero.
The minimum nonzero support size is 12. After deleting any three
positions the restricted checks therefore still have rank 12 and
minimum support at least nine. They define precisely the shortened
code, by inserting zeros in the deleted positions. Its binary
dimension is 24. The verifier finds 7,623 pairs of a check and
an 18-position subset contained in its support, counting each
support of size $b$ with multiplicity $\binom b{18}$. The displayed
$P,Q$ are one such restricted check.

Under any independent letter permutations, a GC bit is a nonzero
binary linear form on the two symbol bits plus a constant. These
six possibilities exhaust the balanced Boolean functions on two
bits. Let $H$ be the linear image on the 18 class bits, $s$ the
offset and $U=H^\perp$. Every nonzero element of $U$ pulls back
to a restricted check with identical support.

Two nonempty complementary supports would both have size nine.
Each original support would then have size 12 and contain all three
deleted positions. Their union would cover all 21 positions.
The verifier checks that no two of the 63 size-12 supports do so.
A separate enumeration built dual words by orthogonality to the
15 shifts and checked the absence of complementary supports for
each of the 1,330 deletions.

If $U$ contains the all-ones vector, this rules out every other
nonzero check. Thus $H$ is the even subspace and at most 128
lifts occur per mask. Otherwise $U$ has dimension at most three.
The binary Griesmer bound for dimension four needs at least
$9+5+3+2=19$ positions. Indeed removing the support of a minimum
word of weight $d$ drops dimension by one and leaves distance at
least $\lceil d/2\rceil$ by comparing the two lifts of each
nonzero residual word.

The indicator of $s+H$ is the average of its signed characters
over $U$. Each mask in the image has $2^{24-18}|U|$ lifts, so the
weight-nine count is

$$
64\sum_{v\in U}(-1)^{s\cdot v}
[z^9](1-z)^{|v|}(1+z)^{18-|v|}.
$$

The zero term contributes $64\cdot48620$. At weights 9 through
17 the coefficient has absolute value at most 2,860. Hence this
second case gives at most $64(48620+7\cdot2860)=4{,}392{,}960$.
The first case attains the family maximum in the construction above.

## Upper bound for arbitrary codes

Keep any $m=23{,}483{,}225$ words of a hypothetical code at least
that large. For an ordered pair let $r$ count changes from GC to AT.
There are also $r$ changes from AT to GC. Each common class has
size $u=9-r$. Let $j,t$ count letter mismatches within common GC
and common AT respectively. Distance is $2r+j+t$.

### Nonnegative totals

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and $(v)_i$ for a falling
factorial. The term for $(a,b,\ell)$ is zero if $\max(a,b)>u$,
and otherwise equals

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

To see why its sum over all ordered pairs is nonnegative, choose
disjoint sets of $a$ GC and $b$ AT positions. A word failing a class
test has feature zero. Otherwise multiply its low-bit signs
$(-1)^{t_i}$ there and multiply by $g_p-g_q$ on each of an ordered
list of $\ell$ disjoint ordered pairs of unused positions.

Sum the products of matching features of two words. The selected
sets give the two $K$ factors. Each pair of endpoints contributes
$+1$ between common GC and common AT, $-1$ between opposite changes,
and zero otherwise. Choose the $i$ negative slots and assign distinct
endpoints. Dividing out the $2^\ell$ possible orientations gives
the formula. Its matrix is a scaled Gram matrix, so the total is
a sum of squares with a positive scale factor.

### Integer occupancy totals

A bin fixes letters at $a$ GC and $b$ AT positions, plus classes
at $p$ more GC and $q$ more AT positions, all disjoint. The number
of common bins is

$$
\binom{u-j}a\binom{u-t}b\binom{u-a}p\binom{u-b}q
$$

with impossible choices giving zero. The number $B$ of bins and
total number $H$ of hits satisfy

$$
B=2^{a+b}\binom{18}a\binom{18-a}b\binom{18-a-b}p\binom{18-a-b-p}q,
\qquad H=m\binom9a\binom9b\binom{9-a}p\binom{9-b}q.
$$

The ordered-pair total, including the diagonal, is the sum of
squared bin occupancies. Write $H=kB+e$ with $0\le e<B$.
Summing $(z-k)(z-k-1)\ge0$ over integer occupancies $z$ gives
a lower bound of $(B-e)k^2+e(k+1)^2$.

### Exact contradiction

The checker follows #783. I divided the multipliers of #646 by
$10^9$, rounded to the nearest integer with halves upward and
verified the resulting integers anew. The earlier RC proof tested
the doubled size 23,483,226. Here the calculation tests one fewer
word directly. No rounding assumption enters the proof.

In `DUAL` each row $(a,b)$ starts at $\ell=0$. There are 184
positive Gram coefficients and five `CELLS` coefficients indexed
by $(a,b,p,q)$. Each multiplies both the displayed term and its
version with $j,t$ exchanged. Swapping classes preserves the space
and the occupancy floor since each class has size nine.

Let $D$ be the diagonal score, $T$ the maximum score over the 363
triples with $0\le r\le9$, $0\le j,t\le9-r$ and $2r+j+t\ge5$, and
$L$ the sum of weighted occupancy floors in both orientations.
The total score is at least $L$ and at most $C=mD+m(m-1)T$.

```text
D       61846310929844740164699520
T       444261059028992892
L       1697343854856953166652352730243336
C       1697343852891456905244672108672800
L - C   1965496261407680621570536
```

The positive gap excludes $m$ and every larger size. An independent
integer calculation multiplied the sign polynomials, recursed on the
first pair of endpoints and used $(2k+1)H-k(k+1)B$ for the floor.
It reproduced all five totals, with maxima at $(0,7,8)$ and $(0,8,7)$.

## Credits

The construction and comparison build on #783 and #619, the dual
on #646, and the verification methods on #598, #672, #777 and #783.
I also credit #60, #98, #148, #181, #302, #371, #396, #455, #480
and the following prior submissions to the same problem.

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
#567 (mrcoven94-3), #552 (marko-vasic-1), #475 (mrcoven94-2),
#443 (Nyovelt-1), #421 (mrcoven94-1).
