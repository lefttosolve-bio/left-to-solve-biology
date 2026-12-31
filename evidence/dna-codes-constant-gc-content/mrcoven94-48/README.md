# 737 reverse-complement representatives at (18, 10, 9)

$$
737 \le A_4^{\mathrm{GC,RC}}(18,10,9) \le 9910.
$$

The lower bound adds 330 representatives to 407 in each historical
table, an increase of **81.08%**. The 737 representatives and their
reverse complements give 1,474 distinct words. Of the 1,085,601
unordered pairs, 118,512 attain distance ten. Exactly 250 of those
pairs are reverse complements.

This submission claims one secondary table entry. The verifier also
shows that no further reverse-complement pair can be added to this
particular set. The exact maximum remains open.

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The program
needs no other files. The first line contains the parameters, the
sorted list of literal representatives and two histograms indexed by
distance starting at zero. The last line matches `claim.json`.

```python
import json

with open("result.txt") as stream:
    record = json.loads(stream.readline())
    claim = json.loads(stream.readline())
assert record["table"] == "GC,RC"
assert len(record["words"]) == record["size"] == 737
assert sum(record["self_distances"]) == 737
assert sum(record["unordered_distances"]) == 1085601
assert claim == {"interval": ["737", "9910"]}
```

With only `run.py` mounted, the one-CPU offline Docker command using
`lts-biology-run:ba0c7bb96b07` took 13.242 seconds including startup
and printed 15,740 bytes. A repeat under the same limits using
Python 3.12.16 and `resource.getrusage` took 11.028 seconds, measured
12,800 KiB peak process RSS and produced identical bytes. Both `-O`
and `-OO` exited 1 with empty stdout.

An independent C++ check read the printed strings, verified the
alphabet, length, weight and distinctness, reconstructed the mates
and compared all pairs character by character. Both histograms agreed.
I separately evaluated the dual using polynomial multiplication and
a recurrence on the first pair of positions. It gave the same integer gap.

## Comparison and scope

I ranked the six cells by the smaller percentage gain over the
2010 and 2012 tables, requiring an improvement over the survey too.
The last column is the first integer beating the selected ratio,
$\lfloor 737 B/407\rfloor+1$, where $B$ is the larger historical
entry. The family screens below explain the comparison. They do
not establish the largest gain possible across arbitrary codes.

| RC cell | 2010 | 2012 | Survey | Needed |
| --- | ---: | ---: | ---: | ---: |
| (20, 6, 10) | 11,806,240 | 11,806,240 | 11,806,240 | 21,378,868 |
| (20, 8, 10) | 184,756 | 184,756 | 368,504 | 334,559 |
| (20, 11, 10) | 766 | 766 | 766 | 1,388 |
| (18, 10, 9) | 407 | 407 | 407 | 738 |
| (18, 11, 9) | 133 | 133 | 133 | 241 |
| (19, 11, 9) | 285 | 285 | 285 | 517 |

I used the second [Gaborit–King table of June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
For [Aboluion, Smith and Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
the [accessible article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
identifies the maximum over GC weights but omits the numerical rows.
I used [Mikhail Levit's comparison of the transcription with King](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It records 137 ties and 33 increases without omissions. All six
cells here are ties. I checked [The Art of DNA Strings](https://www.researchgate.net/publication/304759600_The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory),
Table XII for distances six and eight and Table XIII for ten and
eleven. The survey raises the distance-eight threshold to 368,505
for a strict improvement.

All 39 records in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
have lengths seven through sixteen. On December 14, 2026 I checked
changed paths across 637 [open pull requests](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #722 and inspected the claims of all 56 matching submissions.
These were the 49 credited below and #60, #98, #302, #371, #396,
#455 and #480. None claims one of these six RC cells. In particular
#595 treats ordinary GC at (18, 10, 9). The trials in #681 and #714
are comparisons in submissions for other cells.

### Screening the starting construction

The starting family fixes one GC letter per pair of coordinates,
with an AT center at odd length. There are at most $2^{\lfloor n/2\rfloor}$
GC masks. Within a mask the low bits form a binary code.

At length 20 and distances six and eight, puncture one low bit.
The radius-two or radius-three balls around the resulting binary
words of length 19 are disjoint. Dividing $2^{19}$ by the respective
volumes 191 and 1,160 gives at most 2,744 or 451 words per mask.
After doubling is accounted for this bounds the starting family by
1,404,928 or 230,912 representatives. The larger trials in #681
also fall short of the thresholds here. Even a literal list of
184,757 length-20 strings exceeds the stdout budget.

For distance eleven I screened the version used below with two
complementary low masks per active GC mask. The resulting caps at
lengths 20 and 19 are 1,024 and 512 representatives. At length 18,
two active masks cannot differ on just one pair. Outside that pair
one of the two low choices would differ in at most eight positions.
Thus the active masks are an independent set in the nine-dimensional
cube. Suppose reversal permutes the nine pairs, as below. It must
flip the orientations of an odd number of pairs, since each fixed
pair flips and exchanged pairs contribute an even number. Consequently
the even and odd parts each contain the same number $s$ of active masks.

The cube's even-to-odd adjacency matrix has constant row and column
sum nine. Off the constant vectors its operator norm is seven.
Indeed the full cube has character eigenvectors indexed by subsets
$S$ with eigenvalue $9-2|S|$, and the empty and full subsets give
the two vectors constant on each part. Center the two indicator
vectors by subtracting $s/256$. The absence of edges gives
$9s^2/256\le 7s(1-s/256)$ by Cauchy's inequality. Thus $2s\le224$
representatives. These screens concern the starting family only.
For the chosen distance ten I could use every mask, then add words
outside the family.

## Construction

Index bit positions from zero. A raw word consists of an 18-bit
GC mask $g$ and an 18-bit low mask $t$. Split both into two blocks
of nine. Let $p=(0\ 1)(2\ 3)(4\ 5)(6\ 7)$ fix 8. Let $J$ exchange
the blocks and apply $p$ within each. Set $F=2^{18}-1$.

To display the word, flip low bit 8 and use the alphabet ATCG with
index twice the high bit plus the resulting low bit. Read the first
block in order, then the second in the order $p(8),p(7),\ldots,p(0)$.
Reversal therefore acts by $J$. Complement flips the displayed low
bits. On raw masks the mate is
$$
(g,t)\longmapsto (Jg,Jt\mathbin{\oplus}130815),
\qquad 130815=F\mathbin{\oplus}2^8\mathbin{\oplus}2^{17}.
$$

Let $H(x)$ XOR the entries of the following list whose indices
are set in the nine-bit input $x$.

```text
207300 233832 107938 172769 171650 33679 158979 132921 13863
```

The starting set consists of the 1,024 raw words
$$
(513x\mathbin{\oplus}511, H(x)\mathbin{\oplus}e),
\qquad 0\le x<512,\quad e\in\{0,F\}.
$$
The two blocks of the GC mask are complements. The row check gives
$JH(x)=H(p(x))$ and $H(511)=130815$. Taking a mate replaces $x$
by $511\mathbin{\oplus}p(x)$.

I searched for these rows by simulated annealing, maintaining the
row symmetry. For input difference $x$ of weight $k$ the GC bits
already differ at $2k$ positions. On the other positions the weight
of $H(x)$ must be between $10-2k$ and eight, accounting for both
low choices. I penalized distances outside this range for $1\le k\le4$.
Once the penalty reached zero, I enumerated the compatible shifts
below. Each remaining mate pair became a vertex, with conflicts for
distances under ten. Starting with the weight-nine layer of shift
$(255,44145)$, I used tabu search to insert vertices and evict their
conflicts, periodically rebuilding the candidate pool around the
best set. The 225 additional pairs are recorded by one raw word
each in `EXTRA`. No search decisions or random seeds enter verification.

### Direct checks and maximality

The verifier constructs the literal strings and forms every mate
again using character translation and reversal. It checks length,
alphabet, GC count and uniqueness on both halves. It measures all
self distances directly. For all unordered pairs it encodes the
letters by membership in AG and AC, two bits distinguishing all four
letters. The population count of the OR of the two XORs gives the
Hamming distance.

Every raw word has a unique description
$$
(513i\mathbin{\oplus}511\mathbin{\oplus}a,\quad
 H(i)\mathbin{\oplus}y\mathbin{\oplus}e)
$$
with $i,a$ nine-bit masks, $0\le y<2^{17}$ and $e\in\{0,F\}$.
The upper GC block determines $i$, then the lower determines $a$,
then the highest low bit after removing $H(i)$ determines $e$.
Weight nine requires even $|a|$.

For each $a$, compare with all starting words using the input
difference $x$. The GC difference mask is $513x\oplus a$ of
weight $k$. Let $b$ be the weight of $y\oplus H(x)$ restricted to
the common positions. The two distances are $k+b$ and $18-b$.
For $k<10$ keep exactly $10-k\le b\le8$. This test is independent
of $i,e$. Function `compatible_shifts` tests all $2^{17}$ values
of $y$ in parallel using bit planes. Each column adds a mismatch
by XOR and propagates a carry by AND. The five digits suffice for
18 positions. When at most 96 values remain, the function finishes
the same tests individually.

Exactly 1,266 shifts survive. Expanding them and filtering by weight,
mate order and self distance gives 165,932 candidate pairs. Each
has a word too close to a member of the 450 added words. This
excludes any further addition with the existing code held fixed.

## Unrestricted integer upper bound

Suppose 9,911 representatives exist. Adjoin their mates to obtain
$m=19,822$ distinct words of weight nine and distance at least ten.
Larger codes contain such a subset of pairs. Sum all kernels below
over ordered pairs including the diagonal.

Let $r$ count GC to AT changes, equal to the number of AT to GC
changes. Write $u=9-r$. Of the $u$ common GC and $u$ common AT
positions let $j,t$ count low disagreements respectively. The
distance is $2r+j+t$. The coefficient dictionary in `run.py`
uses three types of indices. Three- and four-entry terms are
added twice, once at $(r,j,t)$ and once at $(r,t,j)$, exchanging
the two classes.

### Signed features

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and $(x)_i$ for a
falling factorial. A triple $(a,b,\ell)$ contributes zero if
$u<\max(a,b)$ and otherwise contributes
$$
K_a(u,j)K_b(u,t)\sum_{i=0}^\ell(-1)^i\binom\ell i
 (u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

Select disjoint sets of $a$ GC and $b$ AT positions. The feature
vanishes if any selected class is wrong. Otherwise take the product
of the selected low-bit signs. Multiply by $g_p-g_q$ for each of
an ordered list of $\ell$ ordered pairs of remaining positions,
using distinct endpoints. Sum the products of the two words'
features over the choices and divide by $2^\ell$. The low signs
give the two coefficients. Each positive pair connects a common
GC to a common AT. A negative pair connects opposite class changes.
Choosing the negative pairs and assigning distinct endpoints gives
the factorials, with the two orientations canceling the divisor.
This proves the formula and nonnegativity of its total as a scaled
sum of squares.

### Integer occupancies

The four-entry terms here have the form $(a,b,0,0)$. Specify exact
letters on $a$ GC and $b$ AT positions. The shared pattern count
is $\binom{u-j}{a}\binom{u-t}{b}$. The total is a sum of squares
of occupancies over
$P=2^{a+b}\binom{18}{a}\binom{18-a}{b}$ patterns. Their hits total
$Q=m\binom9a\binom9b$. Write $Q=qP+e$. Since each integer count
$h$ satisfies $(h-q)(h-q-1)\ge0$, the total is at least
$(P-e)q^2+e(q+1)^2$. The exchanged term has the same bound.

### Quaternary characters and parity

A singleton $(a,)$ contributes
$L_a(d)=[z^a](1+3z)^{18-d}(1-z)^d$.
On $a$ selected coordinates choose a nonzero binary linear form
on the two letter bits at each and multiply their signs. At a
coordinate the three sign products sum to three on equal letters
and minus one on unequal letters. Expanding squares thus identifies
the total of $L_a$ with the sum of squared character sums.

For the $h=\binom{18}a$ characters using only the GC bit, the
character sums add to $m K_a(18,9)$. Their squared sums total at
least $\lceil (m K_a(18,9))^2/h\rceil$. For all characters the
product of signs over the words is the character of their XOR.
If that XOR has $v$ nonzero coordinates, the number with positive
product is $(3^a h+L_a(v))/2$. Each has an even number of negative
signs, so its sum is two modulo four and its square is at least
four. Minimize the count over $0\le v\le18$ and subtract up to $h$
to avoid counting any GC-only character twice.

### Contradiction

I found the coefficients by numerical linear programming, centering
each kernel by its guaranteed average and normalizing its diagonal.
I minimized the sum of nonnegative weights with off-diagonal values
at most minus one, then undid the normalization and rounded at scale
$10^{14}$. The checker uses only integer coefficients and checks
every index and sign. For the 33 terms it computes the weighted
lower bound $H$, the diagonal $S$ and the largest score $U$ over
all 260 triples with $0\le r\le9$, $0\le j,t\le9-r$ and
$2r+j+t\ge10$.

```text
H                   109127945073879537044874
S                   1982370096466489332
U                   177741883275468
H - m S - m(m-1) U  65546235504064554
```

The lower bound exceeds the possible total, proving the stated
upper endpoint.

## Credits

The verifier adapts the signed features and occupancy calculations
of #718 (mrcoven94-44, (13,5,6) RC), the parity idea of #595 and
the verification approach of #701. I also consulted #717 (mrcoven94-43),
#719 (mrcoven94-45), #720 (mrcoven94-46) and
#721 (mrcoven94-47). The historical comparisons credit Gaborit and
King, Aboluion, Smith and Perkins, Mikhail Levit, the survey authors
and owhs above.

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
