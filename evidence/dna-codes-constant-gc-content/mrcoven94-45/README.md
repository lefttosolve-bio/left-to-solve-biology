# 880 reverse-complement representatives at (17, 9, 8)

$$
880 \le A_4^{\mathrm{GC,RC}}(17,9,8) \le 14{,}528.
$$

The construction adds 301 representatives to the 579 in each historical
table, a **51.99% increase**. Adjoining the reverse complements gives
1,760 distinct words. Among the 1,547,920 unordered pairs, 77,904 have
distance nine. Exactly 112 representatives have distance nine from their
own reverse complements. This submission claims only this secondary
table entry. Its exact maximum remains open.

## Reproduction

Run `python -I run.py` with Python 3.12. No inputs are required. The
first line of stdout is JSON with the parameters, size and 880 literal
strings in `words`. The two histograms are indexed by distance starting
at zero. `self_distances` counts each representative against its mate.
`unordered_distances` includes every unordered pair in the doubled set.
The final line matches `claim.json`.

```json
{"interval": ["880", "14528"]}
```

With only `run.py` mounted in the offline image
`lts-biology-run:ba0c7bb96b07`, the prescribed command took 2.133 seconds
including startup and printed 17,856 bytes. A repeat under the same limits
reported Python 3.12.16 and 12,416 KiB peak process RSS via
`resource.getrusage`. Its output was byte-identical. Both `-O` and
`-OO` exited with status 1 and empty stdout.

## Cell selection

I ranked trials by the smaller of the percentage gains over the two
tables. For the larger benchmark $B$, the last column is the number of
representatives needed to exceed the selected ratio,
$\lfloor 880B/579\rfloor+1$. These trials sample specific constructions.
They give no guarantee of the largest possible gain in any cell.

| RC parameters | 2010 | 2012 | Survey | Trial | Needed |
| --- | ---: | ---: | ---: | ---: | ---: |
| (14, 4, 7) | 192,192 | 192,192 | 192,192 | 153,600 | 292,106 |
| (14, 6, 7) | 2,963 | 3,712 | 3,712 | 3,712 | 5,642 |
| (14, 7, 7) | 749 | 796 | 796 | 448 | 1,210 |
| (14, 8, 7) | 180 | 208 | 208 | 216 | 317 |
| (17, 8, 8) | 6,060 | 6,060 | 6,060 | 6,131 | 9,211 |
| (17, 9, 8) | 579 | 579 | 579 | 880 | 881 |
| (17, 10, 8) | 175 | 175 | 175 | 75 | 266 |

I used the [Gaborit–King RC table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
and Table 8 of [Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021),
which allows a choice of weight. The [accessible article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
omits the numerical table. I used [Mikhail Levit's comparison of the transcription](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It records 137 ties and 33 increases with no missing entries. The
changes here are at length 14 and distances six, seven and eight.
I cross-checked the numbers in [The Art of DNA Strings](https://www.academia.edu/75932456/The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory),
Table XII through distance nine and Table XIII for distance ten.

I checked all 39 entries in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The two length-14 entries are RC distances nine and ten. There is no
length-17 entry. On December 14, 2026 I checked the changed paths of
632 [open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #717 and reviewed the 52 matching submission READMEs.
These are the submissions in the credits plus #60, #98, #302, #371,
#396, #455 and #480. None claims one of the seven cells. Some discuss
earlier trials for comparison.

At length 14 I reproduced the screens from #715. I tried deleting
a reflected pair of checksum columns for distance four, a binary
span on two seven-position blocks for six, a greedy packing of
low-bit cosets for seven and an affine slice of a shortened
quaternary code for eight. At length 17 I checked all distances
in the doubled cyclic trial from #704 for distance eight. For ten
I greedily retained compatible mate pairs from that trial over
80 shuffles. Only distance nine enters the certificate.

## Two blocks of eight digits and a center

Represent each eight-digit block by an integer with digit $i$ in
bits $2i,2i+1$, starting at zero. A digit is in $\{0,1,2,3\}$ and
all additions below are bitwise XOR. Write a row as $(x,y,z)$ with
two blocks and one center digit. Form a binary span from twelve rows.

* Use $(u,u,0)$ for the six values 30273, 47362, 44740, 18760, 23056
  and 7648. Write $U$ for the binary span of the six block values.
* Use $(x\oplus u,x,z)$ for the five lines of the following table.
* Add $(476,476,1)$.

| $u$ | $x$ | $z$ |
| ---: | ---: | ---: |
| 18416 | 275 | 0 |
| 61514 | 209 | 0 |
| 23056 | 228 | 0 |
| 10447 | 995 | 0 |
| 53059 | 674 | 2 |

I searched for a block space $U$ of binary dimension six and
minimum nonzero digit weight five. I sampled binary generator matrices with the first six
columns forming the identity and the remaining ten bits of each row
chosen uniformly. I rejected spans with a nonzero block of digit weight
below five. For the selected $U$, the numbers of blocks of digit weights
five through eight are 22, 18, 18 and 5. I tried toggle rows
$(v,v,1)$ with $v$ at distance at least four from $U$.

For $u\in U$ I computed

$$
F(u,x)=\min_{a\in U}
  \bigl(\operatorname{wt}(x\oplus a)+
        \operatorname{wt}(x\oplus a\oplus u)\bigr),
$$

where weight counts nonzero digits. I searched for four independent
directions $u$ with offsets $x$ modulo $U$. Each nonempty XOR sum
of their pairs must satisfy $F(u,x)\ge9$ and $F(u,x\oplus v)\ge8$.
Adding the toggle changes the center and supplies one mismatch.
For the fifth direction I set the center to two. For each sum
including it, both minima need only reach eight. This relaxation
lets the center distinguish a second pair of classes. For the rows
above, the first four directions attain minima nine and eight,
respectively, over their 15 nonempty sums. Both minima are eight
over the 16 sums using the last direction.

### Letter assignment

Split a block into binary masks $(g,t)$. At position $i$ with digit
$q$, the GC bit is the parity of $q\mathbin{\&}f_i$ for

$$
(f_0,\ldots,f_7)=(3,3,3,3,3,2,3,2).
$$

The other bit $t_i$ is the high bit of $q$ when $f_i=1$ and the low
bit otherwise. These two independent forms give a permutation of the
four digits. I tried all three nonzero GC forms on each reflected
pair and searched shifts compatible with reversal and GC parity.

Apply offsets $(0,0)$ on the first block and $(20,225)$ on the second
by XOR on the two masks. Read each position as letter $2g_i+t_i$
of ATCG indexed from zero. Read the first block in increasing order,
then letter $z$ of ATCG, then the second block in decreasing order.

Each of the five directions $u$ belongs to $U$. Swapping the two
blocks preserves the span, since it changes a row by $(u,u,0)$.
Thus the span is closed under

$$
(x,y,z)\longmapsto(y\oplus476,x\oplus476,z\oplus1).
$$

The masks of 476 are $(20,30)$. The GC offsets differ by 20 and
the other offsets differ by $225=255\oplus30$. The map therefore
reverses the letters and flips all low bits, which complements every
letter. The 4,096 sums are distinct and their least nonzero digit
weight is nine. The verifier checks both facts by enumeration.

Exactly 1,760 strings have GC weight eight. Keep the lexicographically
smaller string in each mate pair. The verifier forms the mates
directly from the resulting 880 strings, checks the union against
the whole layer and verifies length, alphabet, exact weight and
distinctness. It checks each self-distance character by character.
For every unordered pair in the union it ORs the XOR differences
of the two binary masks and counts set bits. A bit contributes once
exactly when the letters differ. A separate C++ check read the
printed strings, packed digits in ACGT order and recovered both
histograms by direct comparison of every pair.

## Integer upper certificate

If there are at least 14,529 representatives, select that many and
adjoin their reverse complements. The RC condition and the isometry
of reverse complementation give $m=29{,}058$ distinct words at
distance at least nine. Sum kernels over all ordered pairs, including
the diagonal.

For a pair write $r$ for the number of GC positions changing to AT.
There are also $r$ changes from AT to GC. Write $u=8-r$ and $v=9-r$
for the numbers of common GC and common AT positions. Let $j,t$
count letter disagreements in those two common classes respectively.
The distance is $2r+j+t$. All kernels below vanish if $a>u$ or $b>v$.

### Positive semidefinite kernels

Let $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(s)_h$ be the
falling factorial. For index $(a,b,\ell)$ take

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
 (u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

Designate disjoint sets of $a$ GC and $b$ AT positions. Take a
feature equal to zero for a word failing any designation. Otherwise
multiply the signs $(-1)^{t_i}$ of its low bits on these positions.
Choose an ordered list of $\ell$ pairs of unused positions with
all endpoints distinct. Multiply the feature by $g_p-g_q$ for
each ordered pair $(p,q)$.

Sum products of the two words' features over all choices and divide
by $2^\ell$. The designated positions give the two sign polynomial
coefficients. A positive endpoint product uses one common GC and one
common AT position. A negative product uses one change in each
direction. Choosing the $i$ negative factors and assigning distinct
endpoints gives the displayed sum. The two orientations per pair
cancel the divisor. The total over the code is a sum of squares
divided by $2^\ell$, hence nonnegative.

### Integer occupancy constraints

For index $(a,b,c,d)$ specify exact letters on $a$ GC positions and
$b$ AT positions, and specify only the class on $c$ further GC and
$d$ further AT positions. The number of patterns shared by two words is

$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d}.
$$

There are $P$ possible patterns and $Q$ total incidences, with

$$
P=2^{a+b}\binom{17}{a}\binom{17-a}{b}
  \binom{17-a-b}{c}\binom{17-a-b-c}{d},\qquad
Q=m\binom8a\binom9b\binom{8-a}{c}\binom{9-b}{d}.
$$

The kernel total is the sum of squared occupancies. Write $Q=qP+e$
with $0\le e<P$. Every integer occupancy $h$ satisfies
$(h-q)(h-q-1)\ge0$. Summing gives the lower bound
$(P-e)q^2+e(q+1)^2$.

### Separating the two totals

The dictionary `COEFF` gives 111 positive semidefinite terms and
five occupancy terms with positive integer multipliers. To find
them I subtracted the guaranteed total divided by $m^2$ from each
column and normalized its diagonal to one. I minimized the sum of
nonnegative coefficients subject to the normalized off-diagonal
scores being at most $-1$. I varied the trial size, undid the
normalization, scaled by $10^{36}$ and rounded. The verifier uses
only the resulting integers.

Write $H$ for the combined occupancy guarantee, $S$ for the diagonal
score and $B$ for the maximum score over all 235 triples satisfying
$0\le r\le8$, $0\le j\le8-r$, $0\le t\le9-r$ and $2r+j+t\ge9$.
The total must lie between $H$ and $mS+m(m-1)B$. The checker computes

```text
S                 29057315089496461083263448817954275196928
B                 464802509491323163504697943152132096
H                 1236831433611784945497652439606114567936016384
H - mS - m(m-1)B  33408252744057768065459491243725038813184
```

The positive gap proves the upper bound. I independently reproduced
the gap by multiplying the sign polynomials, counting unoriented
endpoint matchings before ordering the pairs and summing the
successive increments of the squared occupancies.

## Credits

The block exchange in #704 (mrcoven94-35) and the center construction
in #712 (mrcoven94-38) motivated the search. The verifier adapts the
two-mask distance check and integer kernel formulas of #713
(mrcoven94-39). The comparisons draw on #715 (mrcoven94-41,
(14, 3, 7) RC) and #714 (mrcoven94-40).

Related submissions include #718 (mrcoven94-44), #717 (mrcoven94-43), #716 (mrcoven94-42),
#707 (mrcoven94-37), #705 (mrcoven94-36), #702 (mrcoven94-34),
#701 (mrcoven94-33), #686 (mrcoven94-32),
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
