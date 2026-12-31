# 27,456 reverse-complement representatives at (14, 5, 7)

$$
27{,}456 \le A_4^{\mathrm{GC,RC}}(14,5,7) \le 80{,}976.
$$

The lower bound adds 15,578 representatives to the 11,878 in both
historical tables, a **131.15% increase**. The doubled set has
54,912 words. Exactly 4,312,704 unordered pairs attain distance
five. The least distance from a word to its own reverse complement
is six, attained by 2,208 representatives.

This submission concerns one secondary table entry. It leaves the
exact maximum open. The doubled set is maximal under inclusion.
Every other length-14 word of GC weight seven has at least nine
neighbors at distances one through four in this set.

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The first JSON
line contains the table, parameters, size and sorted list of literal
strings in `words`. Both histograms start at distance zero.
`self_distances` counts representatives against their own mates.
`unordered_distances` counts all unordered pairs in the doubled set.
The last line matches `claim.json`.

```python
import json

with open("result.txt") as f:
    record = json.loads(f.readline())
    claim = json.loads(f.readline())
words = record["words"]
assert len(words) == record["size"] == 27456
assert claim == {"interval": ["27456", "80976"]}
```

The prescribed offline Docker command with only `run.py` mounted
in `lts-biology-run:ba0c7bb96b07` took 5.842 seconds including
startup and emitted 467,065 bytes. A repeat under the same limits
with Python 3.12.16 produced identical bytes and measured 25,716 KiB
peak process RSS using `resource.getrusage`. Both `-O` and `-OO`
exited 1 with empty stdout.

A separate C++ checker read the emitted strings, encoded ACGT in
that order, constructed the mates and compared all 1,507,636,416
unordered pairs directly. Both histograms matched. I also recomputed
the upper certificate independently by multiplying sign polynomials
and counting unordered endpoint matchings before ordering the pairs.
This gave the same integer gap.

## Choice of cell

I compared the percentage gain over the larger historical entry
$B$ for each distance. The last column gives the smallest size
that would beat the selected ratio, $\lfloor 27456 B/11878\rfloor+1$.

| Distance | 2010 | 2012 | Screening result | Needed |
| ---: | ---: | ---: | --- | ---: |
| 3 | 430,080 | 768,768 | LP screen 1,547,820 | 1,777,008 |
| 4 | 192,192 | 192,192 | LP screen 431,751 | 444,252 |
| 5 | 11,878 | 11,878 | Verified construction 27,456 | 27,457 |
| 6 | 2,963 | 3,712 | Two-block trial 3,712 | 8,581 |
| 7 | 749 | 796 | Linear family at most 1,331 | 1,840 |
| 8 | 180 | 208 | Linear family at most 475 | 481 |

I used the [second Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
For [Aboluion, Smith and Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021),
which allows a choice of weight, I used
[Mikhail Levit's comparison of the 170 entries](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It records changes at distances three, six, seven and eight in this
range. I checked all six values against [The Art of DNA Strings, Table XII](https://www.researchgate.net/publication/304759600_The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory).

I checked all 39 entries in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The only length-14 records are GCRC_n14_d9 with 52 representatives
and GCRC_n14_d10 with 26. On December 14, 2026 I checked the changed
paths of 623 [open pull requests](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
and reviewed all 46 matching submissions. These were the 39 in
the credits below plus #60, #98, #302, #371, #396, #455 and #480.
None claimed any of the six entries. The earlier length-14 result
in #567 concerns distance eleven.

The screens used the same LP method below for distances three
and four. Only distance five has a certificate in this submission.
At distance six I tried rotation-invariant binary spaces on two
seven-position blocks with the blocks exchanged by reversal.
Even retaining all $2^{14}$ words of a 14-dimensional space would
give only 8,192 representatives.

For the last two screens I shortened the matrices from Grassl's
[dimension-six](https://www.codetables.de/BKLC/BKLC.php?q=4&n=14&k=6)
and [dimension-five](https://www.codetables.de/BKLC/BKLC.php?q=4&n=14&k=5)
constructions as specified there. I enumerated their duals, obtaining
minimum weights five and four respectively. Thus any four columns
in the first family and any three in the second are independent.
A dependence would give a dual word of smaller weight.

For a uniformly chosen word let $Z$ be the sum of 14 signs, one per
position, positive for GC and negative for AT. Any labeling with two
letters per class gives unbiased signs and preserves the indicated
independence. In both cases $E[Z^2]=14$. At distance seven,
$E[Z^4]=14+6\binom{14}2=560$, so Cauchy–Schwarz gives
$P(Z\ne0)\ge196/560$. At distance eight, $Z^2\le196$ gives
$P(Z\ne0)\ge1/14$. Multiplying the remaining fractions by
$4^6/2$ and $4^5/2$ and rounding down gives the displayed screens
for doubled sets contained in these families. Other constructions
could change the ranking.

## Construction

Index bits from zero, starting at the left of the string. Encode
a word by two masks $(g,t)$, taking letter $2g_i+t_i$ of ATCG
indexed from zero. Complement flips the low bit. For labels $A_i$
write $A(g)$ for the XOR of the labels selected by $g$, and likewise
for $B(t)$. Use the two arrays in `run.py`. The entire doubled set is

$$
S=\{(g,t): |g|=7,\quad A(g)\oplus B(t)=44\}.
$$

I adapted the label search from #647 and #702. The key change was
to fit the checks into eleven bits. I chose seven binary planes
in five bits, requiring their sets of three nonzero vectors to be
disjoint. For each plane I assigned a nonzero linear functional
to bit five, which records GC parity. I varied the upper five
bits of the two basis labels. In each mirror position I used the
image under the linear involution

$$
T(s)=s\oplus ((s\mathbin{\&}31)\ll6).
$$

I tracked sums using at most four distinct positions, with one of
$A_i,B_i,A_i\oplus B_i$ at each. I changed labels involved in zero
sums and temporarily penalized changing the same label again. In
the resulting planes the unique nonzero vector with bit five clear
is $B_i$. Either of the others can serve as $A_i$ with the reflected
choice determined by $T$. Reproduction needs only the final labels.

Each $A_i$ has bit five set. The checker enumerates all $2^{14}$
low masks. The image of $B$ consists of all 1,024 eleven-bit values
with bit five clear, each attained 16 times. Thus every weight-seven
mask $g$ admits 16 low masks. This gives $16\binom{14}7=54912$ words.

Let $R$ reverse the bits and $F=2^{14}-1$. The mate of $(g,t)$ is
$(Rg,Rt\oplus F)$. The checksum of the mate is
$T(44)\oplus B(F)=44$ since $B(F)=768$. A fixed point would have
an even GC count because reflected positions would agree in class.
Taking the lexicographically smaller string of every pair therefore
gives 27,456 representatives.

### All pair distances

The checker constructs each string, forms its literal reverse
complement and verifies that the representatives and mates together
recover the entire layer without duplication. It checks length,
alphabet, GC count and the recovered masks for every word, and
computes every self-distance character by character.

The two XOR differences $(u,v)$ of any pair satisfy $A(u)=B(v)$.
Their Hamming distance is $|u\lor v|$, since a position differs
exactly when at least one bit differs. The checker enumerates every
one of the $2^{17}$ solutions, finding no nonzero difference of
weight below five.

For a fixed difference with $|u|=2r$, a starting GC mask must select
$r$ positions inside $u$ and $7-r$ outside. This is necessary and
sufficient for both masks to have weight seven. Each choice allows
16 starting low masks, with the other word determined by XOR.
The histogram therefore adds
$16\binom{2r}{r}\binom{14-2r}{7-r}$ ordered pairs per difference.
The checker verifies the diagonal, the total $54912^2$, and the
unordered counts after removing the diagonal and halving.

### Maximality under inclusion

For an external word with masks $(g,t)$ put
$s=A(g)\oplus B(t)\oplus44$. This is one of 1,023 nonzero values
in the image of $B$. A neighbor in $S$ at distance below five
corresponds bijectively to a difference $(u,v)$ with

$$
0<|u\lor v|<5,\qquad A(u)\oplus B(v)=s,\qquad |g\oplus u|=7.
$$

The checker groups differences by $s$, retaining one copy of $u$
for each admissible $v$. For each $u$ it packs the last test for
all 3,432 masks into an integer with one byte per mask. No sum has
more than 56 terms, so no byte carries into another. The smallest
byte across all the sums is nine. These 3,432 by 1,023 cases cover
all 56,174,976 external words, since each case represents 16 low masks.

## Exact upper certificate

If 80,977 representatives exist, adjoin their mates to obtain
$m=161954$ distinct words. A larger code would also allow this
selection. All following sums use ordered pairs including the
diagonal. For a pair let $r$ count changes from GC to AT. The reverse
direction has the same count. There are $u=7-r$ positions common
to each class. Let $j,t$ count disagreements within the common GC
and common AT positions respectively. Distance is $2r+j+t$.

### Positive semidefinite kernels

Let $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and $(x)_h$ be a falling
factorial. The three-index kernel is zero when $a>u$ or $b>u$.
Otherwise it is

$$
K_a(u,j) K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

Choose disjoint sets of $a$ GC and $b$ AT positions. The feature of
a word is zero if any designated class is wrong. Otherwise multiply
the low-bit signs $(-1)^{t_i}$ on the selected positions. Also choose
a list of $\ell$ ordered pairs of remaining positions with all endpoints
distinct. Multiply by $g_p-g_q$ for each pair $(p,q)$.

Sum products of two words' features over these choices and divide
by $2^\ell$. The signs give the two polynomial coefficients. A positive
endpoint product joins a common GC to a common AT. A negative one
joins opposite class changes. Choosing the $i$ negative pairs and
assigning endpoints gives the sum above, with the two orientations
per pair canceled by the divisor. Thus the kernel total over all
word pairs is a sum of squares divided by $2^\ell$, hence nonnegative.

### Occupancy kernels

A pattern fixes exact letters on $a$ GC and $b$ AT positions, then
fixes only the class on $c$ further GC and $d$ further AT positions.
The number shared by two words is zero if $a>u$ or $b>u$, otherwise

$$
\binom{u-j}{a}\binom{u-t}{b}\binom{u-a}{c}\binom{u-b}{d}.
$$

The pattern count $P$ and total incidences $Q$ are

$$
P=2^{a+b}\binom{14}{a}\binom{14-a}{b}
\binom{14-a-b}{c}\binom{14-a-b-c}{d},\qquad
Q=m\binom7a\binom7b\binom{7-a}{c}\binom{7-b}{d}.
$$

The kernel total is the sum of squares of the pattern occupancies.
Write $Q=qP+e$ with $0\le e<P$. Summing $(v-q)(v-q-1)\ge0$ over
integer occupancies $v$ gives the lower bound
$(P-e)q^2+e(q+1)^2$ implemented in `collisions`.

### Contradiction

For each index add the kernel values at $(r,j,t)$ and $(r,t,j)$.
Exchanging classes preserves the parameters and the guaranteed
total. Weight this sum by its positive integer in `COEFF`. Let $S_0$
be the resulting diagonal score, $U$ the greatest allowed off-diagonal
score and $H$ the combined lower bound on the total. The checker
validates 88 positive semidefinite terms and two occupancy terms,
$(5,2,0,0)$ and $(6,0,0,0)$.

To find the multipliers I subtracted each kernel's guaranteed average
over $m^2$ pairs, normalized its centered diagonal to one and minimized
the sum of coefficients subject to every allowed off-diagonal score
being at most $-1$. I updated the trial size, reversed the normalization,
scaled by $10^{36}$ and rounded. The verifier uses only integers.
It evaluates the diagonal and all 182 triples with $0\le r\le7$,
$0\le j,t\le7-r$ and $2r+j+t\ge5$.

```text
S0                  161953597871768555654389935662671784312832
U                   112023425872205126269592739344547840
H - m S0 - m(m-1) U 83268424700793473486453542694080321945600
```

The positive difference contradicts the upper limit on the total
score. This excludes 80,977 representatives.

## Credits

The checksum search builds on #647 (mrcoven94-17) and #702
(mrcoven94-34). The distance and dual checks adapt #704
(mrcoven94-35), #701 (mrcoven94-33) and #650 (mrcoven94-18).
Related work includes #712 (mrcoven94-38), #707 (mrcoven94-37), #705 (mrcoven94-36,
the (15,3,7) RC construction), #686 (mrcoven94-32),
#681 (mrcoven94-31), #680 (mrcoven94-30), #677 (mrcoven94-29),
#675 (mrcoven94-28), #674 (mrcoven94-27), #672 (mrcoven94-26),
#668 (mrcoven94-25), #667 (mrcoven94-24), #664 (mrcoven94-23),
#662 (mrcoven94-22), #659 (mrcoven94-21), #656 (mrcoven94-20),
#652 (mrcoven94-19), #646 (mrcoven94-16), #640 (mrcoven94-15),
#636 (mrcoven94-14), #630 (mrcoven94-13), #625 (mrcoven94-12),
#619 (mrcoven94-11), #614 (mrcoven94-10), #609 (mrcoven94-9),
#598 (mrcoven94-8), #595 (mrcoven94-7), #583 (mrcoven94-6),
#581 (mrcoven94-5), #579 (mrcoven94-4), #567 (mrcoven94-3),
#475 (mrcoven94-2), #421 (mrcoven94-1), #552 (marko-vasic-1)
and #443 (Nyovelt-1).
