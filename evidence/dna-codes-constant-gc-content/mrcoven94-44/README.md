# 7,104 reverse-complement representatives at (13, 5, 6)

$$
7{,}104 \le A_4^{\mathrm{GC,RC}}(13,5,6) \le 22{,}662.
$$

This improves the published lower bound of 3,974 by 3,130
representatives, or **78.76%**. The doubled code contains 14,208
distinct words. Exactly 815,040 unordered pairs attain distance
five, including 256 pairs of reverse complements.

This submission claims a single secondary table entry. The exact
maximum remains open. The doubled set is maximal under inclusion.
Every other word of weight six lies within distance four of at
least three of its members.

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The program
needs no other files. Its first line is a JSON record with the table,
parameters, size, upper bound and sorted list of literal strings.
Both histograms are indexed by distance starting at zero. The last
line matches `claim.json`.

```python
import json

with open("result.txt") as f:
    record = json.loads(f.readline())
    claim = json.loads(f.readline())
assert len(record["words"]) == record["size"] == 7104
assert sum(record["self_distances"]) == 7104
assert sum(record["unordered_distances"]) == 100926528
assert claim == {"interval": ["7104", "22662"]}
```

The offline Docker run with only `run.py` mounted, one CPU and the
`lts-biology-run:ba0c7bb96b07` image took 6.819 seconds including
startup and printed 113,945 bytes. A repeat under the same limits
with Python 3.12.16 measured peak process RSS of 16,164 KiB with
`resource.getrusage` and produced identical stdout. Both `-O` and `-OO`
exited 1 with empty stdout.

An independent C++ check encoded the printed strings in ACGT order,
formed their mates, checked the alphabet, lengths, weights and
uniqueness, and compared all 100,926,528 unordered pairs directly.
Both histograms agreed. A separate integer evaluation of the dual
using polynomial multiplication and unordered matchings reproduced
the contradiction below.

## Benchmarks and scope

I compared the gain over the best reported lower bound $B$ at each
of the four distances. The last column is the first size that would
exceed the selected ratio, $\lfloor7104 B/3974\rfloor+1$. The final section gives the arguments and finite search
behind the family comparison. They apply to the specified affine
constructions. The certified interval above applies to all codes.

| Distance | 2010 | 2012 | owhs 2026 | Affine comparison | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 167,263 | 167,263 | | At most 262,144 | 299,003 |
| 5 | 3,974 | 3,974 | | Attained 7,104 | 7,105 |
| 6 | 924 | 924 | | At most 1,536 | 1,652 |
| 7 | 206 | 206 | 209 | At most 372 | 374 |

I used the second [Gaborit–King table of June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
[Aboluion, Smith and Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
allows a choice of GC weight. The [available article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
omits the numerical cells. I used [Mikhail Levit's comparison of the 170 entries](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt),
which records 137 ties and 33 increases, none at length 13. I
cross-checked the four numbers against [The Art of DNA Strings, Table XII](https://www.researchgate.net/publication/304759600_The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory).

I checked all 39 records of [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
Its only length-13 RC entries are GCRC_n13_d7 with 209 and
GCRC_n13_d8 with 67. Its other length-13 entries are ordinary GC
at distances eight, nine and ten.

On December 14, 2026 I checked changed paths across 632
[open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #717 and reviewed the 52 matching submission READMEs.
These were the 44 credited below plus #60, #98, #302, #371, #396,
#455, #480 and #717. None claimed any of the four RC cells. At length 13,
#455 covers ordinary GC at distance eight, #583 includes RC at
distance ten and #716 covers RC at distance four.

## Construction

Number positions from zero at the left. At each position choose the
letter indexed by $2g_i+t_i$ in ATCG, starting at zero. The bits of
$g$ indicate GC membership. Complement flips the bits of $t$.
For the two arrays in `run.py` let $A(g)$ and $B(t)$ be the XORs
of the labels selected by their masks. Use the full set

$$
S=\{(g,t): |g|=6,\quad A(g)\oplus B(t)=1959\}.
$$

The search adapted the paired planes of #713. I chose six disjoint
binary planes in five bits, each with three nonzero points. I lifted
each basis label to eleven bits, initially using bit five for class
parity. For a reflected position the label is the image under

$$
T(s)=s\oplus ((s\bmod32)\cdot64).
$$

The center has labels 32 and 1280, both fixed by $T$. With the
bottom six bits chosen, I grouped sums over at most four positions
by which high labels survived cancellation. For sums whose low
bits vanished I recorded forbidden high XORs. I changed one high
label at a time to reduce violations, briefly excluding recently
changed labels from the next moves.

I then tried other reflection-invariant linear functionals to
select the GC bit. The winning one is the binary dot product with
49. It takes value one on every $A_i$, zero on every $B_i$ and
zero on 1959. The low labels now span only eight dimensions. This
trades fewer admissible GC masks for more words per mask. The
verifier counts 256 attainable low sums with 32 preimages each,
and 444 admissible masks among the 1,716 of weight six. Thus
$|S|=444\cdot32=14208$.

Let $R$ reverse the bits and $F=8191$. The reverse complement is
$(Rg,Rt\oplus F)$. Its checksum is $T(1959)\oplus B(F)=1639\oplus448=1959$.
No letter at the center is self-complementary. Choosing the smaller
string in each orbit gives 7,104 representatives.

### Distance and maximality checks

The program constructs all strings and takes mates by literal
translation and reversal. It checks that their disjoint union equals
$S$, then checks every length, alphabet, GC count and recovered pair
of masks. It measures every self-distance directly.

For each ordered pair of admissible GC masks $g,h$, write $u=g\oplus h$.
The XOR $v$ of the low masks must satisfy $B(v)=A(u)$. The program
checks every such $v$. For each of the 32 choices of the first low
mask, XOR with $v$ gives exactly one legal second mask. The distance
is $|u\lor v|$ for all 32 pairs. The program checks the minimum,
the diagonal, the full ordered count and the unordered histogram.

For an external word of residual $s=A(g)\oplus B(t)\oplus1959\ne0$,
a neighbor in $S$ at distance below five corresponds exactly to

$$
0<|u\lor v|<5,\qquad A(u)\oplus B(v)=s,\qquad |g\oplus u|=6.
$$

The checker groups all short differences with even $|u|$ by residual.
Residual zero has none. For each other residual it adds a byte per
starting mask testing the weight condition, once per difference.
There are at most 46 summands, so bytes cannot carry. It uses only
attainable residuals for each mask. Each case accounts for 32 words.
The minimum count is three over all 14,043,264 external words.

## Exact upper certificate

If 22,663 representatives existed, adjoining their mates would
give $m=45326$ distinct words of minimum distance five. A larger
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
the trial size, undid the normalization, scaled by $10^{30}$ and
rounded. Only integers enter the proof.

The verifier checks the indices and positive integer weights of
117 positive semidefinite terms and six occupancy terms. It
computes their weighted guaranteed total $H$, diagonal score $S_0$
and greatest allowed off-diagonal score $U$. It checks all 146
triples satisfying $0\le r\le6$, $0\le j\le6-r$, $0\le t\le7-r$
and $2r+j+t\ge5$.

```text
S0                  45324811895615144170367695414362112
U                   104864624294215521052991160320
H - m S0 - m(m-1) U 58605101309269462864910089619243008
```

The guaranteed total exceeds the largest possible total, excluding
22,663 representatives.

## How the four distances compare

For the screening argument take an affine space of binary dimension
$k$ in the two masks, closed under reverse complement, with even GC
parity. Require minimum symbol distance $d$ throughout that space
before restricting to weight six. Write $D$ for its direction space
and $p$ for the dimension of its GC projection. Each projected mask
has $2^{k-p}$ preimages. The count of representatives is half the
layer size. For the distance-five optimality statement within this
family I additionally require dual distance at least five.

I use [Bierbrauer et al., Short Additive Quaternary Codes, Table I](https://pages.mtu.edu/~jbierbra/HOMEZEUGS/ShortAddQuatCodes.pdf#page=2).
Binary dimension $k$ corresponds to additive quaternary dimension
$k/2$. At distances five, six and seven the table implies
$k\le15,13,10$ respectively, allowing its unresolved entry at
dimension 6.5. The length-12 row also rules out binary dimension
nine at distance seven.

### Distance three

The radius-one sphere bound gives $40\cdot2^k\le4^{13}$, so
$k\le20$. For $k\le19$ even the entire space has at most 262,144
representatives. At $k=20$, fixing $g$ leaves a binary code with
$14\cdot2^{20-p}\le8192$, hence $p\ge11$. At $p=12$ there are
$1716\cdot128=219648$ representatives. At $p=11$ there is one
more parity test on a subset of $s$ positions. Complementing that
subset if necessary gives $1\le s\le6$. The counts for even parity
are 924, 792, 840, 876, 868 and 848 by summing
$\binom{s}{i}\binom{13-s}{6-i}$ over even $i$. Odd counts are
their differences from 1,716. This gives at most $924\cdot256=236544$.

### Distance five

Here the dual of $D$ consists of binary checks on the two masks.
Weight counts the positions where at least one bit participates.
The verifier checks all 2,047 nonzero combinations of the eleven
checksum bits. Their minimum weight is five, so the checks are
independent and $k=15$. The absence of short zero-check differences
also certifies the distance of the entire space.

A fixed-$g$ binary subcode has dimension $k-p\le5$. Indeed, for
dimension six and distance at least six the binary Griesmer sum
$6+3+2+1+1+1$ exceeds 13. If the minimum is five, delete the support
of a weight-five word. Only its span projects to zero. Every other
word or its translate by that word has at most two ones on the
deleted support, leaving at least three elsewhere. This gives a
binary length-eight, dimension-five code of distance at least three,
contradicting $32\cdot9>256$.

Let $L$ be the orthogonal complement of the projected direction
space, and $g_0$ any projected mask. Expanding the indicator of
$g_0+L^\perp$ in binary characters gives the representative count

$$
2^{k-14}\sum_{h\in L}(-1)^{h\cdot g_0}
[z^6](1-z)^{|h|}(1+z)^{13-|h|}.
$$

Zero and the all-ones vector contribute 1,716 each. Every other
$h$ and its complement give dual checks, so their weights are
between five and eight. Each remaining coefficient has magnitude
20. Since $|L|=2^{13-p}\le2^{18-k}$, the count is at most

$$
2^{k-14}\big(3432+20(2^{18-k}-2)\big)\le7104.
$$

The construction attains this bound.

### Distance six

I screened $k=13$ by a finite search with reversal symmetry.
Reversal acts
linearly on $D$ since the complement translation cancels in
differences. Write a vector as $(x,y,c)$ with six reflected
position pairs aligned in $x,y$ and center symbol $c$. The map
$a=x+y$ has image $K$ and kernel consisting of $(z,z,c)$.
Every $a$ gives $(a,a,0)\in D$ by adding the reversal. Thus
$\dim K\le6$, and the kernel projects injectively to a space $P$
of vectors $z$ of length six and distance at least three.
Indeed, a nonzero kernel word with at most two nonzero positions
in $z$ would have weight at most five. Since $19|P|\le4^6$,
$\dim P=7$ and $\dim K=6$.

Even GC parity forces a kernel center to have class bit zero.
Adding a word to its reverse complement gives a kernel element
with center low bit one. Thus the kernel is exactly
$(z,z,(h(z),0))$ for $z\in P$, writing the low bit first and
using a nonzero linear form $h$ on $P$. Consequently $K=\ker h$
inside $P$ by the dimension count.

Here is the finite screen I used. A five-bit check $H$ for $P$
assigns each position a two-dimensional plane in the syndrome
space. The six planes meet pairwise only at zero by distance three.
Changing the two-bit basis independently on each reflected pair
preserves symbol weight. To enumerate plane sets, fix two planes
with bases $(1,2),(4,8)$ in binary integer notation. Among the
155 planes in five bits, append four more disjoint planes in
increasing order of their sorted nonzero triples. This gives
101,520 completions. Require the union to contain 16, possible by
choosing any point outside the first four-dimensional span as the
fifth basis vector. Repeatedly keep the first remaining set and
remove its equivalents. For each ordered pair of planes and each
ordered basis of both, choose any point of the union outside their
span, and map these five vectors to $1,2,4,8,16$. Removing the
resulting sets leaves 14 representatives in total.

Extend each of the 127 nonzero forms $h$ arbitrarily to all six
symbols. For a lift $(x,x+a,(b,c))$ of $a\in K$ the seven bits

$$
f(a)=(H(x),h(x)+b,c)
$$

are independent of the lift. They are linear in $a$. Conversely
they specify the entire coset modulo the kernel. For each $a\ne0$
start with all 128 possibilities and loop over all 4,096 values
of $x$. Put $j=|x|+|x+a|$ in symbol weights. If $j\le4$ remove
all four possibilities starting with $H(x)$. If $j=5$ remove
$(H(x),h(x),0)$. These are exactly the violations because the
center adds at most one.

To reproduce the search, start with $f(0)=0$ on $U=\{0\}$.
Choose $a\in K\setminus U$ minimizing the sum of remaining list
sizes at $a+u$ over $u\in U$, breaking ties by binary integer
order. Try each seven-bit value $v$ for which $v+f(u)$ is on
the list at $a+u$ for every $u\in U$. Extend by those values and
recurse on the doubled subspace. No full linear map survived
for any of the $14\cdot127$ cases. This auxiliary computation
selects the cell and is independent of the interval certificate.

For $k\le11$ there are at most 1,024 representatives. At $k=12$
the binary Griesmer bound above gives $p\ge7$. On even masks
$Q(g)=\sum_{i<j}g_i g_j$ over the binary field has polar form
equal to the dot product. This form is nondegenerate on the
12-dimensional even space since the all-ones mask is odd.
The projection has polar rank at least $2p-12$, so $Q$ is
nonconstant. At most three quarters of masks have $Q=1$,
necessary for weight six. This gives at most 1,536 representatives.

### Distance seven

At $k\le9$ the whole space gives at most 256 representatives.
Take $k=10$. For the $L=2^{10-p}$ words at a fixed mask, summing
binary distances gives $7L(L-1)\le13L^2/2$. Hence $p\ge7$.
For a quadratic of polar rank $r$, the fraction taking value
one is at most $(1+2^{-r/2})/2$. Indeed, square the mean of its
sign and average over differences. The inner character mean
vanishes unless the difference lies in the radical, which has
relative size $2^{-r}$. Thus $p\ge8$ gives at most 320
representatives.

At $p=7$ each GC mask contributes four representatives. Suppose
at least 94 of the 128 masks have weight six. The polar rank must
be two, since it is even and at least two. The radical has dimension
five. On each of its four cosets $Q$ is affine with the same
linear part, which must vanish to allow more than 64 ones. Hence
three cosets have $Q=1$ and each has at least 30 masks of weight six.

In fact all 32 masks on each of these cosets have weight six.
On the radical the function $\sum_i(-1)^{g_i}-1$ has at most
14 binary characters in its expansion. It vanishes except at
most twice. A nonzero function supported at one point has 32
nonzero Fourier coefficients, and one supported at two points
has at least 16, by splitting the characters according to their
sign on the difference.

Group the 13 coordinates by their linear forms on the radical.
Each nonzero form must occur an even number of times because its
signs cancel. There are at least five independent forms, leaving
either one or three constant positions. If there is one, its GC
bit must be zero on the three cosets, hence everywhere by affinity.
Shortening that position then leaves binary dimension at least
nine at length 12 and distance seven, impossible by the cited table.

With three constant positions there are five independent pairs,
each contributing one GC bit on each of the three cosets.
The three constant positions must therefore have weight one.
All five pair choices are free within each coset, so these three
weight-one patterns must be distinct or the cosets would overlap.
Holding the pairs fixed gives three projected masks differing
pairwise in two of the last three positions.

This triangle is impossible. The low-mask kernel has dimension
three. None of its 13 generator columns can be zero, since the
seven nonzero words have weight sum at least 49 and each column
contributes at most four. Among the ten positions outside the
triangle some two have the same nonzero column. Choose a lift of
each triangle vertex. For each edge restrict the low XOR to the
eleven positions where the GC bits agree. Adding any kernel word
must leave weight at least five there. The sum of eleven signs
is therefore at most one for every kernel input and has mean
zero. Each nonconstant character coefficient has magnitude at
most one, by taking the coefficient of one minus that sum, a
nonnegative function of mean one. The repeated column cannot occur three
times. The three nonzero kernel inputs orthogonal to that column
would then give three words of total weight at least 21, while
the remaining ten positions contribute at most two each. Thus
its two edge signs must be opposite. The parity on those two positions
would have to change along all three edges, a contradiction.
At most 93 masks remain, giving at most 372 representatives.

## Credits

The search extends the paired label method of #713 (mrcoven94-39)
to a fixed center and uses the reflection idea of #630 (mrcoven94-13).
The verifier adapts #716 (mrcoven94-42, (13,4,6) RC) and draws on
#715 (mrcoven94-41, (14,3,7) RC). The integer dual builds on
#714 (mrcoven94-40) and #712 (mrcoven94-38). Related work includes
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
