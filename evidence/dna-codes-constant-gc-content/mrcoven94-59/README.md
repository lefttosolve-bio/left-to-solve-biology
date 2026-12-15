# 382 reverse-complement representatives at (20, 12, 10)

$$
382 \le A_4^{\mathrm{GC,RC}}(20,12,10) \le 4541.
$$

The lower bound adds **203 representatives (+113.41%)** to the
published value of 179. The construction gives 764 distinct words
in 382 reverse-complement pairs. The minimum distance is twelve,
both among all words and between representatives and their own
mates. The upper bound applies to every code in this cell. The
exact maximum remains open.

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The first
line lists the literal representatives in `words` and gives two
histograms indexed by distance from zero. The final line matches
`claim.json` byte for byte. No input, network, data file or solver
is needed. The verifier uses standard-library integer arithmetic
and refuses to run with assertions disabled.

| Hamming distance | Unordered pairs in the doubled set | Representative with its own mate |
| ---: | ---: | ---: |
| 12 | 44,450 | 110 |
| 14 | 101,160 | 0 |
| 16 | 104,570 | 240 |
| 18 | 35,560 | 0 |
| 20 | 5,726 | 32 |
| Total | 291,466 | 382 |

The prescribed offline Docker command with one CPU, only `run.py`
mounted and image `lts-biology-run:ba0c7bb96b07` took 1.16 seconds
including startup. It printed 9,048 bytes. A repeat under Python
3.12.16 with `resource.getrusage` took 0.75 seconds and measured
11,648 KiB peak process RSS. Both outputs matched the local run.
`-O` and `-OO` each exited 1 with empty stdout.

A separate check read the output, reconstructed all mates and
encoded each letter by one set bit in a four-bit field. Subtracting
the number of shared bits from 20 reproduced both histograms.
An independent dual calculation multiplied linear factors for the
sign polynomials and recursed on the first contrast pair. It
reproduced the positive gap below.

## Scope and comparisons

This submission claims a single secondary table entry. I ranked
trials by the percentage increase over the largest of the three
tabulated values. For that baseline $B$ the last column gives
$\lfloor382B/179\rfloor+1$, the first size beating the selected
ratio. The search compares specific construction families. It does
not optimize over all codes.

| RC cell | 2010 | 2012 | Survey | Needed to beat ratio |
| --- | ---: | ---: | ---: | ---: |
| (19, 11, 9) | 285 | 285 | 285 | 609 |
| (19, 12, 9) | 99 | 99 | 99 | 212 |
| (20, 6, 10) | 11,806,240 | 11,806,240 | 11,806,240 | 25,195,440 |
| (20, 8, 10) | 184,756 | 184,756 | 368,504 | 786,417 |
| (20, 12, 10) | 179 | 179 | 179 | 383 |

I read the second [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
[Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
report the maximum over GC weights in Tables 8 and 9. The
[available text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
has the captions but omits the numeric rows. I used
[Mikhail Levit's comparison of the 2012 transcription with King](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
for those numbers. It records 137 ties, 33 increases and no decreases
or omissions. All five cells are ties. I also checked Limbachiya,
Rao and Gupta's [The Art of DNA Strings](https://www.academia.edu/75932456/The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory),
Table XII for distances six and eight and Table XIII for eleven
and twelve.

I checked the parameters of all 39 entries of
[owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
Lengths range from seven through sixteen. On December 14, 2026 I
checked changed paths for all 652 [open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #737 and reviewed the 65 matching READMEs. These were
mrcoven94-1 through mrcoven94-56 and #60, #98, #302, #371, #396,
#443, #455, #480 and #552. None claimed any of the five cells.
Several earlier submissions discuss trials at other parameters,
including #681, #714, #724, #729 and #733.

The [verification contract](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/main/problems/dna-codes-constant-gc-content.json)
calls for an explicit list of words. Even the smaller of the two
distance-six and distance-eight thresholds requires at least
$20(368504+1)=7370100$ bytes of letters alone to improve. This
exceeds the 950,000-byte stdout budget.

### Length 19 screen

I checked all 2,002 choices of five opposite pairs to shorten
in the length-30 parent described below, puncturing infinity and
keeping zero as the center. Let $Z$ be the ten shortened columns,
$c$ the center column and $S$ the fourteen opposite-column sums.
The field ranks of $Z$, $(Z,c)$, $(Z,S)$ and $(Z,S,c)$ were
10, 11, 12 and 13 throughout. Equivalently the binary ranks were
20, 22, 24 and 26. The 1,024 inputs already limit the number of
mate pairs to 512 at distance eleven.

Use the same nonzero binary GC form on both members of each
opposite pair, with arbitrary offsets. The GC parity away from
the center is determined by the opposite sums. The last rank
increase makes the center uniform at fixed sums, so exactly 512
inputs have odd GC weight. For distance twelve, each shortening
had between 69 and 138 words of weight twelve nonzero at infinity
before puncturing. Take one such word. Its three nonzero field
multiples have punctured weight eleven. At least one lies in the
kernel of the binary part of total GC parity, since the multiples
and zero form a binary plane. Translation by this difference
partitions the 512 odd inputs into 256 disjoint conflicting pairs.
At most 256 doubled words, or 128 representatives, survive. These
limits apply only to the families screened.

## From five rows to 382 pairs

Write the field of four elements as $0,1,\omega,\omega+1$, encoded
by digits $0,1,2,3$, with $\omega^2=\omega+1$. Addition is XOR.
The five rows in `ROWS` and their multiples by $\omega$ generate
1,024 distinct words. The minimum nonzero digit weight is twelve.
The code checks both facts directly.

Pack each digit $2x_i+y_i$ into bit $i$ of masks $x,y$, numbering
from zero. The first ten positions form one block and the last ten
form the other. Before mapping letters, XOR $x$ with 776 and $y$
with 49 in the first block only. With $U=1025\cdot421$ and
$V=1025\cdot602$, form
$$
g=(x\mathbin{\&}U)\oplus(y\mathbin{\&}V),\qquad
t=(y\mathbin{\&}U)\oplus(x\mathbin{\&}\neg U)\oplus1023.
$$
Use the low 20 bits of the complement. Read letter $2g_i+t_i$
of `ATCG`, indexed from zero, in order $0,\ldots,9,19,\ldots,10$.
The masks cover all coordinates, so the digit maps are bijective.

Let $J$ exchange blocks. This reverses the displayed order and
preserves the unshifted span by negation of the parent labels.
Flipping the displayed low bit complements a letter. The offset
1023 accounts for this flip upon block exchange. On the original
span the mate map is $z\mapsto Jz\oplus k$, with
$k=(1025\cdot776,1025\cdot49)$, word 385 in the zero-based span
order. This translation lets us use a different mate pairing from
plain block exchange. The program directly checks closure and
absence of fixed points on all 1,024 displayed strings.

### Counting the balanced words

In raw coordinate order group the GC bits as follows.

```text
(0,6) (1,5) (2,3) (4,8) (7,19) (9,17) (10,16) (11,15) (12,13) (14,18)
```

The masks are distinct. In each mask either all ten pairs differ
and the first members have even weight, or all ten pairs agree and
the first members have odd weight. The program checks this split.
Each case allows 512 masks, so every allowed mask occurs. The
first case always has weight ten. The second has weight ten for
exactly $\binom{10}{5}=252$ choices. Thus 764 words qualify.

Take the lexicographically smaller word of each mate pair. The
verifier reconstructs the mates by literal reversal and exchange
of A with T and C with G. It checks that the doubled list recovers
the whole layer, checks uniqueness, length, alphabet and GC count
on both halves and compares every unordered pair character by
character. It also checks all 382 self distances separately.

### Search method

I adapted the extended quadratic-residue construction in #729.
[Grassl's table](https://www.codetables.de/BKLC/BKLC.php?q=4&n=20&k=5)
also gives shortening of the extended length-29 quadratic-residue
code as a construction of a $[20,5,12]_4$ code.

Label the parent coordinates by residues modulo 29 and infinity.
For each finite $i$ put 2 at $i$ and infinity, 1 at finite $j$
with $j-i$ a nonzero square and 0 elsewhere. The rows have field
rank 15. Negation preserves the span since $-1$ is a square.
For the selected example use $E=(2,3,4,7)$ and let $B$ list the
other elements of $\{1,\ldots,14\}$ in increasing order. Reduce
in column order $0,E,-E,\infty,B,-B$. Shorten on all ten initial
pivots. The last five nonzero rows restricted to $B,-B$ give `ROWS`.

I tried all 1,001 choices of $E$ and the three nonzero binary
forms $x,y,x\oplus y$ for GC on each opposite pair, fixing the
first form to $x$ by global field scaling. Nonconstant GC parity
allows at most 512 balanced words. Testing parity on a basis left
2,444,694 combinations of $E$ and forms. For each I tried affine
mate maps $Jz\oplus k$ with $Jk=k$ in the span. Adding a span
word $v$ to every input changes $k$ by $v\oplus Jv$, so four
translation classes suffice here. For each class I translated
the first block by the first block of $k$, skipped odd total
parity and enumerated common GC offsets on both blocks modulo
the projections of exchange-fixed words. Adding an exchange-fixed
word permutes inputs without changing the mate map. I excluded
fixed points and counted the remaining weight-ten pairs. The
largest count was 382, attained with zero common GC offset.
The proof needs only the selected rows and masks.

## Exact upper certificate

Assume there are at least 4,542 representatives. Choose exactly
4,542 and adjoin their mates. Reverse complementation is a Hamming
isometry. The minimum distance and the cross condition therefore
give $m=9084$ distinct words of GC weight ten at distance at least
twelve. All kernel totals below sum over ordered pairs of these
words, including the diagonal.

For two words let $r$ count GC to AT changes. There are also $r$
AT to GC changes. There are $u=10-r$ common GC positions and $u$
common AT positions. Let $j,t$ count disagreements within those
two groups, respectively. Distance is $h=2r+j+t$.

### Signed kernels

For a triple $(a,b,\ell)$ in `COEFF` define
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$. Write $(v)_p$ for a falling
factorial. The kernel is zero if $u<\max(a,b)$ and otherwise is

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

To see why the total is nonnegative, select disjoint sets of
$a$ GC and $b$ AT positions. A word has feature zero if it fails
any selected class. Otherwise multiply the signs of its low bits
on the selected positions, using $+1$ for zero and $-1$ for one.
Multiply also by $g_p-g_q$ for each of an ordered list of $\ell$
ordered pairs of unused positions, all endpoints distinct. Here
$g$ is the displayed word's GC indicator.

Sum products of two words' features over all choices and divide
by $2^\ell$. The selected positions give the two polynomial
coefficients. A positive contrast product joins common GC to
common AT, and a negative one joins two opposite class changes.
Choose the $i$ negative pairs and assign endpoints without
replacement. The orientations cancel the divisor, giving the
formula above. Thus this kernel is a scaled Gram matrix and its
total is a scaled sum of squares.

### Integer occupancies

For a pair $(a,b)$ specify exact letters on $a$ GC and $b$ AT
positions. The kernel $\binom{u-j}{a}\binom{u-t}{b}$ counts
shared patterns. Its total is the sum of squared occupancy counts
for $P=2^{a+b}\binom{20}{a}\binom{20-a}{b}$ patterns, with
$L=m\binom{10}{a}\binom{10}{b}$ total hits. Write $L=qP+e$ with
$0\le e<P$. Since $(v-q)(v-q-1)\ge0$ for every integer count $v$,
the total is at least $(P-e)q^2+e(q+1)^2$.

For both types of `COEFF` entries the verifier adds the value at
$(r,j,t)$ and the value at $(r,t,j)$ before applying the coefficient.
Interchanging GC and AT preserves the proof and lower bound.

### Degree-two Hamming kernel

For the separate coefficient `CHAR`, use each of the three
nonconstant binary characters on a letter's two bits. These are
the signs of the GC bit, the low bit and their XOR. Summing the
three products for two letters gives 3 for equality and $-1$
otherwise. Take the products on two distinct positions and sum
over unordered position pairs and all nine choices of characters.
The result is

$$
Q(h)=9\binom{20-h}{2}-3h(20-h)+\binom{h}{2}.
$$

The total again sums squares of feature sums. Retain only the
190 features using the GC sign on both positions. On each word
the twenty GC signs sum to zero, so their pair products sum to
$(0^2-20)/2=-10$. The 190 feature sums therefore add to $-10m$.
Cauchy–Schwarz and integrality give a lower bound of
$\lceil100m^2/190\rceil$ on the total of $Q$. This kernel enters
once.

### Contradiction

I searched for nonnegative LP weights after subtracting the
guaranteed total divided by $m^2$ from each kernel and normalizing
the resulting diagonal to one. The objective minimized the sum
of the weights with each allowed off-diagonal score at most
$-1$. I undid the normalization, scaled by $10^{18}$ and rounded
to integers. No solver result or rounding assumption enters the
proof. The verifier checks the actual integer inequalities.

It validates the 32 `COEFF` terms and `CHAR`, computes the weighted
lower bound $H$ and diagonal score $S$, and takes the largest
score $U$ over all 305 triples with $0\le r\le10$, $0\le j,t\le 10-r$ and $2r+j+t\ge12$. In particular, even distances in the
construction impose no restriction on the upper certificate.

```text
H                   140400132271944411646229192
S                        9084182578352036053404
U                            701426786589957324
H - m S - m(m-1) U       4713208607161852672328
```

The positive last line contradicts the upper estimate
$mS+m(m-1)U$ for the same total. Hence at most 4,541
representatives can exist.

## Credits

I adapted the field construction, search and verification from
#729 (mrcoven94-52) and the paired-mask analysis and integer dual
work from #733 (mrcoven94-55) at (18,11,9) RC. The new construction
shortens both fixed coordinates, translates one block and uses a
fixed-point-free affine mate map. The comparison also draws on
#739 (mrcoven94-58), #738 (mrcoven94-57), #734 (mrcoven94-56), #732 (mrcoven94-54), #731 (mrcoven94-53),
#728 (mrcoven94-51), #727 (mrcoven94-50), #725 (mrcoven94-49),
#724 (mrcoven94-48), #721 (mrcoven94-47), #720 (mrcoven94-46),
#719 (mrcoven94-45), #718 (mrcoven94-44) and #717 (mrcoven94-43).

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
