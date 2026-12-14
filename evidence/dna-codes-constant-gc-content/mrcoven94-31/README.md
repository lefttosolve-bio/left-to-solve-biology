# 12,108 reverse-complement representatives at (20, 9, 10)

$$
12{,}108 \le A_4^{\mathrm{GC,RC}}(20,9,10) \le 597{,}158.
$$

The lower bound adds 656 representatives (5.73%) to both published
benchmarks below. The 24,216 words obtained by adjoining the reverse
complements are distinct and have minimum Hamming distance nine.
Each word has exactly ten C or G letters. The smallest distance to
a word's own reverse complement is ten, attained by 728 representatives.
This submission improves one secondary entry. The exact maximum is open.

## Benchmarks and selection

| RC cell | Gaborit–King (2010) | Aboluion–Smith–Perkins (2012) | Trial result | Gain over either table |
| --- | ---: | ---: | ---: | ---: |
| (20, 6, 10) | 11,806,240 | 11,806,240 | At most 11,844,096 before RC losses in the family screened | At most 0.33% |
| (20, 8, 10) | 184,756 | 184,756 | 193,216 | 4.58% |
| (20, 9, 10) | 11,452 | 11,452 | 12,108 | 5.73% |

I ranked the trials by the smaller percentage gain over the two tables.
Distance nine gave the largest gain I found. The other trials do not
give upper bounds on those cells.

I used the [Gaborit–King RC table dated June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
and [Aboluion, Smith and Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021).
For the 2012 numbers I relied on [Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It reports 137 ties, 33 increases and no decreases or omissions.
None of the three cells appears among the changes. The 2012 comparison
allows a choice of GC weight. This witness uses ten. The later survey
[The Art of DNA Strings, Table XII](https://www.researchgate.net/publication/304759600_The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory)
also lists 11,452 at distance nine. It lists 368,504 at distance
eight, above the distance-eight trial.

I checked all 39 entries in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
Their maximum length is 16. On December 14, 2026 I checked the paths
of all 593 open pull requests through #678 in
[lefttosolve-bio/left-to-solve-biology](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls).
I inspected the 38 matching submissions, comprising the 31 credited
below and #60, #98, #302, #371, #396, #455 and #480. None claimed any
of these three cells.

## Reproduction

Run `python -I run.py` with Python 3.12. The first JSON line gives
`table`, `n`, `d`, `w`, `size`, two distance histograms indexed from
zero and `words`, a sorted list of 12,108 ordinary 20-letter strings.
The second line matches `claim.json`. The verifier uses only integer
arithmetic and the Python standard library. It needs no input or solver.

## Construction

Use ten-bit masks with position zero at the least significant bit.
Let $R$ rotate a mask left by one position and set
$L_a(x)=\bigoplus_{i:a_i=1} R^i x$. All mask sums below are XOR.
Form the binary space

$$
B=\mathrm{span}_{\mathbb F_2}\{5\cdot 2^i:0\le i<8\}.
$$

Each generator joins two coordinates of the same parity at separation
two. These edges form a path on the even positions and one on the odd
positions. Thus $B$ consists of the masks of even parity on each path.
In particular it is invariant under rotation by five.

For $x,y\in B$, write $[x,y]=x+2^{10}y$ for concatenation. Define

$$
z=[x,y],\qquad
h=[L_2(x)\oplus L_{27}(y), L_{27}(x)\oplus L_2(y)].
$$

Put $F=2^{20}-1$, $U=507375$, $V=642675$ and $A=31775$
(the mask `0x7c1f`). Using $\land$ for bitwise AND, form

$$
p=(h\land U)\oplus(z\land V),\quad
q=(z\land U)\oplus(h\land(F\oplus U)),\qquad
g=p\oplus66,\quad t=q\oplus A.
$$

Since $U\lor V=F$, each position applies an invertible binary
transformation to the two bits. At internal position $i$ use letter
$2g_i+t_i$ of ATCG, indexed from zero. The mask $g$ marks GC positions.
Complement flips $t$. Display positions in this order.

```text
0 1 2 3 4 10 11 12 13 14 19 18 17 16 15 9 8 7 6 5
```

Let $J$ rotate each ten-bit block by five. This reverses the displayed
order. Both circulants commute with $J$, which fixes $U,V,66$ and
takes $A$ to $A\oplus F$. Consequently the reverse complement has
masks $(Jg,Jt\oplus F)$ and comes from the rotated input.
The checker finds 24,336 words with $|g|=10$. It removes the 120
fixed by reverse complement and selects the lexicographically smaller
word of every remaining pair.

### How the trials were found

I searched two ten-coordinate blocks with four circulant multipliers
in place of $(2,27,27,2)$. For distance nine I restricted each input
to $B$, tested differences up to simultaneous cyclic rotation and
screened choices of GC bit invariant under $J$. These choices take
one of the two bits or their XOR at each position. For each even
projection I counted the weight-ten layer under symmetric translations
using the binary parity checks on the projected space. The final
verifier enumerates the winning construction directly.

For the distance-eight comparison I allowed unrestricted ten-bit
inputs. With multipliers $(396,7,769,854)$, masks $(U,V)=(1023,1047552)$
and GC translation 363 in place of 66, all nonzero differences have
weight at least eight. The middle layer has 386,816 words with 384
fixed points, giving the trial in the table.

For distance six I reproduced the screen of #677 using the
[quaternary dimension-13 generator](https://www.codetables.de/BKLC/BKLC.php?q=4&n=20&k=13).
There are 51 full-support dual vectors $v$ normalized to start with 1.
Scale the generator columns by $v$ and take the high bit of each
symbol as GC. A binary mask $u$ checks this projection exactly when
restricting $v$ to its support and zeroing the other coordinates gives
another dual vector. Indeed a nonzero field-linear functional takes
all four values. By binary character orthogonality, half the size
of the translated middle layer, with multiplicity, is

$$
32\sum_{u\text{ a check}}(-1)^{u\cdot s} K_{10}(20,|u|),
\qquad K_a(n,j)=[X^a](1-X)^j(1+X)^{n-j}.
$$

The factor is $4^{13}/(2\cdot2^{20})$. I enumerated the sign patterns
of translations $s$ by generating them from the twenty unit shifts.
The largest such count was 11,844,096.

## Checking every pair

The 16 generators produce a list indexed by their binary coefficient
masks. At all 65,535 nonzero indices the checker requires
$|p\lor q|\ge9$, counting the positions where either bit differs.
The untranslated map is linear, so the difference between any two
words is exactly the entry indexed by the XOR of their input indices.
Both translations cancel. This checks every pair in the full parent,
hence every pair in the doubled set. The verifier also checks distinct
strings, both bits of every letter, lengths, alphabets and GC counts.
For each retained string it looks up the literal reversed complement
and computes the self-distance by direct character comparison.

To count pairs, let $f$ indicate the retained indices. For each
difference $s$ the number of ordered pairs is
$\sum_x f(x)f(x\oplus s)$. The checker applies the unnormalized binary
Walsh transform to $f$, squares each entry, transforms again and
divides exactly by $2^{16}$. This identity follows by summing each
binary character over the inputs. Only the terms with difference
$s$ survive. The histogram includes the 24,216 diagonal pairs and
2,501,376 ordered pairs at distance nine. Its sum is $24{,}216^2$.

## Integer association-scheme LP dual

Assume a code has at least 597,159 representatives and select that
many. Adjoining their reverse complements produces $m=1{,}194{,}318$
distinct words with minimum distance nine. Classify an ordered pair
by $r$ changes from GC to AT, $j$ disagreements on common GC positions
and $t$ disagreements on common AT positions. There are also $r$
changes from AT to GC, leaving $u=10-r$ common positions of each
class. The distance is $2r+j+t$.

### Nonnegative kernel sums

Choose $a$ GC and $b$ AT positions, all disjoint. A word violating
a specified class has feature zero. Otherwise take the product of
the signs of the low bits on these positions, using $(-1)^t$ for
a single bit $t$. Choose a list of $\ell$ ordered pairs from unused
coordinates with all endpoints distinct. Multiply this feature by
$g_i-g_k$ for each pair $(i,k)$.

Sum the products of two words' features over these choices and
divide by $2^\ell$. Summed over all ordered word pairs this gives
a sum of squares divided by $2^\ell$, hence a nonnegative total.
Writing $(x)_i$ for the falling factorial, the kernel equals

$$
K_a(u,j)K_b(u,t)\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

The two $K$ factors count signed choices on the common positions.
A positive product for an endpoint pair uses one position common to
each class. A negative product joins opposite changes of class.
Choosing the $i$ negative pairs and filling all endpoints gives the
falling factorials. Two orientations per pair cancel the divisor.

### Integer pattern counts

Specify exact letters on $a$ GC and $b$ AT positions and just the
classes on $c$ further GC and $d$ further AT positions. The shared
pattern count for two words is

$$
G_{abcd}=\binom{u-j}{a}\binom{u-t}{b}
\binom{u-a}{c}\binom{u-b}{d}.
$$

Both kernel formulas are zero for $a>u$ or $b>u$. The number of
patterns $P$ and the total number of occurrences $Q$ are

$$
P=2^{a+b}\binom{20}{a}\binom{20-a}{b}
\binom{20-a-b}{c}\binom{20-a-b-c}{d},\qquad
Q=m\binom{10}{a}\binom{10}{b}\binom{10-a}{c}\binom{10-b}{d}.
$$

The total of $G$ is the sum of squared pattern counts. Write
$Q=qP+e$ with $0\le e<P$. Each integer count $v$ satisfies
$(v-q)(v-q-1)\ge0$. Summing yields the lower bound
$(P-e)q^2+e(q+1)^2$ used by `collisions`.

### Dual inequality

I used a numerical LP to find weights. At a trial size I subtracted
each kernel's guaranteed average over the $m^2$ pairs and normalized
by its centered diagonal. I minimized the weighted diagonal subject
to a score at most $-1$ on each allowed off-diagonal type. I updated
the size, undid the normalization, scaled by $10^{36}$ and rounded.
Only the resulting integer inequalities enter the proof.

The verifier checks 144 three-index and three four-index positive
integer multipliers. Each multiplies the sum of its kernel at
$(r,j,t)$ and $(r,t,j)$. Interchanging the two classes preserves
the weight, so the same lower bound holds for both. Write $S$ for
this weighted sum and $H$ for the resulting lower bound on its total.
Using the uncentered kernels, the checker evaluates the diagonal
and all 411 permitted off-diagonal types.

```text
S(0,0,0)                          1194316490866799346144570898768412046000128
U = max S(r,j,t) for 2r+j+t >= 9  267759325577041707497616198971949056
H - m S(0,0,0) - m(m-1) U         2122137956000184203190335643922316037980160
```

The last number is positive. The total would have to exceed its
upper bound, which rules out 597,159 representatives.

## Verification and credits

With only `run.py` mounted, the offline Docker command using
`lts-biology-run:ba0c7bb96b07` and Python 3.12.16 took 1.855 seconds
including startup and wrote 278,808 bytes. A second run under the
same limits measured 29,052 KiB peak process RSS and produced identical
output. Both `-O` and `-OO` exited with status 1 and empty stdout.

I independently read the printed words, packed the letters in ACGT
order, constructed their mates and tested all 293,195,220 unordered
pairs directly in C++. All 24,216 strings were distinct. The direct
counts matched every bin of both histograms after accounting for
order and the diagonal.

The circulant search and mask checks build on #680 (mrcoven94-30), #677 (mrcoven94-29).
The LP dual adapts #650 (mrcoven94-18) and #677. The Walsh count
builds on #640 (mrcoven94-15).

Related certificates include #675 (mrcoven94-28), #674 (mrcoven94-27),
#672 (mrcoven94-26), #668 (mrcoven94-25), #667 (mrcoven94-24),
#664 (mrcoven94-23), #662 (mrcoven94-22), #659 (mrcoven94-21),
#656 (mrcoven94-20), #652 (mrcoven94-19), #647 (mrcoven94-17),
#646 (mrcoven94-16), #636 (mrcoven94-14), #630 (mrcoven94-13),
#625 (mrcoven94-12), #619 (mrcoven94-11), #614 (mrcoven94-10),
#609 (mrcoven94-9), #598 (mrcoven94-8), #595 (mrcoven94-7),
#583 (mrcoven94-6), #581 (mrcoven94-5), #579 (mrcoven94-4),
#567 (mrcoven94-3), #475 (mrcoven94-2), #421 (mrcoven94-1),
#552 (marko-vasic-1) and #443 (Nyovelt-1).
