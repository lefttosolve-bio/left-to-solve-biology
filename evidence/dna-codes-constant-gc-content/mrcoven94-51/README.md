# 288 reverse-complement representatives at (17, 10, 8)

$$
288 \le A_4^{\mathrm{GC,RC}}(17,10,8) \le 2{,}713.
$$

Both historical tables give 175. The construction adds 113 representatives,
a **64.57% increase**. All 576 words including the reverse complements have
GC weight eight. Among their 165,600 unordered pairs, 24,112 attain the
minimum distance ten. The least distance to a word's own mate is eleven.

This submission claims one secondary cell. The exact maximum remains open.

## Reproduction

Run `python -I run.py` with Python 3.12. The first line of stdout is
a JSON record. Its `words` array lists the 288 literal representatives
in lexicographic order. Both histograms start at distance zero.
`self_distances` counts each representative against its mate and
`unordered_distances` counts all pairs in the doubled set, including
those mate pairs. The last line matches `claim.json`.

```json
{"interval": ["288", "2713"]}
```

The verifier needs no input. It uses only standard-library integer
arithmetic and exits with status 1 when assertions are disabled.

With only `run.py` mounted read-only, the prescribed offline Docker
command in `lts-biology-run:ba0c7bb96b07` took 2.165 seconds including
startup and printed 6,018 bytes. A repeat under the same limits on
Python 3.12.16 gave byte-identical stdout and measured 11,776 KiB
peak process RSS using `resource.getrusage`. Both `-O` and `-OO`
exited 1 with empty stdout.

## Comparison and scope

I ranked the five candidate cells by the smaller percentage increase
over the two historical values. For the larger value $B$, the last
column is $\lfloor 288B/175\rfloor+1$. The trial column includes
earlier searches as indicated below. These searches cover particular
families and give no guarantee about the best gain possible in any cell.

| RC parameters | 2010 | 2012 | Survey | Best trial found or cited | Needed to beat the selected ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| (14, 4, 7) | 192,192 | 192,192 | 192,192 | 153,600 | 316,294 |
| (14, 6, 7) | 2,963 | 3,712 | 3,712 | 3,712 | 6,109 |
| (14, 7, 7) | 749 | 796 | 796 | 448 | 1,310 |
| (17, 8, 8) | 6,060 | 6,060 | 6,060 | 6,131 | 9,974 |
| (17, 10, 8) | 175 | 175 | 175 | 288 | 289 |

I checked the [Gaborit–King RC table of June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
Table 8 of [Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
allows a choice of GC weight. The [accessible text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
includes the caption but omits the numerical cells. I used
[Mikhail Levit's comparison of the transcription](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
Of 170 entries, 137 agree and 33 increase. Among the five above only
distances six and seven at length 14 change. I checked all five values
against [The Art of DNA Strings](https://www.academia.edu/75932456/The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory),
Table XII through distance nine and Table XIII for distance ten.

I checked all 39 records of [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The only length-14 records are RC distances nine and ten with 52 and
26 representatives. There is no length-17 record. On December 14, 2026
I checked changed paths for 637 [open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #722 and reviewed all 56 matching submission READMEs. These
are the submissions credited below plus #60, #98, #302, #371, #396,
#455 and #480. None claims any of these five cells.

The first three trial counts come from #715. The distance-eight
trial at length 17 is from #704. I also tested two equal blocks of
seven digits for distance six, using the nine diagonal generators
of #720 and the subspace spanned by the first eight. Neither search
found six compatible extra rows. At distance seven I tried the seven
cyclic shifts of the packed block 89 from #720. I found no compatible
five extra rows. For each search I enumerated candidate subspaces of
block sums, then backtracked over offsets modulo the diagonal space,
testing each new linear combination. These trials do not enter either
certificate.

At distance four there is a useful limit on the same strategy. Consider
an affine binary parent of dimension 20 at length 14 and minimum
symbol distance four. The kernel of its projection onto GC masks is
a binary distance-four space of length 14. A binary parity check with
at most four rows cannot support 14 such columns. The columns would
be distinct, nonzero and sum-free, hence disjoint from their translate
by any one column and of size at most eight. The kernel therefore has
dimension at most nine. The projected affine space has dimension at
least eleven. Its indicator is an average of at most eight signed binary
characters. On weight-seven masks a character of support size $s$ sums
to $[z^7](1-z)^s(1+z)^{14-s}$. Only $s=0,14$ give magnitude 3,432.
All other magnitudes are at most 264 by expansion. Thus at most
$2^{20}(2\cdot3432+6\cdot264)/2^{14}$ parent words have the desired
weight, or at most 270,336 representatives after doubling is taken
into account.

## The ten binary generators

Pack eight digits in an integer, with digit $i$ in bits $2i,2i+1$
starting at zero. Addition of packed digits or indices is XOR. Write
a row as $(x,y,z)$ for two such blocks and a center digit. Let $U(i)$
be the XOR selected by the six bits of $i$ from this list in order.

```text
41345   59458   10180   21768   48784   11616
```

Put $h(i)=\operatorname{parity}(i\mathbin{\&}7)$. The first six rows
are $(U(i),U(i),h(i))$ for $i=1,2,4,8,16,32$. Add the following four
rows in the form $(x\oplus U(i),x,c)$.

| $i$ | $U(i)$ | $x$ | $c$ |
| ---: | ---: | ---: | ---: |
| 3 | 18883 | 4672 | 1 |
| 13 | 54093 | 44096 | 0 |
| 32 | 11616 | 55744 | 0 |
| 21 | 14549 | 1536 | 2 |

The verifier enumerates the 1,024 distinct sums. The least nonzero
weight, counting nonzero digits, is ten. By linearity this is the
minimum distance of the parent.

### Search

I sampled binary systematic generators for $U$, with an identity
matrix in the low six bits. I added a row only if every new nonzero
sum had at least five nonzero digits. I tried nonzero linear forms
$h$ and restricted the extra rows to $h(i)=0$. For a candidate
$(i,x,c)$ the required test against the entire diagonal space is

$$
\min_{0\le j<64}\left(
  \mathrm{wt}(x\oplus U(j))+
  \mathrm{wt}(x\oplus U(j)\oplus U(i))+
  [c\ne h(j)]\right)\ge10.
$$

Adding a diagonal row lets us clear the low six bits of $x$. I first
rejected offsets where the two blocks alone gave less than nine for
some $j$. At exactly nine the center must differ. I searched three
independent indices with $c$ in $\{0,1\}$ and required the same test
for every nonempty sum. A fourth row with $c=2$ makes the center
different for every sum containing that row. Such sums only need
nine mismatches in the two blocks. I varied the three possible GC
forms on each paired position, keeping even total GC parity, then
counted the weight-eight layer for compatible translations. In the
second batch I sampled 1,200 block spaces and recorded 20,396
successful lift assignments, including repeats. I screened a subset
of the assignments for letter maps. The following projection gave
the largest weight-eight layer I found.

### From digits to letters

For digit $q$ at position $i$ take the GC bit to be the parity of
$q\mathbin{\&}f_i$, with

$$
(f_0,\ldots,f_7)=(1,3,1,1,1,1,2,1).
$$

Use the high bit of $q$ as the low letter bit if $f_i=1$ and its low
bit otherwise. These two independent binary forms give a permutation
of the four letters. Write $L(x,a,b)$ for the string obtained by
XORing the two resulting masks with $a,b$ respectively and reading
letter $2g_i+t_i$ of ATCG in increasing index order. Here $g,t$ are
the translated masks. For each parent word emit

$$
L(x,1,0)\quad \mathrm{ATCG}[z\oplus2]\quad
\operatorname{reverse}(L(y,80,119)).
$$

Each extra row has $h(i)=0$, so exchanging blocks changes it by
the diagonal row $(U(i),U(i),0)$. The parent also contains
$(T,T,1)$ for $T=U(1)=41345$. Consequently it is invariant under
$(x,y,z)\mapsto(y\oplus T,x\oplus T,z\oplus1)$. The two masks of $T$
are 81 and 136. Since $1\oplus80=81$ and $119\oplus136=255$, the map
reverses the letters and flips every low bit. This is precisely
reverse complementation.

There are 64, 80, 576, 160, 128 and 16 strings at GC weights
4, 6, 8, 10, 12 and 14 respectively. The 576 strings at weight eight
use 288 GC masks twice each. Keep the lexicographically smaller
member of each mate pair. The verifier computes the mates anew,
checks that the doubled list equals the layer without duplicates,
checks length, alphabet and GC weight, and compares all unordered
pairs character by character. It also checks self-distances separately.

| Distance | All pairs | Representative with own mate |
| ---: | ---: | ---: |
| 10 | 24,112 | 0 |
| 11 | 20,320 | 108 |
| 12 | 31,616 | 0 |
| 13 | 28,992 | 48 |
| 14 | 32,784 | 0 |
| 15 | 19,456 | 68 |
| 16 | 7,200 | 0 |
| 17 | 1,120 | 64 |

I independently reproduced both histograms from stdout with two-bit
digits in ACGT order. I also checked maximality under inclusion outside
the verifier. For each of the 24,310 GC masks $g$ and all 131,072 low
masks $t$ I tested whether any doubled word $(a,b)$ satisfies
$\mathrm{wt}((g\oplus a)\lor(t\oplus b))<10$, now counting bits.
I used bit sets for the final nine low bits. All 3,186,360,320 inputs
were covered, so even one more word cannot be added to this doubled set.

## Integer upper certificate

If there were at least 2,714 representatives, keep any 2,714 and
adjoin their mates. Reverse complementation preserves distance.
The RC condition therefore gives $m=5428$ distinct words with
all distances between distinct words at least ten.

For two words let $r$ count GC positions that become AT. The reverse
change also occurs $r$ times. There are $u=8-r$ common GC positions
and $v=9-r$ common AT positions. Let $j,t$ count disagreements on
these two sets. Distance is $2r+j+t$. All totals below are over
ordered pairs of words, including equal words.

### Positive semidefinite kernels

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and $(x)_i$ for a falling
factorial. The kernel indexed by $(a,b,\ell)$ is zero if $a>u$ or
$b>v$. Otherwise it is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

To see why its total is nonnegative, choose disjoint sets of $a$
GC and $b$ AT positions. A feature vanishes if any selected class
is wrong. Otherwise it multiplies the signs $(-1)^{t_i}$ of the
low letter bits on those positions. On unused positions choose an
ordered list of $\ell$ ordered pairs of distinct endpoints, without
reusing any endpoint. Multiply the feature by $g_p-g_q$ for each
pair $(p,q)$, where $g$ is the GC indicator.

Sum the products of the two words' features over all choices and
divide by $2^\ell$. The sign products give the two polynomial
coefficients. For an endpoint pair the product is positive when it
joins a common GC position to a common AT position, and negative
when it joins changes in opposite directions. Other pairs contribute
zero. Choosing the $i$ negative pairs and assigning their endpoints
and the remaining endpoints gives the displayed factorials. Each
pair has two orientations, accounting for the divisor. Summing over
words now gives a sum of squares divided by $2^\ell$.

### Integer occupancies

All four-index terms used here have the form $(a,b,0,0)$. Specify
exact letters at $a$ GC and $b$ AT positions. Two words share
$\binom{u-j}a\binom{v-t}b$ such patterns. Across all words, there are

$$
P=2^{a+b}\binom{17}a\binom{17-a}b
\quad\text{possible patterns and}\quad
Q=m\binom8a\binom9b\quad\text{incidences}.
$$

The ordered-pair total of this kernel equals the sum of squared
pattern occupancies. Write $Q=qP+e$ with $0\le e<P$. Each integer
occupancy $s$ satisfies $(s-q)(s-q-1)\ge0$. Summing gives the lower
bound $(P-e)q^2+e(q+1)^2$.

### Contradiction

The dictionary `COEFF` contains 47 positive semidefinite kernels
and four occupancy kernels with positive integer coefficients.
I found a candidate support by linear programming with each kernel
scaled to diagonal one. I fixed the sum of the scaled multipliers
at one and maximized the guaranteed total minus the diagonal total
and $m(m-1)$ times the largest allowed off-diagonal score. I then
solved the tight off-diagonal equations with common score one by
rational elimination and cleared denominators. Only the resulting
integers enter the proof.

Let $S$ be the combined diagonal score. The verifier evaluates all
206 triples with $0\le r\le8$, $0\le j\le8-r$, $0\le t\le9-r$ and
$2r+j+t\ge10$. Let $B$ be their maximum score and $H$ the weighted
sum of guaranteed occupancy totals. The combined total must lie
between $H$ and $mS+m(m-1)B$. The verifier computes

```text
S                   4328409551017039488
B                       581723519465088
H               40630916226077175398400
H - mS - m(m-1)B      39687292872235008
```

The positive gap excludes 2,714 representatives. I independently
recovered the same gap by multiplying sign polynomials, counting
unordered endpoint matchings before ordering them, and summing
the odd increments of the squared occupancies.

## Credits

The block exchange and center construction build on #721
(mrcoven94-47, (14, 8, 7) RC), #720 (mrcoven94-46), and #719
(mrcoven94-45). I adapted the kernel and occupancy verifier from
#719. The trial comparisons use #715 (mrcoven94-41), #713
(mrcoven94-39), #704 (mrcoven94-35) and #680 (mrcoven94-30).
Related work includes #727 (mrcoven94-50), #725 (mrcoven94-49), #724 (mrcoven94-48), #718 (mrcoven94-44), #717 (mrcoven94-43),
#716 (mrcoven94-42), #714 (mrcoven94-40), #712 (mrcoven94-38),
#707 (mrcoven94-37), #705 (mrcoven94-36), #702 (mrcoven94-34),
#701 (mrcoven94-33), #686 (mrcoven94-32),
#681 (mrcoven94-31), #677 (mrcoven94-29),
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
