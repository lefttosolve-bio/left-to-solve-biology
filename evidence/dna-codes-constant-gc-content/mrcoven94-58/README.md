# 6,139 reverse-complement representatives at (17, 8, 8)

$$
6{,}139 \le A_4^{\mathrm{GC,RC}}(17,8,8) \le 62{,}559.
$$

Both historical tables give 6,060. The construction adds 79
representatives (+1.30%). The doubled code has 12,278 words.
Its minimum distance is eight, and 982 representatives attain the
minimum distance of nine to their own mates.

This submission claims one secondary table entry. The exact maximum
remains open. A separate extension search described below found that
this particular code is maximal under inclusion.

## Reproduction

Run `python -I run.py` with Python 3.12. The program takes no input
and checks both endpoints using standard-library integer arithmetic.
The first line is a JSON object with parameters, size, upper bound,
the 6,139 literal strings in `words` and two distance histograms
indexed from zero. The final line matches `claim.json`.

```json
{"interval": ["6139", "62559"]}
```

With only `run.py` mounted read-only in the offline one-CPU Docker
image `lts-biology-run:ba0c7bb96b07`, the prescribed command took
1.704 seconds including startup and emitted 123,074 bytes. An
instrumented repeat on Python 3.12.16 gave byte-identical stdout and
measured 27,252 KiB peak process RSS via `resource.getrusage`.
Both `-O` and `-OO` exited 1 with empty stdout.

## Selecting the cell

I compared trials by the smaller percentage gain over the two tables.
For the larger benchmark $B$ the last column gives
$\lfloor6139B/6060\rfloor+1$. The ranking covers the constructions
tried. A different family could change it.

| RC parameters | 2010 | 2012 | Survey XII | Trial | Needed to beat the selected ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| (14, 4, 7) | 192,192 | 192,192 | 192,192 | 153,600 | 194,698 |
| (14, 7, 7) | 749 | 796 | 796 | 640 | 807 |
| (17, 8, 8) | 6,060 | 6,060 | 6,060 | 6,139 | 6,140 |

The 2010 numbers are from the second [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
Table 8 of [Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
allows a choice of GC weight. The [accessible article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
shows its caption but omits the numerical cells. I used
[Mikhail Levit's comparison of the transcription](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It records 137 ties and 33 increases with no missing entries. Only
distance seven at length 14 changed among the three rows above. I
checked all three against [The Art of DNA Strings, Table XII](https://www.academia.edu/75932456/The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory).

I checked all 39 records of [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The two length-14 records are RC distances nine and ten, with 52 and
26 representatives. There is no length-17 record.

On December 14, 2026 I checked changed paths across 651
[open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #736. The 65 matching submissions comprise those credited
below plus #60, #98, #302, #371, #396, #455 and #480. None claims
any of the three cells. In particular, [#732](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/732)
reports 6,138 as a comparison trial and claims a different interval.

At distance four I reproduced the reflected checksum search of #715
with 1,200 groups of 128. I also tried varying the labels of the two
middle letters while retaining twelve reflected checksum columns.
At distance seven I rechecked the 640 trial of #732 by expanding its
twelve cosets of the diagonal span of the cyclic shifts of block 89
from #720. The weight-seven slice has 1,280 distinct words, is closed
under block exchange and passes all pair tests. Neither length-14
trial enters the certificates.

## Constructing the words

### Parent and coordinates

Use the generator `1220330221` of [#680](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/680).
Start it at positions 0 through 7 in a zero-filled array of length 17.
For each start use the generator and its image under the substitution
$(0,1,2,3)\mapsto(0,2,3,1)$. Take all binary sums of the resulting
sixteen rows, using XOR on two-bit digits.

Pack the high and low digit bits in masks $a,b$. Position 0 goes to
bit 16, positions 1 through 8 go to bits 0 through 7, and positions
9 through 16 go to bits 15 down to 8. With $H=130557$ and $L=29298$
take

$$
g=(a\mathbin{\&}H)\oplus(b\mathbin{\&}L),\qquad
t=(b\mathbin{\&}H)\oplus(a\mathbin{\&}\neg H).
$$

Here $\neg H$ complements within 17 bits. The two forms distinguish
all four digits at each position. Let $R$ swap the two bytes below
bit 16, fixing that bit. The verifier enumerates 65,536 distinct
$g$ values, all even in weight. Thus $t=p(g)$ is a linear function
on all even masks. It checks $p(Rg)=Rp(g)$ and minimum nonzero
symbol weight eight. By linearity this also gives minimum distance
eight in the parent.

### Orienting the reflected pairs

Keep weight-eight $g$ with $g\ne Rg$. Split them by the high bit
of $g$ (the center class) and the high bit of $p(g)$ (the original
center low bit). Group $g$ and $Rg$ together. Choose one orientation
for each retained pair and erase the center low bit, writing
$u(g)=p(g)\mathbin{\&}65535$.

| Center class | Original low bit for base | Base pairs | Additional pairs | Total |
| --- | ---: | ---: | ---: | ---: |
| AT | 1 | 3,200 | 43 | 3,243 |
| GC | 0 | 2,860 | 36 | 2,896 |

For an oriented mask $g$ read the bit indices in the order
$0,1,\ldots,7,16,15,\ldots,8$. At index $i$ take letter
$2g_i+(u(g)\oplus255)_i$ of ATCG, numbered from zero. Reversing
and complementing this string gives the encoding of $Rg$ with
center low bit one. The byte flip on just one side accounts for
complementation at all sixteen outer positions.

A distance can fall below eight only if the original center letters
differ and the new ones coincide. This requires the same center
class, opposite original low bits and outer distance seven. A
representative and any mate have different center low bits. Two
mates have the distance of their representatives. Thus, within
each class we need only avoid conflicts between representatives
of base pairs and representatives of additional pairs.

### Search and deterministic reconstruction

I used the center choices of [#704](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/704)
and extended the projection search reported in #732. Each candidate
vertex is one orientation of an additional pair. Mark the base
orientations at outer distance seven from that vertex. Remove a
vertex if it marks both orientations of a base pair. Two vertices
are incompatible if they represent the same pair or their marks
jointly forbid both orientations of some base pair.

I searched for mutually compatible sets separately in the two
classes. I grew sets by sampling up to twelve available vertices
and preferring the one with most compatible continuations. At a
local maximum I tried inserting a vertex that displaced one, two
or three chosen vertices, then refilled the set. For the chosen
projection I tried 200 runs of 2,200 steps per class and base bit.
The best choices gave one more AT pair than the 6,138 trial.

The 79 oriented masks in `EXTRAS` specify the result. For each base
pair try the smaller mask first. If any extra would then be too
close, use the larger mask and verify that it fits. The verifier
does not depend on replaying the search.

## Checking every distance

The verifier makes the mates by reversing the literal strings and
substituting TGCA for ACGT. It checks lengths, alphabet, GC counts,
and distinctness across the full union. It compares every word
with its own mate directly.

For each position and each letter, an integer mask marks the earlier
strings with that letter. XOR with the mask of all earlier strings
gives the mismatches against the current letter. The program adds
these mismatch masks using five bit planes. XOR gives the sum bit
and AND propagates a carry to the next plane at the same string
index. Five planes suffice for 17 positions. The union of the
eight and sixteen planes must cover every earlier string. This
tests all 75,368,503 unordered pairs, including the mate pairs.

| Distance | Unordered pairs | Own mate |
| ---: | ---: | ---: |
| 8 | 1,724,132 | 0 |
| 9 | 849,686 | 982 |
| 10 | 7,920,580 | 0 |
| 11 | 3,712,840 | 0 |
| 12 | 22,373,104 | 0 |
| 13 | 8,665,343 | 3,771 |
| 14 | 19,944,618 | 0 |
| 15 | 5,235,190 | 0 |
| 16 | 4,502,204 | 0 |
| 17 | 440,806 | 1,386 |

An independent C++ check encoded the emitted words in ACGT order,
rebuilt the mates, and evaluated the distance of each pair by
counting nonzero two-bit digits of the XOR. Both histograms matched.

## Separate extension check

I also checked maximality outside `run.py`. Each possible RC pair
has one orientation with center low bit zero. Undo the byte flip.
Let $x$ be its sixteen outer GC bits. Weight eight forces $|x|=7$
or 8 and center GC bit $|x|\bmod2$. Write $f(x)$ for the outer low
mask of the parent at that completed GC mask. The completion is
linear, so $f$ is linear. The candidate outer low mask is uniquely
$f(x)\oplus e$ for a 16-bit $e$. The existing words all have $e=0$.

For reproducibility, enumerate displacements $(h,z)$ of two binary
masks on sixteen positions. Their outer distance is the popcount of
$h\mathbin{\mathrm{OR}}z$. Store $h$ in bucket $e=z\oplus f(h)$
in either of two lists.

* The first list takes distances at most six (7,062,925 entries).
* The second takes distance seven with $|h|$ even (12,503,920 entries).

For candidate $(x,e)$ an existing outer mask $x\oplus h$ gives
exactly this displacement by linearity. A first-list hit on either
half of the code rules out the candidate regardless of center.
At distance seven we need identical center letters, which requires
even $|h|$ and a hit on the representative half. An existing word
counts as a hit against itself. For the own-mate test, put
$y=f(x)\oplus e$. The distance is one plus the popcount of
$(x\oplus Rx)\mathbin{\mathrm{OR}}(y\oplus Ry)$.

Of $24310\cdot65536=1593180160$ orientations, 35,212,800 failed
the own-mate test. The first list excluded 1,557,955,398 more and
the second excluded the remaining 11,962. Neither interval endpoint
depends on this separate calculation.

## Integer upper certificate

If there are at least 62,560 representatives, keep any 62,560 and
adjoin their mates. Reverse complementation preserves GC weight and
distance. The RC condition ensures the two halves are disjoint and
separated by distance at least eight. This gives $m=125120$ distinct
words. The proof below applies to any such set, independent of the
construction.

All totals use ordered pairs, including equal words. Let $r$ be the
number of GC positions of the first word that are AT in the second.
The opposite change occurs equally often. There are $u=8-r$ common
GC positions and $v=9-r$ common AT positions. Let $j,t$ count letter
disagreements on these two sets. Distance is $2r+j+t$.

### Positive semidefinite terms

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and $(x)_i$ for a falling
factorial. The three-index kernel vanishes when $a>u$ or $b>v$.
Otherwise its value is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^\ell (-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

Choose disjoint sets of $a$ GC and $b$ AT positions. A feature is
zero on a word if any selected class is wrong. Otherwise multiply
the signs $(-1)^{t_p}$ of the low letter bits at those positions.
From the unused positions choose an ordered list of $\ell$ ordered
pairs of endpoints, with all endpoints distinct. Multiply the feature
by $g_p-g_q$ for each pair $(p,q)$, using the GC indicators of the word.

Sum the products of two words' features over all choices and divide
by $2^\ell$. The signs give the two Krawtchouk factors. A pair of
endpoints contributes positively when it joins a common GC position
to a common AT position. It contributes negatively when it joins
opposite changes of class. Other endpoint pairs give zero. Choosing
the $i$ negative pairs and assigning all endpoints gives the binomial
coefficient and falling factorials. Each pair has two orientations,
accounting for the divisor. Thus the ordered-pair total is a sum of
squares divided by $2^\ell$ and is nonnegative.

### Integer occupancy terms

For a four-index term $(a,b,c,d)$ specify exact letters at $a$ GC
and $b$ AT positions and specify only the classes at another $c$
GC and $d$ AT positions. The kernel counts shared patterns. It is
zero for $a>u$ or $b>v$ and otherwise equals

$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d}.
$$

The counts of possible patterns and total incidences are

$$
P=2^{a+b}\binom{17}{a}\binom{17-a}{b}
\binom{17-a-b}{c}\binom{17-a-b-c}{d},
\qquad Q=m\binom8a\binom9b\binom{8-a}{c}\binom{9-b}{d}.
$$

The kernel total equals the sum of the squares of the pattern
occupancies. Write $Q=qP+e$ with $0\le e<P$. Each integer occupancy
$s$ satisfies $(s-q)(s-q-1)\ge0$. Summing over patterns gives the
lower bound $(P-e)q^2+e(q+1)^2$.

### Strict contradiction

The dictionary `COEFF` has 159 positive semidefinite terms and four
occupancy terms. The search scaled each kernel to diagonal one and
constrained the multipliers to sum to one. The linear program
maximized the guaranteed lower total minus the upper total below.
The weights were then rescaled and rounded to integers. The
verifier checks the resulting inequality using exact arithmetic.

Let $S$ be the combined diagonal value, $B$ the maximum combined
value over the 260 triples with $0\le r\le8$, $0\le j\le8-r$, $0\le t\le9-r$
and $2r+j+t\ge8$, and $H$ the weighted sum of the occupancy lower
bounds. The ordered-pair total must be at least $H$ and at most
$mS+m(m-1)B$. The verifier finds

```text
S                          99999999995292309904
B                               265014252140442
H                     16660806623782305118946560
H - mS - m(m-1)B           37849490708783496320
```

The positive gap excludes 62,560 representatives. I also recovered the
same gap by polynomial multiplication for the sign factors, counting
unordered endpoint matchings before ordering the pairs, and summing
odd increments of squared occupancies.

## Credits

The parent comes from #680 (mrcoven94-30). The orientation method
builds on #704 (mrcoven94-35) and the comparison search of #732
(mrcoven94-54, RC (14, 6, 7)). I adapted the bit-plane checker and
integer dual method from #732 and #728 (mrcoven94-51), using the
length-17 trial multipliers from the work behind #732. The length-14
screens also draw on #715 (mrcoven94-41) and #720 (mrcoven94-46).
The historical and 2026 tables are credited above.

Related submissions include #738 (mrcoven94-57), #734 (mrcoven94-56), #733 (mrcoven94-55),
#731 (mrcoven94-53, RC (13, 3, 6)), #729 (mrcoven94-52),
#727 (mrcoven94-50), #725 (mrcoven94-49), #724 (mrcoven94-48),
#721 (mrcoven94-47), #719 (mrcoven94-45), #713 (mrcoven94-39),
#718 (mrcoven94-44), #717 (mrcoven94-43),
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
