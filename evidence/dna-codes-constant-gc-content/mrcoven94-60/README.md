# 1,196 reverse-complement representatives at (13, 6, 6)

$$
1{,}196 \le A_4^{\mathrm{GC,RC}}(13,6,6) \le 6{,}912.
$$

This improves the lower bound of 924 by **272 representatives (29.44%)**.
The submission claims one secondary table entry. Its exact maximum remains open.

The 1,196 representatives and their reverse complements give 2,392
distinct words of length 13 and GC weight six. Among their 2,859,636
unordered pairs, 118,884 attain distance six. The least distance to
a word's own reverse complement is seven, attained by 166 representatives.

The doubled code is maximal under inclusion. The verifier proves that
every word of length 13 and weight six is within distance five of the
doubled code. The upper certificate applies to every construction at
these parameters.

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The first line
contains the explicit sorted representatives, parameters and counts
indexed by distance starting at zero. The last line matches `claim.json`.

```python
import json

with open("result.txt") as f:
    record, claim = map(json.loads, f)
assert (record["table"], record["n"], record["d"], record["w"]) == ("GC,RC", 13, 6, 6)
assert len(set(record["words"])) == record["size"] == 1196
assert sum(record["self_distances"]) == 1196
assert sum(record["unordered_distances"]) == 2859636
assert claim == {"interval": ["1196", "6912"]}
```

The prescribed offline Docker run used `lts-biology-run:ba0c7bb96b07`
with one CPU and only `run.py` mounted read-only. It took 5.477 seconds
including startup and printed 19,391 bytes. A repeat under the same
limits measured peak process RSS of 27,508 KiB using `resource.getrusage`
on Python 3.12.16 and gave identical stdout. Both `-O` and `-OO` exited
with status 1 and empty stdout.

A separate checker read the printed words, reconstructed their mates,
verified the length, alphabet, weight and distinctness, and compared
the letters of every pair. Both distance histograms agreed. An independent
integer computation using polynomial multiplication and counts of
matchings reproduced the upper certificate's gap.

## Choice of cell

For each cell I used the largest lower bound $B$ in the four sources.
The last column is $\lfloor1196B/924\rfloor+1$, the first size that
would beat the selected ratio. The comparison ranks the trials I found.
Only the first row is submitted.

| RC parameters | 2010 | 2012 | Table XII | owhs 2026 | Trial | Needed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (13, 6, 6) | 924 | 924 | 924 | absent | 1,196 | 1,197 |
| (13, 7, 6) | 206 | 206 | 206 | 209 | 211 | 271 |
| (15, 7, 7) | 1,600 | 1,600 | 1,600 | absent | 1,923 | 2,071 |

I read the second [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
Table 8 of [Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
allows a choice of GC weight. The [accessible article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
omits its numerical cells. I used [Mikhail Levit's comparison of 170 entries](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
All three cells are among the 137 ties. I cross-checked the numbers in
[Limbachiya, Rao and Gupta, The Art of DNA Strings, Table XII, page 12](https://arxiv.org/pdf/1607.00266#page=12).

I checked all 39 entries in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for parameter matches, sizes, distinctness, lengths, alphabets and
weights. Only `GCRC_n13_d7` matches a row. I used its 209 representatives
as the starting point for exchanges at distance seven. At length 15
I used the 1,888-pair trial described in #738 and tried exchanges
with candidates conflicting with at most two original words. I checked
both resulting trial sizes by adjoining mates and testing all distances.

On December 14, 2026 I checked the changed paths of 655
[open pull requests](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #740. I reviewed the 68 matching submission READMEs. They
comprise the 61 credited submissions below plus #60, #98, #302,
#371, #396, #455 and #480. None claims any of the three RC cells.
The comparisons in #731 and #738 accompany claims at (13, 3, 6)
and (15, 8, 7), respectively.

## Construction and verification

Number positions from zero at the left. An integer $z=2^{13}g+t$
encodes the letter at position $i$ by indexing `ATCG` at $2g_i+t_i$
using bits numbered from the low end. The $g$ mask selects GC
positions. Complement flips every bit of $t$.

1. Take `OFFSET` XOR each of the $2^{12}$ combinations of `ROWS`.
   The 4,096 distinct words have 256 class masks with 16 words each.
   The weight-six layer has 136 masks, hence 2,176 words.
2. Generate a group of isometries by reverse complement and XOR
   with `FLIP = 3598`. The flip affects only the low mask and its
   bits are palindromic, so it commutes with reverse complement.
   Each listed orbit has four elements. Remove the 34 orbits in
   `REMOVE` and insert the 88 in `ADD`. Each integer in these
   arrays is the smallest encoding of its orbit. The new size is
   $2176-4\cdot34+4\cdot88=2392$.
3. Keep the lexicographically smaller word from each reverse-complement
   pair. Recompute every mate by literal translation and reversal.
   Verify that the union is disjoint and equals the constructed set.
   Check each string's length, alphabet, GC weight and recovered encoding.
4. Count self-distances letter by letter. For every unordered pair of
   the doubled set count the set bits of
   $(g_1\oplus g_2)\lor(t_1\oplus t_2)$. Each contribution is one
   precisely when the letters differ. The verifier checks each distance
   and both complete histograms.

### Finding the base and the exchanges

I sampled systematic binary subspaces on two aligned six-symbol
blocks and a center. Each symbol uses two bits, and digit zero
occupies the lowest two bits of its block. All additions here are XOR.
For the selected base, start with the seven generators $(p,p,h(p))$
where $p$ runs through the following list and $h$ selects the last
basis coefficient.

```text
641  2434  1284  1672  3472  1568  2624
```

For five independent block sums $a$ in the kernel of $h$ I chose
lifts $(x,x\oplus a,c)$ modulo the first seven generators.

| $a$ | $x$ | $c$ |
| ---: | ---: | ---: |
| 1568 | 2304 | 2 |
| 1672 | 256 | 3 |
| 641 | 1152 | 1 |
| 2196 | 1792 | 0 |
| 2434 | 3840 | 0 |

At each extension I tested every new linear combination of lifts
against the first seven generators' span, requiring at least six
nonzero symbols across the two blocks and center. Translate the
resulting span by $(0,85,2)$. For a digit $q$ of either block, use
its high bit for the GC bit at digit zero and its low bit at digits
one through five. The other bit supplies the low mask, inverted
on the second block. Read the first block in increasing order,
the center as an index in `ATCG`, then the second block in decreasing
order. This gives the offset and twelve differences stored in the
verifier.

I tested different projections and translations, then compared
weight-six layers by the number of additional pairs with few
conflicts. For this layer the search found 104 external pairs with
no conflict, 624 with one, 2,808 with two and 12,360 with three
after screening for self-distance and at most three nearby base
words. These counts cannot simply be added because candidates can
conflict with each other.

I tried subgroups of the 16 low-mask translations preserving the
base, retaining ones stable under reversal. For the winning subgroup,
the search grouped candidates with their translates by 3598 and
their mates, and discarded internally conflicting groups. I made
a graph joining two groups when some pair across them had distance
below six. Starting from the base or a best set so far, I inserted
a group and removed its neighbors, preferring zero or one removal
and occasionally trying two. The best set had 598 groups. The
arrays encode the changes from the base, so reproduction requires
no randomized search.

### Maximality under inclusion

For each class mask $g$ of weight six, split the low mask into five
high bits $h$ and eight low bits $i$. For a codeword with masks $g',t'$,
write $u=g\oplus g'$. If $|u|\ge6$ it cannot cover the query.
Otherwise its high five positions contribute
$k=|u_{\rm high}\lor(h\oplus t'_{\rm high})|$ to the distance.
When $k\le5$ a cached 256-bit set marks exactly the indices $i$ with

$$
|u_{\rm low}\lor(i\oplus t'_{\rm low})|\le5-k.
$$

The verifier takes the union of these sets and checks all 256 bits
are present. Reverse complement pairs $g$ with its reversal. For a
fixed $g$, the flip pairs distinct high parts $h$ and bijects their
low bytes. Both maps preserve the code and distances. Accounting
for these symmetries covers all $\binom{13}{6}2^{13}=14{,}057{,}472$
possible words, including the code itself.

## Exact upper certificate

Suppose there are at least 6,913 representatives. Choose exactly
6,913 and adjoin their reverse complements. The cross-distance
condition prevents any overlap, and reverse complement preserves
distance and GC weight. This gives $m=13826$ ordinary words with
weight six and minimum distance six.

All sums here use ordered pairs including the diagonal. Let $r$
count positions changing from GC to AT, necessarily equal to the
number changing from AT to GC. The common GC and AT sets have
sizes $u=6-r$ and $v=7-r$. Let $j,t$ count disagreements on those
sets. The Hamming distance is $2r+j+t$.

### Positive semidefinite kernels

Define $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$. Write $(s)_k$ for
the falling factorial, zero for $k>s$. A triple $(a,b,\ell)$
in `COEFF` specifies the kernel

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

Both kernel types are zero if $a>u$ or $b>v$. For a triple, select
disjoint sets of $a$ GC and $b$ AT positions, then a list of $\ell$
ordered pairs of unused positions with all endpoints distinct.
Give each word a feature equal to zero for any wrong class on
the selected sets. Otherwise multiply its low-bit signs on those
sets and multiply by $g_p-g_q$ for each ordered pair $(p,q)$.

Sum the products of two words' features over these choices.
The signs on the first sets give the two polynomial coefficients.
A nonzero endpoint product is positive for a common GC paired
with a common AT, negative for opposite class changes. Choose
the $i$ negative pairs and assign distinct endpoints, giving
the falling factorials. There are two orientations per pair.
Dividing by $2^\ell$ yields the displayed kernel. Its total over
the code is a sum of squares divided by $2^\ell$, hence nonnegative.

### Occupancy kernels

For $(a,b,c,d)$ specify letters at $a$ GC and $b$ AT positions
and only the classes at $c$ more GC and $d$ more AT positions.
Two words have the following number of patterns in common.

$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d}.
$$

The number of patterns $P$ and total word-pattern incidences $Q$ are

$$
P=2^{a+b}\binom{13}{a}\binom{13-a}{b}\binom{13-a-b}{c}\binom{13-a-b-c}{d},
\qquad
Q=m\binom6a\binom7b\binom{6-a}c\binom{7-b}d.
$$

The kernel total equals the sum of squared pattern occupancies.
Write $Q=qP+e$ with $0\le e<P$. Each integer occupancy $s$ satisfies
$(s-q)(s-q-1)\ge0$. Summing gives the guaranteed total
$(P-e)q^2+e(q+1)^2$.

| Index | $P$ | $Q$ | $q$ |
| --- | ---: | ---: | ---: |
| (1, 5, 0, 0) | 658,944 | 1,742,076 | 2 |
| (2, 4, 0, 0) | 1,647,360 | 7,258,650 | 4 |
| (3, 3, 0, 0) | 2,196,480 | 9,678,200 | 4 |
| (4, 0, 1, 0) | 102,960 | 414,780 | 4 |
| (5, 0, 0, 0) | 41,184 | 82,956 | 2 |

### Contradiction

I used a numerical linear program to find multipliers. I centered
the kernels by subtracting guaranteed averages over $m^2$ pairs,
normalized each centered diagonal to one and minimized the sum
of nonnegative multipliers subject to every allowed off-diagonal
score being at most $-1$. I updated the trial size, undid the
normalization, scaled by $10^{36}$ and rounded. The verifier uses
only the resulting integers.

The program checks the indices and positive coefficients for 99
Gram kernels and five occupancy kernels. Let $H$ be their weighted
guaranteed total and $S_0$ the combined diagonal score. The verifier
finds the maximum combined score $U$ on all 134 triples with
$0\le r\le6$, $0\le j\le6-r$, $0\le t\le7-r$ and $2r+j+t\ge6$.

```text
S0                   13825904603114355274555020759816766226432
U                    204691281697748923137948045574930432
H                    230286708520934010590662748695572107917000704
H - m S0 - m(m-1) U  4149018363650413369678370350486857449472
```

The strictly positive gap contradicts the upper estimate
$mS_0+m(m-1)U$ on the same total. This excludes 6,913 representatives.

## Credits

The starting point was #738 (mrcoven94-57, (15,8,7) RC), including
its comparison trials and exchange search. The paired-block search
builds on #731 (mrcoven94-53), #727 (mrcoven94-50), #721 (mrcoven94-47)
and #720 (mrcoven94-46). The integer dual and coverage checks adapt
#718 (mrcoven94-44) and #738. Gaborit–King (2010), Aboluion–Smith–Perkins
(2012), Levit, Limbachiya, Rao and Gupta, and owhs/DNA_GC_codes_2026
are linked in the comparison above.

Related submissions include #740 (mrcoven94-59), #739 (mrcoven94-58),
#734 (mrcoven94-56), #733 (mrcoven94-55),
#732 (mrcoven94-54), #729 (mrcoven94-52), #728 (mrcoven94-51),
#725 (mrcoven94-49), #724 (mrcoven94-48), #719 (mrcoven94-45),
#717 (mrcoven94-43), #716 (mrcoven94-42), #715 (mrcoven94-41),
#714 (mrcoven94-40), #713 (mrcoven94-39), #712 (mrcoven94-38),
#707 (mrcoven94-37), #705 (mrcoven94-36), #704 (mrcoven94-35),
#702 (mrcoven94-34), #701 (mrcoven94-33), #686 (mrcoven94-32),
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
