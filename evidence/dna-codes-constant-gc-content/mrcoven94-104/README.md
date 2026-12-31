# 1,788,928 ordinary constant-GC words at (14, 3, 7)

$$
\boxed{1{,}788{,}928 \le A_4^{\mathrm{GC}}(14,3,7) \le 3{,}095{,}640}
$$

This submission claims one entry in the first table. Each word has
length 14 and exactly seven letters in C or G. The minimum Hamming
distance is three. There is no reverse-complement condition. The exact
maximum remains open.

The construction adds **52,800 words (3.0413%)** to the 1,736,128
obtained by doubling [#715](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/715).
It adds **251,392 words (16.3503%)** to the 2010 first table.
The verifier also proves that even replacing arbitrarily many words
from any five of its 1,747 groups cannot increase the size.

## Reproduction

Run `python -I run.py > result.txt` under Python 3.12. The program uses
only standard-library integer arithmetic and takes no input. Its first
line gives the complete word list in dictionary form, the parameters,
the histogram indexed by distance, the exchange check and the upper
certificate. Its last line matches `claim.json` exactly.

```json
{"interval": ["1788928", "3095640"]}
```

This decoder reads the literal words from stdout alone. Each group has
four hexadecimal digits for its GC mask and one for a row number.
Each row lists 1,024 low masks of four hexadecimal digits apiece.
Bit zero is the leftmost letter.

```python
import json

def decode(data):
    rows = [[int(row[i:i+4], 16) for i in range(0, len(row), 4)]
            for row in data["rows"]]
    s = data["groups"]
    for i in range(0, len(s), 5):
        g, key = int(s[i:i+4], 16), int(s[i+4], 16)
        for t in rows[key]:
            yield "".join("ATCG"[2*((g >> j) & 1) + ((t >> j) & 1)]
                          for j in range(14))

with open("result.txt") as stream:
    record, claim = map(json.loads, stream)
assert (record["table"], record["n"], record["d"], record["w"]) == ("GC", 14, 3, 7)
assert sum(1 for _ in decode(record["words"])) == record["size"] == 1788928
assert sum(record["unordered_distances"]) == 1600130800128
assert claim == {"interval": ["1788928", "3095640"]}
```

With only `run.py` mounted in `lts-biology-run:ba0c7bb96b07`, the
offline read-only one-CPU Docker run took 8.139 seconds including startup
and printed 74,997 bytes. An instrumented repeat under the same limits
on Python 3.12.16 took 8.900 seconds and measured 23,084 KiB peak process
RSS with `resource.getrusage`. Both outputs agreed byte for byte.
Both `-O` and `-OO` exited 1 with empty stdout.

## Comparison across the five ordinary entries

I ranked each trial against the largest comparison in its row. The last
column gives the smallest size that would strictly beat the selected
ratio of 1,788,928 to 1,736,128. The ranking is limited to the searches
described here. It does not establish the best possible gain.

| Distance | GK ordinary | Twice ASP | Twice open RC | Best trial | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 1,537,536 | 1,537,536 | 1,736,128 (#715) | **1,788,928** | 1,788,929 |
| 4 | 439,296 | 384,384 | none | 439,296 | 452,657 |
| 5 | 28,032 | 23,756 | 54,912 (#713) | 54,912 | 56,583 |
| 7 | 1,856 | 1,592 | none | 1,856 | 1,913 |
| 8 | 512 | 416 | 640 (#721) | 640 | 660 |

The [Gaborit–King tables of June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
mark the distance-three entry with c. The other four entries carry x
for [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
I checked [Aboluion–Smith–Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
indirectly using [Mikhail Levit's comparison of its transcription with the GK RC table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
I kept their values for comparison even where ASP permits other GC weights.

For an RC code at the given weight, adjoining its reverse complements
doubles its size. The RC condition separates the halves, including each
word from its own mate. The map preserves GC count and Hamming distance.
I checked all 39 records and 36,696 listed words in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, distinctness, alphabet, length, GC weight and distance,
including the mates for RC entries. None covers these five rows.

On December 14, 2026 I screened changed paths for all 710
[open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #797 and checked the 110 matching submission summaries.
None claimed one of the five ordinary entries. The relevant RC
claims are [#715](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/715),
[#713](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/713)
and [#721](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/721).

### Screening constructions

At distances three through five I repeated the two-column checks of
#780 and #796. At each position take the three nonzero binary sums
of the two columns. I tested that choosing one of these at each of
one to $d-1$ distinct positions always gives nonzero XOR. For every
linear functional nonzero on each column plane, use the nonzero
column it kills as the low column. Count weight-seven masks by
syndrome modulo the low span and multiply by the low kernel size.

* At three the columns were $32+i$ and $16\oplus i\oplus xi$ for
  $0\le i<14$, with $xi$ computed modulo $x^4+x+1$. This yielded
  1,757,184 before the new construction below.
* At four I used the first 14 affine ovoid points of #707 in
  lexicographic order, with multipliers one and a primitive element
  of the four-element field. At five I used the eleven-bit checks
  of #713. The three cases had 3, 9 and 18 eligible functionals.

At seven I tested both seven-position blocks of #754 with independent
invertible two-by-two matrices on the two cubic constituents over the
eight-element field. Of $504^2$ pairs, 3,528 passed the distance test.
At eight I tested the ten generators of #721. For each parent I tried
GC forms with zero column sum and all translations, counting the middle
layer by binary character sums as in #796.

I also used the [18-coordinate GF(4) generator from the code tables](https://www.codetables.de/BKLC/BKLC.php?q=4&n=15&k=6)
of MacWilliams, Odlyzko, Sloane and Ward. Shortening three coordinates
and puncturing a fourth gave 12,240 choices at seven. Shortening four
gave 3,060 choices at eight. The respective best layers in this screen
were 1,856 and 528.

## Construction at distance three

Each group fixes a GC mask $g$ and a four-bit checksum $s$.
Write $B(t)$ for the XOR of the entries of the following row selected
by the set bits of $t$.

```text
B   1  3  6  4  11  13  15  9  10  5  7  8  12  2
```

Take every $t$ with $B(t)=s$. At position $i$ the letter is entry
$2g_i+t_i$ of the zero-based string ATCG. The final group list is in
`GROUPS`. The search is unnecessary for verification.

### How the groups were found

I adapted the edge labels of #791 to three cycles of length four
and two isolated edges. Read the cycles in order, including the
closing edge. Each edge gives one coordinate.

```text
cycles   (0,1,2,4)   (3,8,5,10)   (6,12,9,14)
edges    (7,11)      (13,15)
```

Write $A_i$ for the first endpoint and $B_i$ for the XOR of the
two endpoints. The search key is $z=s\oplus A(g)$, where $A(g)$
uses the same subset convention as $B(t)$. Two groups on distinct
masks can conflict only when the masks exchange two positions
$i,j$. In that case the low difference must be confined to these
two positions to give distance below three. Equivalently the key
difference must be the XOR of one endpoint from each edge.

For key zero this forbids just swaps of incident edges. Partition
masks by the number of selected edges in each cycle and each
isolated edge. In each part a forbidden swap reverses the parity
of the count on alternating cycle edges. Selecting the larger
parity class in each part gives 1,736 groups. Fourteen parts have
a strict majority and 60 are tied.

I screened 192 edge arrangements with the first cycle fixed, keeping
distinct nonzero edge XORs. For the displayed arrangement I found
112 possible extra groups with nonzero key, each imposing consistent
choices on the tied parts. A clique search selected ten with compatible
choices and no mutual conflicts. Local search then inserted groups,
removed conflicting groups and temporarily blocked their reinsertion.
This raised the count from 1,746 to 1,747.

### Checking every pair

The decoder verifies that the 16 rows partition the 14-bit low masks
by checksum, each with 1,024 entries. It checks that the 1,747 GC
masks are distinct. The two seven-letter halves are encoded bijectively.
The verifier constructs every string and checks its length, alphabet
and GC count. A string recovers both masks, so no string is repeated.

For a pair of groups let $u$ be the XOR of the GC masks. If the
low masks differ by $v$, their distance is the bit count of
$u\mathbin{\mathrm{OR}}v$. Between groups with checksums $s,s'$,
every $v$ in row $s\oplus s'$ occurs exactly 1,024 times, since
each first low mask determines the second. Within a group, every
nonzero difference in row zero occurs 512 times unordered.

The program aggregates the group pairs into 52,849 classes with
equal $u$ and checksum difference. It evaluates every low difference
in each class. Of the 1,600,130,800,128 unordered pairs, 102,716,416
attain distance three and none are closer. A separate C++ audit marked
each decoded string in a bitmap and enumerated every ordered pair
of low masks for all 256 row pairs. It reproduced the histogram.

### Exchanges touching at most five groups

For each of the 3,432 possible GC masks and each of the 16 rows, mark
the selected groups reachable within distance two. On the same GC
mask, zero, one or two low flips reach every checksum. On a different
mask the only possible class change is a swap, with either low bit
at each of its two positions. Each mark supplies a fixed XOR map
sending the entire candidate row bijectively to a selected group
within distance two. Every row has a mark, proving maximality.

Suppose deletions touch at most five selected groups. Ignore any
deleted words that are reinserted by cancelling those deletions.
Each outside row used for insertion must have its whole neighborhood
among the touched groups. The checker counts the outside rows whose
neighborhoods lie in each connected union of at most five groups,
counting repeated neighborhoods separately. Connectivity here means
that successive neighborhoods can be added with nonempty intersection
with the union so far.

| Union size | Connected unions tested | Most rows contained |
| ---: | ---: | ---: |
| 1 | 20 | 1 |
| 2 | 150 | 2 |
| 3 | 795 | 3 |
| 4 | 3,377 | 4 |
| 5 | 11,109 | 5 |

For any subset of candidate rows, split the neighborhood union into
connected components and add these inequalities. There are at least
as many neighboring groups as rows. Hall's theorem therefore assigns
each used row a distinct neighboring group. Within each assignment
the fixed XOR map injects the inserted words into deleted words.
The images are disjoint across assignments, proving no net gain.

## Integer upper certificate

From any hypothetical larger code take exactly $m=3{,}095{,}641$
words. Sum over ordered pairs including the diagonal. If $r$ positions
change from GC to AT, the same number change from AT to GC. Each
class has $u=7-r$ common positions. Let $j,t$ be the respective
numbers of letter disagreements within common GC and common AT.
Distance is $2r+j+t$.

### Association-scheme kernels

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(x)_h$ denote
a falling factorial. For index $(a,b,\ell)$ take zero if
$u<\max(a,b)$ and otherwise use

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2 .
$$

For the Gram representation, choose disjoint sets of $a$ GC and
$b$ AT positions. Assign a word zero if these classes fail.
Otherwise multiply its low-bit signs on those positions. On the
remaining coordinates choose a list of $\ell$ ordered pairs with
all endpoints distinct. Multiply the feature by $g_p-g_q$ for each
pair $(p,q)$ in the list.

Sum products of two words' features over all choices and divide
by $2^\ell$ for orientations. The sign sums give the two Krawtchouk
coefficients. A positive contrast joins common GC to common AT.
A negative contrast joins opposite class changes. Choosing which
contrasts are negative and filling their endpoints and the remaining
endpoints without replacement gives the formula. Each kernel total
is a positive multiple of a sum of squares.

### Integer occupancy

A quadruple $(a,b,c,d)$ specifies exact letters on $a$ GC and $b$ AT
positions and just classes on $c$ further GC and $d$ further AT
positions, all disjoint. The shared pattern count is zero for
impossible choices and otherwise equals

$$
\binom{u-j}a\binom{u-t}b\binom{u-a}c\binom{u-b}d.
$$

The number of patterns $P$ and total incidences $Q$ are

$$
P=2^{a+b}\binom{14}a\binom{14-a}b\binom{14-a-b}c\binom{14-a-b-c}d,
\qquad Q=m\binom7a\binom7b\binom{7-a}c\binom{7-b}d.
$$

Summing the kernel gives the sum of squared occupancies. Write
$Q=qP+e$ with $0\le e<P$. For each integer occupancy $h$ we have
$(h-q)(h-q-1)\ge0$. Summing gives the floor
$(P-e)q^2+e(q+1)^2$.

### Parity at odd size

For each index the verifier adds both orientations $(j,t)$ and
$(t,j)$ before multiplying by its weight. Let $w(a,b)$ be the
coefficient of $(a,b,0)$ in `COEFF`, zero if absent. The effective
weight for a fixed designated GC and AT split is
$w(a,b)+w(b,a)$, including both copies when $a=b$.

Fix any set of $k$ sign positions. Split the $m$ words according
to the GC and AT assignment on that set. Since $m$ is odd, some
assignment has an odd number of words. Its sum of low-bit sign
products is odd as well. Its square contributes at least one
before weighting. For $\ell=0$ there is no orientation divisor.
Distinct sign sets give distinct squares. Thus the PSD terms
alone contribute at least

$$
\sum_{k=1}^{14}\binom{14}k
\min_{a+b=k,\ 0\le a,b\le7}\bigl(w(a,b)+w(b,a)\bigr)
=172{,}194{,}552{,}633{,}600 .
$$

### Contradiction

I used numerical linear programming to find a candidate dual,
normalized by the diagonal, then recovered rational weights and
cleared denominators. The verifier uses 100 integer PSD weights and
one integer occupancy weight at $(5,2,1,0)$. It checks all 197
allowed off-diagonal types. The diagonal is 3,303,011,096,985,600
and the maximum off-diagonal value is zero.

```text
Weighted occupancy floor    10,224,936,430,218,923,212,800
Parity contribution                   172,194,552,633,600
Upper limit from diagonal   10,224,936,575,283,599,769,600
Excess                                 27,129,876,076,800
```

The lower total exceeds the upper limit, excluding $m$ and all
larger sizes. The parity term is needed here. The same weights
without it already exclude 3,095,642. An independent calculation
multiplied sign polynomials, recursed on the first contrast pair,
used $(2q+1)Q-q(q+1)P$ for the occupancy floor and enumerated
the nonempty sign sets. It reproduced the excess.

## Credits

The checksum search builds on #715 and #791. The comparison screens
and integer kernels draw on #780 and [#796 (mrcoven94-100)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/796),
which treats ordinary $A_4^{\mathrm{GC}}(14,9,7)$. The subsequent
#797 (mrcoven94-101) treats a different length. Earlier work includes
#793 (mrcoven94-99), #792 (mrcoven94-98), #791 (mrcoven94-97),
#790 (mrcoven94-96), #789 (mrcoven94-95), #788 (mrcoven94-94),
#785 (mrcoven94-93), #784 (mrcoven94-92),
#783 (mrcoven94-91), #782 (mrcoven94-90), #780 (mrcoven94-89),
#779 (mrcoven94-88), #777 (mrcoven94-87), #776 (mrcoven94-86),
#774 (mrcoven94-85), #773 (mrcoven94-84), #772 (mrcoven94-83),
#770 (mrcoven94-82), #768 (mrcoven94-81), #767 (mrcoven94-80),
#766 (mrcoven94-79), #765 (mrcoven94-78), #764 (mrcoven94-77),
#763 (mrcoven94-76), #762 (mrcoven94-75), #760 (mrcoven94-74),
#759 (mrcoven94-73), #758 (mrcoven94-72), #756 (mrcoven94-71),
#754 (mrcoven94-70), #753 (mrcoven94-69), #751 (mrcoven94-68),
#750 (mrcoven94-67), #749 (mrcoven94-66), #747 (mrcoven94-65),
#746 (mrcoven94-64), #745 (mrcoven94-63), #744 (mrcoven94-62),
#742 (mrcoven94-61), #741 (mrcoven94-60), #740 (mrcoven94-59),
#739 (mrcoven94-58), #738 (mrcoven94-57), #734 (mrcoven94-56),
#733 (mrcoven94-55), #732 (mrcoven94-54), #731 (mrcoven94-53),
#729 (mrcoven94-52), #728 (mrcoven94-51), #727 (mrcoven94-50),
#725 (mrcoven94-49), #724 (mrcoven94-48), #721 (mrcoven94-47),
#720 (mrcoven94-46), #719 (mrcoven94-45), #718 (mrcoven94-44),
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
#579 (mrcoven94-4), #567 (mrcoven94-3), #552 (marko-vasic-1),
#475 (mrcoven94-2), #443 (Nyovelt-1), #421 (mrcoven94-1).
