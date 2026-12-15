# 3,294,720 reverse-complement representatives at (15, 3, 7)

$$
3{,}294{,}720 \le A_4^{\mathrm{GC,RC}}(15,3,7) \le 5{,}482{,}416.
$$

The lower endpoint exceeds both historical tables by 1,648,480
representatives, a 100.14% increase. The construction was reported
as a preliminary calculation in #704 (mrcoven94-35), #702 (mrcoven94-34), whose claim
is for distance five. Here I certify the distance-three entry, give
the full word list, count every distance in the doubled code and
supply an integer dual upper certificate. This is the only cell
claimed. Its maximum remains open.

The representatives and their reverse complements give 6,589,440
distinct words. Of their 21,710,356,462,080 unordered pairs,
392,071,680 are at distance three and none are closer. Exactly
3,680 representatives have distance three to their own mates.

## Reproducing the list

Run `python -I run.py > result.txt` under Python 3.12. The last line
matches `claim.json`. The first line supplies the table, parameters,
size, upper endpoint, two histograms indexed from zero and a
dictionary encoding of every representative. This decoder reads
only the output. It needs no checksum labels or search.

```python
import base64
import json
import struct

def decode(record):
    def raw(key):
        return base64.b64decode(record["words"][key], validate=True)
    rows = list(struct.iter_unpack("<512H", raw("rows")))
    for g, index in struct.iter_unpack("<HB", raw("groups")):
        middle = "A" if g.bit_count() == 7 else "C"
        for t in rows[index]:
            outer = "".join("ATCG"[2*((g>>i)&1)+((t>>i)&1)] for i in range(14))
            yield outer[:7] + middle + outer[7:]

with open("result.txt") as f:
    record = json.loads(f.readline())
    claim = json.loads(f.readline())
assert claim == {"interval": ["3294720", "5482416"]}
assert sum(1 for word in decode(record)) == record["size"] == 3294720
```

Each group contains a little-endian 16-bit GC mask and one byte
indexing a row of 512 little-endian 16-bit low masks. There are
6,435 groups and 32 rows. The list uses each mask in its selected
row once. The representative orientation is determined by the
center, which is always A or C.

With only `run.py` mounted, the prescribed offline Docker run in
`lts-biology-run:ba0c7bb96b07` took 13.091 seconds including startup
and emitted 69,863 bytes. A repeat under the same limits with
Python 3.12.16 produced identical output and measured 23,468 KiB
peak process RSS via `resource.getrusage`. Both `-O` and `-OO` exited
with status 1 and empty stdout.

A separate C++ check used only the emitted rows and groups. It
constructed the literal strings and their mates, checked uniqueness
with a bitmap indexed by base-four words and counted self-distances
directly. For each pair of rows it tabulated the multiplicities
of all low XORs. Combining those distributions with the outer GC
XOR and center mismatch for each ordered group pair reproduced all
16 bins of the Python histogram.

## Benchmarks and scope

I used the higher of the two historical lower bounds as the denominator
for each gain. The last column is the smallest size that would exceed
the selected ratio, computed as $\lfloor B\cdot3294720/1646240\rfloor+1$
for that denominator $B$.

| Distance at length 15, weight 7 | Gaborit–King 2010 | Aboluion–Smith–Perkins 2012 | Trial size | Needed |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 1,646,240 | 1,646,240 | 3,294,720 | 3,294,721 |
| 4 | 411,821 | 411,821 | 447,744 | 824,203 |
| 6 | 6,634 | 6,648 | 5,392 | 13,306 |
| 7 | 1,600 | 1,600 | 1,152 | 3,203 |
| 8 | 347 | 410 | 320 | 821 |

I read the [Gaborit–King second table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
[Aboluion, Smith and Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
allow a choice of weight in Table 8. The [available article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
has the caption but omits the numbers. I used [Mikhail Levit's comparison of the 170 cells](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
and checked all five figures against [The Art of DNA Strings, Table XII](https://www.researchgate.net/publication/304759600_The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory).
Only distances six and eight changed among these five.

I checked all 39 entries in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The sole length-15 entry, `GCRC_n15_d8`, has size 395. On December 14,
2026 I inspected the submission READMEs of all 43 [matching open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+dna-codes-constant-gc-content).
They were #60, #98, #302, #371, #396, #421, #443, #455, #475,
#480, #552, #567, #579, #581, #583, #595, #598, #609, #614,
#619, #625, #630, #636, #640, #646, #647, #650, #652, #656,
#659, #662, #664, #667, #668, #672, #674, #675, #677, #680,
#681, #686, #701 and #702. None claims the five entries here.
The other length-15 submissions #371 and #480 cover distance 12.

### Nonlinear packing trials

These comparisons describe the constructions tested. They give no
upper bounds on other constructions.

* For distance four I used the first 14 outer columns of #680, pairing
  positions $i$ and $i\oplus1$ under reversal. For center C I used
  all 3,003 weight-six outer masks with checksum 64 and included their
  G mates. For center A I tried checksums 0 through 127 in order,
  then weight-seven masks in increasing order, with at most one
  checksum per mask. I kept a group and its T mate when neither
  conflicted with an earlier group or the other new group. Testing
  every outer displacement that could give distance below four
  left 495 further groups of 128 representatives each.
* For six through eight I grouped words by a fixed 15-bit GC mask
  and a coset of a binary space on the low bits. In the order used
  for this trial, reversal interchanges the two seven-bit halves
  and fixes bit seven. The space is generated by 21845, 26214 and
  30840, with 32767 added at six and seven. I paired each group
  with its mate and made six greedy sweeps per distance in shuffled
  mask and coset orders. For a GC difference $u$ and a difference
  $v$ of coset representatives I rejected conflicts by minimizing
  $|u\lor(v\oplus b)|$ over the binary space. The table records
  the largest packing found in these sweeps.

## The distance-three construction

Number the 14 outer positions from zero, reading left to right and
skipping the center. The letter at position $i$ is entry $2g_i+t_i$
in ATCG, starting at zero. A GC letter has $g_i=1$. Complementation
flips just $t_i$. For edge $(x_i,y_i)$ in `EDGES`, set
$A_i=x_i$ and $B_i=x_i\oplus y_i$. Write $A(g)$ for the XOR of
the labels selected by the set bits of $g$, and similarly for $B(t)$.

| Center | Outer GC weight | Required $A(g)\oplus B(t)$ |
| --- | ---: | ---: |
| A | 7 | 0 |
| T | 7 | 4 |
| C | 6 | 8 |
| G | 6 | 9 |

The dictionary partitions all 16,384 low masks by $B(t)$ into 32
equal rows. Every allowed $g$ thus has 512 choices per center,
giving $512(\binom{14}7+\binom{14}6)=3294720$ representatives.

For $T(x)=x\oplus\lfloor x/8\rfloor$, reflection sends the high
label to $T(A_i)\oplus4$ and the low label to $T(B_i)$. The low
labels XOR to zero. Thus reversing both masks and complementing
the low mask sends key $z$ to $T(z)\oplus4(|g|\bmod 2)$, as required.
The verifier checks this correspondence directly on decoded groups
and every member of each row. Within a center, groups have different
GC masks, and each row has distinct entries. The four centers separate
the remaining words. The checker reconstructs every literal word,
checks its length, alphabet and GC count, and tests the distance to
its mate as one plus the number of outer coordinates where at least
one bit differs.

### Accounting for all ordered pairs

The distance between two outer words is $|u\lor v|$ for the GC and
low XORs $u,v$. The center adds one if it differs. The verifier counts
all ordered pairs by processing one outer coordinate at a time.
The state records the two GC counts, the XOR of the two checksums
and the distance so far. Each choice of the two GC bits and low XOR
has two realizations. A GC change toggles the checksum difference
by $A_i$ and a low change toggles it by $B_i$. For each pair of
centers the final GC counts and checksum difference are prescribed.
For fixed GC masks and low XOR exactly 512 of the 16,384 first low
masks realize the first key. The second key follows automatically.
Dividing by 32 therefore counts the desired pairs exactly.

The histogram sums to $6589440^2$. As a second check, `check_pairs`
enumerates every XOR capable of giving distance at most three. If
the outer GC counts are $p,q$ and $r=|u|$, the first mask must put
$k=(p+r-q)/2$ ones on the changed coordinates. For each feasible $u$
and each $v$ with the required checksum, the number of ordered pairs
is $512\binom{r}{k}\binom{14-r}{p-k}$. The two counts agree at
distances zero through three, giving 6,589,440, 0, 0 and 784,143,360.

## Integer upper certificate

Suppose there are 5,482,417 representatives, taking a subset if
necessary. Reverse complement is an isometry preserving GC weight.
The distance conditions make the representatives disjoint from
their mates. Adjoining the mates therefore gives $m=10964834$
words of GC weight seven, with minimum distance three.

In an ordered pair let $r$ count GC to AT changes. There are also
$r$ AT to GC changes. Write $u=7-r$ and $v=8-r$ for the two
common class sizes. Within these common parts let $j,t$ count
letter disagreements, respectively. The distance is $2r+j+t$.

### Positive semidefinite kernels

Define $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(x)_i$ denote
a falling factorial. A triple $(a,b,\ell)$ contributes zero if
$a>u$ or $b>v$. Otherwise its kernel is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

To see positivity, extend the two-bit notation to all 15 positions.
Choose disjoint sets of $a$ GC and $b$ AT coordinates and an ordered
list of $\ell$ ordered pairs of unused coordinates with no repetitions.
The feature is zero unless all selected classes agree with the word.
Otherwise multiply the signs $(-1)^{t_i}$ on the selected sets by
the factors $g_i-g_k$ for the ordered pairs $(i,k)$.

Sum the products of features on two words over all choices and divide
by $2^\ell$. The signed choices of the two sets give the two $K$
factors. Each positive pair uses one common GC and one common AT,
while a negative pair uses two opposite changes. Choosing the $i$
negative pairs and assigning their endpoints gives the sum above.
Both orientations give the same product, explaining the divisor.
Summing over ordered word pairs now gives a sum of squares divided
by $2^\ell$, hence a nonnegative total.

### Integer pattern counts

A quadruple $(a,b,c,d)$ specifies exact letters at $a$ GC and $b$ AT
positions and only the classes at $c$ more GC and $d$ more AT
positions. Its kernel counts patterns shared by the two words.
For $a\le u$ and $b\le v$ it is

$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d},
$$

and otherwise zero. The number of patterns $P$ and the total number
of occurrences $Q$ are

$$
P=2^{a+b}\binom{15}{a}\binom{15-a}{b}
\binom{15-a-b}{c}\binom{15-a-b-c}{d},
\qquad
Q=m\binom7a\binom8b\binom{7-a}{c}\binom{8-b}{d}.
$$

Write $Q=qP+e$ with $0\le e<P$. The sum of this kernel over word
pairs is the sum of squared pattern multiplicities. Summing
$(z-q)(z-q-1)\ge0$ over their integer multiplicities $z$ shows
that this total is at least $(P-e)q^2+e(q+1)^2$.

### Exact contradiction

I found weights by numerical linear programming during discovery.
For each trial size I centered each kernel by subtracting its
guaranteed total divided by the square of the trial size. I normalized
by the centered diagonal, minimized the combined diagonal subject
to off-diagonal scores at most $-1$, and updated the size. After
undoing normalization I scaled by $10^{36}$ and rounded. Only integer
weights and the original kernels enter verification.

Let $S$ be the combined kernel, $H$ its guaranteed total and $U$ its
largest score at distance at least three. The checker validates
223 positive semidefinite terms and two pattern terms with positive
integer coefficients. It evaluates the diagonal and all 233 allowed
off-diagonal types. The results are

```text
S(0,0,0)                   10964832379880454689990499476664541620731904
U                          136674723101463841137604516812685312
H - m S(0,0,0) - m(m-1) U  18543054319320316250531835913476402017468416
```

The positive last value contradicts the upper estimate on the sum
over the $m$ diagonal and $m(m-1)$ off-diagonal pairs. This proves
the stated upper endpoint.

## Credits

The checksum construction comes from [#702 (mrcoven94-34), (15,5,7) RC](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/702)
and the center method of #668. The proof and checks also build on
[#701 (mrcoven94-33), (20,10,10) RC](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/701),
#686 (mrcoven94-32), #681 (mrcoven94-31), #680 (mrcoven94-30)
and #650 (mrcoven94-18). I used the Gaborit–King (2010) and
Aboluion–Smith–Perkins (2012) tables and owhs/DNA_GC_codes_2026
linked above for the comparison.

Related certificates include #677 (mrcoven94-29), #675 (mrcoven94-28),
#674 (mrcoven94-27), #672 (mrcoven94-26), #668 (mrcoven94-25),
#667 (mrcoven94-24), #664 (mrcoven94-23), #662 (mrcoven94-22),
#659 (mrcoven94-21), #656 (mrcoven94-20), #652 (mrcoven94-19),
#647 (mrcoven94-17), #646 (mrcoven94-16), #640 (mrcoven94-15),
#636 (mrcoven94-14), #630 (mrcoven94-13), #625 (mrcoven94-12),
#619 (mrcoven94-11), #614 (mrcoven94-10), #609 (mrcoven94-9),
#598 (mrcoven94-8), #595 (mrcoven94-7), #583 (mrcoven94-6),
#581 (mrcoven94-5), #579 (mrcoven94-4), #567 (mrcoven94-3),
#475 (mrcoven94-2), #421 (mrcoven94-1), #552 (marko-vasic-1)
and #443 (Nyovelt-1).
