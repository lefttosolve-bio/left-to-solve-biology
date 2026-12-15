# 6,604,800 ordinary constant-GC words at (15, 3, 7)

$$
6{,}604{,}800 \le A_4^{\mathrm{GC}}(15,3,7) \le 10{,}964{,}832.
$$

This improves the first Gaborit–King table and twice the construction
in [#705](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/705)
by **15,360 words (+0.2331%)**. The only claim is for ordinary GC
at length 15, distance three and GC weight seven. There is no
reverse-complement requirement. The maximum remains open.

The construction replaces one group per GC mask on a 495-mask subset
with two groups on 255 masks and none on the other 240. Each group
has 1,024 words. Every omitted word of the prescribed length and
weight lies within distance two of the resulting code.

## Reproduction

Run `python -I run.py > result.txt` under Python 3.12. The program
uses standard-library integer arithmetic and takes no input. Its
first JSON line contains the parameters, a lossless dictionary of
the complete word list, verification counts and dual totals. Its
second line matches `claim.json`.

```json
{"interval": ["6604800", "10964832"]}
```

This standalone reader recovers each literal word from stdout alone.
A group stores a little-endian 16-bit GC mask and one byte indexing
a row of 1,024 little-endian 16-bit low masks.

```python
import base64
import json
import struct

def decode(words):
    def unpack(name, fmt):
        data = base64.b64decode(words[name], validate=True)
        return struct.iter_unpack(fmt, data)
    rows = list(unpack("rows", "<1024H"))
    for g, key in unpack("groups", "<HB"):
        for t in rows[key]:
            yield "".join("ATCG"[2*((g >> i) & 1) + ((t >> i) & 1)]
                          for i in range(15))

with open("result.txt") as stream:
    record, claim = map(json.loads, stream)
assert (record["table"], record["n"], record["d"], record["w"]) == ("GC", 15, 3, 7)
assert sum(1 for word in decode(record["words"])) == record["size"] == 6604800
assert claim == {"interval": ["6604800", "10964832"]}
```

In the official offline one-CPU image `lts-biology-run:ba0c7bb96b07`
with only `run.py` mounted read-only, the run took 4.749 seconds
including startup and printed 113,827 bytes. A repeat measured
15,504 KiB peak process RSS with `resource.getrusage` on Python
3.12.16 and gave byte-identical output. Both `-O` and `-OO` exited
1 with empty stdout.

## Comparison

For each trial I used the largest comparison in its row. An RC code
that tests every word against its own mate can be doubled by adjoining
all reverse complements. The RC inequalities separate the two halves
and the reverse-complement map preserves distance within the new half.

| Distance | Ordinary GK | Twice ASP and twice survey RC | Twice owhs RC | Twice open RC | Best trial |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 6,589,440 | 3,292,480 | none | 6,589,440 (#705) | **6,604,800** |
| 4 | 1,647,360 | 823,642 | none | 1,414,144 (#727) | 1,647,360 |
| 7 | 6,960 | 3,200 | none | none | 6,960 |
| 8 | 1,920 | 820 | 790 | 1,024 (#738) | 1,920 |

The original distance-three checksum trial tied the record. A
quaternary ovoid check matrix at four and translated projections
of punctured or shortened quaternary parents at seven and eight
also gave ties. Only the distance-three replacement below improved
a row. This comparison covers the constructions tested.

The [June 23, 2010 Gaborit–King first table](https://rambutan.umassmed.edu/king/dnacodes.html)
attributes the first two entries to Gaborit and King, seven to
Montemanni and Smith, and eight to
[Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
I checked [Aboluion, Smith and Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
indirectly using [Mikhail Levit's comparison of all 170 transcribed entries](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
Among the four rows only distance eight changed from the GK RC table.
In [Limbachiya, Rao and Gupta, The Art of DNA Strings](https://arxiv.org/pdf/1607.00266#page=10),
Table XI indexes bound methods. Table XII gives the same four RC
values as ASP. Table XIII starts at distance ten.

I checked all 39 entries in [owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The sole length-15 entry is RC at distance eight with 395 words.
On December 14, 2026 I checked the changed paths of 703
[open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #790 and the 105 matching submission READMEs. I found
no ordinary claim in these four cells. The RC submissions were
[#705](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/705),
[#727](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/727)
and [#738](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/738).

## Construction

Use bit zero for the first position. For masks $g,t$ the letter
at position $i$ is entry $2g_i+t_i$ of zero-based ATCG. Write
$A(g),B(t)$ for the XORs of selected columns in the arrays in
`run.py`. A key $z$ at $g$ includes all $t$ satisfying
$B(t)=A(g)\oplus z$. Each of the 32 possible right sides has
1,024 preimages. The output stores the right side as the row index.

Start with key zero on each of the $\binom{15}{7}=6435$ masks.
For masks containing positions 0, 1 and 2, count selected positions
among $4,6,8,10,12,14$. If this count is even, take both keys 0
and 16. If odd, take neither. Of the $\binom{12}{4}=495$ affected
masks the even cases number
$2\binom64+\binom62^2=255$. Thus the size is
$(6435-495+2\cdot255)\cdot1024=6{,}604{,}800$.

### Why the replacement works

I searched for cycles on the nonzero four-bit vectors such that
the edge XORs use all 15 nonzero values exactly once. These cycles
are read cyclically, with one position assigned to each outgoing
edge in the order shown.

```text
(1, 2, 3)  (4, 8, 5, 10)  (6, 12, 7, 15)  (9, 13, 11, 14)
```

At each vertex use two labels, its value and that value plus 16.
The outgoing edge starts at the label with high bit equal to the
vertex's index modulo two within its cycle, starting at zero.
The incoming edge ends at the other label. For edge $i$, $A_i$ is
its starting label and $B_i$ is the XOR of its endpoints.

Within one GC mask a low difference of weight one or two has
nonzero low four checksum bits since the projected $B_i$ are
distinct and nonzero. It cannot give key difference 0 or 16.
Two different GC masks at distance below three must exchange a
single pair of positions $i,j$. To violate distance three the low
masks must agree off those positions. The key difference must then
equal the XOR of an endpoint of edge $i$ and one of edge $j$.
All 30 labels are distinct, ruling out key difference zero.
Difference 16 requires adjacent edges of a cycle. If one mask
has key 16 the triangle is full, so no swap inside it is possible.
A swap on a four-cycle preserves the full triangle and reverses
the tested parity. The other mask therefore has no selected key.

### Verification on the decoded dictionary

The checker decodes both arrays, tests all row memberships and
checks distinctness within rows and among group descriptors.
It constructs every literal string in three five-letter pieces,
checks the piece map is bijective, and tests length, alphabet and
GC weight on every string. A string determines $g,t$, hence its
unique row $B(t)$ and unique group.

For each pair of groups put $u=g\oplus h$. A low difference $v$
gives distance $|u\mathbin{\mathrm{OR}}v|$. The 20,617,470 group
pairs with $|u|>3$ already exceed three. For the other 180,555
pairs the verifier tests every low difference in the row indexed by
the XOR of the two row indices, caching 172 distinct cases. Each
difference occurs 1,024 times since fixing either low mask determines
the other. Within a group each nonzero difference of checksum zero
occurs 512 times unordered. This checks all 21,811,688,217,600
unordered pairs, including 438,666,240 at distance three.

For maximality, from each group mark the low rows reachable by up
to two low flips on the same GC mask, or by one GC swap and any low
flips confined to its two positions. Translation by a fixed low
difference reaches an entire row. The marks cover every row for
every weight-seven mask, blocking all 204,257,280 outside words.

A separate C++ audit unpacked the dictionary, used a bitmap for
uniqueness and tabulated low differences by enumerating every pair
of entries for each pair of rows. The pair totals agreed.

## Integer association-scheme upper certificate

Take any $m=10{,}964{,}833$ words from a hypothetical larger code.
Sum kernels over ordered pairs including the diagonal. If $r$ GC
positions change to AT, exactly $r$ change in the reverse direction.
Write $u=7-r,v=8-r$ for the common GC and AT counts and $j,t$ for
the disagreements in those respective classes. Distance is $2r+j+t$.

### Positive semidefinite terms

Set $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and use falling factorials
$(x)_s$. For a triple $(a,b,\ell)$ the kernel is zero when $a>u$
or $b>v$. Otherwise it is

$$
K_a(u,j)K_b(v,t)\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

Choose $a$ GC positions and $b$ AT positions disjointly. A word
failing those classes has feature zero. Otherwise multiply its
low-bit signs $(-1)^{t_p}$ there and multiply by $g_p-g_q$ for
each of $\ell$ ordered pairs of unused positions, with all
endpoints distinct and pairs in sequence.

Sum the products of the two words' features over all choices.
The sign sums give the two $K$ factors. A positive contrast joins
common GC to common AT. A negative contrast joins opposite class
changes. Choosing the $i$ negative contrasts and filling endpoints
without replacement gives the sum above after dividing out the
$2^\ell$ orientations. Thus the kernel is a scaled Gram matrix
and its total is nonnegative.

### Occupancy terms

For $(a,b,c,d)$ specify exact letters on $a$ GC and $b$ AT positions
and only class on another $c$ GC and $d$ AT positions. The number
of patterns shared by two words is zero for impossible choices and
otherwise equals

$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{c}\binom{v-b}{d}.
$$

There are $P$ patterns and $L$ total hits, where

$$
P=2^{a+b}\binom{15}a\binom{15-a}b\binom{15-a-b}c\binom{15-a-b-c}d,
\qquad L=m\binom7a\binom8b\binom{7-a}c\binom{8-b}d.
$$

The kernel total is the sum of squared occupancies. Moving a hit
from a larger count to a smaller one decreases this sum whenever
they differ by at least two. For $L=qP+e$ with $0\le e<P$ the
minimum is $(P-e)q^2+e(q+1)^2$.

### Excluding the next size

Numerical linear programming supplied candidate weights during
discovery. The certificate checks all 222 PSD and three occupancy
terms with positive integer multipliers. Let $S$ denote the weighted
kernel, $T$ its diagonal, $U$ its maximum on the 233 relation types
with distance at least three and $H$ the weighted occupancy minimum.
The code would require $H\le mT+m(m-1)U$. Exact evaluation gives

```text
T             25529489756469233568075706184808
U             318220633792257453064192
H             318185498030002746566675947742816414184
mT+m(m-1)U    318185479473044729656411728201987027816
gap           18556958016910264219540829386368
```

The positive gap excludes $m$ and all larger sizes by taking subsets.
An independent calculation using polynomial multiplication, recursive
contrast counts and the occupancy formula $(2q+1)L-q(q+1)P$
reproduced the gap.

## Credits

I used the dictionary precedent of #705, the group verification
approach in #785 and the asymmetric kernel implementation of #749.
The earlier submissions below provided comparison bounds, search
ideas and certificate methods for the
[constant-GC problem](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/main/problems/dna-codes-constant-gc-content.json).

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
