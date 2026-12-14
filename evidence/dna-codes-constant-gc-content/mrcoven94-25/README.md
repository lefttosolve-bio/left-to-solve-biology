# 38,365,184 reverse-complement representatives at (17, 3, 8)

$$
38{,}365{,}184 \le A_4^{\mathrm{GC,RC}}(17,3,8) \le 74{,}987{,}646.
$$

This improves the lower bound by 12,009,664 representatives, or
45.57%, against both tables below. The 76,730,368 words obtained
by adjoining the reverse complements are distinct, have exactly
eight GC letters each and have minimum distance three. The upper
bound follows from an integer association-scheme LP dual. The exact
maximum for this secondary table cell remains open.

## Comparison and scope

| RC cell | Gaborit–King (2010) | Aboluion–Smith–Perkins (2012) | Size needed to exceed this percentage |
| --- | ---: | ---: | ---: |
| (17, 3, 8) | 26,355,520 | 26,355,520 | 38,365,185 |
| (17, 4, 8) | 6,587,200 | 6,587,200 | 9,588,851 |

I read row 17 in the [second Gaborit–King table, June 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
For [Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of Tables 8 and 9](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
That comparison lists 137 ties, 33 improvements and no decreases.
Neither of these two entries appears among the improvements. I use
the reported figures even where the table allows a choice of weight.

I checked all 39 entries in [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
Their lengths range from 7 through 16. On December 14, 2026, I also
checked the READMEs of all 32 [open PRs matching the problem](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+dna-codes-constant-gc-content).
They were #60, #98, #302, #371, #396, #421, #443, #455, #475, #480,
#552, #567, #579, #581, #583, #595, #598, #609, #614, #619, #625,
#630, #636, #640, #646, #647, #650, #652, #656, #659, #662 and #664.
None claimed either cell. The length-17 RC results in #614, #662
and #664 have different distances.

The last column uses $\lfloor B\cdot38365184/26355520\rfloor+1$
for each baseline $B$. Distance three gave the largest percentage
I could certify. The distance-four screening is described below.
Only the distance-three interval is claimed.

## Reproduction and decoding

Run `python -I run.py > result.txt` with Python 3.12. The first line
is a JSON record with an explicit list in dictionary form. The last
line matches `claim.json`. The following decoder needs only the first
line. It streams the representatives in stored order.

```python
import base64
import json
import struct
import zlib

def raw(s):
    return zlib.decompress(base64.b64decode(s, validate=True))

def decode(record):
    words = record["words"]
    low = struct.unpack("<4096H", raw(words["low"]))
    outer = {name: raw(s) for name, s in words["outer"].items()}
    for middle, k, z in words["centers"]:
        for g, b in struct.iter_unpack("<HB", outer[f"{k},{z}"]):
            for t in low[128*b:128*(b+1)]:
                s = "".join("ATCG"[2*((g >> i) & 1) + ((t >> i) & 1)]
                            for i in range(12))
                yield s[:6] + middle + s[6:]

with open("result.txt") as f:
    record = json.loads(f.readline())
for word in decode(record):
    print(word)
```

The 400 literal middle strings index 48 lists of outer blocks by
weight and key. Each three-byte block contains a little-endian
16-bit GC mask followed by a one-byte row number. The low dictionary
lists 32 rows of 128 little-endian 16-bit masks each. Bit zero is
the leftmost outer coordinate. The checker tests every compressed
stream by decoding it before printing.

In the official offline image `lts-biology-run:ba0c7bb96b07`, mounting
only `run.py`, the prescribed command took 1.784 seconds including
startup and printed 113,876 bytes. A second run with the same limits
measured 12,876 KiB peak process RSS using `resource.getrusage` and
returned identical bytes. Both `-O` and `-OO` exited with status 1
and empty stdout. The verifier uses only standard-library Python
and integer arithmetic.

## Construction

Split the 17 positions into a left flank of six, a center of five
and a right flank of six. Join the flanks in that order to form
the twelve outer positions. Represent their letters by two masks
$g,t$ in ATCG order, with letter index $2g_i+t_i$. For a label
array $L$ write $L(g)$ for the XOR of the labels with $g_i=1$.

A center $x$ of weight $k$ carries one key
$z\in\{0,1,2,3,16,17,18,19\}$. Use every outer word satisfying

$$
|g|=8-k,\qquad A(g)\oplus B(t)=z.
$$

The arrays are given in `run.py`. Their design starts with twelve
distinct values $A_i$ from 4 through 15. On each two-bit chunk let
$P$ permute $0,1,2,3$ to $0,2,3,1$, respectively. Take
$B_i=16\oplus A_i\oplus P(A_i)$. Thus the 24 endpoints $A_i$ and
$A_i\oplus B_i$ are all distinct and outside the eight keys.
The keys are closed under XOR and all $B_i$ are also outside them.

Let $R$ reverse twelve bits. The outer mate has masks
$(Rg,4095\oplus Rt)$. The reflected key for a center of weight $k$ is

$$
z'=z\oplus\lfloor z/16\rfloor\oplus 2(k\bmod 2).
$$

Indeed, reflected $A$ labels differ by XOR with 2, reflected $B$
labels differ by XOR with 1 and all twelve $B$ labels XOR to zero.
The top bit of $z$ gives the parity of the low mask. The program
checks the key formula on every block and the low-mask involution
on every dictionary entry.

### Finding the center lists

For each center weight I searched over assignments of a center to
a key together with its reverse complement at the reflected key.
Two assignments conflict if they reuse a center or put two centers
at distance below three at the same key. The endpoint separation
above handles different keys. I used random insertions that remove
conflicting assignments, gradually reducing the chance of accepting
a loss. For weight three I also permuted positions and exchanged
letters within classes in individual lists, then selected four lists
whose unions with their respective mates were pairwise disjoint.
The data in `CENTERS` suffice to reproduce the result without search.

| Center GC count | Centers per key in doubled set | Representative centers | Outer GC masks per center | Representatives |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 4 | 16 | 495 | 1,013,760 |
| 1 | 16 | 64 | 792 | 6,488,064 |
| 2 | 30 | 120 | 924 | 14,192,640 |
| 3 | 30 | 120 | 792 | 12,165,120 |
| 4 | 16 | 64 | 495 | 4,055,040 |
| 5 | 4 | 16 | 220 | 450,560 |

Each mask in the fourth column contributes 128 words for each
representative center. The count of centers is halved only once.

## Exhaustive lower-bound checks

The verifier tests the alphabet, class, complement and mismatch
formulas at all twelve outer coordinates. It constructs both possible
128-letter columns for each coordinate of every dictionary row and
tests every letter and class. Each selected block uses twelve checked
columns of total GC weight $8-k$ per row and five checked middle
letters of weight $k$. Every center occurs once across both halves.
Within one center, distinct high masks separate blocks and the
strictly increasing low lists separate entries. This proves global
distinctness. Reflection of each low list is a bijection onto its
mate list since it is an involution and the sizes agree.

For a pair of centers $x,y$ with keys $z,w$, let their distance be
$b$. An outer difference $(u,v)$ is the XOR of the two mask pairs.
Its distance is $|u\mathbin{\rm OR}v|$, and it must satisfy

$$
A(u)\oplus B(v)=z\oplus w.
$$

If $r=|u|$, the change of outer GC count is one of
$-r,-r+2,\ldots,r$. For centers of weights $k,l$ it must equal
$k-l$. The program enumerates every nonzero outer displacement of
distance one or two, a total of $12\cdot3+\binom{12}{2}9=630$.
For each distance budget and possible change it records every
resulting XOR. Allowing extra changes can only enlarge the forbidden
set.

1. Within one center, a distinct pair needs a nonzero displacement.
   The checker excludes zero XOR at change zero and budget two.
2. For distinct centers it adds the zero displacement. It visits all
   $\binom{800}{2}$ center pairs. Whenever $b<3$ it excludes the
   required XOR at budget $2-b$ and change $k-l$. Larger center
   distances suffice on their own.

The sizes of the checked products sum to 2,943,774,648,342,528
unordered pairs. This includes both orientations of every RC pair.
The verifier also computes every self-distance. For each outer
block it counts the popcounts of
$(g\oplus Rg)\mathbin{\rm OR}(t\oplus4095\oplus Rt)$ over the full
row and adds the actual center distance to the reverse complement.
The counts at distances 3, 5, 7, 9, 11, 13, 15 and 17 are 13,440,
99,840, 733,568, 2,797,056, 7,243,136, 11,751,936, 11,019,904 and
4,706,304. In particular the minimum is attained.

As an independent audit I decoded stdout, indexed the 3,807,232
outer words by direct two-bit ACGT packing and checked the mate
mapping. I looked up every single and double outer substitution
within each list and every single substitution across lists whose
centers can differ in one position. I checked equality of outer
words across lists by uniqueness in the index. The audit reproduced
the self-distance histogram over all 38,365,184 representatives.

## Integer association-scheme LP dual

Any admissible set of representatives gives a doubled code of size
$m=2|C|$. The RC condition separates the two halves and reflection
preserves Hamming distance. We bound every code of weight eight
and distance at least three, without further structure.

For an ordered pair let $r$ count GC positions changing to AT.
Exactly $r$ AT positions change to GC. There are $u=8-r$ common GC
and $v=9-r$ common AT positions. Let $j,t$ count letter mismatches
in these respective common classes. The distance is $2r+j+t$.

### Kernels with nonnegative totals

Choose disjoint sets of $a$ GC and $b$ AT positions. Define a feature
to be zero on words failing those class requirements. Otherwise take
the product of the signs $(-1)^{t_i}$ on the chosen positions, where
$t_i$ is the low bit in ATCG order. On unused positions take an
ordered sequence of $\ell$ disjoint ordered pairs $(p,q)$. Multiply
the feature by $g_p-g_q$ for each pair.

Sum the products of the two words' features over all choices and
divide by $2^\ell$. Its sum over ordered word pairs is a sum of
squares divided by $2^\ell$, hence nonnegative. For $a>u$ or $b>v$
the kernel is zero. Otherwise, with $(x)_i$ the falling factorial and
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$, the kernel is

$$
F_{ab\ell}=K_a(u,j)K_b(v,t)
\sum_{i=0}^\ell(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

The two Krawtchouk factors sum the sign products. Each nonzero pair
factor joins either a common GC to a common AT (positive), or a
GC-to-AT change to an AT-to-GC change (negative). Choose the $i$
negative pairs and assign distinct positions of each kind. The two
orientations per pair cancel the normalizing denominator.

### Dual evaluation

I used a numerical LP to identify candidate tight relations and
solved the resulting equations over the rationals. Clearing the
denominators gives the nonnegative integers in `DUAL`. Each row
fixes $(a,b)$ and starts at $\ell=0$. Omitted entries are zero.
Only the integer certificate is used for verification.

Let $S$ be the weighted sum of the kernels above. The verifier checks
all 309 nonzero coefficients and their index ranges. It evaluates
the diagonal and every one of the 323 relations with $2r+j+t\ge3$,
obtaining

$$
S(0,0,0)=355482549767142604800,\qquad
\max_{2r+j+t\ge3} S(r,j,t)=-2370274099200.
$$

The ordered-pair sum is nonnegative by the feature construction.
For $m>0$ this gives

$$
0\le m\cdot355482549767142604800
      -m(m-1)\cdot2370274099200.
$$

Integer division gives $m\le149{,}975{,}292$, hence
$|C|\le74{,}987{,}646$. The empty code satisfies this as well.
The argument needs only dual feasibility.

## Distance-four comparison

I screened fixed-syndrome binary checksums on all 17 positions, with
one complete low row per included GC mask as in #659. At low rank
$r$ each row contains $2^{17-r}$ words. Rank at least eight gives
at most $24310\cdot256=6{,}223{,}360$ representatives.

At rank seven, if the low labels have a common one bit, low parity
is an affine function of the GC mask. Reverse complement changes
that parity at odd length. Consequently a selected mask must have
odd intersection with a set obtained by XORing a fixed mask and
its reversal. With $h$ the size of that set, the maximum of
$\sum_{i\text{ odd}}\binom hi\binom{17-h}{8-i}$ over even
$0\le h\le16$ is 12,870. This gives at most 6,589,440
representatives, as in the screen of #664.

I also tried seven-bit labels without requiring a common bit.
I used the linear involution $T(v)=v\oplus\lfloor v/16\rfloor$
on mirror pairs, with center labels 0 and 1 for high and low.
I varied the other eight label pairs by simulated annealing over
300 starts of 40,000 steps. I found no array passing both tests
below. These tests give a short explanation of the cutoff for the
full-rank trials.

* A zero XOR of one, two or three low labels at different positions
  rules out even a single full row.
* For positions $i,j$, take one endpoint from each of
  $\{A_i,A_i\oplus B_i\}$ and $\{A_j,A_j\oplus B_j\}$.
  If their XOR is zero or a low label, swapping these two GC bits
  allows a low difference supported there plus at most one other
  position. The complete rows conflict for every such swap.
  The $\binom{15}7=6435$ disjoint pairs of GC masks lose at least
  one mask each. This leaves at most
  $(24310-6435)\cdot512=9{,}152{,}000$ representatives.

Both outcomes fall short of 9,588,851. This comparison concerns
the families and arrays screened. It makes no general upper-bound
claim at distance four.

## Credits

Gaborit–King (2010), Aboluion–Smith–Perkins (2012) and
owhs/DNA_GC_codes_2026 provide the benchmarks. I adapted the
integer kernel evaluation and the distance-four comparison from
[#664 (mrcoven94-23)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/664)
and the association-scheme method of
[#662 (mrcoven94-22)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/662).
The block dictionary follows #659. The endpoint approach draws on
#656 and #636. The five-letter center lists, outer labels and LP
multipliers here are specific to this construction.

Related contributions in this series include
[#659 (mrcoven94-21)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/659),
[#656 (mrcoven94-20)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/656),
[#652 (mrcoven94-19)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/652),
[#650 (mrcoven94-18)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/650),
[#647 (mrcoven94-17)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/647),
[#646 (mrcoven94-16)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/646),
[#640 (mrcoven94-15)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/640),
[#636 (mrcoven94-14)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/636),
[#630 (mrcoven94-13)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/630),
[#625 (mrcoven94-12)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/625),
[#619 (mrcoven94-11)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/619),
[#614 (mrcoven94-10)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/614),
[#609 (mrcoven94-9)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/609),
[#598 (mrcoven94-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/598),
[#595 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/595),
[#583 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/583),
[#581 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/581),
[#579 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/579),
[#567 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/567),
[#552 (marko-vasic-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/552),
[#475 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/475),
[#443 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/443)
and [#421 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421).
