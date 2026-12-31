# 2,020,671,488 reverse-complement representatives at (20, 3, 10)

$$
2{,}020{,}671{,}488 \le A_4^{\mathrm{GC,RC}}(20,3,10)
\le 4{,}033{,}383{,}077.
$$

The construction adds 1,263,910,912 representatives. Each has length
20 and ten letters in C or G. The 4,041,342,976 representatives and
mates together have minimum Hamming distance three. This improves one
secondary table cell. The maximum remains open.

| Comparison for length 20, distance 3 | Lower bound | Increase |
| --- | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 756,760,576 | 167.0% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 756,760,576 | 167.0% |

The [accessible 2012 text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
omits the numerical cells. [Mikhail Levit's comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
covers all 170 entries and gives no change at (20, 3).
[The Art of DNA Strings, Table XII](https://www.researchgate.net/publication/304759600_The_Art_of_DNA_Strings_Sixteen_Years_of_DNA_Coding_Theory)
also reports 756,760,576. Even a 500% increase would require
4,540,563,456 representatives, exceeding the upper endpoint proved below.

## Reproduce the list

Run `python -I run.py > result.txt` with Python 3.12. The verifier
uses standard-library integers and takes no input. The last JSON line
matches `claim.json`. The first line gives the parameters, a compressed
list of every representative and the ordered distance histogram of the
doubled code.

Each four-byte record contains a three-byte GC mask and a one-byte
dictionary index. Dictionary entries store increasing lists of low masks
by three-byte differences from the previous mask, starting at zero.
All integers are little-endian. Bit zero is the leftmost letter. The
following decoder uses only that output.

```python
import base64
import json
import zlib
from itertools import accumulate

def raw(s):
    return zlib.decompress(base64.b64decode(s, validate=True))

def read24(b, j):
    return int.from_bytes(b[j:j+3], "little")

def decode(record):
    words = record["words"]
    blocks = []
    for s in words["low_blocks"]:
        b = raw(s)
        assert len(b) % 3 == 0
        blocks.append(list(accumulate(read24(b, j) for j in range(0, len(b), 3))))
    rows = raw(words["groups"])
    assert len(blocks) == 64 and len(rows) == 4 * 61752
    assert sum(len(blocks[k]) for k in rows[3::4]) == record["size"]
    for j in range(0, len(rows), 4):
        g = read24(rows, j)
        for t in blocks[rows[j+3]]:
            yield "".join("ATCG"[2*((g >> i) & 1) + ((t >> i) & 1)]
                          for i in range(20))

with open("result.txt") as f:
    record = json.loads(f.readline())
for word in decode(record):
    print(word)
```

In the official offline Docker image with only `run.py` mounted, the
verifier took 2.166 seconds and wrote 279,140 bytes. A second run under
the same limits gave identical output and measured 64,536 KiB peak
process RSS. Both `-O` and `-OO` exited with status 1 and empty stdout.

I independently decoded the list and compared every representative
to its mate. The smallest self-distance was four, attained by 673,280
representatives. A separate index of the decoded blocks and their mates
tested low-mask XORs of weight at most two within each GC group and
across 4,365,912 block pairs whose GC masks differ in two positions.

## Construction

Represent a word by two 20-bit masks $g,t$. The zero-based index
$2g_i+t_i$ in ATCG selects its letter at position $i$. Complement
toggles $t_i$. For an array $L$ let $L(x)$ be the XOR of all $L_i$
where $x_i=1$. Take the five-bit arrays $A,B$ in `run.py` and let
$r$ be the ordinary sum of the following coefficients over the set
bits of $g$, reduced modulo three.

```
0 0 0 0 | 0 1 2 1 0 2 2 0 1 2 1 0 | 0 0 0 0
```

Use every word satisfying

$$
|g|=10, \qquad r\in\{0,1\},\qquad
A(g)\mathbin{\mathrm{XOR}}B(t)=2+16r.
$$

The search paired the labels $A_i,A_i\oplus B_i$ so that low four-bit
values on the outside eight positions were disjoint from those on the
inside twelve. Among inside positions, a shared endpoint requires
different colors. The symmetric three-color assignment above supplies
those colors. The verifier checks the resulting arrays directly.

Among the twelve inner positions there are four of each color.
For $k=2,\ldots,10$ ones there, the numbers of masks with residue
zero or one are
$44,148,330,528,618,528,330,148,44$.
These follow by summing $\binom4i\binom4j\binom4l$ over
$i+j+l=k$ and $j+2l\equiv0,1\pmod3$.
Multiplying each count by $\binom8{10-k}$ and summing gives 123,332
GC masks. Enumeration of all $2^{20}$ low masks gives 32,768 in each
of the 32 checksum classes.

### Reverse complement and distinctness

Let $R$ reverse 20 bits. The mate is $(Rg,\mathbf1\oplus Rt)$.
On five-bit labels use the binary linear map

$$
T(v)=v\oplus ((v\mathbin{\&}8)\gg3)
          \oplus ((v\mathbin{\&}4)\ll2).
$$

The checker verifies $B_{19-i}=T(B_i)$, $A_{19-i}=T(A_i)\oplus2$
and $B(\mathbf1)=0$. The ten copies of 2 cancel. The colors are
symmetric and $T$ fixes both targets 2 and 18. Thus the whole set is
closed under reverse complement.

For each GC mask the verifier checks its weight and the required
checksum of its reversal. It enumerates every low mask and verifies
the involution and image class. For $g<Rg$ take the full block. For
the 172 symmetric masks take exactly the low masks smaller than their
mates. The checker finds zero fixed words in the occupied blocks.
The 61,580 full lists and 172 half lists therefore give exactly
2,020,671,488 representatives.

The two bits at each of the 20 positions recover the letter uniquely.
The checker tests all four bit combinations at every position, including
their complements and GC membership. GC masks occur in increasing
order, each low list is strictly increasing and the comparison with
the mate separates the two halves. The checker verifies the compression
round trip for every list and for the group records.

### Checking every pair

For equal GC masks a distance of one or two would require a zero
sum of one or two distinct low labels. The checker tests all 210
possibilities. Unequal weight-ten masks differ in at least two bits.
At distance at most two they must exchange a GC and an AT position
$i,j$, with low flips $u,v$ possible only there. The required checksum
difference is

$$
A_i\oplus A_j\oplus u B_i\oplus v B_j = 16(r\oplus r').
$$

The checker tries all 190 position pairs and all four flip choices.
It rules out nonzero bottom four bits immediately. For both positions
outside, the residue stays fixed. Otherwise it tests every compatible
inner mask and its changed residue. No short difference is possible.
This covers all pairs of distinct words in the doubled set. The checker
also exhibits a distance-three pair. For self-comparisons it checks the
GC distance directly for each nonsymmetric mask and the low distance
of every selected entry of every symmetric block.

### Independent ordered distance count inside the verifier

Write $x=t\oplus t'$ and $\chi_p(s)=(-1)^{p\cdot s}$ for the
binary dot product. For fixed $g,g'$, the indicator for the required
checksum of $x$ is the average over all 32 characters of

$$
\chi_p(B(x)\oplus A(g)\oplus A(g')\oplus16(r\oplus r')).
$$

At a nonzero argument a character that changes the sign pairs off all
terms. At zero all signs are positive. Each admissible $x$ gives
32,768 choices of $t$ and then determines $t'$.

The dynamic program tracks both GC counts and both residues. Summing
over the bit $x_i$ gives $1+\chi_p(B_i)z$ when the GC bits agree
and $\chi_p(A_i)(1+\chi_p(B_i))z$ otherwise. At the end it applies
the residue sign and keeps only weight ten and residues zero or one
on both sides. Evaluation at $z=2^{66}$ preserves the final coefficients
because each is nonnegative and bounded by $(2M)^2<2^{66}$. The 21
bins sum to this square. They start with 4,041,342,976 diagonal pairs,
two zeros and 861,834,575,872 ordered pairs at distance three.

## Exact upper certificate

Suppose there are at least 4,033,383,078 representatives. Take that
many and include all their mates. Reverse complement is an isometry
preserving GC weight, and the cross-distance condition prevents all
coincidences. This gives $m=8{,}066{,}766{,}156$ distinct weight-ten
words of minimum distance three.

For an ordered pair of words let $r$ count positions changing from GC
to AT, now independently of the construction. The same number change
from AT to GC. Put $u=10-r$. Let $j,t$ count disagreements among the
$u$ common GC and $u$ common AT positions respectively. The Hamming
distance is $2r+j+t$.

### Association scheme kernels

Choose disjoint sets of $a$ GC and $b$ AT positions. A word's feature
is zero if it fails any selected class. Otherwise the feature is the
product of its low-bit signs there. On the remaining coordinates choose
a list of $\ell$ ordered pairs with all coordinates distinct. Multiply
the feature by $g_i-g_k$ for each pair $(i,k)$. Sum the feature products
of two words over the selections and lists, dividing by $2^\ell$.
Summing this kernel over the whole code, including the diagonal, gives
a sum of squares divided by $2^\ell$.

Use falling factorials $(x)_i$ and write
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$. The kernel vanishes for $a>u$
or $b>u$. Otherwise it equals

$$
K_a(u,j) K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

The two polynomial coefficients count signed selections. A remaining
pair contributes positively if it joins common GC to common AT and
negatively if it joins opposite class changes. Both orientations give
the same sign. Selecting which pairs are negative and assigning distinct
coordinates gives the displayed sum.

### Integer occupancy constraints

Specify exact letters on $a$ GC and $b$ AT positions and just the
classes on $c$ further GC and $d$ further AT positions, all disjoint.
The shared pattern count for a pair is

$$
G_{abcd}=\binom{u-j}a\binom{u-t}b\binom{u-a}c\binom{u-b}d.
$$

There are $L=\binom{20}a\binom{20-a}b\binom{20-a-b}c
\binom{20-a-b-c}d2^{a+b}$ patterns. The total hits are
$Q=m\binom{10}a\binom{10}b\binom{10-a}c\binom{10-b}d$.
The sum of $G$ over ordered pairs is the sum of squared occupancies.
For $Q=qL+e$ with $0\le e<L$, each integer occupancy $h$ satisfies
$(h-q)(h-q-1)\ge0$. The sum is therefore at least
$(L-e)q^2+e(q+1)^2$.

### Dual arithmetic

Numerical optimization suggested the coefficients. The certificate
uses only integers. A row of `DUAL` gives values for $(a,b)$ starting
at $\ell=0$. The three occupancy indices in `CELLS` are
$(8,3,2,0),(8,4,1,0),(9,4,1,0)$. For each of the 272 positive
entries $s$ with kernel $G$, the checker uses the exact integer
multiplier $13{,}168{,}189{,}440{,}000s/G(0,0,0)$. It checks the
index ranges, signs and remainders.

Each kernel is added in both orders $G(r,j,t)+G(r,t,j)$. Exchanging
GC and AT preserves the weight-ten layer, so both totals satisfy the
same lower bound. For the resulting weighted sum $F$ the checker finds

$$
F(0,0,0)=212449409820103988219584439214869299200000,
$$

$$
U=\max_{2r+j+t\ge3}F(r,j,t)=158018273280000.
$$

The maximum tests all 499 allowed off-diagonal types. Hence the total
is at most $mF(0,0,0)+m(m-1)U$. The weighted occupancy bounds alone
exceed this by 1873293187370578562903569237803663360000. All other
kernel totals are nonnegative. This contradiction proves the upper
endpoint.

## Credits and overlap

The published constructions of Gaborit–King (2010) and
Aboluion–Smith–Perkins (2012) motivated this search. The bit-plane
dictionary, short-difference checks and LP verifier build on
[#630 (mrcoven94-13)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/630)
and [#625 (mrcoven94-12)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/625).
Earlier reflection and counting constructions include
[#619 (mrcoven94-11)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/619)
and [#614 (mrcoven94-10)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/614).
Earlier symmetry, counting and occupancy methods include
[#609 (mrcoven94-9)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/609),
[#598 (mrcoven94-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/598),
[#595 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/595)
and [#583 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/583).
Related contributions include
[#581 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/581),
[#579 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/579),
[#567 (mrcoven94-3)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/567),
[#552 (marko-vasic-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/552),
[#475 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/475)
and [#421 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/421).
[#443 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/443)
addresses (20, 16, 10).

I checked all 39 entries of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
and the 22 matching open PRs #60, #98, #302, #371, #396, #421, #443,
#455, #475, #480, #552, #567, #579, #581, #583, #595, #598, #609,
#614, #619, #625 and #630. None claimed the reverse-complement cell
(20, 3, 10).
