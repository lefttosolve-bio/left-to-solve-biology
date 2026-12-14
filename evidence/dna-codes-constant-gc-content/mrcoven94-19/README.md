# 379,011,072 reverse-complement representatives at (20, 4, 10)

$$
379{,}011{,}072 \le A_4^{\mathrm{GC,RC}}(20,4,10) \le 1{,}094{,}526{,}907.
$$

The explicit code has 379,011,072 words. Each has length 20 and
exactly ten C or G letters. Adjoining the reverse complements gives
758,022,144 distinct words of minimum Hamming distance four.
Exactly 182,784 representatives have distance four to their own
reverse complement. The exact maximum remains open. This submission
improves a single secondary cell.

| Published RC table | Previous lower bound | Added | Increase |
| --- | ---: | ---: | ---: |
| [Gaborit–King (2010), second table](https://rambutan.umassmed.edu/king/dnacodes.html) | 189,189,536 | 189,821,536 | 100.33% |
| [Aboluion–Smith–Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021) | 189,432,064 | 189,579,008 | 100.08% |

I read the first value directly from the 2010 table. For the 2012
value I used [Mikhail Levit's transcription and comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It covers all 170 RC entries and lists the change at length 20,
distance four. I could not verify Table 8 directly in the paper.

## Reproduction and list format

Run `python -I run.py > result.txt` with Python 3.12. The first JSON
line gives the parameters, list of representatives and counts by
self-distance, indexed from zero. The last line matches `claim.json`.
All verification uses standard-library exact integer arithmetic.
The search and LP solver are unnecessary.

The first line is a dictionary-compressed list. Every group has a
three-byte GC mask followed by one byte selecting a low-mask list.
Lists 0 through 127 store a root each and share 8,192 offsets.
Lists 128 through 135 store 4,096 low masks each in full. Integers
are little-endian. Bit zero corresponds to the leftmost letter.
The following decoder uses only stdout and streams the representatives.

```python
import base64
import json
import zlib

def decode(record):
    def raw(name):
        return zlib.decompress(base64.b64decode(record["words"][name], validate=True))

    def read(b, i):
        return int.from_bytes(b[i:i+3], "little")

    def masks(name, count):
        raw_list = raw(name)
        assert len(raw_list) == 3*count
        return [read(raw_list, i) for i in range(0, len(raw_list), 3)]

    offsets = masks("offsets", 8192)
    roots = masks("roots", 128)
    halves = masks("halves", 8*4096)
    groups = raw("groups")
    assert len(groups) == 4*46392
    for i in range(0, len(groups), 4):
        g, k = read(groups, i), groups[i+3]
        if k < 128:
            lows = (roots[k] ^ x for x in offsets)
        else:
            assert k < 136
            start = (k-128)*4096
            lows = halves[start:start+4096]
        for t in lows:
            yield "".join("ATCG"[2*((g >> j) & 1) + ((t >> j) & 1)]
                          for j in range(20))

with open("result.txt") as f:
    record = json.loads(f.readline())
for word in decode(record):
    print(word)
```

## Construction and verification

Use two binary masks $g,t$ for each word. The pair of bits at a
position gives the zero-based index $2g_i+t_i$ in ATCG. The first bit
indicates the GC class and complement toggles the second bit.
Write $L(x)$ for the XOR of the entries of an array $L$ indexed by
the set bits of $x$. With the two arrays in `run.py`, the doubled
code consists of all solutions of

$$
|g|=10,\qquad A(g)\oplus B(t)=0.
$$

I searched by simulated annealing on ten mirror pairs of labels.
The low labels are distinct seven-bit integers with bit six set.
The high labels have bit seven set on the eight outer positions
and clear on the twelve inner positions. The search penalized a pair
$i,j$ whenever a choice from $\{A_i,A_i\oplus B_i\}$ and a choice
from $\{A_j,A_j\oplus B_j\}$ had XOR zero or equal to a low label.
The reflection rule below determines the other ten positions. The
extra XOR by eight in that rule lets the labels of a mirror pair
differ in bit three while preserving the equation for even GC weight.

### Distances on the entire doubled code

Two words with XOR differences $u$ in their GC masks and $v$ in their
low masks have distance $|u\mathbin{\mathrm{OR}}v|$. They satisfy
$A(u)\oplus B(v)=0$ by linearity. Equal GC counts imply even $|u|$.
The verifier tries every support of size one, two and three with
all three possible nonzero two-bit changes on each position. Of
the 60, 1,710 and 30,780 changes respectively, it rules out every
even-class-weight change by a nonzero syndrome. This checks every
possible violation, within and between blocks and across both
orientations. Offsets 0 and 15 in the same block give distance four.

### Size, distinctness and reverse complements

The high bit of the check requires even GC count on the eight
outer positions. There are

$$
\sum_{i=0,2,4,6,8}\binom{8}{i}\binom{12}{10-i}=92{,}532
$$

eligible GC masks. The checker enumerates all masks on both planes.
There are 128 low checksums with 8,192 preimages each. For each key
it XORs its first preimage with every distinct zero-checksum offset,
checks the resulting key, and thus exhausts the bucket bijectively.
A block uses the bucket with key $A(g)$. Different masks separate
blocks, and the encoding of the two bits into letters is injective.
The checker constructs every possible column of 8,192 letters in
offset order. It tests the alphabet, class and complement of every
entry. It then checks that every block has 20 such columns, ten in
the GC class. This verifies the length and weight of every row.

Let $R$ reverse twenty bits and put $T(s)=s\oplus((s\gg4)\mathbin{\&}7)$.
The checker verifies the binary linear involution $T$ on the byte
range and the relations

$$
A_{19-i}=T(A_i)\oplus8,\qquad B_{19-i}=T(B_i),\qquad B(\mathbf1)=0.
$$

Ten copies of eight cancel. Thus $(g,t)\mapsto(Rg,\mathbf1\oplus Rt)$
maps a block of key $s$ to the reversed block of key $T(s)$.
The program checks both images explicitly, including the mate
and inverse image of every low mask.

For $g<Rg$ emit the full block and skip its partner. For $g=Rg$ the
key lies between 8 and 15. In each such bucket the verifier retains
the 4,096 masks $t<\mathbf1\oplus Rt$. It also counts every low
difference $\delta=t\oplus\mathbf1\oplus Rt$ by key. For every emitted
block and every such difference it checks

$$
4\le |(g\oplus Rg)\mathbin{\mathrm{OR}}\delta|\le 20.
$$

This excludes fixed points and tests every self-comparison. For a
palindromic GC mask each pair occurs twice in the bucket with the same
difference, so the multiplicities are halved. The final count is
$46{,}140\cdot8{,}192+252\cdot4{,}096=379{,}011{,}072$.
All compressed fields are checked by round trip.

## Integer association-scheme LP dual

Suppose a code has at least 1,094,526,908 representatives. Keep
exactly that many. Reverse complement preserves distances and GC
weight, and the RC condition separates the two halves. This yields
$m=2{,}189{,}053{,}816$ words at distance at least four.

Classify each ordered pair by $(r,j,t)$. There are $r$ changes in
each direction between GC and AT. Each class has $u=10-r$ common
positions, with $j$ disagreements in common GC and $t$ in common AT.
The distance is $2r+j+t$.

### Nonnegative sums

Choose disjoint position sets of sizes $a,b$ required to be GC and
AT respectively. Give a word feature value zero if the classes fail.
Otherwise use the product of signs $(-1)^{t_i}$ of its low bits on
those sets. On the remaining positions choose a list of $\ell$
ordered pairs with all positions distinct, multiplying the feature
by $g_i-g_k$ for each pair $(i,k)$. For each choice the total of
feature products over all ordered word pairs equals a square.

Sum over choices and divide by $2^\ell$. Write $(x)_i$ for a
falling factorial and $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$.
The resulting kernel vanishes for $a>u$ or $b>u$. Otherwise it is

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^\ell (-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

The two coefficients sum the signs of the selected common
positions. A pair of coordinates contributes positively between
common GC and common AT, negatively between the two opposite changes
of class, and zero otherwise. The binomial chooses the negative
pairs. Falling factorials select their coordinates and those of the
positive pairs, with the two orientations accounting for the divisor.

### Integer occupancies

A pattern specifies exact letters at $a$ GC and $b$ AT positions,
and just the class at $c$ more GC and $d$ more AT positions. The four
sets are disjoint. A pair shares the following number of patterns,
taken as zero if either class is too small.

$$
G_{abcd}=\binom{u-j}{a}\binom{u-t}{b}\binom{u-a}{c}\binom{u-b}{d}.
$$

The number of possible patterns and the total number of hits are

$$
L=\binom{20}{a}\binom{20-a}{b}\binom{20-a-b}{c}\binom{20-a-b-c}{d}2^{a+b},
\qquad Q=m\binom{10}{a}\binom{10}{b}\binom{10-a}{c}\binom{10-b}{d}.
$$

For $Q=qL+e$ with $0\le e<L$, each integer occupancy $h$ satisfies
$(h-q)(h-q-1)\ge0$. Summing gives a lower bound of
$(L-e)q^2+e(q+1)^2$ on the sum of squared occupancies. That sum
equals the total of $G$ over ordered pairs including the diagonal.
The function `collisions` computes this lower bound.

### Exact contradiction

A numerical LP identified active constraints. I solved the selected
linear equations over the rationals and cleared denominators.
The checker uses only the resulting 269 positive integers. Keys with
three indices select the first kernels. The other two keys,
$(7,3,0,7)$ and $(8,5,0,0)$, select occupancy kernels.
For each coefficient add the kernel at $(r,j,t)$ and at $(r,t,j)$
before multiplying. Exchanging the two classes preserves all bounds.
For the combined score $S$ the verifier checks the diagonal and the
maximum over all 493 permitted off-diagonal types.

$$
S(0,0,0)=55069231946751314246640932972199936000,
\qquad U=\max_{2r+j+t\ge4}S(r,j,t)=3042765368932807345766400000.
$$

The total score is at most $mS(0,0,0)+m(m-1)U$. The weighted
occupancy lower bounds alone exceed this by
$56172993285509314728919327272075264000$. All remaining terms
have nonnegative total. This contradiction proves the upper endpoint
without a numerical tolerance.

## Checks and credits

The official offline Docker image `lts-biology-run:ba0c7bb96b07`
with only `run.py` mounted produced 351,439 bytes in 4.30 seconds
including startup. A separate run under the same limits measured
17,032 KiB peak process RSS and returned identical bytes. Both
`-O` and `-OO` exited with status 1 and empty stdout.

I also checked the decoded lists independently of the labels.
A separate checker reconstructed the full low buckets, verified
closure of the offset set under XOR, and checked all offset pairs.
It reconstructed the reverse-complement blocks and reproduced the
self-distance histogram. For each of the 2,292,840 unordered block
pairs at GC-mask distance two it excluded every low difference on
the two changed positions with at most one additional flip. Larger
GC-mask distances are already at least four.

The shared offset dictionary and the LP checker adapt #650 (mrcoven94-18).
The mirrored label search follows #630 (mrcoven94-13). Related
construction, symmetry and certificate work includes #647 (mrcoven94-17),
#646 (mrcoven94-16), #640 (mrcoven94-15), #636 (mrcoven94-14),
#625 (mrcoven94-12), #619 (mrcoven94-11), #614 (mrcoven94-10),
#609 (mrcoven94-9), #598 (mrcoven94-8), #595 (mrcoven94-7),
#583 (mrcoven94-6), #581 (mrcoven94-5), #579 (mrcoven94-4),
#567 (mrcoven94-3), #552 (marko-vasic-1), #475 (mrcoven94-2),
#421 (mrcoven94-1) and #443 (Nyovelt-1).

I checked all 39 entries of
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
and all 27 matching open PRs in
[lefttosolve-bio/left-to-solve-biology](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls).
The PRs were the 20 numbered contributions credited above plus
#60, #98, #302, #371, #396, #455 and #480. None claimed this RC cell.
