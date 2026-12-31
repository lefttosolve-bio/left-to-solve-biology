# 7,528,960 reverse-complement representatives at (17, 4, 8)

$$
7{,}528{,}960 \le A_4^{\mathrm{GC,RC}}(17,4,8) \le 21{,}146{,}846.
$$

This adds 941,760 representatives, a 14.30% increase over both
historical RC tables. The doubled set has 15,057,920 distinct
words of weight eight and minimum distance four. Its smallest
distance between a word and its own reverse complement is five.
Only this secondary cell is claimed. Its exact maximum remains open.

## Choosing the cell

| RC cell | Gaborit–King (2010) | Aboluion–Smith–Perkins (2012) | Size needed for a strictly larger gain |
| --- | ---: | ---: | ---: |
| (17, 4, 8) | 6,587,200 | 6,587,200 | 7,528,961 |
| (17, 8, 8) | 6,060 | 6,060 | 6,927 |
| (19, 9, 9) | 3,678 | 3,678 | 4,204 |

The last column is $\lfloor B\cdot7528960/6587200\rfloor+1$ for
benchmark $B$. Distance four gave the largest percentage improvement
I could certify. The family checks below explain the other two
screens. They leave room for better constructions.

I read the [second Gaborit–King table, June 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
For [Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of Tables 8 and 9](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It reports 137 ties and 33 increases, with no decreases or missing
cells. None of these three cells appears among the increases.
I used the published sizes even where a choice of weight was allowed.

I checked all 39 entries of [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
For lengths 7 through 16 the counts were 3, 5, 7, 5, 7, 3, 5, 2, 1
and 1. Neither target length occurs. On December 14, 2026 I checked the
submission READMEs for all 38 [matching open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+dna-codes-constant-gc-content).
They were #60, #98, #302, #371, #396, #421, #443, #455, #475, #480,
#552, #567, #579, #581, #583, #595, #598, #609, #614, #619, #625,
#630, #636, #640, #646, #647, #650, #652, #656, #659, #662, #664,
#667, #668, #672, #674, #675 and #677. None claimed any of the
three cells. In particular #675 studied a restricted distance-four
construction while claiming another cell.

## What changed

The distance-four screen in [#675 (mrcoven94-28)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/675)
kept every base group with middle A and its mate with middle T.
This left few choices for C and G. I removed 3,048 of the original
12,870 A groups and their mates. That allowed 4,883 C groups and
their mates. Each group contributes 512 representatives on its
chosen side. The total is $(12870-3048+4883)512=7528960$.
The earlier ceiling of 6,917,120 assumed all base groups were retained.

### The word list

Run `python -I run.py > result.txt` under Python 3.12. The last
line matches `claim.json`. The first JSON line gives the table,
parameters, size, counts and the complete list in dictionary form.
This decoder uses only the first line. It expands the representatives
in order without any search.

```python
import base64
import json
import zlib

def decode(record):
    data = record["words"]
    def unpack(name):
        return zlib.decompress(base64.b64decode(data[name], validate=True))
    blocks, groups = unpack("rows"), unpack("groups")
    assert len(blocks) == 128*1024 and len(groups) == 14705*3
    rows = []
    for start in range(0, len(blocks), 1024):
        row = []
        t = 0
        for p in range(start, start+1024, 2):
            t ^= int.from_bytes(blocks[p:p+2], "little")
            row.append(t)
        rows.append(row)
    for p in range(0, len(groups), 3):
        g = int.from_bytes(groups[p:p+2], "little")
        tag = groups[p+2]
        for t in rows[tag & 127]:
            s = "".join("ATCG"[2*((g>>i)&1)+((t>>i)&1)]
                        for i in data["order"])
            yield s[:8] + "AC"[tag>>7] + s[8:]

with open("result.txt") as f:
    record = json.loads(f.readline())
for word in decode(record):
    print(word)
```

The 128 rows each store 512 successive XOR differences of 16-bit
low masks, starting from zero. A group contains a 16-bit GC mask
and a byte holding the center class above a seven-bit row index.
Both streams use little-endian integers, zlib and base64. The
program checks both compression round trips.

### How the groups were found

The outer coordinates use the arrays $A,B$ from the screen in
#675. For any column array $L$, write $L(v)$ for the XOR of its
entries at the set bits of mask $v$. The letter at position $i$
is indexed by $2g_i+t_i$ in ATCG order. The coordinate order in
the output makes reversal $R$ exchange positions $i$ and $i\oplus1$.
The center goes between the two eight-letter halves.

A representative has center A and $|g|=8$, or center C and $|g|=7$.
For each selected group take all $t$ such that

$$
 B(t)=A(g)\oplus16\oplus z.
$$

For A use $z=0$. For C the embedded list DATA contains 2,472 masks
with $z=0$ and 2,411 with $z=10$. Each record stores $g$ in two
little-endian bytes followed by $z$. Reverse complement changes
the center to T or G and the outer masks to $(Rg,65535\oplus Rt)$.

To see the removal rule, put $T(s)=s\oplus((s\mathbin{\rm div}16)
\bmod4)\oplus5\lfloor s/64\rfloor$ for seven-bit syndromes.
The arrays satisfy $T(B_i)=B_{i\oplus1}$,
$T(A_i)=A_{i\oplus1}\oplus10$, and the XOR of all $B_i$ is zero.
For eight outer GC bits the extra tens cancel. Since $T(16)=17$,
the full T-center base uses offset 1. A conflict between C and
either base center requires just one changed outer GC bit $i$,
from zero to one. Write $h=g\oplus 2^i$. Changing the low bit
there is optional, giving $e\in\{A_i,A_i\oplus B_i\}$. At most
one additional low flip is possible. Put $J=\{0,B_0,\ldots,B_{15}\}$.
Remove A group $h$ if $z\oplus e\in J$, and A group $Rh$ if
$z\oplus e\oplus1\in J$ because its T mate conflicts. Reversal
covers conflicts with G as well.

For the search I grouped masks by their lowest byte and the
number of set bits in mask 0x6500. I used binary variables for C
choices and A removals, forbidding conflicting choices and charging
each removal only once. I then allowed individual masks to change
and used a minimum cut to select compatible additions sharing the
same removals. The final selection is explicit. Verification needs
neither the optimizer nor any assumption that its result is optimal.

### Exact verification of the lower bound

The verifier enumerates all 65,536 low masks and partitions them
into 128 rows of 512 distinct masks. It checks the entire reverse
complement image of every row. Each of the 29,410 doubled groups
has a unique pair (center letter, outer GC mask). The letter map
recovers both masks, proving distinctness throughout the doubled set.

The program checks all 65,536 possible eight-letter blocks for
length, alphabet, GC weight and recovery of both byte masks. It
checks the four center letters separately. It assembles every
representative and mate, tests their lengths, checks the GC mask
weight on both sides, counts C and G in each representative and
checks the actual reverse-complement string. The distance to the
mate is one plus the popcount of the OR of the two outer mask
differences.

| Self distance | 5 | 7 | 9 | 11 | 13 | 15 | 17 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Representatives | 28,544 | 113,600 | 532,544 | 1,422,976 | 2,290,944 | 2,204,864 | 935,488 |

For any two words let $u$ indicate unequal centers, $x$ be the
outer GC-mask XOR and $y$ the low-mask XOR. Their distance is
$u+|x\mathbin{\rm OR}y|$. If this is below four, $y$ is one of the
697 masks of weight at most three. Equal center classes require
even $|x|$, so only zero and two are possible. Different classes
require odd $|x|$ and cost one at the center, so only one is possible.

For every such $x,u$ the program tabulates all $B(y)$ with
$u+|x\mathbin{\rm OR}y|<4$, omitting only $x=y=0,u=0$.
The two row indices must XOR to $B(y)$. The verifier tests that
this XOR is absent from the forbidden table for every applicable
unordered group pair, including each group with itself. This tests
1,570,954 group pairs directly. All others have distance at least
four from the centers and GC masks alone. The two cases cover

$$
29410\binom{512}{2}+\binom{29410}{2}512^2
=113{,}370{,}469{,}834{,}240
$$

unordered distinct pairs in the doubled set. For an example at
distance four, the first row used by the list includes
`CGCGAAAAAAAAACCCC` and `GCCGAAAAAAAAACCGG`.

## Integer association-scheme LP dual

For any admissible set of representatives, adjoining all mates
doubles its size. The halves are disjoint by the cross-distance
condition. Reverse complement is an isometry preserving GC content.
Write $m$ for this doubled size.

For a pair of words write $r$ for the number of GC-to-AT changes,
also the number of AT-to-GC changes. Let $p=8-r$ and $q=9-r$.
There are $j$ letter mismatches on the $p$ common GC positions and
$t$ on the $q$ common AT positions. Their distance is $2r+j+t$.

For disjoint subsets of sizes $a,b$, require GC on the first and
AT on the second. The feature is zero if either condition fails.
Otherwise multiply the low-bit signs $(-1)^{t_i}$ at the selected
positions, here using $t_i$ for each letter's low bit including
the center. Choose an ordered list of $\ell$ disjoint ordered
coordinate pairs from the remaining positions and multiply by
$g_i-g_k$ for each pair $(i,k)$.

Sum the products of matching features of two words over all choices
and divide by $2^\ell$. Summing this kernel over all ordered word
pairs, including the diagonal, gives a nonnegative multiple of a
sum of squares. With falling factorials $(x)_i$ and
$K_a(p,j)=[z^a](1-z)^j(1+z)^{p-j}$, the kernel is

$$
 F_{ab\ell}=K_a(p,j)K_b(q,t)
 \sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
 (p-a)_{\ell-i}(q-b)_{\ell-i}(r)_i^2.
$$

It vanishes if $a>p$ or $b>q$. The two coefficients sum the sign
products. A remaining pair contributes positively if it joins
common GC to common AT, negatively if it joins changes of opposite
directions, and zero otherwise. Both orientations give the same
product. Choosing the $i$ negative pairs and assigning distinct
positions gives the displayed sum.

I located a basis by numerical LP and solved its 301 tight equations
over the rationals with right side $-1$. Clearing denominators gave
the integer coefficients in DUAL. Each row fixes $(a,b)$ and starts
at $\ell=0$. The verifier checks index ranges and positivity of all
301 nonzero coefficients. It evaluates their weighted sum $P$ on
the diagonal and every one of the 317 triples with $2r+j+t\ge4$.
The exact results are

```text
P(0,0,0)      359678612558524575231704678400
max off-diagonal    -8504308617089712537600
```

Writing $L$ for the diagonal and $-B$ for the maximum off the
diagonal gives $0\le mL-m(m-1)B$. For $m>0$ this forces
$m\le1+\lfloor L/B\rfloor=42{,}293{,}693$. Halving and flooring
gives 21,146,846. The two endpoint checks use integer arithmetic
throughout. There is no rounding error in the certificate.

## Checks on the other candidates

These bounds concern the screened families only. Use digits
$0,1,2,3$ for $0,1,v,v+1$ over the field with $v^2=v+1$.

At (17, 8, 8) I considered the eight shifted copies of
`1220330221` starting at positions 0 through 7 with zero padding.
This generator is the product of `11211`, `12121` and `11` in
ascending coefficient order, extending the cyclic search of #662.
Enumerating its quaternary span gave the following weight counts.

| Weight | 0 | 8 | 10 | 12 | 14 | 16 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Count | 1 | 1,530 | 8,160 | 25,704 | 24,480 | 5,661 |

Every difference has even weight. This survives translation,
coordinate permutations and independent letter permutations.
At odd length every word differs from its own mate in an odd
number of positions, since the center differs and the other
mismatches come in pairs. No doubled code fits inside one such
image.

At (19, 9, 9) I tested the seven rows below following the
[puncturing and shortening construction in Grassl's table](https://www.codetables.de/BKLC/BKLC.php?q=4&n=19&k=7).
I bounded all nonzero coordinate scalings and translations
for a doubled code contained in a single such image.

Project the scaled span onto its GC bits. Let $h$ be the binary
kernel dimension and $U$ the binary orthogonal complement of
the projected image, of dimension $5+h$. Its elements are the
binary dependencies among the scaled quaternary columns. Indeed
a zero GC bit sum for all linear combinations implies a zero
field sum by also multiplying by $v$. Thus $U$ has minimum
distance at least four by the column test below. If $U$ contains
all ones, every word of the coset has the same field sum, which
reverse complement changes by 1. This case is impossible.

For a translation with GC mask $b$ the number of representatives
is at most

$$
\frac1{64}\sum_{u\in U}(-1)^{b\cdot u}K_9(19,|u|).
$$

This follows by averaging the binary characters of $U$ to test
membership in the translated image, summing over weight-nine
masks and multiplying by $2^h/2$ for lifts and halving.

For $h\le2$, there are at most 127 nonzero terms. At most nine
have weight 17 or 18 since their complements have size at most
two and pairwise distance at least four. The absolute coefficient
is 4,862 for those terms and at most 858 for other nonzero terms.
The ceiling is therefore
$\lfloor(92378+127\cdot858+9\cdot4004)/64\rfloor=3709$.

For $h\ge3$, take a three-dimensional binary subspace of the
kernel. Its seven nonzero words have total weight at most
$4\cdot19$, so one has weight at most ten. Before scaling, three
independent basis words agree wherever two are nonzero, since
after scaling every nonzero entry must be 1. The following
calculation tries every such triple, fills unconstrained positions,
and evaluates all translation signs by the Walsh transform.
It finds 33 scalings and an upper bound of 1,592 for this case.

```python
from itertools import combinations, product
from math import comb

rows = """1202313231320210000
0120231323132021000
0012023132313202100
0001202313231320210
0000120231323132021
0000013101231010023
0000011100110313132""".split()
times = ((0,0,0,0), (0,1,2,3), (0,2,3,1), (0,3,1,2))
cols = [[sum(times[t][int(r[i])] << (2*j) for j,r in enumerate(rows))
         for t in range(4)] for i in range(19)]
S = {v for c in cols for v in c[1:]}
assert len(S) == 57 and 0 not in S
assert all(not (a ^ b in S) for c,d in combinations(cols, 2)
           for a in c[1:] for b in d[1:])
P = [(0,0)]
for r in rows:
    for t in (1,2):
        a = sum((times[t][int(v)] >> 1) << i for i,v in enumerate(r))
        b = sum((times[t][int(v)] & 1) << i for i,v in enumerate(r))
        P += [(g ^ a, u ^ b) for g,u in P]
def wt(x):
    return (x[0] | x[1]).bit_count()
def agree(x,y):
    return x[0] & y[1] == x[1] & y[0]
assert min(map(wt,P[1:])) == 9
scales = set()
for x in P[1:]:
    if wt(x) > 10:
        continue
    Y = [y for y in P[1:] if y != x and agree(x,y)]
    for y,z in combinations(Y,2):
        if not agree(y,z) or z == (x[0]^y[0],x[1]^y[1]):
            continue
        g,u = (x[i] | y[i] | z[i] for i in range(2))
        for fill in product((1,2,3), repeat=19-wt((g,u))):
            it = iter(fill)
            scales.add(tuple((0,1,3,2)[2*((g>>i)&1)+((u>>i)&1)]
                             or next(it) for i in range(19)))
K = [sum((-1)**i * comb(j,i)*comb(19-j,9-i) for i in range(10))
     for j in range(20)]
def bound(scale):
    basis, U = {}, [0]
    for i,t in enumerate(scale):
        v, m = cols[i][t], 1<<i
        while v:
            j = v.bit_length()
            if j not in basis:
                basis[j] = v,m
                break
            a,b = basis[j]
            v,m = v^a,m^b
        else:
            U += [u^m for u in U]
    V = [K[u.bit_count()] for u in U]
    step = 1
    while step < len(V):
        for i in range(len(V)):
            if not i & step:
                a,b = V[i],V[i+step]
                V[i],V[i+step] = a+b,a-b
        step *= 2
    return max(V)//64
assert len(scales) == 33 and max(map(bound,scales)) == 1592
```

## Reproduction checks and credits

The prescribed offline command in `lts-biology-run:ba0c7bb96b07`,
with only `run.py` mounted, took 13.521 seconds including startup
and printed 58,155 bytes. A second run under the same limits took
15.206 seconds and reported 32,444 KiB peak process RSS via
`resource.getrusage`. Its stdout was identical. Both `-O` and
`-OO` exited with status 1 and empty stdout.

I separately decoded the dictionary from stdout, recovered the
low-mask syndromes from the rows, checked linearity against each
single-bit flip and enumerated every nonzero quaternary difference
of weights one through three. None connected two doubled words.

Gaborit–King (2010), Aboluion–Smith–Perkins (2012) and
owhs/DNA_GC_codes_2026 provided the benchmarks. I used the outer
labels and base construction of #675, the dictionary approach
of #659, the cyclic and projection screens of #662 and the kernel
evaluation of #668. The exchange of A groups for C groups, selected
masks, doubled distance check and dual coefficients here are specific
to the distance-four claim.

Related submissions include
[#677 (mrcoven94-29)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/677),
[#675 (mrcoven94-28)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/675),
[#674 (mrcoven94-27)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/674),
[#672 (mrcoven94-26)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/672),
[#668 (mrcoven94-25)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/668),
[#667 (mrcoven94-24)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/667),
[#664 (mrcoven94-23)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/664),
[#662 (mrcoven94-22)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/662),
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
