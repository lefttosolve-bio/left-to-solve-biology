# 224,768 reverse-complement representatives at (13, 3, 6)

$$
224{,}768 \le A_4^{\mathrm{GC,RC}}(13,3,6) \le 411{,}837.
$$

The lower endpoint adds **57,505 representatives (+34.38%)** to 167,263
in both historical tables. This submission claims one secondary cell.
The maximum remains open.

The code together with its reverse complements has 449,536 distinct
words. Among 101,041,082,880 unordered pairs, 19,916,288 have distance
three. Exactly 608 representatives have distance three to their own
mate. The doubled code is maximal under inclusion. Each of the
13,607,936 omitted words of weight six has a neighbor at distance
at most two.

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The verifier uses
only the standard library and integers. Its first stdout line is JSON
with the parameters, both bounds, two histograms indexed by distance
from zero and the explicit list of representatives. The second line
matches `claim.json`.

Each word uses three bytes in big-endian order, encoded together in
Base64. The upper 11 bits give the zero-based index of the GC mask
among weight-six masks in increasing integer order. The lower 13 bits
give the low mask. This reader recovers every string from stdout alone.

```python
import base64
import json

def decode(record):
    masks = [g for g in range(8192) if g.bit_count() == 6]
    raw = base64.b64decode(record["words"], validate=True)
    assert len(raw) == 3 * record["size"]
    for i in range(0, len(raw), 3):
        z = int.from_bytes(raw[i:i+3], "big")
        g = masks[z >> 13]
        yield "".join("ATCG"[2*((g >> j) & 1) + ((z >> j) & 1)]
                      for j in range(13))

with open("result.txt") as f:
    record = json.loads(f.readline())
    claim = json.loads(f.readline())
assert claim == {"interval": ["224768", "411837"]}
assert sum(1 for x in decode(record)) == 224768
assert sum(record["unordered_distances"]) == 101041082880
assert sum(record["self_distances"]) == 224768
```

The prescribed offline Docker command with only `run.py` mounted
read-only in `lts-biology-run:ba0c7bb96b07` took 13.823 seconds
including startup and printed 899,477 bytes. A second run with
`resource.getrusage` on Python 3.12.16 took 6.928 seconds, measured
19,212 KiB peak process RSS and gave identical output. Both `-O`
and `-OO` exited 1 with empty stdout.

A separate C++ audit read the three-byte records, reconstructed the
strings and their mates, checked length, alphabet, GC weight, global
uniqueness and self-distances, and compared all rows after translating
each to contain zero. It checked closure of that common row under XOR,
then counted distances for every unordered pair of rows using every
element of the common row. Both histograms agreed. A separate integer
calculation using polynomial multiplication and unordered matchings
reproduced the upper certificate's gap.

## Selection and sources

I compared the gains relative to the largest reported lower bound
$B$ in each row. The last column gives the first size that would
exceed the selected ratio, $\lfloor224768 B/167263\rfloor+1$.
The search comparison applies to the families tested. It does not
determine which cell has the greatest possible improvement.

| RC parameters | 2010 | 2012 | Table XII | owhs 2026 | Needed |
| --- | ---: | ---: | ---: | ---: | ---: |
| (13, 3, 6) | 167,263 | 167,263 | 167,263 | absent | 224,769 |
| (13, 6, 6) | 924 | 924 | 924 | absent | 1,242 |
| (13, 7, 6) | 206 | 206 | 206 | 209 | 281 |
| (15, 7, 7) | 1,600 | 1,600 | 1,600 | absent | 2,151 |
| (15, 8, 7) | 347 | 410 | 410 | 395 | 551 |

I used the second [Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
[Aboluion–Smith–Perkins (2012)](https://doi.org/10.1016/j.disc.2011.11.021)
allow a choice of GC weight in Table 8. The [accessible article text](https://www.academia.edu/98364935/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_constant_GC_content_and_a_reverse_complement_constraint)
has the caption but omits the numerical cells. I used
[Mikhail Levit's comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt),
which lists 137 ties and 33 increases across 170 cells. Only (15, 8)
changed among the five. I checked the numbers against
[The Art of DNA Strings, Table XII, page 12](https://arxiv.org/pdf/1607.00266#page=12).

I inspected all 39 entries of [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
and compared the recorded sizes with the counts of distinct words.
The two RC entries at length 13 are `GCRC_n13_d7` with 209 and
`GCRC_n13_d8` with 67. The only length-15 entry is `GCRC_n15_d8`
with 395.

On December 14, 2026 I checked the changed paths of 644
[open PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #729 and reviewed the 61 matching submission READMEs.
They were the 54 credited submissions below plus #60, #98, #302,
#371, #396, #455 and #480. None claimed any of these five RC cells.
At length 13, #455 covers ordinary GC, #583 includes RC at distance
ten, and #716 and #718 cover RC at four and five. The length-15
submissions cover twelve (#371 and #480), five (#702), three (#705),
six (#720) and four (#727).

### Other construction trials

For the other distances I searched binary linear spaces on triples
$(x,y,c)$ with two reflected blocks and a center. Each symbol is a
two-bit field, indexed from the low end of each block. Within the
subspace fixed by block exchange the blocks agree. For each candidate
block sum $s=x\oplus y$ I tested cosets of the fixed space by enumerating
all their elements, discarding any coset that violated the distance
from zero. I extended a basis of sums one lift at a time, testing the
new combinations with all previous lifts.

At length 13 I sampled 1,000 systematic fixed spaces of binary
dimension seven for distance six, and 3,000 of dimension six for
distance seven. In each case the center was the last information bit.
I tried hyperplanes in the subspace with center zero as the possible
block sums. At six the best slice I found gave 1,088 representatives.
At seven no trial reached the desired dimension ten. These searches
were bounded and do not exclude other fixed spaces or nonlinear codes.

At length 15 I repeated the screens of #720 and #727. Let $E$ be the
binary span of the seven cyclic symbol shifts of the packed block 89.
At seven take $(x,x,0)$ for $x\in E$ and add $(138,138,1)$ as a fixed
generator. Try all 127 hyperplanes of $E$ as block sums. At eight
take $(x,x,h(x))$ for each nonzero binary linear form on $E$ and try
all 63 hyperplanes of its kernel. Neither search reached the target
binary dimension, respectively 14 and 12. The smaller length-15
trials in #705 gave 1,152 and 320 representatives.

## Lower certificate

Position zero is the leftmost position. The letter in position $i$
is entry $2g_i+t_i$ of ATCG, starting at zero. Write $A(g)$ and
$B(t)$ for XOR sums of columns of the arrays in `run.py` selected
by the two masks. A group $(g,z)$ contains all 512 low masks with
$B(t)=z$. The 13 low columns are distinct and nonzero and the
verifier counts the preimages of all 16 checksums.

Let $R$ reverse the 13 bits and $T(z)=z\oplus(z\gg2)$. Both arrays
reflect by $T$ and the XOR of all low columns is one. Thus the mate
of a word in $(g,z)$ belongs to $(Rg,T(z)\oplus1)$. Keep the smaller
mask of each selected reversal pair as the representative group.
For an adjustment $s$ the group's checksum is

$$
z=A(g)\oplus4\oplus s.
$$

Its mate uses adjustment $T(s)$ because $T(4)=5$.

### Two cycles and a local search

For the initial groups take $s=0$. For two different GC masks only a
swap at two positions $i,j$ can give distance below three. The low
bits may then differ only on those two positions. Consequently the
two edges $\{A_i,A_i\oplus B_i\}$ and $\{A_j,A_j\oplus B_j\}$
must intersect. The edges of this construction trace the cycles

```text
4, 8, 5, 10, 4
6, 12, 9, 14, 7, 15, 11, 13, 6
```

and one isolated edge 0 to 1 for the center. I found the cycles by
trying one vertex from each nontrivial orbit of $T$ and completing
each cycle by reflection, requiring distinct nonzero edge XORs.

Take the parity of the GC bits at positions 0, 2, 4, 8, 10, 12.
These positions alternate along each cycle. XOR this parity with the
center bit, then toggle it if the center is GC and all four positions
0, 1, 11, 12 of the first cycle are AT. Select a mask when the result
is one. Any swap of intersecting edges flips the parity and preserves
the other two tests. This gives 434 representative groups.

I searched a graph of groups with their mates. Each vertex specifies a
GC mask and adjustment together with the reflected choice. I excluded
self-conflicts, joined two vertices if their words could be at distance
below three, and tried inserting a vertex while removing its current
conflicts. I favored insertions with zero or one conflict, occasionally
allowing larger exchanges. The recorded changes remove 14 groups and
add 19, including some with a new checksum at an old mask. Thus

$$
|C|=(434-14+19)\cdot512=224768.
$$

The finite arrays `DROP` and `ADD` give every change needed for replay.

### All pairs and maximality

The program decodes every representative and its mate as literal
strings. It checks the alphabet, length, weight, reversal with
complementation, self-distance and 1,024 distinct strings in each
paired group. All 878 group masks are distinct and are recoverable
from the letter classes. This proves global distinctness.

For each ordered pair of groups set $u=g\oplus h$ and
$s=z\oplus y$ for their mask and checksum differences. Every low
difference $v$ with $B(v)=s$ occurs 512 times because each first
low mask determines the second by XOR. The distance is the number
of set bits of $u\lor v$. The program aggregates equal $(u,s)$ and
enumerates every such $v$ unless the columns on the support of $u$
span all four bits. In that case, writing $k=|u|$, each choice of
bits outside the support has $2^{k-4}$ completions. Exactly
$\binom{13-k}j2^{k-4}$ low differences have distance $k+j$.
The program checks each distance, the diagonal count and the full
ordered total before halving the off-diagonal counts.

For maximality it enumerates all same-class-mask differences with at
most two low changes, plus every two-position GC difference with low
changes confined to those positions. For a source group the number
of neighbors depends only on its mask and checksum. Each displacement
determines one target for each source word. Checking all 1,716 masks
and 16 checksums gives one hit for each included word, itself, and at
least one for each omitted word.

## Upper certificate

Suppose there were 411,838 representatives. A larger family could
be restricted to that size. Adjoining all mates would give $m=823676$
distinct words at distance at least three. Use ordered pairs including
the diagonal. Let $r$ count GC to AT changes, equal to the number of
AT to GC changes. Let $j,t$ count disagreements on the $u=6-r$
common GC and $v=7-r$ common AT positions. The distance is $2r+j+t$.

### Positive semidefinite kernels

For $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and falling factorials
$(x)_k$, a triple $(a,b,\ell)$ specifies

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}i
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

A kernel is zero if $a>u$ or $b>v$. To obtain the Gram representation,
choose disjoint sets requiring $a$ GC and $b$ AT letters. A feature is
zero on a class mismatch. Otherwise multiply the signs $(-1)^{t_i}$
of the selected low bits, then multiply by $g_p-g_q$ for each of
$\ell$ ordered pairs on the remaining positions with all endpoints
distinct. Sum products of features of two words and divide by $2^\ell$.

The selected signs give the two polynomial coefficients. A positive
endpoint product joins common GC to common AT. A negative one joins
opposite class changes. Choose the $i$ negative slots and assign
distinct endpoints, giving the falling factorials. The two orientations
per pair cancel the divisor. Summing over all word pairs gives a sum of
squares divided by $2^\ell$, hence a nonnegative total.

### Integer occupancies with sampled AT bits

The three four-entry indices $(a,b,l,7)$ use an additional constraint.
A pattern requires GC on $a$ positions and AT on $b$ other positions.
There are $P=\binom{13}a\binom{13-a}b$ patterns and
$Q=m\binom6a\binom7b$ incidences. For each GC mask draw seven fair
bits for its AT positions. Keep a word only if its low AT bits match
the draw. Every word survives with probability $1/128$. There are
two ways to couple the draws.

* For $l=0$ draw independently for distinct masks. Two words with
  different masks both survive with probability $1/128^2$. Equal
  masks use the same draw, so both survive with probability $1/128$
  if $t=0$, and zero otherwise.
* For $l=1$ draw one common 13-bit string and restrict it to each
  mask's AT positions. Both words survive only if $t=0$, in which
  case they fix $14-v$ bits and the probability is $2^{v-14}$.

For each pattern let $h$ be its integer occupancy after sampling.
The kernel is $128^2$ times the joint survival probability times
$\binom ua\binom vb$. Its ordered total is therefore $128^2$ times
the expected sum of $h^2$. Set $q=\lfloor Q/(128P)\rfloor$.
Summing $(h-q)(h-q-1)\ge0$ and using the expected total occupancy
$Q/128$ gives the guaranteed kernel total

$$
(2q+1)128Q-q(q+1)128^2P.
$$

Only the resulting integers are used. No sampling occurs in the
verifier. These constraints lowered the upper endpoint from 411,840
in my initial calculation with ordinary pattern occupancies to 411,837.

### Dual contradiction

I used a numerical LP to find candidate weights. I subtracted each
kernel's guaranteed average over the $m^2$ pairs, normalized the
centered diagonal to one, and minimized total nonnegative weight
with each allowed off-diagonal score at most $-1$. I updated the
trial size, undid the normalization, scaled by $10^{36}$ and rounded.
The proof checks the resulting integers independently of the search.

The verifier checks 148 positive semidefinite terms and three
occupancy terms with positive weights. Let $H$ be the weighted
guaranteed total, $S_0$ the weighted diagonal score and $U$ the
maximum over all 161 allowed off-diagonal triples. The program
enumerates $0\le r\le6$, $0\le j\le6-r$, $0\le t\le7-r$
with $2r+j+t\ge3$.

```text
S0                   823675812751869946984895988691729888837632
U                    1533103414668651472007384204979470336
H                    1718564134263140520595897346100074551807706136576
H - m S0 - m(m-1) U  1416916762266436074678276329709923723116544
```

The positive gap contradicts the upper estimate $mS_0+m(m-1)U$.
The bound holds for every code in the cell.

## Credits

The reflected labels and grouped checks build on #727 (mrcoven94-50,
(15,4,7) RC), #718 (mrcoven94-44), #715 (mrcoven94-41) and
#705 (mrcoven94-36). The paired searches and integer kernel verifier
adapt work in #720 (mrcoven94-46) and #716 (mrcoven94-42). I used the
Gaborit–King (2010), Aboluion–Smith–Perkins (2012) and
owhs/DNA_GC_codes_2026 benchmarks linked above.

Related submissions include #729 (mrcoven94-52), #728 (mrcoven94-51),
#725 (mrcoven94-49, ordinary GC (16,9,8)), #724 (mrcoven94-48,
(18,10,9) RC), #721 (mrcoven94-47), #719 (mrcoven94-45),
#717 (mrcoven94-43), #714 (mrcoven94-40), #713 (mrcoven94-39),
#712 (mrcoven94-38), #707 (mrcoven94-37), #704 (mrcoven94-35),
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
