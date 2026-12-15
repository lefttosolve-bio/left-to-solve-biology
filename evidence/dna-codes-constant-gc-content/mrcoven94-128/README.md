# 13,178,880 reverse-complement representatives at (16, 3, 8)

$$
\boxed{13{,}178{,}880\le A_4^{\mathrm{GC,RC}}(16,3,8)\le21{,}055{,}320}
$$

This single secondary entry in the second table adds **4,480 representatives
(0.034005%)** to the published 13,174,400. The doubled code contains
26,357,760 distinct words. Its minimum distance is three and the minimum
distance from a representative to its own mate is four.

[#707](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/707)
and [#717](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/717)
already report the same count as a comparison trial using a quaternary
linear code. Here a switched binary checksum gives a separate construction,
an explicit list and a certificate for this cell. The percentage uses the
published tables. The exact maximum remains open.

## Reproduction

Run `python -I run.py > result.txt` under Python 3.12. The verifier
needs only the standard library and takes no input. It checks the
decoded list and both upper certificates with integer arithmetic.
The last line matches `claim.json` byte for byte.

```json
{"interval": ["13178880", "21055320"]}
```

The one-CPU offline run in `lts-biology-run:ba0c7bb96b07` with only
`run.py` mounted read-only took 2.119 seconds including Docker startup
and emitted 104,550 bytes. A repeat on Python 3.12.16 took 1.790 seconds,
measured 27,204 KiB peak process RSS using `resource.getrusage` and
reproduced every byte. Both `-O` and `-OO` exited 1 with empty stdout.

### Read the explicit list

The first JSON line contains `words`, a Base64-encoded zlib stream.
The first 65,536 bytes store 16 tables of 2,048 little-endian 16-bit
low masks each. The next 2,048 bytes store table 16 with 1,024 masks.
Each remaining three-byte row gives a little-endian GC mask and a
one-byte table index. Use every table entry in order for that row.
This reader needs only the output and can stream all representatives.

```python
import base64, json, zlib

def words(record):
    raw = zlib.decompress(base64.b64decode(record["words"], validate=True))
    assert len(raw) == 67584 + 3*6470
    for p in range(67584, len(raw), 3):
        g = int.from_bytes(raw[p:p+2], "little")
        k = raw[p+2]
        assert k <= 16
        for q in range(4096*k, min(4096*(k+1), 67584), 2):
            t = int.from_bytes(raw[q:q+2], "little")
            yield "".join("ATCG"[2*((g>>i)&1) + ((t>>i)&1)] for i in range(16))

with open("result.txt") as stream:
    record, claim = map(json.loads, stream)
assert (record["table"], record["n"], record["d"], record["w"]) == ("GC,RC", 16, 3, 8)
assert sum(1 for _ in words(record)) == record["size"] == 13178880
```

## Constructing the doubled code

Index bits from zero with bit zero on the left of the DNA word.
Use two 16-bit masks $g,t$ and read symbol $2g_i+t_i$ in ATCG order.
The GC positions are the support of $g$. For bit reversal $R$ the mate
is $(Rg,65535\oplus Rt)$. Distance is the population count of
$(g\oplus h)\mathbin{\mathrm{OR}}(t\oplus v)$.

Let $A(g)$ and $B(t)$ be the XORs over set bits of the following labels.

```text
A    0  2  3  1  8 10 11  9 12 14 15 13  4  6  7  5
B   16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31
```

For each weight-eight mask use all low masks satisfying

$$
 B(t)=4\oplus A(g)\oplus
 [\mathrm{wt}(g_{0..3})=\mathrm{wt}(g_{12..15})].
$$

The label map $i\mapsto A_i$ applies the two-bit permutation
$(0,2,3,1)$ independently to the two base-four digits of $i$.
Both it and $i\mapsto A_i\oplus i$ are binary linear permutations.
Without the bracket, a swap $i,j$ changes the checksum by neither
zero nor $i\oplus j$. Toggling the low bit could break this only
when $A_i\oplus A_j=1$ or $(A_i\oplus i)\oplus(A_j\oplus j)=1$.
Both require $i,j$ in the same four-position block. Such a swap
leaves the bracket unchanged. This permits the switch on 3,418 masks.

Every selected $t$ has even weight by its checksum's top bit.
Reversal replaces each label index by $i\oplus15$, leaving both XORs
unchanged on even-weight masks. The XOR of all 16 low labels is
zero, so complementing $t$ also preserves its checksum. The bracket
is reversal invariant. On a palindromic $g$ each of the four selected
mirror pairs contributes the same XOR, giving $A(g)=0$ and target 5.
A fixed low mask would choose one index per mirror pair, giving
checksum 0 or 15 since the XOR of indices 0 through 7 is zero.
Thus no word is its own mate.

Each of the 12,870 GC masks has 2,048 low masks. For $g<Rg$ keep all
of them. For the 70 masks with $g=Rg$ keep just the 1,024 low masks
smaller than their mates. This gives $6400\cdot2048+70\cdot1024$
representatives.

## Exhaustive checks on the list

The verifier decodes the payload, checks uniqueness and checks every
table against its checksum. It forms the mate sets, checks disjoint
halves for the palindromic rows and uses each GC mask orbit exactly
once. The doubled list fills every prescribed table. The program
expands all letters column by column, checks all 16 positions against
the alphabet and both bits, and checks the complemented reversed
columns and weight eight on both sides.

All unordered pairs in the doubled list fall into three groups.
This includes all representative pairs, all mate pairs and all cross
pairs, including a representative against its own mate.

| GC mask difference | Unordered word pairs | Verification |
| --- | ---: | --- |
| Zero | 26,977,167,360 | Check all 2,047 nonzero differences of checksum zero. |
| Two bits | 1,727,382,159,360 | Check all 411,840 mask swaps. |
| Four or more bits | 345,611,383,603,200 | Each changed class forces a mismatch. |

For a swap of $i,j$, distance below three would require a low XOR
supported on those two positions. Its checksum must belong to
$\{0,B_i,B_j,B_i\oplus B_j\}$. The program excludes all four values
for every swap. To count pairs at distance three, add one changed
low bit outside the swap. Each qualifying difference gives 2,048
pairs on that mask pair. Exactly 1,686,896,640 pairs attain three.
For the last group, each mask has $\binom8k^2$ neighbors differing
in $2k$ bits. The three counts sum to $\binom{26357760}{2}$.

A separate pass counts every self-distance using the actual low XOR
with the mate. The doubled counts are divided by two.

| Distance | 4 | 6 | 8 | 10 | 12 | 14 | 16 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Pairs | 48,640 | 225,280 | 1,020,928 | 2,367,488 | 4,132,352 | 3,731,456 | 1,652,736 |

An independent C++ check on the Docker output reconstructed the
strings, matched this histogram, tested disjoint radius-one binary
balls within each mask and checked that the two low lists projected
away from each swap have no common entry.

## Upper bound from binary projections

Any feasible representative set doubles to a distance-three code,
since RC preserves distance and GC weight. Within one GC mask the
low bits form a binary distance-three code. Appending a parity bit
gives an even binary code of length 17 and distance at least four.
I give an integer dual for the bound $A(17,4)\le3272$ of
[Pin-Chieh Tseng and Wei-Hsuan Yu, Integer projections and capacity,
Table I and Theorem 7](https://arxiv.org/pdf/2612.18146).
The following six subspaces and weights suffice to verify it locally.

Assume a subset of $s=3273$ extended words. For a 17-bit vector $v$
let $S_v=\sum_x(-1)^{v\cdot x}$ and
$E_k=\sum_{\mathrm{wt}(v)=k}S_v^2\ge0$.
Put $K_k(n,i)=[z^k](1-z)^i(1+z)^{n-i}$. Summing $K_k(17,i)$ over
ordered pairs at their distances gives $E_k$ by expanding the signs.
Use coefficients $(10,6,6,3,3,1,1)$ at degrees zero through six.
Their combination is 28,672 on the diagonal, zero at 4 through 14
even, and 4,096 at 16. At most one word lies at distance 16 from
a given word because all such words are one step from its antipode.
Subtracting the constant term gives

$$
5\sum_{k=1}^6 c_k E_k \le 5s(32768-10s)=621870.
$$

For each basis in `PROJECTIONS`, let $V$ be its span and $q=|V|$.
Partition the words by their inner products with the basis vectors.
If the occupancies are $h_j$, character orthogonality gives
$\sum_{v\in V}S_v^2=q\sum_j h_j^2$. Indeed, for a pair in different
bins the signs cancel, and for a pair in the same bin they sum to $q$.
With $r=s\bmod q$, balancing integer occupancies and dropping $S_0^2$
leaves at least $r(q-r)$.

Average over coordinate permutations. Since each word has even parity,
complementing $v$ leaves $S_v$ unchanged. A vector of folded weight
$k=\min(\mathrm{wt}(v),17-\mathrm{wt}(v))$ contributes
$E_k/\binom{17}k$ on average. The verifier enumerates each span,
checks rank, excludes the all-ones vector and accumulates the weighted
multiplicities for nonzero vectors. They are
$(510,4080,10200,35700,30940,61880,0,0)$ at weights one through eight,
equal to $5c_k\binom{17}k$ with absent coefficients zero.
The weighted occupancy floors total **719,406**, exceeding 621,870.
Thus each mask holds at most 3,272 words and

$$
2M\le\binom{16}8\cdot3272=42{,}110{,}640.
$$

I found the subspaces by varying binary generator columns, penalizing
folded weights outside one through six, then fitting nonnegative
multipliers against these coefficient budgets. The search and any
numerical optimization are unnecessary for verification.

## Independent constant-GC association-scheme dual

The full GC dual excludes $m=42{,}161{,}817$ doubled-layer words,
giving $M\le21{,}080{,}908$ on its own. The interval uses the smaller
of the two bounds. For each proof one may take a subset of the excluded
size from a larger code. Neither upper proof requires the construction.

For an ordered pair let $r$ count GC-to-AT changes, also the number of
AT-to-GC changes. Put $u=8-r$. Let $j,t$ count disagreements on the
$u$ common GC and $u$ common AT positions respectively. The verifier
checks all 278 triples with $0\le r\le8$, $0\le j,t\le u$ and
$2r+j+t\ge3$. It scores the diagonal separately.

A triple $(a,b,\ell)$ in `COEFF` has kernel zero for $a>u$ or $b>u$.
Otherwise use falling factorials and the kernel

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}i
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2.
$$

For a Gram representation, choose disjoint sets of $a$ GC and $b$
AT positions, then an ordered list of $\ell$ disjoint ordered pairs
on the unused positions. Give a word value zero if any selected
class fails. Otherwise multiply its selected signs (A and C positive,
T and G negative) by $g_p-g_q$ on each ordered pair. Summing products
over feature choices gives the displayed kernel times $2^\ell$.
The first choices give the two sign coefficients. A positive pair
uses common GC and common AT endpoints. A negative pair uses opposite
class changes. Both orientations contribute equally, and the falling
factorials count endpoints without replacement. Thus each kernel is
positive semidefinite and sums to a nonnegative number on the code.

A quadruple $(a,b,c,d)$ counts common patterns with exact letters
at $a$ GC and $b$ AT positions and classes alone at another $c$ GC
and $d$ AT positions. The kernel is

$$
\binom{u-j}a\binom{u-t}b\binom{u-a}c\binom{u-b}d
$$

when $a,b\le u$, and zero otherwise. The number of patterns and their
total incidences are

$$
P=2^{a+b}\binom{16}a\binom{16-a}b\binom{16-a-b}c\binom{16-a-b-c}d,
\qquad
L=m\binom8a\binom8b\binom{8-a}c\binom{8-b}d.
$$

The kernel sums to the sum of squared occupancies. For $L=qP+e$,
$0\le e<P$, this is at least $(P-e)q^2+e(q+1)^2$, by summing
$(h-q)(h-q-1)\ge0$ over integer occupancies $h$.

The program adds each weighted kernel in both class orders, exchanging
$j,t$. The pattern floor doubles. Finally subtract `FAR` on pairs with
$r=0$ and $j+t\ge15$. Each word has at most one such neighbor since
both possible distances are within one of its binary antipode in the
same mask. Thus the correction costs at most $m\cdot\texttt{FAR}$ in
the lower bound. With corrected floor $F$, diagonal $S$ and largest
allowed score $U$, the total must obey $F\le mS+m(m-1)U$.

```text
F                    36948838881372587736556194750365102505984
S                            876357756492532545248036275617792
U                                          1542906800301408256
F - mS - m(m-1)U             782903779226459425645523147685888
```

The positive gap is the contradiction. The LP search used scaled
kernels, then rounded the multipliers to integers. The verifier checks
the signs, index ranges and final inequality from scratch. I also
recomputed this gap using polynomial multiplication for the signs
and a recurrence on the first contrast pair.

## Choice of cell and sources

I compared the two assigned length-16, weight-eight entries in the
reverse-complement table. The last column reports my verified trials.

| Distance | Gaborit–King | ASP Table 8 | Survey XII | owhs | Trial |
| ---: | ---: | ---: | ---: | --- | ---: |
| 3 | 13,174,400 | 13,174,400 | 13,174,400 | absent | 13,178,880 |
| 7 | 12,864 | 13,856 | 13,856 | absent | 13,856 |

I checked the [Gaborit–King second table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
and credit Smith, Aboluion, Montemanni and Perkins
[SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005) for their
contributions to the tables. I checked
[Aboluion, Smith and Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
via [Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It reports 137 ties and 33 increases with no missing cells. At length
16 it records an increase at seven and a tie at three.
Limbachiya, Rao and Gupta's [The Art of DNA Strings, Tables XII and XIII](https://arxiv.org/pdf/1607.00266#page=12)
places both entries in XII. XIII begins at distance ten.
I checked all 39 entries and 36,696 listed words in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, alphabet, length, GC weight, uniqueness and pairwise distances,
including mates for RC entries. Its only length-16 entry has distance 12.

At seven I used the binary span of the following integers, with bits
$2i,2i+1$ giving $g_i,t_i$ respectively.

```text
21845 43690 334817 666994 1129607 2233545 4269875 8534289
16852620 33700804 67188840 134356156 268503834 537005359 1073812907 2147625725
```

The 65,536-word BCH parent has minimum nonzero symbol weight seven.
Its weight-eight layer contains 27,840 words. I tested all 256
palindromic shifts $z$ in $(g,t)\mapsto(Rg,Rt\oplus z)$.
Each is ordinary RC in translated coordinates, using a low translation
$b$ with $b\oplus Rb=65535\oplus z$. Sixteen shifts preserve the
layer. Two fix 224 words and fourteen fix 128. Removing fixed words
at $z=4080$ gives 13,856 pairs.

I also checked all 843,420,480 weight-eight words outside that layer.
For each GC mask I enumerated cosets of the 32-element low kernel.
For a coset representative I found conflicts with the full layer at
distances below seven. Translating the low bits of both words by a
kernel element preserves a conflict. For each conflict I discarded
all translations for which its layer word survived the fixed-word
removal. No outside word survived. Removed fixed words themselves
fail the self-distance test. This rules out adding one pair while
holding the trial fixed. Exchanges or other families could improve it.

At three, each low list here is a coset of a binary linear code.
Disjoint radius-one balls of size 17 give at most $65536/17$ words
per mask. A linear coset has power-of-two size, hence at most 2,048.
The construction reaches this family ceiling. The comparison selects
the larger gain found, with no claim of unrestricted optimality.

## Prior submissions and credits

On December 14, 2026 I reviewed changed paths for 743
[open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #830 and screened the 136 matching submission READMEs.
Neither target was claimed. The comparison trials of #707 and #717
are credited above. The list encoding and full GC proof build on #707,
#803, #805 and #810. I also credit #830 (mrcoven94-127),
#829 (mrcoven94-126), #827 (mrcoven94-125, ordinary GC at 13,3,6),
#826 (mrcoven94-124), #824 (mrcoven94-123), #823 (mrcoven94-122),
#822 (mrcoven94-121), #821 (mrcoven94-120) and the following prior
submissions to this problem.

#820 (mrcoven94-119), #819 (mrcoven94-118), #818 (mrcoven94-117),
#817 (mrcoven94-116), #812 (mrcoven94-115), #811 (mrcoven94-114),
#810 (mrcoven94-113), #809 (mrcoven94-112), #808 (mrcoven94-111),
#807 (mrcoven94-110), #806 (mrcoven94-109), #805 (mrcoven94-108),
#804 (mrcoven94-107), #803 (mrcoven94-106), #802 (mrcoven94-105),
#801 (mrcoven94-104), #800 (mrcoven94-103), #799 (mrcoven94-102),
#797 (mrcoven94-101), #796 (mrcoven94-100), #793 (mrcoven94-99),
#792 (mrcoven94-98), #791 (mrcoven94-97), #790 (mrcoven94-96),
#789 (mrcoven94-95), #788 (mrcoven94-94), #785 (mrcoven94-93),
#784 (mrcoven94-92), #783 (mrcoven94-91), #782 (mrcoven94-90),
#780 (mrcoven94-89), #779 (mrcoven94-88), #777 (mrcoven94-87),
#776 (mrcoven94-86), #774 (mrcoven94-85), #773 (mrcoven94-84),
#772 (mrcoven94-83), #770 (mrcoven94-82), #768 (mrcoven94-81),
#767 (mrcoven94-80), #766 (mrcoven94-79), #765 (mrcoven94-78),
#764 (mrcoven94-77), #763 (mrcoven94-76), #762 (mrcoven94-75),
#760 (mrcoven94-74), #759 (mrcoven94-73), #758 (mrcoven94-72),
#756 (mrcoven94-71), #754 (mrcoven94-70), #753 (mrcoven94-69),
#751 (mrcoven94-68), #750 (mrcoven94-67), #749 (mrcoven94-66),
#747 (mrcoven94-65), #746 (mrcoven94-64), #745 (mrcoven94-63),
#744 (mrcoven94-62), #742 (mrcoven94-61), #741 (mrcoven94-60),
#740 (mrcoven94-59), #739 (mrcoven94-58), #738 (mrcoven94-57),
#734 (mrcoven94-56), #733 (mrcoven94-55), #732 (mrcoven94-54),
#731 (mrcoven94-53), #729 (mrcoven94-52), #728 (mrcoven94-51),
#727 (mrcoven94-50), #725 (mrcoven94-49), #724 (mrcoven94-48),
#721 (mrcoven94-47), #720 (mrcoven94-46), #719 (mrcoven94-45),
#718 (mrcoven94-44), #717 (mrcoven94-43), #716 (mrcoven94-42),
#715 (mrcoven94-41), #714 (mrcoven94-40), #713 (mrcoven94-39),
#712 (mrcoven94-38), #707 (mrcoven94-37), #705 (mrcoven94-36),
#704 (mrcoven94-35), #702 (mrcoven94-34), #701 (mrcoven94-33),
#686 (mrcoven94-32), #681 (mrcoven94-31), #680 (mrcoven94-30),
#677 (mrcoven94-29), #675 (mrcoven94-28), #674 (mrcoven94-27),
#672 (mrcoven94-26), #668 (mrcoven94-25), #667 (mrcoven94-24),
#664 (mrcoven94-23), #662 (mrcoven94-22), #659 (mrcoven94-21),
#656 (mrcoven94-20), #652 (mrcoven94-19), #650 (mrcoven94-18),
#647 (mrcoven94-17), #646 (mrcoven94-16), #640 (mrcoven94-15),
#636 (mrcoven94-14), #630 (mrcoven94-13), #625 (mrcoven94-12),
#619 (mrcoven94-11), #614 (mrcoven94-10), #609 (mrcoven94-9),
#598 (mrcoven94-8), #595 (mrcoven94-7), #583 (mrcoven94-6),
#581 (mrcoven94-5), #579 (mrcoven94-4), #567 (mrcoven94-3),
#475 (mrcoven94-2), #421 (mrcoven94-1), #552 (marko-vasic-1),
#443 (Nyovelt-1).
