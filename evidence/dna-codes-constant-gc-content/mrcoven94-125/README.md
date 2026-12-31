# 488,960 ordinary constant-GC words at (13, 3, 6)

$$
\boxed{488960\le A_4^{\mathrm{GC}}(13,3,6)\le 823675}
$$

The code adds **15,872 words (+3.35%)** to 473,088 in the first
Gaborit–King table. It exceeds the doubled #731 construction by
39,424 words (+8.77%). This is a single ordinary GC claim. There
is no reverse-complement condition. The exact maximum remains open.

## Reproduction

Run `python -I run.py > result.txt` in Python 3.12. The program reads
no input and uses standard library integer arithmetic. The first JSON
line gives the parameters, explicit word list, unordered pair counts by
distance starting at zero, outside neighbor counts and dual totals.
The second line matches `claim.json`.

```json
{"interval": ["488960", "823675"]}
```

The offline, one-CPU Docker run using `lts-biology-run:ba0c7bb96b07`
with only `run.py` mounted read-only took 5.193 seconds including startup
and emitted 655,391 bytes. A measured repeat under the same limits on
Python 3.12.16 took 4.636 seconds and reproduced every byte. Peak process
RSS was 55,444 KiB by `resource.getrusage`. Both `-O` and `-OO` exited 1
with empty stdout.

### Reading the word list

Decode `words` from Base64. Each 514-byte row starts with a two-byte
little-endian GC mask. The remaining 512 bytes each represent one word.
The byte gives the first eight low bits. Groups of sixteen consecutive
bytes share the same five remaining bits, counting from 0 to 31. This
reader uses only stdout.

```python
import base64
import json

def decode(record):
    data = base64.b64decode(record["words"], validate=True)
    assert len(data) == 955 * 514
    for p in range(0, len(data), 514):
        g = int.from_bytes(data[p:p+2], "little")
        for j, b in enumerate(data[p+2:p+514]):
            t = 256 * (j // 16) + b
            yield "".join("ATCG"[2*((g >> i) & 1) + ((t >> i) & 1)]
                          for i in range(13))

with open("result.txt") as stream:
    record, claim = map(json.loads, stream)
assert (record["table"], record["n"], record["d"], record["w"]) == ("GC", 13, 3, 6)
assert len(set(decode(record))) == record["size"] == 488960
assert sum(record["unordered_distances"]) == 119540696320
assert claim == {"interval": ["488960", "823675"]}
```

## Construction

Number positions from zero on the left. Bit $i$ of $g$ selects the
class AT or CG and bit $i$ of $t$ chooses the first or second letter
in that class. Let $B(t)$ be the XOR of the following labels at set
bits of $t$.

```text
5 14 3 2 13 8 11 4 15 12 7 10 1
```

For each integer $16g+s$ in `ROWS`, take all $(g,t)$ with $B(t)=s$.
Enumerating all 8,192 low masks gives 512 preimages of each checksum.
There are 955 distinct masks $g$ of weight six, giving $955\cdot512$
words. The program decodes its own output and checks each recovered
mask pair against this specification. It builds every literal string,
checks length, alphabet and GC count, and inserts the strings in a
single set to check global distinctness.

### Finding the rows

I extended the eight-position prefix construction from #823 with
a ninth label 15. I kept its four suffix labels and initially wrote
$g=p+512q$. The trial checksum was $C[p]\oplus A(q)$, where $A$
uses the four labels 11, 4, 6 and 8. A missing prefix contributes
zero rows. An included prefix contributes $\binom4{6-|p|}$ rows.

For a swap of positions $i,j$, the forbidden checksum differences
are $0,B_i,B_j,B_i\oplus B_j$. A low difference giving distance
less than three must vanish outside the swap. Thus these four
values give the exact conflict test. For a prefix-to-suffix swap,
the change in $A(q)$ also enters the checksum difference. The four
suffix pairs $\{A_i,A_i\oplus B_{9+i}\}$ are disjoint, so swaps
within the suffix cannot cause a conflict.

I seeded the half with ninth bit zero from #823. I sampled prefix
insertions, removed conflicting assignments and temporarily blocked
their reinsertion. Restarts from perturbed best tables reached 910
rows. I then removed the prefix restriction. In the graph on all
$1716\cdot16$ choices $(g,s)$, choices with equal masks conflict,
and different masks conflict exactly by the swap test above. I kept
counts of selected neighbors, inserted free choices, and tried moves
displacing one to three choices with occasional larger perturbations.
That gave 954 rows and a further restart search reached 955. The
certificate needs only the resulting list.

### All pairwise distances

The distance is the population count of $(g\oplus h)\lor(t\oplus t')$.
For a pair of rows $(g,s),(h,z)$ and any fixed $t$ in the first row,
the map $v\mapsto t\oplus v$ bijects the fiber $B(v)=s\oplus z$
with the second row. Its distance depends only on $g\oplus h$ and
$v$. The verifier groups equal row differences and checksum differences,
tests every $v$ and counts 512 pairs per row pair for each $v$.
Within rows it tests every nonzero $v$ with $B(v)=0$, counting
$488960/2$ pairs per difference because both orders occur.
All 119,540,696,320 unordered pairs are covered.

| Distance | Pairs |
| ---: | ---: |
| 3 | 24,394,240 |
| 4 | 138,859,264 |
| 5 | 616,808,960 |
| 6 | 2,466,467,840 |
| 7 | 7,066,049,536 |
| 8 | 15,263,766,784 |
| 9 | 25,079,090,176 |
| 10 | 29,615,943,680 |
| 11 | 24,215,644,672 |
| 12 | 12,192,520,448 |
| 13 | 2,861,150,720 |

A separate C++ audit read the decoded strings with the two-bit
alphabet order ACGT. It checked every string and global uniqueness.
It translated each row by its first word using XOR, verified that
all translated rows were the same set closed under XOR, and compared
the first word of each row to every word of every later row and to
its own remaining members. Translation preserves Hamming distance,
so multiplying by 512 between rows and 256 within rows reproduced
the entire histogram.

The code is also maximal under inclusion. For fixed $g,s$, every
word in the row has the same number of codewords within distance
two. Count low changes of weight at most two with $g$ unchanged
and the four possible low changes on each GC swap. Each change
determines a unique target word. The verifier checks that selected
words see only themselves and all 13,568,512 omitted words see
at least one codeword. This does not imply optimality.

## Upper certificate

I use the ordinary-code dual from [#731](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/731)
directly. Assume $m=823676$ words exist, taking a subset if necessary.
For ordered pairs including the diagonal, let $r$ be the number of
GC positions becoming AT, also the number changing the other way.
Write $u=6-r$ and $v=7-r$. Let $j,t$ count disagreements on the
common GC and AT positions respectively. Distance is $2r+j+t$.

### Positive semidefinite kernels

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and $(x)_k$ for falling
factorials. A triple $(a,b,\ell)$ in `COEFF` contributes the kernel

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}i
 (u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

All kernels vanish when $a>u$ or $b>v$. Choose disjoint sets of
$a$ GC and $b$ AT positions. The feature of a word is zero on a
class mismatch. Otherwise it is the product of low-bit signs on
those sets times $\prod(g_p-g_q)$ for a list of $\ell$ ordered
pairs of further positions, with all endpoints distinct.

Sum products of features over the choices and divide by $2^\ell$.
The signs give the two polynomial coefficients. Each positive
endpoint product uses a common GC and common AT position. Each
negative one uses opposite class changes. Choosing the $i$ negative
slots and assigning endpoints gives the displayed factorials.
The two orientations of each pair cancel the divisor. This Gram
representation makes the ordered total nonnegative.

### Integer occupancy constraints

A quadruple $(a,b,l,7)$ requires GC at $a$ specified positions and
AT at $b$ other positions. The number of patterns and incidences are

$$
P=\binom{13}a\binom{13-a}b,\qquad Q=m\binom6a\binom7b.
$$

For each GC mask draw seven fair bits for its AT positions, keeping
words whose AT low bits agree. For $l=0$ the draws for different
masks are independent. For $l=1$ use restrictions of one common
13-bit draw. Each word survives with probability $1/128$.
Different masks with independent draws have joint probability
$1/128^2$. In all other cases the words specify $14-v$ bits and
survive together with probability $2^{v-14}$ if $t=0$, zero otherwise.

The kernel is $128^2$ times this joint probability times
$\binom ua\binom vb$. Its ordered total is $128^2$ times the expected
sum of squared surviving pattern counts. For each integer count $h$,
$(h-q)(h-q-1)\ge0$ where $q=\lfloor Q/(128P)\rfloor$.
The expected total count is $Q/128$, so the guaranteed kernel total is

$$
(2q+1)128Q-q(q+1)128^2P.
$$

The verifier uses this integer formula without random draws.

### Contradiction

The program checks the indices and positive integer coefficients
for 148 PSD kernels and three occupancy terms. It adds their weighted
guarantees to get $H$, computes diagonal score $S$ and maximizes the
weighted score $U$ over all 161 allowed off-diagonal types. Every
pair has $0\le r\le6$, $0\le j\le u$, $0\le t\le v$, and distinct
words require $2r+j+t\ge3$.

```text
H                 1718564134263140520595897346100074551807706136576
S                 823675812751869946984895988691729888837632
U                 1533103414668651472007384204979470336
H - mS - m(m-1)U  1416916762266436074678276329709923723116544
```

The total must be at least $H$ and at most $mS+m(m-1)U$. The
positive gap excludes $m$ and hence every larger size. Neither
endpoint depends on numerical tolerances or search convergence.

## Comparison of the two ordinary cells

I compared each checked size to the largest benchmark in its row.

| Distance | GK ordinary | Twice ASP | Twice open RC | Best checked | Gain |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 473,088 | 334,526 | 449,536 (#731) | 488,960 | 3.35% |
| 4 | 109,824 | 54,752 | 109,824 (#716) | 109,824 | 0% |

At distance four I checked the full 1,716-row construction of
[#716](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/716).
I also searched for seven-bit checksums admitting a second row on a
weight-six mask, and for six-bit checksums allowing a parity restriction
on the GC masks. Neither search improved that benchmark. A size of
113,509 would beat the selected gain. This comparison ranks the
constructions tested and gives no optimality assertion about either cell.

I read the [first Gaborit–King table, June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html).
Both entries carry the linear-construction mark c. The table incorporates
[Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005)
under mark x. My numerical SAMP check is indirect through that update.
The [available text](https://www.academia.edu/106633320/Linear_and_nonlinear_constructions_of_DNA_codes_with_Hamming_distance_d_and_constant_GC_content)
describes the weight maximization but omits the numerical cells of Table 7.
For [Aboluion–Smith–Perkins (ASP, 2012)](https://doi.org/10.1016/j.disc.2011.11.021)
I read 167,263 and 27,376 in [Table 8](https://figures.academia-assets.com/99736589/table_009.jpg).
I included their doubles as benchmarks even though ASP allows a
choice of weight.

For weight six, adjoining reverse complements doubles an RC family.
The map preserves weight and distances, and the RC condition including
self comparisons separates the halves. I reran the lower verifiers
of #731 and #716 and checked their counts of 224,768 and 54,912
representatives respectively.

I checked all 39 entries in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json).
The records contain 36,696 words. I checked sizes, lengths, alphabet,
GC counts, uniqueness and distances, including reverse complements
where applicable, for 494,144,500 unordered comparisons. Neither
target occurs in either table.

On December 14, 2026 I checked changed paths for 739
[open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #826 and screened 133 matching submissions. Neither ordinary
cell was already claimed.

## Credits

The construction extends #823 (mrcoven94-122) at $(12,3,6)$.
I used the label and row-search ideas of #801, #817 and #819,
and the comparison trials of #824 (mrcoven94-123) at $(13,5,6)$.
The upper certificate uses the integer weights, Gram kernels and
occupancy argument of #731. I also credit #826 (mrcoven94-124),
#822 (mrcoven94-121), #821 (mrcoven94-120) and the following
contributors to the problem.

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
