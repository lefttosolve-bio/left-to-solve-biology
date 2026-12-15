# 136 ordinary constant-GC words at (14, 9, 7)

$$
\boxed{136 \le A_4^{\mathrm{GC}}(14,9,7) \le 550}
$$

This claims one entry in the first table. There is no reverse-complement
constraint. The 136 words improve the published ordinary entry of 112
by **24 words (21.43%)**. The exact maximum remains open.

The construction also adds six words to the 130-word exploratory result
in [#780](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/780).
The verifier proves two facts about this construction. No independent
permutations of the four letters at the 14 coordinates give a larger
weight-seven layer of the same 256-word parent. No deletion of up to
six of the 136 words permits a net increase, even allowing insertions
from outside that parent.

## Reproduce the interval

Run `python -I run.py > result.txt` with Python 3.12. The program
takes no input. It uses only standard-library integer arithmetic.
The first JSON line gives the literal strings, parameters, distance
counts, search checks and upper certificate. The last line matches
`claim.json`.

```python
import json

with open("result.txt") as f:
    record, claim = map(json.loads, f)
assert (record["table"], record["n"], record["d"], record["w"]) == ("GC", 14, 9, 7)
assert len(record["words"]) == record["size"] == 136
assert sum(record["unordered_distances"]) == 9180
assert claim == {"interval": ["136", "550"]}
```

With only `run.py` mounted in `lts-biology-run:ba0c7bb96b07`, the
offline, read-only one-CPU command took 3.918 seconds including
startup and printed 2,864 bytes. An instrumented repeat under the same
limits on Python 3.12.16 took 4.120 seconds, measured 64,640 KiB peak
process RSS using `resource.getrusage` and reproduced the same bytes.
Both `-O` and `-OO` exited 1 with empty stdout.

## Choice of cell

I ranked the trials by the ratio of their size to the largest
comparison in their row. The last column gives the smallest integer
size strictly beating that comparison times $136/112$. The ranking
is limited to the constructions screened below. Only the last row
is submitted.

| Distance | GK ordinary | Twice ASP | Twice owhs RC | Twice open RC | Trial | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 1,537,536 | 1,537,536 | none | 1,736,128 (#715) | 1,757,184 | 2,108,156 |
| 4 | 439,296 | 384,384 | none | none | 439,296 | 533,431 |
| 5 | 28,032 | 23,756 | none | 54,912 (#713) | 54,912 | 66,679 |
| 7 | 1,856 | 1,592 | none | none | 1,856 | 2,254 |
| 8 | 512 | 416 | none | 640 (#721) | 640 | 778 |
| 9 | 112 | 98 | 104 | none | **136** | 137 |

The [Gaborit–King tables of June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
mark 112 with m for a miscellaneous GK construction. The x entries at
four, five, seven and eight credit [Smith, Aboluion, Montemanni and
Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion, Smith and Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of the transcription with the GK RC table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
The six values agree with Table XII of [Limbachiya, Rao and Gupta](https://arxiv.org/pdf/1607.00266#page=10).
I retained the comparisons even where ASP allows a choice of GC weight.

For each RC entry, adjoining the reverse complements doubles the size.
The RC condition separates the two halves, including each word from
its own mate. The transformation preserves GC weight and Hamming
distance. I verified size, distinctness, alphabet, length, GC count and
distances for all 39 records (36,696 listed strings) in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json),
including the mates in each RC distance check. The only entry in the
six rows is RC at nine with 52 representatives.

On December 14, 2026 I checked the changed paths of all 708
[open Biology pull requests](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #795 and the 108 matching submission READMEs. None claims
an ordinary entry among these six. The three relevant RC claims are
[#715](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/715),
[#713](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/713)
and [#721](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/721).

### Comparison searches

For distances three through five I repeated the check-column
experiments of #780. Let $A_i,B_i$ be the two binary syndrome
columns at position $i$. I tested that any choice of one nonzero
column from each of one to $d-1$ different planes
$\{A_i,B_i,A_i+B_i\}$ has nonzero sum. A binary functional nonzero
on every plane picks out a unique nonzero column in each plane for
the low bit. For each such assignment I counted weight-seven GC
masks by syndrome modulo the low span, multiplying each count by
the size of the low kernel.

* At three use $A_i=32+i$ and $B_i=16\oplus i\oplus xi$ for
  $0\le i<14$, multiplying by $x$ modulo $x^4+x+1$.
* At four use the first 14 affine ovoid points
  $(1,x,y,x^2+xy+\alpha y^2)$ of #707, in lexicographic order
  on $0,1,\alpha,1+\alpha$, with $\alpha^2=1+\alpha$. Take
  the point and its $\alpha$ multiple as binary columns.
* At five use the eleven-bit labels in #713. The three cases
  gave 3, 9 and 18 eligible functionals respectively.

At seven I used the two seven-position blocks of #754. On each of
the two cubic constituents over the eight-element field I joined
the two binary tracks of the first block to those of the second by
an invertible two-by-two matrix. I tested both matrices independently.
Of the $504^2$ choices, 3,528 gave minimum distance at least seven.
At eight I used the ten generators of #721. I counted the weight-seven
layers for GC forms summing to zero and all translations, as in #780.
At nine the punctured ovoid trial of #754 and #780 gave 130. The
order-three search below gave 136.

## Construction

At each coordinate label a letter by two bits $g,t$ with zero-based
index $2g+t$ in `ATCG`. For each eight-bit message $m$ form the
14-bit masks

$$
g_i=\langle m,\mathrm{GC}_i\rangle + (1664)_i,
\qquad t_i=\langle m,\mathrm{LOW}_i\rangle .
$$

Here the inner product is binary, $(1664)_i$ denotes bit $i$ of 1664,
and bit zero comes first. The two rows of column labels are

```text
 GC   6  98 116 178 166 235 152  99 131 177 230 212 45 57
LOW  80  48  54  71 120 127  95 155 124  67  88  91  5 14
```

Following the order-three search idea in #770, split each column into
blocks of three, three and two bits. The map
$(a,b,c)\mapsto(b,a+b,c)$ acts on the two-dimensional binary column
spaces. I used four orbits of length three and two fixed spaces. A
local search replaced one orbit at a time, penalizing every nonzero
message by its number of zero symbols beyond five. I tried coordinate
letter assignments on parents with zero penalty. The verifier needs
only the displayed columns.

The 255 nonzero message differences all change at least nine letters.
The translated GC weights $1,3,5,7,9,11,13$ have multiplicities
$2,12,46,136,46,12,2$. Keep exactly the weight-seven words. The
verifier checks the resulting strings individually and counts
letter mismatches directly on every unordered pair.

| Distance | 9 | 10 | 11 | 12 | 13 | 14 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Pairs | 2,782 | 2,624 | 1,528 | 624 | 1,370 | 252 |

### Best layer of this parent

The six possible two-letter GC subsets at a position are precisely
the three nonzero binary linear forms on its two bits and their
complements. If the sum of the chosen columns is nonzero, any offset
leaves exactly 128 messages of odd weight. For zero sum, matching
the two seven-column XORs gives 18,627 assignments before offsets.

For one assignment let $V$ be the space of projected masks and
$H=V^\perp$ its binary dual. A member of $H$ selects columns whose
XOR is zero. For an offset $b$, the number of messages giving weight
seven is

$$
\frac{256}{2^{14}}\sum_{h\in H}(-1)^{h\cdot b}
[z^7](1-z)^{|h|}(1+z)^{14-|h|}.
$$

Indeed, the sum of the characters over $H$, divided by $|H|$, tests
membership in $V$. Each projected mask occurs $256/|V|$ times.
The verifier orders $H$ by subset sums of a basis and uses successive
sum and difference steps to evaluate all characters. The maximum
is 136.

### Exchanges of at most six words

Call a selected word a neighbor if it agrees with the candidate in
at least six positions. The verifier finds a translation by XOR
that preserves the selected set and complements all GC bits. Thus
only half of the 3,432 GC masks need to be scanned. For a fixed
mask, the 16,384 low masks are represented by bits of one integer.
Only coordinates in the same class can agree. The left table counts
agreements on the first seven positions, capped at six. The right
table tests whether the other seven positions supply the remaining
agreements. Binary addition in parallel counts neighbors, saturating
at seven. For low counts the verifier recovers the actual neighbor
sets for both halves.

Among the 56,229,752 outside words, none has fewer than three
neighbors. An insertion requires deleting all its neighbors. The
table counts neighbor sets with multiplicity for different candidates.

| Size | Outside words | Distinct unions | Most insertions allowed by a union |
| ---: | ---: | ---: | ---: |
| 3 | 28 | 28 | 1 |
| 4 | 190 | 192 | 2 |
| 5 | 1,590 | 1,656 | 2 |
| 6 | 8,944 | 10,789 | 4 |

The starting unions are individual neighbor sets. Add another set
whenever it increases the union size to at most six. A size-six
set can only contribute its own union within that limit. Hence the
enumeration covers all possible unions, including those obtained
by disjoint sets. For each union count all outside words whose
neighbors are contained in it. Even ignoring conflicts among these
words, the count is smaller than the number of required deletions.

## Integer upper certificate

Suppose a larger code has at least $m=551$ words and take a subset
of exactly that size. Count ordered pairs with the diagonal included.
Let $r$ be the number of positions changing from GC to AT. The
same number change from AT to GC. Write $u=7-r$. The two words
have $u$ common GC and $u$ common AT positions. Let $j,t$ be the
numbers of mismatches in those respective classes. Distance is
$2r+j+t$.

### Association-scheme kernels

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(x)_k$ be the
falling factorial. For a key $(a,b,\ell)$ in `PSD` use zero when
$u<\max(a,b)$ and otherwise use

$$
K_a(u,j)K_b(u,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(u-b)_{\ell-i}(r)_i^2 .
$$

For a Gram representation choose disjoint sets of $a$ GC and $b$
AT positions. A word with any wrong class has feature zero.
Otherwise take the product of the low-bit signs on those sets. On
the remaining positions choose an ordered list of $\ell$ disjoint
pairs and multiply by the differences of GC indicators across
the pairs. Sum the two words' feature products over all choices,
dividing by $2^\ell$ for pair orientations.

The two signed subset sums give the two coefficients $K$. An endpoint
pair contributes positively when it joins common GC to common AT
and negatively when it joins opposite changes of class. Choosing
the negative pairs and filling the endpoints without replacement
gives exactly the displayed kernel. Its sum over codeword pairs is
nonnegative because it is a positive multiple of a sum of squares.

### Occupancy and contradiction

The term $(a,b)$ in `OCC` counts agreements on $a$ exact GC letters
and $b$ exact AT letters, so its value is
$\binom{u-j}a\binom{u-t}b$. There are
$L=2^{a+b}\binom{14}a\binom{14-a}b$ such patterns. The words have
$Q=m\binom7a\binom7b$ total incidences with them. The kernel sum
is the sum of squared integer occupancies. For $Q=qL+s$ with
$0\le s<L$ it is at least $(L-s)q^2+s(q+1)^2$, by summing
$(h-q)(h-q-1)\ge0$ over all occupancies $h$.

The program uses the ten positive PSD multipliers and two positive
occupancy multipliers in the source. It includes both orientations
$(j,t)$ and $(t,j)$ for each term. The diagonal score is 209,219,808.
Across all 111 allowed off-diagonal types the largest score is
708,960. The weighted occupancy lower bound therefore implies

$$
330{,}281{,}392{,}896
\le \sum_{x,y} S(x,y)
\le 551(209{,}219{,}808)+551\cdot550(708{,}960)
=330{,}130{,}442{,}208.
$$

The contradiction by 150,950,688 excludes 551 and all larger sizes.
An independent calculation used polynomial multiplication, recursion
on the first contrast pair and the equivalent occupancy expression
$(2q+1)Q-q(q+1)L$. It reproduced the gap. Encoding each output
letter by a separate bit also reproduced every distance count.

## Credits

The comparison and exchange checks build on #754 and #780. The
column search adapts #770. The association-scheme and occupancy
arguments follow the earlier submissions below. The preceding RC
submission #792 (mrcoven94-98) concerns
$A_4^{\mathrm{GC,RC}}(20,6,10)$. Other relevant work includes
#793 (mrcoven94-99) and #791 (mrcoven94-97).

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
