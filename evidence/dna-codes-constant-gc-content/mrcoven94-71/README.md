# 52 ordinary constant-GC words at (13, 9, 6)

$$
52 \le A_4^{\mathrm{GC}}(13,9,6) \le 160.
$$

The two seeds below give **four more words than the 48 in owhs
(+8.33%)** and six more than the 46 in the Gaborit–King table
(+13.04%). This is one first-table claim. There is no reverse-complement
condition. The exact maximum remains open.

The verifier also establishes two properties of the construction.
It attains the maximum under the joint symmetries of rotation and
letterwise complementation. Even if both symmetries are dropped,
no exchange removing at most seven of these words can increase the size.

## Witness

```text
GATGGCCATCTAA
GCACAGTGCTTAA
```

Take all 13 cyclic shifts of each seed. Include each shift and its
letterwise complement (A swaps with T, C swaps with G). The order
of positions stays the same during complementation.

The program checks every literal string for length 13, alphabet,
and exactly six C or G letters. It checks distinctness and compares
the letters of every unordered pair. The histogram sums to 1,326.

| Hamming distance | 9 | 10 | 11 | 12 | 13 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pairs | 468 | 624 | 156 | 26 | 52 |

## Reproduction

Run `python -I run.py > result.txt` on Python 3.12. The program uses
only the standard library and exact integers. No input files, search
software or network access are needed. The first line gives the
parameters, sorted literal list, histogram and certificate totals.
The last line matches `claim.json`.

```python
import json

with open("result.txt") as f:
    record, claim = map(json.loads, f)
assert (record["table"], record["n"], record["d"], record["w"]) == ("GC", 13, 9, 6)
assert len(set(record["words"])) == record["size"] == 52
assert sum(record["unordered_distances"]) == 1326
assert claim == {"interval": ["52", "160"]}
```

The prescribed offline one-CPU Docker run in
`lts-biology-run:ba0c7bb96b07`, with just `run.py` mounted read-only,
took 4.05 seconds including startup and printed 1,478 bytes.
A repeat on Python 3.12.16 with `resource.getrusage` reported
32,440 KiB peak process RSS and identical stdout. Both `-O` and
`-OO` exited with status 1 and empty stdout.

An independent check packed the emitted letters in ACGT order,
reproduced the histogram, used binomial sums for the polynomial
coefficients and distributed incidences cyclically to check the
occupancy minima. A separate C++ scan of all 14,057,472 possible
words reproduced the neighborhood counts and exchange maxima.

## Why these two supports suffice

A support is the set of GC positions. If a code is closed under
letterwise complementation, compare a word with both members of
a different complementary pair. The two agreement counts sum to
the number of positions where the classes match. Each count is at
most four. Therefore distinct pairs cannot use the same support,
and their supports differ in at least five positions. Equal weights
make this difference even, hence at least six.

In a rotation-invariant code each support has 13 shifts, since 13
is prime and the supports are nonconstant. Encode position zero by
the least significant bit. The verifier finds 132 minimum masks of
shift orbits. Of these, 54 have support distance at least six from
all their nonidentity shifts. Exactly one unordered pair of these
54 passes the same test at every relative shift, namely 427 and 633.
There cannot be three mutually compatible orbits. The bound for this
family is thus $2\cdot13\cdot2=52$ and the seeds realize it.

To find the letters, enumerate low masks from 0 through 4095 on each
of these supports. Use the index $2g_i+t_i$ in zero-based ATCG
order, with support bit $g_i$ and low bit $t_i$. Restricting the last
low bit to zero picks one word per complementary pair. Keep assignments
that pass the within-orbit distances, then test the two orbits against
each other. Among the choices I found, I selected one with few outside
words at low conflict counts. Only the two displayed seeds are needed
to reproduce the witness.

## Unrestricted upper bound

Fix a position and a letter C or G. Delete that common position from
the words having the specified letter there. This preserves every
distance and gives length 12 and weight five. I show that 38 such
words are impossible. Summing the resulting cap of 37 over all 26
choices counts each original word six times. Thus
$6M\le26\cdot37=962$, giving $M\le160$. The shortening argument
is the GC case of [King's recursion](https://arxiv.org/abs/math/0306197).

### Integer association-scheme dual on the shortened space

Suppose there are $m=38$ words, taking a subset if necessary.
For two words let $r$ count positions changing from GC to AT.
Exactly $r$ change the other way. Put $u=5-r$ and $v=7-r$.
Let $j,t$ count letter changes within the common GC and common AT
positions respectively. The distance is $2r+j+t$. Write $z=v-2t$.
The score uses these five kernels with positive integer multipliers.

| Kernel | Value | Multiplier |
| --- | --- | ---: |
| PSD (0,1,0) | $z$ | 14 |
| PSD (0,1,1) | $z(u(v-1)-r^2)$ | 1 |
| PSD (0,2,0) | $(z^2-v)/2$ | 11 |
| Occupancy (0,0,2,0) | $\binom{u}{2}$ | 11 |
| Occupancy (1,1,0,0) | $(u-j)(v-t)$ | 22 |

For a word define $s_i$ to be 1 on A, $-1$ on T and zero on GC.
The first and third kernels are Gram matrices with features $s_i$
and $s_i s_j$ for $i<j$, respectively. For the third, squaring the
first kernel gives $v$ diagonal terms and twice the pair sum.
For the second use features $s_i(g_p-g_q)$ with $p<q$ distinct from
$i$. For a common AT index $i$, the sum of contrast products on the
remaining positions counts $u(v-1)$ pairs joining opposite common
classes positively and $r^2$ pairs of opposite changes negatively.
Summing over $i$ gives the stated kernel. The total of each PSD
kernel over ordered word pairs, including the diagonal, is a sum
of squares.

The fourth kernel counts shared unordered pairs of GC positions.
There are 66 patterns and each word uses 10. The fifth counts
shared ordered GC and AT positions with both exact letters specified.
There are $4\cdot12\cdot11=528$ patterns and each word uses 35.
For either pattern family the total kernel sum equals the sum of
squared occupancies. With $P$ patterns and $I=qP+e$ incidences,
$0\le e<P$, this sum is at least $(P-e)q^2+e(q+1)^2$.
Moving one incidence from a larger count to a smaller one decreases
the sum whenever the two counts differ by at least two.

The resulting weighted floor is 100,804. The diagonal score is
1,419. The program enumerates all 49 triples with $0\le r\le5$,
$0\le j\le u$, $0\le t\le v$ and $2r+j+t\ge9$. Their largest score
is 33. The total is therefore at most

$$
38\cdot1419+38\cdot37\cdot33=100320<100804.
$$

The gap of 484 proves the contradiction. A numerical linear program
suggested the multipliers. All deductions above and all checks in
the program use integers.

## Local exchange certificate

An outside word conflicts with a selected word if their distance is
at most eight. A deletion set frees an outside word exactly when it
contains that word's entire set of conflicts.

| Number $k$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Outside words with $k$ conflicts | 0 | 0 | 0 | 0 | 312 | 3,328 | 25,350 | 164,138 |
| Most outside words freed by $k$ deletions | 0 | 0 | 0 | 0 | 2 | 2 | 4 | 7 |

The program uses all 132 support representatives and 4,096 low masks
per support. Each represents 26 words under rotation and complement.
These transformations preserve distance and permute the 52 words.
For each candidate support the program uses one bit per low mask.
The mismatch positions are the union of support differences and
low-bit differences. Four binary planes accumulate their count.
A second set of bit vectors tracks counts of zero through seven
conflicts, dropping larger counts. Selected words are excluded.
The verified permutations recover the multiplicity of every remaining
conflict set of size at most seven.

If a deletion set frees any outside words, choose one with the
fewest conflicts, say $d$. By symmetry its conflict set can be
taken to be a stored representative. For each such set the verifier
adds every choice of up to $7-d$ more deletions. It sums multiplicities
of all contained conflict sets of size at least $d$, grouping them
by the portion outside the representative. For a true minimum $d$
this counts every freed word. Each sum counts only genuinely freed
words, so the maxima are exact. Even before testing compatibility
among additions, no exchange of this size can improve the witness.

## Comparison with earlier results

I used the largest applicable size in each row. An RC code whose
distance condition includes each word against its own mate gives
twice as many ordinary words by adjoining all mates. “Needed” is the
first integer strictly above $52B/48$ for comparison size $B$.

| Distance | GK ordinary | Twice ASP | owhs ordinary or doubled RC | Twice open RC | B | Trial | Needed |
| ---: | ---: | ---: | --- | --- | ---: | --- | ---: |
| 3 | 473,088 | 334,526 | None | 449,536 (#731) | 473,088 | Output limit | 512,513 |
| 4 | 109,824 | 54,752 | None | 109,824 (#716) | 109,824 | Output limit | 118,977 |
| 5 | 8,614 | 7,948 | None | 14,208 (#718) | 14,208 | 14,208 | 15,393 |
| 6 | 3,432 | 1,848 | None | 2,392 (#741) | 3,432 | 3,472 | 3,719 |
| 7 | 464 | 412 | 418 doubled | None | 464 | 480 | 503 |
| 8 | 134 | 124 | 137 ordinary, 134 doubled | None | 183 (#455) | Excluded | 199 |
| 9 | 46 | 46 | 48 ordinary | None | 48 | 52 | 53 |

The [June 2010 Gaborit–King tables](https://rambutan.umassmed.edu/king/dnacodes.html)
incorporate [Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
The ordinary entries at six and seven carry the SAMP mark.
For [Aboluion, Smith and Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison with the second GK table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It lists no change at length 13. The RC entries also agree with
[The Art of DNA Strings, Table XII](https://arxiv.org/pdf/1607.00266#page=12).

I checked all 39 entries of [owhs/DNA_GC_codes_2026 at e3b6ed8](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for sizes, lengths, alphabet, GC weight, distinctness and distances,
including mates in the RC cases. Its five length-13 entries comprise
the four shown above and 21 ordinary words at distance ten.

On December 14, 2026 I checked changed paths for 669
[open biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #754 and inspected the 79 matching submission READMEs.
[PR #455](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/455)
already claims the ordinary distance-eight cell, so I excluded it.
The 211 RC words at distance seven in the discussion of #741 would
give 422, still below 464. I found no open ordinary or RC claim at
length 13 and distance nine.

At distances three and four the letters alone would exceed the
950,000-byte limit for explicit lists. At five I projected the additive
parent of #718. At six I tried binary graph codes generated by
$(I,A)$ with a zero-diagonal circulant binary matrix $A$, retaining
the 28 matrices giving distance at least six. This family is motivated
by [Danielsen and Parker's directed graph construction](https://arxiv.org/abs/0902.3883).
At seven I used the length-16 quaternary parent from #667, setting
two of the fifteen nonzero evaluation positions to zero, removing
those positions and puncturing the zero evaluation position.
I tried all 105 pairs.

For each parent I tested the three nonzero binary GC forms per
symbol, restricting to choices whose XOR vanishes so the projection
has constant parity. I counted weight-six words in the translated
projections by a binary Walsh transform and checked the winning
counts by direct enumeration. Distance nine gave the largest
percentage gain in these searches. This comparison does not rule
out stronger constructions elsewhere. The only claimed interval
is for ordinary GC at (13, 9, 6).

## Credits

[PR #750, mrcoven94-67](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/750)
at $A_4^{\mathrm{GC}}(15,6,7)$ informed the projection screen and
exchange check. The short integer dual adapts the PSD and occupancy
method of [PR #749](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/749)
and its predecessors. The orbit search here uses two new seeds.
Earlier submissions consulted or compared are listed below.

#754 (mrcoven94-70), #753 (mrcoven94-69), #751 (mrcoven94-68), #750 (mrcoven94-67),
#749 (mrcoven94-66), #747 (mrcoven94-65), #746 (mrcoven94-64),
#745 (mrcoven94-63), #744 (mrcoven94-62), #742 (mrcoven94-61),
#741 (mrcoven94-60), #740 (mrcoven94-59), #739 (mrcoven94-58),
#738 (mrcoven94-57), #734 (mrcoven94-56), #733 (mrcoven94-55),
#732 (mrcoven94-54), #731 (mrcoven94-53), #729 (mrcoven94-52),
#728 (mrcoven94-51), #727 (mrcoven94-50), #725 (mrcoven94-49),
#724 (mrcoven94-48), #721 (mrcoven94-47), #720 (mrcoven94-46),
#719 (mrcoven94-45), #718 (mrcoven94-44), #717 (mrcoven94-43),
#716 (mrcoven94-42), #715 (mrcoven94-41), #714 (mrcoven94-40),
#713 (mrcoven94-39), #712 (mrcoven94-38), #707 (mrcoven94-37),
#705 (mrcoven94-36), #704 (mrcoven94-35), #702 (mrcoven94-34),
#701 (mrcoven94-33), #686 (mrcoven94-32), #681 (mrcoven94-31),
#680 (mrcoven94-30), #677 (mrcoven94-29), #675 (mrcoven94-28),
#674 (mrcoven94-27), #672 (mrcoven94-26), #668 (mrcoven94-25),
#667 (mrcoven94-24), #664 (mrcoven94-23), #662 (mrcoven94-22),
#659 (mrcoven94-21), #656 (mrcoven94-20), #652 (mrcoven94-19),
#650 (mrcoven94-18), #647 (mrcoven94-17), #646 (mrcoven94-16),
#640 (mrcoven94-15), #636 (mrcoven94-14), #630 (mrcoven94-13),
#625 (mrcoven94-12), #619 (mrcoven94-11), #614 (mrcoven94-10),
#609 (mrcoven94-9), #598 (mrcoven94-8), #595 (mrcoven94-7),
#583 (mrcoven94-6), #581 (mrcoven94-5), #579 (mrcoven94-4),
#567 (mrcoven94-3), #552 (marko-vasic-1), #480 (Faisven22-1),
#475 (mrcoven94-2), #455 (brightburrow-1), #443 (Nyovelt-1),
#421 (mrcoven94-1), #396 (mv2sa-1), #371 (TaifengYi-1),
#302 (pankajarm-1), #98 (sobrien032-1), #60 (chambersmason-1).
