# 514 ordinary constant-GC words at (13, 7, 6)

$$
\boxed{514\le A_4^{\mathrm{GC}}(13,7,6)\le 3682}
$$

This first-table construction adds **50 words (+10.78%)** to the
Gaborit–King entry of 464, credited there to SAMP. It also adds 34
words to the 480-word exploratory result in
[#756](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/756).
The exact maximum remains open. There is no reverse-complement constraint.

The first 512 words come from selecting a weight layer of a linear
parent. No independent permutations of the four letters at the 13
positions yield a larger layer of this parent. Exchanging 14 words
for 16 takes the size to 514. The verifier proves that deleting up to
five words from this final set cannot make room for a net increase.

## Reproduction

Run `python -I run.py > result.txt` with Python 3.12. The standard
library verifier takes no input and uses integer arithmetic throughout.
The first line contains the explicit sorted list of strings, parameters,
distance histogram and proof totals. The last line matches `claim.json`.

```python
import json

with open("result.txt") as f:
    record, claim = map(json.loads, f)
assert (record["table"], record["n"], record["d"], record["w"]) == ("GC", 13, 7, 6)
assert len(record["words"]) == record["size"] == 514
assert sum(record["unordered_distances"]) == 131841
assert claim == {"interval": ["514", "3682"]}
```

The offline one-CPU Docker command with only `run.py` mounted in
`lts-biology-run:ba0c7bb96b07` took 7.145 seconds including startup
and printed 8,772 bytes. An instrumented repeat on Python 3.12.16 took
8.311 seconds and measured 33,488 KiB peak process RSS using
`resource.getrusage`. The outputs were byte-identical. Both `-O` and
`-OO` exited 1 with empty stdout.

## Comparison and selection

I ranked trials against the largest comparison $B$ in each row.
The last column is the first size strictly above $514B/464$.
The ranking covers the constructions screened here. It does not
establish which distance admits the greatest possible improvement.
Only distance seven is claimed.

| Distance | GK ordinary | Twice ASP | Twice owhs RC | Twice open RC | Best trial here including doubled RC | Needed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 473,088 | 334,526 | none | 449,536 (#731) | 449,536 | 524,068 |
| 4 | 109,824 | 54,752 | none | 109,824 (#716) | 109,824 | 121,659 |
| 5 | 8,614 | 7,948 | none | 14,208 (#718) | 14,208 | 15,740 |
| 6 | 3,432 | 1,848 | none | 2,392 (#741) | 3,472 | 3,802 |
| 7 | 464 | 412 | 418 | none | **514** | 515 |

The [Gaborit–King tables of June 23, 2010](https://rambutan.umassmed.edu/king/dnacodes.html)
mark the last two ordinary entries with x for
[Smith, Aboluion, Montemanni and Perkins (SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion, Smith and Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021),
I used [Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
It records no changes from the second GK table at length 13. I kept
the ASP values even though that table allows a choice of weight.

Adjoining the reverse complements of all representatives doubles
an RC code. The operation preserves weight and within-half distances.
The RC condition, including each self comparison, guarantees separation
between halves. I checked all 39 entries and 36,696 listed strings in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, distinctness, length, alphabet, GC count and distances.
Including the mates for RC records gave 494,144,500 unordered pairs
across the checks. Only the 209 RC representatives at seven occur
in the five rows.

On December 14, 2026 I checked changed paths for 710
[open Biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #797 and screened all 110 matching submission READMEs.
None claims one of the five ordinary cells. The four matching RC
claims are in the table. The 211 representatives discussed as a trial
in #741 would give 422 ordinary words, still below 464.

### Other trials

For distances three through five I followed #780. Represent each
symbol by two bits with binary check columns $A_i,B_i$. At three
take $A_i=32+i$ and $B_i=16\oplus i\oplus xi$ for $0\le i<13$,
where $xi$ denotes multiplication by $x$ modulo $x^4+x+1$.
At four use the labels from #716 with bit 128 added to every $A_i$
to impose GC parity. At five use #718. I checked that each nonempty
sum choosing one of $A_i,B_i,A_i\oplus B_i$ at fewer than $d$
distinct positions is nonzero.

For each binary functional nonzero on every column plane, take the
unique nonzero column it kills as the low column and either other
choice as the GC column. This fixes GC parity in each syndrome class.
Count weight-six supports by syndrome modulo the low span and multiply
by the low kernel size. At three the three functionals gave 439,296,
below twice #731. At four all 20 gave 109,824. At five 26 gave
13,728 and two gave 14,208.

At six I repeated the circulant search in #756. Of 4,096 binary
circulants $A$ with diagonal zero, 28 generated minimum symbol
distance at least six via $(I,A)$. Testing the even-parity projections
and translations as below gave 3,472. This is a gain of 1.17%.

## Constructing the 514 words

Use zero-based positions from the left. For a ten-bit message $m$,
set $g_i$ and $t_i$ to the binary dot products of $m$ with columns
`GC[i]` and `LOW[i]`. Bit $i$ is the coefficient of $2^i$ in each
mask. The letter is entry $2g_i+t_i$ of ATCG. The verifier checks
that the union of the two masks has at least seven bits for every
nonzero message. By linearity this certifies the parent distance.

I found the columns by searching for a quaternary linear code of
dimension five. In two-bit blocks use $u^2=u+1$ over the binary field.
For a column with binary representation $a$, take the two forms
$a,ua$. Scaling a column by a nonzero field element permutes the
three nonzero forms. I sampled 13 columns from the 341 projective
points and replaced one column at a time, penalizing each projective
message with $h$ zero symbols by $\max(h-6,0)^2$. I sometimes
accepted higher penalties while cooling the search. I screened the
zero-penalty parents for large layers. The listed binary columns
suffice for exact reproduction.

In increasing message order, XOR the GC mask with 15, then keep
only weight-six masks. The resulting list has 512 words. Remove the
14 zero-based list indices in `DROP` and insert the 16 mask pairs
in `ADD`. The deleted indices are exactly the union of the old
neighbors of the insertions at distance below seven.

To find the exchange I collected outside words with at most five
neighbors in the initial layer. I inserted candidates and removed
their conflicts, temporarily barring some recent deletions from
reentry. After reaching 514 I reduced the number of changes with
a binary integer program. I allowed outside words with at most three
neighbors plus the successful insertions. Each insertion required
deletion of all its neighbors, incompatible insertions were mutually
exclusive and the net gain had to be at least two. Neither the search
nor its numerical solver is part of the proof.

The program checks length, alphabet, GC count and distinctness on
the literal output words, then compares letters for every unordered
pair. A separate check using one bit per letter per position reproduced
the same counts.

| Distance | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Pairs | 12,747 | 16,834 | 28,684 | 28,376 | 27,646 | 14,813 | 2,741 |

### Best layer of the parent

A letter permutation selects two of the four bit pairs as GC.
This is a nonzero binary form plus a constant. If the XOR of the
13 selected forms is nonzero, exactly 512 messages have even GC
weight. Otherwise join the choices on six and seven positions by
equal XOR. The program finds 1,500 such choices.

For a matrix of chosen forms, let $H$ be the binary space of column
dependencies. Its elements index precisely the characters trivial on
the projected message space. For a translation $z$ the count at
weight six, with message multiplicities, is

$$
\frac{1024}{2^{13}}\sum_{h\in H}(-1)^{h\cdot z}
 [X^6](1-X)^{|h|}(1+X)^{13-|h|}.
$$

Indeed the sum over $H$ of the characters evaluated at a mask
translated by $z$ is $|H|$ on the required coset and zero elsewhere.
Each projected mask in the coset has $1024|H|/2^{13}$ preimages.
A Walsh transform in a basis of $H$ covers every possible restriction
of the translation character. The largest count is 512.

### No improving exchange with at most five deletions

For each of the 1,716 GC masks the verifier tests all 8,192 low
masks in parallel. A candidate conflicts with a selected word when
at least seven letters match. Split the positions into six and seven.
Within each block only common-class positions can match. For each
threshold $i$ from zero to six intersect the lanes with at least $i$
left matches and at least $7-i$ right matches. The union is the
conflict vector. Three binary planes count conflicts, saturating at
seven. For every outside lane below six the program recomputes the
neighbor set directly. No outside word has zero conflicts.

| Size | 1 | 2 | 3 | 4 | 5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Outside words with this many conflicts | 30 | 93 | 561 | 3,244 | 14,405 |
| Connected unions of this size | 28 | 91 | 641 | 4,646 | 32,753 |
| Most words freed by such a union | 2 | 4 | 6 | 8 | 10 |

In a proposed exchange connect two inserted words if their neighbor
sets intersect. Different components use disjoint deletions, so a
net gain requires a component with more insertions than neighbors.
The program starts with individual neighbor sets and adds any
intersecting set that increases the union size to at most five.
This enumerates every connected union by growing along a spanning
tree, skipping sets already contained. A size-five set can only
occur in its own union under this limit.

For each union of size $k$ collect all outside words whose neighbor
sets are contained in it. The final row counts those words before
testing their mutual distances. Branch on including the next word,
keeping only compatible candidates and decreasing the allowance by
one, or skip that word. Every branch certifies that at most $k$
mutually compatible words can be inserted.

## Upper certificate for unrestricted ordinary codes

If a code has at least $m=3683$ words, retain any $m$ of them.
For an ordered pair let $r$ positions change from GC to AT. By equal
weights $r$ change in the other direction. There are $u=6-r$ common
GC and $v=7-r$ common AT positions. Let $j,t$ count disagreements
in these two classes. Then $d_H=2r+j+t$.

### Positive semidefinite kernels

Write $K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$ and let $(x)_k$ denote a
falling factorial. Each key $(a,b,\ell)$ in `PSD` gives zero when
$a>u$ or $b>v$. Otherwise its kernel is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2 .
$$

To see the Gram representation, choose disjoint subsets of $a$ GC
and $b$ AT positions. The feature vanishes for a wrong class.
Otherwise multiply the low-bit signs on both subsets. On remaining
positions take an ordered list of $\ell$ disjoint ordered pairs and
multiply the feature by the difference of GC indicators on each pair.
Sum the products of the two words' features over all these choices
and divide by $2^\ell$ for endpoint orientations.

Summing the signed subset products gives the two $K$ factors. Among
the remaining positions each pair must join common GC to common AT
for a positive contribution or opposite class changes for a negative
one. Choosing the negative pairs and assigning distinct endpoints
gives the factorial sum. Thus the kernel sum over ordered codeword
pairs including the diagonal is a positive multiple of a sum of squares.

### Integer occupancies

For a key $(a,b,x,y)$ in `OCC`, specify $a$ exact GC letters, $b$
exact AT letters, then $x$ more positions required to be GC and
$y$ more required to be AT. All four sets are disjoint. The number
of patterns shared by a pair is

$$
\binom{u-j}a\binom{v-t}b\binom{u-a}x\binom{v-b}y,
$$

taken as zero if $u<a$ or $v<b$. There are

$$
L=2^{a+b}\binom{13}a\binom{13-a}b\binom{13-a-b}x\binom{13-a-b-x}y,
\qquad Q=m\binom6a\binom7b\binom{6-a}x\binom{7-b}y
$$

patterns and incidences respectively. Summing the shared count over
ordered pairs gives the sum of squared pattern occupancies. Write
$Q=qL+s$ with $0\le s<L$. Summing $(h-q)(h-q-1)\ge0$ over the
integer occupancies $h$ gives the lower bound $(L-s)q^2+s(q+1)^2$.

### Contradiction

I used a linear program to find multipliers, then scaled and rounded
them. The proof uses only the 66 positive integer PSD weights and
five positive integer occupancy weights in `run.py`. Let $S$ be
their weighted sum of kernels. The program computes the diagonal
and enumerates all 118 triples with $0\le r\le6$, $0\le j\le u$,
$0\le t\le v$ and $2r+j+t\ge7$. Their maximum gives

$$
\begin{aligned}
451802540919853965
&\le\sum_{p,q} S(p,q)\\
&\le 3683\cdot99999998162194
 +3683\cdot3682\cdot6153691458\\
&=451749009277155650.
\end{aligned}
$$

The contradiction by 53,531,642,698,315 rules out 3,683 and every
larger size. An independent calculation reproduced the gap using
polynomial multiplication for $K$, recursion on the first pair
of endpoints and $(2q+1)Q-q(q+1)L$ for the occupancy floor.

## Credits

The layer comparison and coverage algorithm build on #756, #780
and #796. The upper proof uses the association-scheme and occupancy
methods in #793, #796 and #797. I also credit the earlier submissions
in this series and the contributors below.

#797 (mrcoven94-101) for $A_4^{\mathrm{GC}}(19,7,9)$,
#796 (mrcoven94-100) for $A_4^{\mathrm{GC}}(14,9,7)$,
#793 (mrcoven94-99), #792 (mrcoven94-98), #791 (mrcoven94-97),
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
