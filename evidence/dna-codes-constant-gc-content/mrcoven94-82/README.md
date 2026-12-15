# 314 ordinary constant-GC words at (15, 9, 7)

$$
\boxed{314 \le A_4^{\mathrm{GC}}(15,9,7) \le 2044}
$$

This is one first-table claim. Each word has length 15 with exactly
seven C or G letters. The minimum Hamming distance is nine. There
is no reverse-complement requirement. The maximum remains open.

The construction improves the ordinary lower bound of 240 by 74 words
(**30.83%**). It exceeds twice the published reverse-complement bound
of 109 by 96 words (44.04%). A binary additive code gives 312 words
in the required layer. Removing four of them allows six new words.
Every outside word then conflicts with at least two of the 314.

## Reproduction

Run `python -I run.py > result.txt` using Python 3.12. The program needs
no input, network, auxiliary files or third-party packages. The first
line is JSON containing the literal strings in `words`, the parameters,
the unordered distance histogram, the coverage counts and the upper
certificate totals. The final line matches `claim.json`.

```python
import json

with open("result.txt") as f:
    record, claim = map(json.loads, f)
assert (record["table"], record["n"], record["d"], record["w"]) == ("GC", 15, 9, 7)
assert len(record["words"]) == record["size"] == 314
assert sum(record["unordered_distances"]) == 49141
assert claim == {"interval": ["314", "2044"]}
```

With only `run.py` mounted in `lts-biology-run:ba0c7bb96b07`, the
offline one-CPU command took 3.362 and 4.117 seconds including startup
and wrote 6,094 bytes on each run. Two instrumented repeats under the
same restrictions using Python 3.12.16 and `resource.getrusage` measured
20,640 and 20,756 KiB peak process RSS and returned identical stdout.
Both `-O` and `-OO` exited 1 with empty
stdout. The verifier uses exact integer arithmetic throughout.

## Comparison and scope

| Distance | Ordinary GK | Twice ASP | Twice open RC | Twice owhs RC | Best comparison | Trial |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 6,589,440 | 3,292,480 | 6,589,440 (#705) | none | 6,589,440 | output limit |
| 4 | 1,647,360 | 823,642 | 1,414,144 (#727) | none | 1,647,360 | output limit |
| 5 | 103,680 | 51,340 | 111,968 (#702) | none | 111,968 | output limit |
| 7 | 6,960 | 3,200 | none | none | 6,960 | 6,960 |
| 8 | 1,920 | 820 | 1,024 (#738) | 790 | 1,920 | 1,920 |
| 9 | 240 | 218 | none | none | 240 | **314** |
| 10 | 124 | 74 | none | none | 124 | 126 |

The [June 23, 2010 Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html)
marks 240 with x, crediting [Smith, Aboluion, Montemanni and Perkins
(SAMP, 2011)](https://doi.org/10.1016/j.disc.2010.03.005). For
[Aboluion–Smith–Perkins (ASP, 2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021)
I used [Mikhail Levit's comparison of the transcription with the second
King table](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt).
At the distances screened the only length-15 change is 410 at eight.
Tables XII and XIII of [Limbachiya, Rao and Gupta, The Art of DNA
Strings](https://arxiv.org/pdf/1607.00266) give the same RC numbers
in these columns. Doubling includes each representative's reverse
complement. The RC constraint separates the two halves and the
isometry preserves distances within each half.

I checked all 39 entries and all 36,696 listed strings in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
for size, uniqueness within entries, alphabet, length and GC weight.
The only length-15 entry is RC at eight. On December 14, 2026 I
checked the changed paths of all 682 [open biology PRs](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
through #768 and reviewed the 90 matching submission READMEs.
None claimed an ordinary cell in the comparison. The earlier
distance-nine trial in #750 had 292 words. This construction adds
22 over that trial (7.53%).

The [problem statement](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/main/problems/dna-codes-constant-gc-content.json)
requires an explicit list. Even at the smallest of the first three
comparison sizes the letters alone require 1,679,520 bytes.
For seven and eight I used the extended quaternary BCH parent
described in #667, respectively puncturing and shortening at one
position. For ten I took 15 points of the elliptic quadric, using
columns $(1,x,y,x^2+xy+\alpha y^2)$ with $x,y$ in the field of four
elements, $\alpha^2+\alpha+1=0$, omitting $(x,y)=(\alpha+1,\alpha+1)$.

For each parent I tried binary GC forms with zero total XOR and
all offset classes. A nonconstant total parity allows at most half
the words to have odd weight. For a fixed projection I used the
binary Walsh transform on its quotient to count weight-seven vectors
in each coset. The trial column compares constructions screened,
without assuming that this search exhausts possible codes. Only the
interval at nine is certified here.

## From 512 words to 312

Write a symbol as two bits $(g,t)$, indexing `ATCG` by $2g+t$.
The GC indicator is $g$. Bit zero is the first position. Starting
with $(31168,0)$, add any subset of the nine pairs in `ROWS`
componentwise by XOR. The 512 results are distinct. Subtracting
the offset gives a binary linear space. The verifier checks that for
each nonzero difference the union of its two bit supports has size
at least nine.

Here is why the projection concentrates 312 words at weight seven.
Let $h$ consist of positions 0 through 5 of $g$, and let $s$ be the
triple at 9, 10, 11. The partners of the six bits of $h$ are at
6, 7, 8, 12, 13, 14 in that order. Reading the generators gives
the following relations, also directly checkable on the 512 pairs.

* The triple $s$ has odd weight. Each choice of $h$ and odd $s$
  occurs twice, with the two low masks differing by XOR with 4039.
* If $h$ has even weight the partners complement it, contributing
  six GC bits across the pairs. There are 32 such choices of $h$.
* If $h$ has odd weight the partners copy it. To reach weight seven
  one needs three ones in $h$ and one in $s$. A triple of weight
  three would require $h$ to have even weight two.

Thus the count is $2\cdot3(32+\binom63)=312$. The other odd
weights 1, 3, 5, 9, 11, 13, 15 occur 0, 36, 12, 104, 36, 12, 0
times respectively.

I found the parent by grouping the 15 positions into five triples.
On nine-bit column vectors, divide the bits into three blocks of
three and use the order-three transformation
$(a,b,c)\mapsto(b,a+b,c)$ over the binary field. For each triple
I chose two initial column vectors and rotated both twice. A local
search changed one triple at a time, penalizing each nonzero message
by the excess, if any, of its number of zero symbols over six.
I then looked for favorable GC projections among the parents with
zero penalty. This search and the numerical search for dual
multipliers are unnecessary for verification.

## Four out, six in

Each row below represents two words. Include both the low mask shown
and its XOR with 4039.

| Action | GC mask | Low mask |
| --- | ---: | ---: |
| Remove | 21292 | 9486 |
| Remove | 13596 | 17959 |
| Add | 7948 | 25568 |
| Add | 15889 | 18062 |
| Add | 24104 | 525 |

I screened outside words against the 312-word layer, kept candidates
conflicting with at most four members and searched for compatible
replacements with shared conflicts. The verifier recomputes exactly
which old words conflict with any insertion. It checks the resulting
literal strings for length, alphabet, GC count and distinctness, then
counts mismatches letter by letter on every pair.

| Distance | 9 | 10 | 11 | 12 | 13 | 14 | 15 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Unordered pairs | 8,853 | 9,110 | 11,418 | 7,882 | 7,178 | 3,720 | 980 |

### No extension after deleting at most one word

The ambient layer has $\binom{15}{7}2^{15}=210862080$ words.
The verifier counts codewords within distance eight of each word
in the layer. All 314 members have count one. All 210,861,766
outsiders have count at least two. Hence even after deleting one
member, every outsider still conflicts with a retained member.
This is a local property of this particular set.

For the check, pack each symbol into two bits. The verifier checks
that toggling the low mask by 4039 preserves the code. This is an
isometry of the layer and flips the first low bit, so it suffices
to inspect prefixes with that bit zero and double the counts.

Split the positions into seven and eight. Group suffixes by GC count
and give each suffix one bit of an integer. For a fixed codeword,
let $B_k$ mark suffixes with at most $k$ mismatches so far. On
processing another position with agreement mask $E$, update
$B_k$ to $(B_k\cap E)\cup B_{k-1}$ in descending order, with
$B_{-1}$ empty. All nonnegative budgets start with all bits set.
A prefix at distance $h$ uses $B_{8-h}$. For each prefix maintain
two masks for zero and one hits. A hit moves zero to one and one
to the untracked state of two or more. Early exit occurs only
when both masks are empty. The final zero mask must be empty
and the one mask must match the actual members exactly.

## Integer upper certificate

Suppose there are $m=2045$ words. A larger code would also have
such a subset. For an ordered pair, let $r$ count the positions
changing from GC to AT. Exactly $r$ change from AT to GC. Among the
$u=7-r$ common GC positions and $v=8-r$ common AT positions let
$j,t$ count the respective mismatches. The distance is $2r+j+t$.
The verifier enumerates all 146 triples satisfying

$$
0\le r\le7,\quad 0\le j\le u,\quad 0\le t\le v,\quad 2r+j+t\ge9.
$$

The score $F$ is the sum of the following two kinds of kernels with
the positive integer multipliers in `WEIGHTS`. All totals are over
ordered pairs, including the diagonal.

### Association-scheme PSD terms

For a three-entry key $(a,b,\ell)$ define
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$. Write $(n)_k$ for a falling
factorial, zero for $k>n$. The kernel is zero if $u<a$ or $v<b$.
Otherwise it is

$$
K_a(u,j)K_b(v,t)
\sum_{i=0}^\ell(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

To see positivity, choose disjoint coordinate sets requiring $a$
GC positions and $b$ AT positions. On each word use the product
of the signs $(-1)^{\text{low bit}}$ on these positions, or zero
if any class is wrong. Multiply by $g_p-g_q$ for each of an ordered
list of $\ell$ ordered pairs of unused positions, with all endpoints
distinct.

Sum the products of these features on two words over all choices.
The two sign sums give the $K$ factors. A contributing endpoint
pair either joins common GC to common AT, giving product $+1$,
or joins the two opposite types of change, giving $-1$. Choose
the $i$ negative pairs and assign endpoints without replacement.
Each pair can be oriented in two ways. This gives $2^\ell$ times
the displayed kernel. Summing over all word pairs therefore gives
a sum of squares divided by $2^\ell$, which is nonnegative.

### Occupancy terms

A four-entry key $(a,b,p,q)$ specifies exact letters at $a$ GC and
$b$ AT positions, then just classes at $p$ more GC and $q$ more
AT positions. Use disjoint sets. The kernel counts patterns common
to both words, zero when $u<a$ or $v<b$ and otherwise

$$
\binom{u-j}{a}\binom{v-t}{b}\binom{u-a}{p}\binom{v-b}{q}.
$$

The number of patterns $P$ and total hits $H$ are

$$
P=2^{a+b}\binom{15}{a}\binom{15-a}{b}
\binom{15-a-b}{p}\binom{15-a-b-p}{q},
\qquad
H=m\binom7a\binom8b\binom{7-a}{p}\binom{8-b}{q}.
$$

The sum of the kernel is the sum of squared pattern occupancies.
Write $H=kP+e$ with $0\le e<P$. Moving one hit from a larger
occupancy to a smaller one decreases this sum whenever they differ
by at least two. Thus the sum is at least $(P-e)k^2+e(k+1)^2$.

### Contradiction

The verifier checks the indices and signs of all 30 PSD and three
occupancy multipliers. Let $L$ be the weighted sum of the occupancy
floors. The first row below is a lower bound on the total score.
The diagonal and largest allowed off-diagonal value give an
incompatible upper bound.

| Quantity | Integer |
| --- | ---: |
| $L$ | 45,910,562,870,706,205 |
| $F(0,0,0)$ | 9,999,999,832,704 |
| $B=\max_{2r+j+t\ge9} F(r,j,t)$ | 6,090,149,203 |
| $U=mF(0,0,0)+m(m-1)B$ | 45,906,701,523,435,620 |
| $L-U$ | 3,861,347,270,585 |

Since $L>U$, the assumed 2,045 words cannot exist. This proves
the upper endpoint independently of the construction.

## Credits

The length-15 screen and the association-scheme kernels build on
#750. The shared-conflict exchanges in #765 (mrcoven94-78,
ordinary $A_4^{\mathrm{GC}}(18,12,9)$) and the projection search
in #764 (mrcoven94-77, ordinary $A_4^{\mathrm{GC}}(17,9,8)$)
informed this work. The generators, six insertions, full coverage
check and numerical dual here concern only ordinary $(15,9,7)$.

Earlier submissions in this series and related certificates include
the following.

#768 (mrcoven94-81), #767 (mrcoven94-80), #766 (mrcoven94-79),
#765 (mrcoven94-78), #764 (mrcoven94-77), #763 (mrcoven94-76),
#762 (mrcoven94-75), #760 (mrcoven94-74), #759 (mrcoven94-73),
#758 (mrcoven94-72), #756 (mrcoven94-71), #754 (mrcoven94-70),
#753 (mrcoven94-69), #751 (mrcoven94-68), #750 (mrcoven94-67),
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
#567 (mrcoven94-3), #552 (marko-vasic-1), #475 (mrcoven94-2),
#443 (Nyovelt-1), #421 (mrcoven94-1).
