# 352 reverse-complement representatives at (19, 11, 9)

$$
352 \le A_4^{\mathrm{GC,RC}}(19,11,9) \le 5981.
$$

The construction adds 67 representatives (23.51%) to the historical
lower bound of 285. Each word has length 19 and exactly nine C or G
letters. The 352 words and their reverse complements form 704 distinct
words with minimum Hamming distance 11. This certifies one entry in
the second table. Its exact maximum remains open.

## Reproduce the certificate

Run `python -I run.py` with Python 3.12. The program uses standard-library
integer arithmetic and needs no input files, network or solver. The
first JSON line gives the table, parameters, literal representatives
in `words`, two distance histograms indexed from zero and the upper
certificate. The second line matches `claim.json` byte for byte.

```json
{"interval": ["352", "5981"]}
```

The offline one-CPU run in `lts-biology-run:ba0c7bb96b07` mounted only
`run.py` read-only at `/work/run.py`. It took 0.621 seconds including
startup and emitted 8,189 bytes. A repeat with Python 3.12.16 measured
11,904 KiB peak process RSS. A further run with a 120 MiB memory cap
and 25-second timeout gave identical stdout. Both `-O` and `-OO`
exit 1 with empty stdout because the checks require assertions.

## Construction

Use two 18-bit masks for the positions outside the center. The high
mask $g$ selects the GC class and the low mask selects a letter.
Replace $t$ by $t\oplus52$ and read digit $2g_j+t_j$ in the alphabet
ATCG, numbered from zero. Read bits 0 through 8, insert the center,
then read bits $9+P(j)$ for $j=8,7,\ldots,0$. Here $P$ exchanges
0 with 1, 2 with 3, 4 with 5 and 6 with 7, fixing 8. Write $p$ for
the corresponding permutation of nine-bit masks.

For each nine-bit input $i$, XOR the rows selected by its set bits
to obtain $H(i)$. Row $j$ has lower half $B_j$ and upper half
$p(B_{P(j)})$, with $B$ given in `run.py`. Use

$$
g=(513i)\oplus511,\qquad t=H(i).
$$

The halves of $g$ are complementary, giving weight nine. Use A at
the center for even input weight and T for odd. The verifier checks
that reversing and complementing sends input $i$ to $p(i)\oplus511$.
This pairs the 512 parent words, so the 256 A-centered words give
one representative per pair.

For the other 96 representatives, use the raw mask pairs in `EXTRA`
with center C. Each has eight GC positions outside the center. The
search screened candidates for outside distance at least ten from
every parent and from their own mate. Two C-centered candidates
conflict if their outside distance is below eleven or if either is
within nine outside differences of the other's G-centered mate.
Local exchanges in this conflict graph produced the stored set.
The certificate uses the final masks directly.

## Independent distance check

The verifier checks the alphabet, length, weight and uniqueness of
all 704 strings. It compares every unordered pair, including each
representative against every reverse complement. The self column
counts a subset of those pairs. An independent audit of Docker stdout
encoded each letter as one set bit in a four-bit field and subtracted
the shared bit count from 19. It reproduced both columns.

| Distance | Unordered pairs | Representative with own mate |
| ---: | ---: | ---: |
| 11 | 28,876 | 46 |
| 12 | 23,732 | 0 |
| 13 | 33,744 | 90 |
| 14 | 46,248 | 0 |
| 15 | 50,090 | 102 |
| 16 | 35,778 | 0 |
| 17 | 18,188 | 68 |
| 18 | 9,512 | 0 |
| 19 | 1,288 | 46 |
| Total | 247,456 | 352 |

## Why 5,982 representatives are impossible

Suppose a family has at least 5,982 representatives. Choose 5,982
and adjoin their reverse complements. The cross-distance
condition includes self comparisons, so all $m=11964$ words are
distinct. Reverse complementation preserves GC weight and distance.
The ordinary integer certificate from [#772](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/772)
rules out this doubled family.

For an ordered pair let $r$ count GC-to-AT changes. There are also
$r$ AT-to-GC changes. Write $u=9-r$ and $v=10-r$ for common GC
and AT positions. Within them let $j,t$ count letter disagreements.
The verifier scores all 280 classes with $0\le r\le9$, $0\le j\le u$,
$0\le t\le v$ and $2r+j+t\ge11$, plus the diagonal separately.

For each of the 51 triples $(a,b,\ell)$ in `COEFF`, put
$K_a(u,j)=[z^a](1-z)^j(1+z)^{u-j}$. The kernel vanishes for
$a>u$ or $b>v$. Otherwise, with falling factorials $(x)_k$, it is

$$
K_a(u,j)K_b(v,t)\sum_{i=0}^{\ell}(-1)^i\binom{\ell}{i}
(u-a)_{\ell-i}(v-b)_{\ell-i}(r)_i^2.
$$

Its sum over all ordered pairs is nonnegative. To see this, select
$a$ GC and $b$ AT positions, scoring a word zero if a class fails.
Multiply the selected low-bit signs by $g_p-g_q$ for each of an
ordered list of $\ell$ disjoint ordered pairs of unused positions,
where $g$ is the GC indicator. Summing feature products gives the
two sign coefficients. A positive contrast pairs common GC with
common AT, and a negative one pairs opposite class changes. Choosing
$i$ negative contrasts and counting endpoints without replacement
gives the displayed sum after dividing by $2^\ell$ for orientations.
This is a scaled Gram matrix, whose total is a sum of squares.

The three remaining terms $(a,b,0,0)$ count shared exact-letter
patterns, giving $\binom{u-j}{a}\binom{v-t}{b}$. There are
$P=2^{a+b}\binom{19}{a}\binom{19-a}{b}$ patterns and
$L=m\binom9a\binom{10}b$ incidences. The ordered-pair total is the
sum of squared pattern occupancies. For $L=qP+e$, $0\le e<P$, this
is at least $(P-e)q^2+e(q+1)^2$ since every integer occupancy $h$
satisfies $(h-q)(h-q-1)\ge0$.

All 54 multipliers are positive integers. The weighted occupancy
floor $F$ must therefore be at most the diagonal contribution plus
the largest possible off-diagonal contribution.

```text
F                      2738321145205674120707544
Diagonal S                 119644715726779074905
Maximum off-diagonal U          9130731316512827
F - mS - m(m-1)U            52815171793821910560
```

The positive gap is a contradiction. Thus the ordinary size is at
most 11,963 and the RC size at most 5,981. The independent audit
multiplied the sign polynomials directly, recursed on the first
contrast and maximized $(2q+1)L-q(q+1)P$ over integer $0\le q\le m$
for each occupancy term. It recovered all four totals.

## Comparisons and credits

The [Gaborit-King (2010) second table](https://rambutan.umassmed.edu/king/dnacodes.html)
marks 285 with v, crediting Montemanni and Smith. Its x entries credit
Smith, Aboluion, Montemanni and Perkins
[SAMP (2011)](https://doi.org/10.1016/j.disc.2010.03.005).
For [Aboluion-Smith-Perkins (2012), Table 8](https://doi.org/10.1016/j.disc.2011.11.021),
[Mikhail Levit's transcription comparison](https://gist.github.com/MikhailLevit1987/f80776c00af60f6cf376b93b5b3e5f18#file-compare_king_vs_aboluion2012-txt)
reports a tie for this cell. [Limbachiya, Rao and Gupta, Table XIII](https://arxiv.org/pdf/1607.00266#page=13)
also list 285. The 39 entries checked in
[owhs/DNA_GC_codes_2026](https://github.com/owhs/DNA_GC_codes_2026/blob/e3b6ed8a4d1ba2efc7420401deca3061dd5dc853/codes.json)
contain 36,696 words at lengths 7 through 16.

The [PR review](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls)
covered changed paths for all 777 PRs through #785, including closed
PRs. Of 104 matching PRs, none claims GC,RC (19, 11, 9). #148 and
#181 share an ordinary (10, 6, 5) submission. #772 treats ordinary
GC at the same parameters and supplies the dual and its evaluation.
The mask construction builds on #733 and the length-19 trial in
#782, whose main claim is GC,RC (19, 12, 9).

Related submissions on this problem include
#785 (mrcoven94-93), #784 (mrcoven94-92), #783 (mrcoven94-91),
#782 (mrcoven94-90), #780 (mrcoven94-89), #779 (mrcoven94-88),
#777 (mrcoven94-87), #776 (mrcoven94-86), #774 (mrcoven94-85),
#773 (mrcoven94-84), #772 (mrcoven94-83), #770 (mrcoven94-82),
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
#567 (mrcoven94-3), #475 (mrcoven94-2), #421 (mrcoven94-1),
#552 (marko-vasic-1) and #443 (Nyovelt-1).
