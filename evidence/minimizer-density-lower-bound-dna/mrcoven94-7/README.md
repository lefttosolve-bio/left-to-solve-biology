# Exact forward sampling on nine DNA bases

At $(w,k)=(9,1)$, the selector in [run.py](run.py) charges **209,722 of 1,048,576** contexts. It attains the unrestricted necklace lower bound on every rotation class. The exact density is

$$
d^*(9,1)=d(f)=g_4(9,1)=\frac{104861}{524288}.
$$

This pair has $w\ge 3$ and $k\equiv 1\pmod w$, as required by the [problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna). I checked the [authors' baseline](https://github.com/treangenlab/sampling-scheme-analysis/tree/0552731d615e9d8349cbf7ce6df1467646a847b0/fwd/dens). The files matching `w*-k1-s4.pck` cover widths 2 through 6. The result there for width 9 and $k=1$ uses alphabet size 2. The related DNA result in #448 has $k=10$.

## Why the selector looks beyond the minimum

Consider the circular contexts `ACACACACAC` and `ACACACACAG`. Marking each occurrence of the smallest letter gives the same alternating pattern for both, in every rotation. The first context has period 2. Any forward selector that attains the bound on it must charge once per two shifts. A rule using just the marks would then charge five times over the ten distinct rotations of the second context. Its bound is only two.

The selector uses extra letters near alternating patterns. On these two examples, starting at the displayed rotation and shifting left, it produces these offsets over ten steps.

| Circular context | Offsets |
| --- | --- |
| `ACACACACAC` | 8, 7, 8, 7, 8, 7, 8, 7, 8, 7 |
| `ACACACACAG` | 8, 7, 6, 5, 4, 3, 2, 7, 6, 5 |

The first row repeats a two-step cycle. The second row charges on the jump from 2 to 7 and the wrap from 5 to 8.

## Reading the witness

Call `f(window)` on nine letters in the order A < C < G < T. It returns an offset from 0 through 8.

1. Mark the positions of the smallest letter with ones and all others with zeros. Read the mask as a binary integer with the leftmost bit most significant.
2. If the mask differs in at most two positions from `010101010` or `101010101`, read the letters at all positions where the mask and that pattern both have zero. The patterns differ in all nine positions, so there is at most one match. Otherwise read no extra letters.
3. Encode those extra letters from left to right as base-three digits. The first letter above the minimum has digit zero, the next has digit one and the next has digit two. For example, if the minimum is C, the allowed digits are 0 for G and 1 for T.
4. Each mask has a subtable containing $3^r$ decimal offsets for $r$ extra letters. The base-three number indexes that subtable from zero, with index zero for an empty sequence. The 7,385 digits in `TABLE` concatenate the subtables in increasing order of masks 1 through 511. Every entry selects a marked position.

## Unrestricted lower bound

For adjacent offsets $x,y$, write $J=1+y-x$ for the advance in absolute position. Forwardness gives $J\ge 0$, the offset range gives $J\le 9$, and a context charges exactly when $J>0$. Around the $p$ distinct rotations of a length-ten context of least period $p$, the offsets cancel in the sum of advances, leaving $p$. Therefore at least $\lceil p/9\rceil$ rotations must charge. This applies to all forward selectors, even if they may select any letter.

For each divisor $p$ of 10 there are $4^p$ words whose period divides $p$. Subtracting the counts of smaller least periods gives the second column. Dividing by $p$ gives the class count.

| Least period | Words | Classes | Minimum charges per class | Required charges |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 4 | 4 | 1 | 4 |
| 2 | 12 | 6 | 1 | 6 |
| 5 | 1,020 | 204 | 1 | 204 |
| 10 | 1,047,540 | 104,754 | 2 | 209,508 |
| Total | 1,048,576 | 104,968 | | 209,722 |

## Exact replay

Run `python3.12 -I run.py`. The script uses the standard library and rejects optimized execution because its checks use assertions. It evaluates the selector on all $4^9$ windows in lexicographic order. A context has a base-four index $c$ with its first letter most significant. The two window indices are $\lfloor c/4\rfloor$ and $c\bmod 4^9$. Appending the first digit to the suffix rotates the context by one letter.

The checker follows each orbit back to its start, visits each context once, checks every advance and demands the exact minimum charge count on each orbit. It also computes the unrestricted bound separately by divisor subtraction and checks that the total excess is zero. There is no sampling or rounding. The last line prints the reduced point interval from [claim.json](claim.json).

## Search and credits

I used CaDiCaL through PySAT to find the table. Threshold variables encoded offsets. Shift constraints enforced forwardness, and clauses limited charges on circular patterns. I fixed the choices for a sole mark at either endpoint and refined the mask description near the two alternating patterns. The radius of two was a search choice. The independent DNA enumeration certifies the supplied digits without a solver or any assumptions about the search.

The necklace bound is due to [Kille, Groot Koerkamp, McAdams, Liu and Treangen (2024)](https://doi.org/10.1093/bioinformatics/btae736). Marçais et al. (2017) related density and charged contexts. The minimum masks build on #46, #407, #423, #477 and #524. The (10,1) exact closure by mrcoven94-6 supplied the direct DNA enumeration approach. [#856 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/856) at (12,1) informed the threshold search. [#841 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/841) at (5,11) motivated refining exceptional windows. OpenAI Codex assisted with search, verification and writing.

The merged keddy24-1 result concerns (3,4). The following 23 earlier submissions are credited as listed in the supplied references. Listing related work does not imply acceptance.

| PR | Contributor | Parameters or result |
| --- | --- | --- |
| [#26](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/26) | rterzini | (3,4) |
| [#41](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/41) | sobrien032 | (4,5) |
| [#44](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/44) | sobrien032 | (3,7) |
| [#45](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/45) | sobrien032 | (5,6) |
| [#46](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/46) | sobrien032 | (6,7) |
| [#83](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/83) | sobrien032 | (3,10) |
| [#84](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/84) | sobrien032 | (4,9) |
| [#96](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/96) | rich2600 | (4,5) |
| [#107](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/107) | sobrien032 | (7,8) |
| [#293](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/293) | bigdegenenergy | (3,4) |
| [#407](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/407) | bjquinn | (8,9) |
| [#423](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/423) | mrcoven94 | (4,13) |
| [#448](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/448) | Nyovelt | (9,10) |
| [#477](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/477) | mrcoven94 | (11,12) and (6,13) |
| [#518](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/518) | bjquinn | Strict lower bound at (16,1) |
| [#519](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/519) | bjquinn | (3,16) |
| [#520](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/520) | bjquinn | (10,11) |
| [#521](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/521) | bjquinn | (12,13) |
| [#522](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/522) | bjquinn | (13,14) |
| [#523](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/523) | bjquinn | (14,15) |
| [#524](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/524) | bjquinn | (15,16) |
| [#594](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/594) | mrcoven94 | Strict lower bounds including (32,2) |
| [#622](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/622) | skippyssk | Seven brief examples and (2,15) |
