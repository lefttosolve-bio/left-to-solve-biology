# Exact forward sampling on eight DNA bases

For $(w,k)=(8,1)$, the forward selector in [run.py](run.py) charges **58,264 of 262,144 contexts**. It meets the unrestricted necklace lower bound on each rotation class, giving the point interval in [claim.json](claim.json).

$$
d^*(8,1)=d(f)=g_4(8,1)=\frac{58264}{262144}=\frac{7283}{32768}.
$$

This pair satisfies $w\ge 3$ and $k\equiv 1\pmod w$ in the [DNA density problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna). The earlier width-eight DNA result in #407 concerns $k=9$.

## Why the selector needs a tie-break

Compare the circular words `ACCACCACC` and `ACCACCACG`. The positions of the minimum letter A agree in every rotation. Any selector using only those positions would repeat the same three offsets three times on both words. A cycle of three shifts must charge at least once, so that rule would pay at least three times on the nine distinct rotations of the second word. Its lower bound is two.

The selector distinguishes them by comparing short blocks three positions apart. Reading the first eight letters after each left rotation gives these offsets, starting at the displayed words.

| Circular word | Offsets over nine shifts | Advances to the next window |
| --- | --- | --- |
| `ACCACCACC` | 0 2 1 0 2 1 0 2 1 | 3 0 0 3 0 0 3 0 0 |
| `ACCACCACG` | 0 5 4 3 2 1 0 2 1 | 6 0 0 0 0 0 3 0 0 |

The first row covers the same three distinct rotations three times. The second covers one full orbit. For instance, after one shift the second word presents the window `CCACCACG`. Its two blocks `CC` and `CG` compare strictly, changing the offset from 2 to 5.

## Reconstructing the selector

Number positions from 0 on the left. Mark every occurrence of the smallest letter under A < C < G < T. Read the eight marks as bits with the first mark most significant. The digit at this index in `TABLE` gives the default offset. Index 0 is unused.

Only the following masks require another test. Compare the block of length $r$ beginning at $i$ with the one beginning at $i+3$ in lexicographic order. Use the last column if the first block is strictly smaller. Equality keeps the default.

| Mask | $i$ | $r$ | Default | If smaller |
| --- | ---: | ---: | ---: | ---: |
| `00100100` | 3 | 2 | 2 | 5 |
| `01001001` | 2 | 2 | 1 | 4 |
| `10010010` | 1 | 2 | 0 | 3 |
| `00110110` | 4 | 1 | 6 | 3 |
| `01101101` | 3 | 1 | 5 | 2 |
| `10110110` | 4 | 1 | 6 | 3 |
| `11011011` | 2 | 1 | 4 | 1 |

## Lower bound for every forward selector

For offsets $x,y$ in consecutive windows, the absolute advance is $J=1+y-x$. Forwardness requires $J\ge 0$ and the offset range implies $J\le 8$. A context charges precisely when $J>0$.

A nine-letter word of least period $p$ has $p$ distinct rotations. The $p$ advances around them sum to $p$ because each offset occurs once with each sign. Consequently at least $\lceil p/8\rceil$ advances must be positive. This argument allows the selector to use every letter and choose any position.

For $p$ dividing 9, exactly $4^p$ words have period dividing $p$. Subtract the words of smaller least period dividing $p$, then divide by $p$ to count the classes.

| Least period | Words | Classes | Charges required per class | Required charges |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 4 | 4 | 1 | 4 |
| 3 | 60 | 20 | 1 | 20 |
| 9 | 262,080 | 29,120 | 2 | 58,240 |
| Total | 262,144 | 29,144 | | 58,264 |

## Exact replay

Run `python3.12 -I run.py`. The script is self-contained and rejects `-O` and `-OO` because it uses assertions. It evaluates `f` on all 65,536 windows and checks that each offset is in range and selects a minimum.

For each nine-letter context encoded as a base-four integer $c$, its two window indices are $\lfloor c/4\rfloor$ and $c\bmod 4^8$. Multiplying the latter by four and appending the original leading digit rotates the context left. The verifier follows each orbit until it returns to its start. It checks forwardness on every transition, the sum of advances and the exact number of charges on every orbit, and full coverage of all 262,144 contexts. The observed class counts must agree with the independent divisor calculation above. The script requires zero total excess and prints the reduced interval on its last line.

## Search and credits

I used PySAT with CaDiCaL to assign one marked position to each kind of window. Clauses ruled out backward shifts and capped the number of charged transitions on each cycle. I first distinguished windows near repeating three-bit patterns using comparisons between letters three places apart. I then constrained groups of choices to agree and reran the search with just the seven block tests above. The verifier needs only the final table and tests. It makes no assumption that this is the smallest possible set of tests.

The necklace lower bound comes from [Kille et al. (2024)](https://doi.org/10.1093/bioinformatics/btae736). Marçais et al. (2017) related density to charged contexts. The minimum masks build on #46, #407, #423, #477 and #524. The supplied references informed the construction and verification.

- mrcoven94-7 at (9,1) showed how to refine masks near periodic patterns and verify exact attainment orbit by orbit.
- [#861 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/861) at (10,1) supplied the mask table and direct DNA enumeration approach.
- [#856 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/856) at (12,1) informed the SAT search for a forward selector.
- [#841 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/841) at (5,11) motivated treating exceptional windows separately.

OpenAI Codex assisted with the construction, verification and writing. The merged keddy24-1 result concerns (3,4). The 23 earlier open PRs below are credited as listed in the supplied references. Their inclusion does not imply acceptance.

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
