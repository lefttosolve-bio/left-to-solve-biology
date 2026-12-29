# Optimal forward sampling on eleven DNA bases

For $(w,k)=(11,1)$ the selector in [run.py](run.py) charges **2,796,240 of 16,777,216** contexts. It meets the unrestricted necklace lower bound with **zero excess**. The [point interval](claim.json) records

$$
d^*(11,1)=d(f)=g_4(11,1)=\frac{174765}{1048576}.
$$

Here $w\ge3$ and $k\equiv1\pmod w$, as required by the [problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna/agent.txt). The [authors' baseline](https://github.com/treangenlab/sampling-scheme-analysis/tree/0552731d615e9d8349cbf7ce6df1467646a847b0/fwd/dens) lists DNA results for $k=1$ at widths 2 through 6. The earlier width-eleven result in #477 uses $k=12$. I found no submission for this pair in the open PRs credited below. Independent review is pending.

## The selector

Call `f(window)` on eleven uppercase DNA letters. The answer is a position from 0 through 10, numbered from the left. The selector needs no state from earlier windows.

Map A, C, G and T to 0, 1, 2 and 3, respectively. Read the window as a base-four integer with the leftmost digit most significant. The byte at that index in `TABLE` is the offset. The complete table has $4^{11}=4{,}194{,}304$ bytes in lexicographic order. The script stores it as a Base64-encoded XZ stream.

The two windows `GACGACGACGA` and `GACGACGACTA` have the same minimum positions, yet the first selects 7 and the second selects 4. The distinction between the final runs `CG` and `CT` matters on a circle.

## Why a minimum mask alone cannot work

Consider the circular words `ACGACGACGACG` and `ACGACGACGACT`. Their masks marking the smallest letter repeat every three shifts. A selector consulting just those marks would repeat its three offsets four times on the second word. Each three-step segment advances by three in total, forcing at least four charges. The word has least period twelve, so its necklace target is only two.

The table gives these sequences starting at the displayed rotation. The last advance in each row includes the step back to the start.

| Circular word | Offsets on distinct rotations | Advances |
| --- | --- | --- |
| `ACGACGACGACG` | `6 5 7` | `0 3 0` |
| `ACGACGACGACT` | `6 5 4 3 2 1 0 8 7 6 5 7` | `0 0 0 0 0 0 9 0 0 0 3 0` |

## Lower bound for every forward selector

For a twelve-letter context, let $x$ and $y$ be the offsets on its eleven-letter prefix and suffix. The selected absolute position advances by $J=1+y-x$. Forwardness requires $J\ge0$, the offset range gives $J\le11$, and a context charges exactly when $J>0$.

A word of least circular period $p$ has $p$ distinct rotations. The suffix window at each rotation is the prefix window at the next. The offsets cancel when the advances are summed, leaving $p$. At least $\lceil p/11\rceil$ rotations must therefore charge. This bound lets the selector choose any position in the window.

For each divisor $p$ of twelve, exactly $4^p$ words have period dividing $p$. Subtract the counts for proper divisors to get the number of words of least period $p$, then divide by $p$ for the number of classes.

| Least period | Contexts | Classes | Minimum per class | Required charges |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 4 | 4 | 1 | 4 |
| 2 | 12 | 6 | 1 | 6 |
| 3 | 60 | 20 | 1 | 20 |
| 4 | 240 | 60 | 1 | 60 |
| 6 | 4,020 | 670 | 1 | 670 |
| 12 | 16,772,880 | 1,397,740 | 2 | 2,795,480 |
| Total | 16,777,216 | 1,398,500 | | 2,796,240 |

## Exact replay

Run `python3.12 -I run.py`. The script uses only the standard library and rejects optimized execution to keep assertions active. It checks the table length and offset range and computes the necklace bound by divisor subtraction.

Write each context uniquely as $aMb$, where $M$ is a ten-letter middle string and $a,b$ are single bases. If $m$ is the base-four index of $M$, the two window indices are

$$
a\cdot4^{10}+m\quad\text{and}\quad4m+b.
$$

For every $0\le m<4^{10}$ the verifier reads the four prefix offsets at stride $4^{10}$ and the four consecutive suffix offsets. It checks all sixteen pairs, including repeated values with their multiplicities. Thus every DNA context is checked exactly once. Each advance must lie in $[0,11]$. The verifier counts positive advances, checks full coverage and requires the difference from the lower bound to be zero. Since no class can pay less than its minimum, equality in total also proves equality on every class. The last line prints the reduced fraction twice using exact arithmetic.

## How the table was found

I grouped windows by marking every occurrence of the smallest letter, then splitting the unmarked positions into maximal contiguous runs. Runs touching the ends stay separate. For each pair of equal-length runs, I recorded their lexicographic comparison (less, equal or greater). The mask and these comparison outcomes gave 18,591 window types on DNA.

I used PySAT with CaDiCaL to choose one marked position per type. On each circular word I required forward steps and limited the number of distinct selected sites modulo its least period to one for a proper period and two for period twelve. For example, on a full period each change of site advances by between one and eleven. If only two sites occur, a round trip between them consumes all twelve units of advance. I added constraints from failing circles until the candidate passed, then expanded the choices to all DNA windows. The checker uses the expanded table directly. Verification requires neither a SAT solver nor any assumption about the grouping.

## Credits

The necklace bound is due to [Kille, Groot Koerkamp, McAdams, Liu and Treangen (2024)](https://doi.org/10.1093/bioinformatics/btae736). Marçais et al. (2017) related density to charged contexts. The minimum-mask approach draws on #46, #407, #423, #477 and #524. OpenAI Codex assisted with the construction, verification and writing. The following submissions informed the search and certificate.

- [#868 (mrcoven94-9)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/868) at (7,1) used comparisons between unmarked letters two positions apart.
- [#865 (mrcoven94-8)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/865) at (8,1) used block comparisons to resolve repeating masks.
- [#864 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/864) at (9,1) refined the alternating masks.
- [#861 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/861) at (10,1) verified all DNA rotations.
- [#856 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/856) at (12,1) used threshold constraints and counted fillings of a minimum mask.
- [#841 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/841) at (5,11) isolated the alternating case.

The merged keddy24-1 result concerns (3,4). The remaining 23 related open PRs are credited below. Listing a PR does not imply acceptance.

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
