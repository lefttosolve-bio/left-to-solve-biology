# Exact DNA forward sampling for (7, 1)

The selector in [run.py](run.py) charges **16,390 of 65,536 contexts**. It attains the unrestricted necklace lower bound on each of the 8,230 rotation classes. The resulting [claim](claim.json) for the [DNA density problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna) is

$$
d^*(7,1)=d(f)=g_4(7,1)=\frac{16390}{65536}=\frac{8195}{32768}.
$$

Here $w=7\ge 3$ and $k=1\equiv 1\pmod{7}$. The earlier width-seven result in #107 concerns $k=8$.

## Why the bound applies to every forward selector

A context consists of eight letters. Its prefix and suffix of length seven are consecutive windows. If their zero-based offsets are $x$ and $y$, the selected position advances by $J=1+y-x$. Forwardness gives $J\ge 0$, and the offset range gives $J\le 7$. The context charges exactly when $J>0$. Under uniform independent DNA letters the density is the fraction of contexts that charge.

Consider a word of least circular period $p$. Its $p$ distinct rotations form a cycle. Each suffix is the next prefix, so the offsets cancel in the sum of advances, leaving $p$. At least $\lceil p/7\rceil$ advances must therefore be positive. This argument permits any choice of offset in each window.

For each divisor $p$ of eight, exactly $4^p$ words have period dividing $p$, since the first $p$ letters determine them. Subtract the counts for proper divisors to obtain the words of least period $p$, then divide by $p$ to count classes.

| Least period | Words | Classes | Required per class | Required charges |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 4 | 4 | 1 | 4 |
| 2 | 12 | 6 | 1 | 6 |
| 4 | 240 | 60 | 1 | 60 |
| 8 | 65,280 | 8,160 | 2 | 16,320 |
| Total | 65,536 | 8,230 | | 16,390 |

## How to choose an offset

Order the bases A < C < G < T. Mark each occurrence of the window's smallest base with a one and every other position with a zero. Read these seven bits as a binary index, leftmost bit most significant. The digit at that index in `DEFAULT` in [run.py](run.py) gives the default offset. Index zero is unused.

For the five masks below, try each listed offset $i$ in order before using the default. The bases at $i$ and $i+2$ are both minima. **Return the first $i$ for which the base at $i+1$ is smaller than the base at $i+3$.** If no comparison succeeds, use the default.

| Mask | Offsets to try | Default |
| --- | --- | ---: |
| `0001010` | 3 | 5 |
| `0010101` | 2 | 4 |
| `0101010` | 1, 3 | 5 |
| `0101011` | 1 | 3 |
| `1010101` | 0, 2 | 4 |

For example, the windows `ACACACA` and `ACAGACA` have the same mask. The first returns 4 because both comparisons tie. The second returns 0 because C precedes G.

This distinction is necessary for a rule based on minimum masks. On the four distinct rotations of `ACAGACAG`, the masks alternate between `1010101` and `0101010`. Using only the masks would repeat the same two offsets twice. Each pair of shifts would advance by two in total, forcing at least two charges where the bound is one. The comparisons let the selector adapt to the actual period.

| Circular word | Offsets over distinct rotations | Advances including wraparound |
| --- | --- | --- |
| `ACACACAC` | 4 5 | 2 0 |
| `ACAGACAG` | 0 3 2 1 | 4 0 0 0 |
| `ACAGACAT` | 0 3 2 1 0 3 2 1 | 4 0 0 0 4 0 0 0 |

## Replaying the certificate

Run `python3.12 -I run.py`. The verifier uses only the standard library and rejects `-O` and `-OO` to keep assertions active. It evaluates all 16,384 windows and checks that each selected offset is in range and marks a minimum. It then enumerates all eight-letter strings, following left rotations from each unseen string until the cycle closes. Each transition uses the actual prefix and suffix of that context.

The verifier checks forwardness on every transition, the sum of advances and the exact charge count per cycle, full coverage and agreement with the independent class counts. It requires zero excess before printing the reduced point interval. Forwardness supplies a feasible upper bound and the cycle argument supplies the matching lower bound.

## Construction and credits

I searched with PySAT and CaDiCaL. Each window type had to choose exactly one marked position. I excluded backward moves, forced a charge variable for every positive move and capped charges on each rotation class at its lower bound. I refined masks within one bit of either alternating pattern using comparisons of unmarked bases two positions apart. Constraining choices to agree across comparison outcomes reduced the rule to the five masks and seven tests above. Replaying the certificate requires no solver.

The necklace bound is due to [Kille et al. (2024)](https://doi.org/10.1093/bioinformatics/btae736). Marçais et al. (2017) related density to charged contexts. The minimum-mask construction draws on #46, #407, #423, #477 and #524. The supplied references informed the search and verification.

- mrcoven94-8, the exact (8,1) closure, supplied the template for the comparison rules, orbit verifier and credit list adapted here.
- [#864 (mrcoven94-7)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/864) at (9,1) refined masks near periodic patterns.
- [#861 (mrcoven94-6)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/861) at (10,1) used a mask table with direct DNA enumeration.
- [#856 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/856) at (12,1) informed the SAT encoding of forward selectors.
- [#841 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/841) at (5,11) motivated separate rules for exceptional windows.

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
