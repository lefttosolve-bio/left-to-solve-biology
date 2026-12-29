# Exact density for twelve consecutive DNA 1-mers

For $(w,k)=(12,1)$, the rule in [run.py](run.py) charges **10,324,444 of 67,108,864** DNA contexts. This attains the unrestricted necklace bound with **zero excess charges**. The exact optimal density is

$$
d(f)=g_4(12,1)=\frac{2581111}{16777216}.
$$

The pair satisfies $w\ge3$ and $k\equiv1\pmod w$. The [problem statement](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna) permits $k=1$. In the [authors' baseline results](https://github.com/treangenlab/sampling-scheme-analysis/tree/0552731d615e9d8349cbf7ce6df1467646a847b0/fwd/dens), the DNA files for $k=1$ cover widths 2 through 6. The width-12 file for $k=1$ there uses the binary alphabet. I found no claim for this DNA pair among the related submissions listed below. Independent review is pending.

## The rule

Call `f(window)` on 12 uppercase DNA letters. With A < C < G < T, write a one at every occurrence of the smallest visible letter and a zero elsewhere. Read these bits as an integer, most significant bit first. Use that index into `TABLE` to get the selected position, numbered 0 through 11 from the left.

The 4,096 hexadecimal digits in the code encode one offset each, in increasing mask order. The first digit is unused. For example, `CCCCCCCCCCCA` gives mask 1 and selects position 11. The same 12 letters always give the same answer, regardless of what precedes or follows them.

## Lower bound for all forward rules

Let $x$ and $y$ be consecutive offsets. The absolute position advances by $J=1+y-x$. A forward rule has $0\le J\le12$ and charges exactly when $J>0$. On a rotation class of least period $p$, summing the advances telescopes to $p$. Thus at least $\lceil p/12\rceil$ of the distinct rotations must charge.

Since 13 is prime, there are four constant classes of period 1 and $(4^{13}-4)/13$ classes of period 13. Every forward rule must therefore charge at least

$$
4+2\frac{4^{13}-4}{13}=10{,}324{,}444
$$

contexts. This argument applies even to rules that use all the letter identities. The checker independently computes the class counts by subtracting words of smaller period at each divisor of 13.

## Exact verification on DNA

Run `python3.12 -I run.py`. Only the Python standard library is needed. The program rejects optimized execution because its checks use assertions. It checks the table length and every offset, then tests the indexing of `f` on a realization of every nonempty window mask.

For the full census, mark all occurrences of the minimum in a **13-letter context**. The checker visits all 8,191 nonempty masks. Removing the last and first bits respectively gives the prefix and suffix restrictions.

- When both restrictions are nonempty, the same minimum occurs in both windows. The two lookups give their actual offsets for every filling of this mask. The program verifies $0\le J\le12$ and records whether $J>0$.
- When the prefix restriction is empty, only the last letter was marked. The suffix has mask 1 and offset 11, so $J=12-x>0$ for all prefix offsets.
- When the suffix restriction is empty, only the first letter was marked. The prefix has mask 2048 and offset 0, so $J=1+y>0$ for all suffix offsets.

In the last two cases the window that loses the minimum recomputes its own minimum. The checks cover its entire offset range.

A mask with $r$ zeros has exactly $\sum_{b=0}^3 b^r$ fillings. For each $b$ there is one possible minimum with $b$ larger letters. Each unmarked position independently takes one of those letters. At $r=0$ the empty assignment contributes one even for $b=0$.

The checker verifies the mask counts against binomial coefficients. It checks that the all-ones mask charges and that exactly two thirteenths of the masks at each other nonempty weight charge. It multiplies by the filling counts, checks that all $4^{13}$ contexts are covered and compares the charge total with the lower bound. The last line gives the reduced rational twice, as in [claim.json](claim.json).

## Search and credits

I found the table with a Boolean satisfiability solver. Each 12-bit window had eleven threshold variables for its offset. I required forward transitions, fixed the two boundary offsets used above and limited charges around each binary rotation class to its necklace minimum. The solver is unnecessary for verification. The complete array in the script is the witness.

This uses the necklace bound of [Kille, Groot Koerkamp, McAdams, Liu and Treangen (2024)](https://doi.org/10.1093/bioinformatics/btae736). Marçais et al. (2017) related density and charged contexts. The minimum-mask construction builds on #46, #407, #423, #477 and #524. [#841 by mrcoven94 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/841) informed the treatment of exceptional windows and the verification by mask multiplicity. At the prime context length here a single table suffices. OpenAI Codex assisted with the search, verification and exposition.

The merged keddy24-1 result concerns (3,4). The table below credits the 23 earlier related submissions listed in #841. Inclusion records related work and does not imply acceptance.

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
