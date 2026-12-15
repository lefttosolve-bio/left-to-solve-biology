# Optimal forward sampling on ten DNA bases

For $(w,k)=(10,1)$ the selector in [run.py](run.py) charges exactly **762,604 of 4,194,304** DNA contexts. It meets the unrestricted lower bound with **zero excess charges**. Thus

$$
d^*(10,1)=d(f)=g_4(10,1)=\frac{190651}{1048576}.
$$

Here $10\ge 3$ and $1\equiv 1\pmod{10}$, as required by the [problem](https://lefttosolve.com/biology/p/minimizer-density-lower-bound-dna). This is a single point claim. The DNA results for $k=1$ in the [baseline identified by #856](https://github.com/treangenlab/sampling-scheme-analysis/tree/0552731d615e9d8349cbf7ce6df1467646a847b0/fwd/dens) cover widths 2 through 6. The width-10 result in #520 uses $k=11$.

## Selector

Given a ten-letter window, mark every occurrence of its smallest letter under A < C < G < T. Interpret the marks as ten bits from most to least significant, with 1 for a mark. Return the digit at that index in the 1,024-digit table, counting from zero. The digit is the selected position from the left, also counting from zero. Entry zero is unused.

For example, the consecutive windows of `CCCCCCCCCAC` have masks 1 and 2. The two offsets are 9 and 8, so both windows select the same A. No charge occurs. In fact, the selector always picks an occurrence of the minimum. The verifier checks that property for all 1,023 nonempty window masks. Ties depend on the pattern of marks. For example, ten identical letters give mask 1,023 and the selector returns 4.

## Why no forward scheme does better

For successive window offsets $x,y$, the absolute position advances by $J=1+y-x$. Every forward rule satisfies $0\le J\le10$ and charges exactly when $J>0$. On a circle of least period $p$, the $p$ advances over the distinct rotations sum to $p$ because each offset appears once with each sign. Hence at least $\lceil p/10\rceil$ rotations charge. This holds for every forward selector, including those using all the letter identities.

Since 11 is prime, the four constant contexts each charge once. All other contexts form classes of size 11, each requiring at least two charges. The resulting lower bound is

$$
4+2\frac{4^{11}-4}{11}=4+2\cdot381300=762604.
$$

## Two exact checks

Run `python3.12 -I run.py`. The verifier uses only the standard library. It rejects both optimization flags because it uses assertions. The final line gives the reduced point interval in [claim.json](claim.json).

1. **Direct DNA enumeration.** The verifier calls the public selector on all $4^{10}$ windows in lexicographic order and stores one byte per answer. A window's index $i$ is its base-four encoding. Removing the first letter and appending each possible letter gives the four consecutive indices starting at $4(i\bmod 4^9)$. This visits each eleven-letter string once, including those whose two windows have different minima. The program checks the advance and counts charges on every transition.
2. **Rotation classes of masks.** Mark the minimum of the full eleven-letter context. The checker partitions all 2,047 nonempty masks into the all-ones class and 186 classes of size 11. Removing the final or initial bit gives the two window masks whenever the corresponding restriction is nonempty. An empty restriction means that window chooses a new minimum. The checker tries every possible offset for that window. The other offset is 9 for a sole final mark and 0 for a sole initial mark, so the charge is forced in either case. Each nonconstant class must pay exactly twice and the constant class once. For a mask with $r$ zeros the number of DNA fillings is $\sum_{b=0}^3 b^r$, since a minimum with $b$ larger letters permits $b$ independent choices per zero. For $r=0$ the empty assignment counts once for each minimum. The weighted totals must equal the direct count.

The second check also explains why this same table is optimal over any finite ordered alphabet. Every nonconstant eleven-letter word has a nonconstant minimum mask, and all eleven rotations of that mask together charge twice. In particular, for independent draws with letter probabilities $p_a$, each word and its rotations have equal probability. With $C=\sum_a p_a^{11}$ the optimal charge probability is $C+2(1-C)/11$. The submitted interval concerns uniform DNA only.

## Construction and credits

I found the table with a Boolean satisfiability search using CaDiCaL through PySAT. Nine ordered threshold bits represented each offset. The constraints required forwardness on each shift, fixed the two singleton boundary entries and capped charges separately on each circular mask. The table is the entire witness. Replaying the proof requires no solver.

Marçais et al. (2017) related sampling density to charged contexts. The lower bound follows [Kille, Groot Koerkamp, McAdams, Liu and Treangen (2024)](https://doi.org/10.1093/bioinformatics/btae736). The minimum-mask approach builds on #46, #407, #423, #477 and #524. [#856 (mrcoven94-5)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/856) supplied the prime-length search method and boundary treatment at (12,1). [#841 (mrcoven94-4)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/841) at (5,11) motivated checking the selector independently of the weighted mask count. OpenAI Codex assisted with the search, verification and writing.

The merged keddy24-1 result concerns (3,4). The following 23 earlier submissions are credited as listed in #841 and #856. Their inclusion records related work without implying acceptance.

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
