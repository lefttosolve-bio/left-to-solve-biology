# Six words are optimal for the reverse-complement cell (15, 12, 7)

This addresses the question's alternative of closing any table cell by an upper bound. The [Gaborit–King table](https://rambutan.umassmed.edu/king/dnacodes.html) lists 6 in the reverse-complement table at row 15, column 12, without an optimality mark. The interval measures the maximum size of the original code, before doubling.

**Lower bound.** I found six words by local search. Run `python3 -I run.py` to check their alphabet, length and GC weight and all 66 unordered pairs after adjoining their reverse complements. This includes each word against its own reverse complement. Positive minimum distance excludes duplicates. The search itself is outside the proof.

**Upper bound.** Suppose we could select seven words. Adjoin their reverse complements. This gives 14 distinct words at pairwise distance at least 12 by the two distance conditions and invariance under reverse complementation. Among the 91 pairs, seven are mates. Each mate pair agrees an even number of times because the middle letter differs and mirrored positions agree in pairs. Thus at most 2 agreements are possible for each mate pair and 3 for each other pair, at most 7 × 2 + 84 × 3 = 266 in total.

For each column histogram h of four letter counts summing to 14, let c(h) be the sum of the four binomial coefficients choose(h_i, 2). This counts agreeing pairs. The LP minimizing total agreements assigns nonnegative multiplicities to histograms with multiplicities summing to 15. Its dual maximizes 15y subject to y ≤ c(h) for every h. The checker verifies y = 18 on all 680 histograms, with equality at (4,4,3,3). Thus there must be at least 270 agreements, a contradiction. The upper bound even holds without the GC condition.

All checks use integers. The argument combines the column count and doubling in [King, Theorems 4 and 7](https://arxiv.org/abs/math/0306197) with the parity observation preceding Lemma 10.
