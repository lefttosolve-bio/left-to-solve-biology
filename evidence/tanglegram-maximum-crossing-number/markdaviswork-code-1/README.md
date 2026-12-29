# A 32-leaf tanglegram with minimum crossing count 220

The interval [220, 220] is for the specific pair of trees and matching printed by run.py. It gives a lower bound of 220 on the largest possible minimum at size 32. It does not assert that 220 is the largest possible value.

## Reproduction

Run `python3 run.py` with Python 3.12. The first JSON line gives two complete binary trees in Newick notation and a permutation. Entry i of the permutation is the right leaf matched to left leaf i, indexed from zero. The final line gives the exact interval. No external data or packages are used.

## Certificate

Each internal fork can retain its original order (sign +1) or swap its children (sign -1). For a pair of matching edges, their relative order on a given side changes exactly when their lowest common ancestor on that side swaps. A full tree layout permits these choices independently.

Start in increasing label order on each tree. For every i < j, put +1 if p[i] < p[j] and -1 otherwise in the cell indexed by their left and right lowest common ancestors, adding contributions in the same cell. The left and right ancestor indices are the common binary prefixes of the labels on their respective sides. The bit length of the XOR gives the number of low bits to remove to recover the common prefix. This applies because the Newick trees split consecutive powers of two in half recursively.

For sign vectors x and y the resulting signed sum x^T M y counts agreements minus crossings. Therefore minimizing crossings is equivalent to maximizing this sum. The code enumerates all 496 edge pairs to construct M. It checks that each nonzero cell joins a depth a to depth 4-a. Consequently the five blocks have disjoint row and column variables, and the global maximum equals the sum of their separate maxima.

For each block orient its shorter dimension as rows. Simultaneous negation of both sign vectors leaves the score unchanged, so fix the first row sign positive. Enumerate every remaining row sign assignment. Each column can be optimized independently by choosing the sign of its signed column sum, contributing the absolute value of that sum. This is exact even for zero sums.

The five block maxima are 16, 8, 8, 8 and 16. Thus the minimum is (496 - 56) / 2 = 220. All computations are exact integer operations, so no rounding or numerical tolerance is involved.

## Context

The construction modifies bit reversal using Walsh signs. The verification derives the coefficients from actual pairs and does not require an asymptotic bound. The switch formulation and earlier construction appear in [Czabarka, Liu and Szekely, The Largest Crossing Number of Tanglegrams](https://arxiv.org/abs/2307.04309), sections 2 and 3.

This AI-generated certificate was prepared with OpenAI Codex. The [research repository](https://github.com/markdaviswork-code/tanglegram-crossing-research/tree/a04d69f6d95e76289e3a89397c541d6c0d563a8e) contains an additional verifier based on inversion counts. The separate proposed proof for arbitrary sizes is outside this submission.
