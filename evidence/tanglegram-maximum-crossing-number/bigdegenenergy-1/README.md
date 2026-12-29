# Exact certificate: gamma(6) = 4

This establishes a new exact value at size 6, not a new lower bound at a power of two. The stated prior exact record was gamma(8) = 9 (Czabarka–Liu–Székely, 2024); the problem lists no prior value for size 6. The size-16 and size-32 lower bounds of 44 and 208 are not changed by this result.

## Exhaustiveness and arithmetic

A one-leaf tree has the empty-tuple shape. Every larger rooted binary tree splits at the root into two nonempty smaller trees. Recursively enumerate all leaf-count splits and both child shapes, sorting the two children and deduplicating. By induction, sorting identifies precisely the unordered isomorphism classes, so the procedure includes every shape and finds six at size 6. Give each shape canonical leaf labels 0 through 5. For each of the 36 ordered pairs of shapes, test all 720 permutations mapping right labels to their matched left labels. Every size-6 tanglegram appears at least once: transport its matching by any isomorphisms to the chosen shape representatives. Duplicates do not change the maximum.

Layouts are all concatenations of child layouts in both possible child orders. Reversing both full leaf orders preserves every crossing, and reversal is attainable by swapping the children at every internal vertex. This operation toggles the left root orientation, so fixing that orientation loses no possible crossing count. There are then 16 left layouts and 32 right layouts. A leaf order is encoded by one bit for each pair of distinct matched labels i < j: the bit is one exactly when i follows j. Two matching edges cross exactly when the relative order of these labels differs on the two sides. Thus the population count of the XOR is exactly the crossing number. The program computes all layout minima and takes their maximum over the full enumeration. The counts of represented instances with minima 0 through 4 are 9644, 9838, 5562, 748 and 128, respectively; none are higher.

## Attaining tanglegram

With equal leaf labels matched, the first witness found by the program is:

- L: `(((0,1),(2,3)),(4,5));`
- R: `(((0,4),2),((3,5),1));`

The program also verifies this witness directly over all 32 by 32 layouts, counting opposite signs of position differences instead of using bit masks. The minimum is 4. The witness gives the lower bound, and exhaustiveness gives the upper bound.

## Reproduction

Run `python3 run.py`. The computation is single-threaded, uses only the standard library and exact integer arithmetic, and takes a few seconds on one CPU with memory well below 1.5 GB. Progress, histogram, and the witness go to stderr; the exact interval alone goes to stdout. Credit: @bigdegenenergy.
