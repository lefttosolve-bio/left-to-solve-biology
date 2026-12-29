# An optimal DNA forward scheme for (6,7)

For six consecutive 7-mers, the minimum density on A, C, G, T is **1935833/8388608**. The scheme in `run.py` charges exactly 15,486,664 of the 67,108,864 thirteen-letter contexts.

## Evaluating the scheme

Given any twelve-letter DNA window, find its least letter under A < C < G < T. Form a twelve-bit integer whose 1 bits mark every occurrence of this letter, with the leftmost position most significant. Return the corresponding digit of the 4,096-entry binary table embedded in the program. The output is the selected 7-mer's zero-based offset from the start of the window. This determines all 16,777,216 DNA offsets.

The binary search imposed two boundary values. A single 1 at the start of the window gives offset 0, and a single 1 at the end gives offset 5. Starting from a local-search table, exact searches over the allowed arrangements of offsets on rotation classes repaired the remaining classes. On a thirteen-letter circle with a unique least letter, only the window omitting it changes the identity of its marked letter. Its neighboring offsets are 0 and 5, so both incident transitions are forward and charged for every choice at the middle window. When the least letter occurs at least twice, every window marks that same letter. On a nonconstant circle the resulting binary mask has period thirteen, since thirteen is prime.

## Verification and error analysis

Run `time python3.12 -I run.py`. The program builds the entire four-letter offset table in base-four order, checks its length and range, and examines all fixed-length thirteen-letter words, including those with leading A's. Dividing the encoded context by four drops its last letter. Taking its residue modulo 4^12 drops the first. For each such prefix and suffix the program checks that the prefix offset is at most one plus the suffix offset. It counts a charge exactly when the two sides are unequal.

Six consecutive uncharged steps would lower an offset by six, which is impossible in the range 0 through 5. Each primitive necklace of period thirteen therefore charges at least three times. A constant context must charge on its single transition. There are four constant classes and (4^13 − 4)/13 = 5,162,220 classes of period thirteen. The program recomputes these counts and checks equality with the lower-bound numerator 4 + 3 × 5,162,220 = 15,486,664. Integer comparisons and exact rational reduction give the same endpoint twice with zero rounding error.

The lower bound is due to Kille, Groot Koerkamp, McAdams, Liu and Treangen, *A near-tight lower bound on the density of forward sampling schemes*, Bioinformatics 41(1), btae736.
