# An optimal four-letter forward scheme for (3,10)

The scheme charges **25,811,104 of 67,108,864** thirteen-letter contexts over A, C, G and T. Its exact density is **806597/2097152**, the Kille et al. lower bound for a window of 3 consecutive 10-mers.

## Selecting a position

Given a twelve-letter window, mark every occurrence of its least letter under A < C < G < T with 1 and every other position with 0. Read the resulting bits from left to right. Each of the 3 overlapping 10-bit words is an integer with its first bit most significant. The tuple `ORDER` in `run.py` lists all 1,024 such integers, best first. Return the zero-based start of the best-ranked word. If it occurs more than once, return its leftmost start. These instructions determine an offset for all 16,777,216 windows, including constant windows.

The order was found by moving one binary k-mer at a time within a permutation and giving greater weight to rotation classes with excess charges. The recorded order suffices to reproduce the result.

## Why marking the least letter works here

The program first checks all 8,192 binary contexts. The binary rule is forward and has 3,152 charges, one per constant class and 5 per nonconstant class. On a nonconstant DNA circle of length thirteen, the mask marking its least letter has period thirteen because thirteen is prime. If the least letter occurs twice or more, every twelve-letter window sees it and reads its own part of that same mask.

If the least letter occurs just once, one window omits it. On the preceding window the unique 1 is at the start and the binary rule returns 0. On the following window the unique 1 is at the end and the rule returns 2. Filling the intervening window with any allowed offset leaves both transitions forward and charged. This accounts for changes of least letter. A constant DNA circle charges once.

## Exhaustive verification and error analysis

Run `time python3.12 -I run.py`. The program verifies that the stored order is a permutation, expands the DNA table in lexicographic order and checks its length and offset range. It caches identical blocks of offsets by splitting each window into two six-letter halves. A half contributes its marked positions exactly when its least letter is also the least of the entire window.

For each integer from 0 through 67,108,863, the program interprets its thirteen base-four digits as a context, including leading A's. Integer division by four indexes the twelve-letter prefix. Reduction modulo 4^12 indexes the suffix. The program rejects any prefix offset greater than the suffix offset plus one and counts a charge precisely when those two sides differ.

On a cyclic rotation class of length p, each uncharged step lowers the offset by one. At most 2 consecutive steps can therefore be uncharged, so the class has at least ceil(p/3) charges. The four constant classes each contribute one. The other (4^13 − 4)/13 = 5,162,220 rotation classes have length thirteen and each require at least 5. The program recomputes the necklace bound by divisor counting and checks exact equality with 4 + 5 × 5,162,220 = 25,811,104. It reduces the count divided by 4^13 with integer arithmetic and prints the same fraction as both endpoints. The rounding error is zero.

The lower bound is due to Kille, Groot Koerkamp, McAdams, Liu and Treangen, *A near-tight lower bound on the density of forward sampling schemes*, Bioinformatics 41(1), btae736.
