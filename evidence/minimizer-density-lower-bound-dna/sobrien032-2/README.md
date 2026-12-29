# An optimal DNA forward scheme for (4,5)

The minimum density at window size 4 and k-mer length 5 is **10923/32768**. This scheme on A, C, G, T has 87,384 charged contexts among the 262,144 words of length nine.

## How to evaluate the scheme

In the given eight-letter window, take the first letter in alphabetic order that occurs. Mark every occurrence of that letter with a 1 and every other position with a 0. Read these eight bits from left to right as a binary integer and return the corresponding entry of `BINARY` in `run.py`. For example, the singleton masks 10000000 and 00000001 return 0 and 3. The 256 digits in the file determine the offset on every one of the 65,536 windows.

A local search on binary rotation classes found the seed. The two singleton values let the construction handle a change in the least letter. Around a nine-letter circle with a unique occurrence of its least letter, the window that omits it has a predecessor of offset 0 and a successor of offset 3. Any offset on the intervening window preserves forwardness and charges both incident transitions. If the least letter occurs at least twice, its mask agrees across the circle. A nonconstant length-nine binary mask has period three or nine. An optimal binary seed charges three transitions in nine steps for either period. The executable check below verifies the resulting DNA scheme directly.

## Exact check

Run `time python3.12 -I run.py`. The program generates the full offset table in A, C, G, T lexicographic order. It checks the offset range and enumerates every length-nine word, including leading A's, repeated words and the four constant words. Integer division by four gives the prefix index and the residue modulo 65,536 gives the suffix index. For each word the program checks that the prefix offset is at most one plus the suffix offset, then counts a charge exactly when these numbers differ.

On a rotation class of period p, at most three consecutive transitions can be uncharged because each uncharged transition decreases the offset by one. At least ceil(p/4) transitions must be charged. The primitive necklace counts for periods 1, 3 and 9 are 4, 20 and 29,120. Their contributions total 4 + 20 + 3 × 29,120 = 87,384. The code recomputes the counts by removing words of smaller period and checks equality. All comparisons and counts use integers. The printed endpoints are the same reduced fraction, so the interval has zero width and no rounding error.

The lower bound is due to Kille, Groot Koerkamp, McAdams, Liu and Treangen, *A near-tight lower bound on the density of forward sampling schemes*, Bioinformatics 41(1), btae736. This certificate covers the stated parameter pair.
