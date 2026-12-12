# An 8,192-leaf tanglegram with minimum crossing number 16,764,664

For the two complete binary trees and the zero-based matching emitted by the program, the minimum over **all** child swaps is 16,764,664. This is a lower bound for the maximum γ(8192) over all tanglegrams. The singleton interval in claim.json concerns only the explicit witness.

The [published construction](https://doi.org/10.37236/12194) gives 16,748,544 at this order. Applying the unmodified [digital rule of NickPlaysCrypto, desk candidate 384](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1) gives 16,764,448. We gain 216 crossings over that rule by changing two pairs of blocks. The idea of shifting Walsh columns comes from [woud420 at 1,024 leaves](https://github.com/woud420/left-to-solve-biology/tree/902072dcf289ebe23971161c5a51d866562e17c9/evidence/tanglegram-maximum-crossing-number/woud420-6) and [4,096 leaves](https://github.com/woud420/left-to-solve-biology/tree/933d7ad12f5bf095f84237870a2f804d3e62ef64/evidence/tanglegram-maximum-crossing-number/woud420-7). See also [PR 184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184) for the earlier Cartesian product construction.

## Building the witness

Run `python3 -I run.py` with Python 3.12 and NumPy. The first line gives two Newick trees, the right label partner[x] of each left label x, and the seven maxima in order of increasing smaller depth. The final line is the claim. No data files, search or network access are needed.

Read the 13 bits of a left label x from right to left. At step t starting at zero, set k = 12 − t. Let p be the first k bits of x and q the t bits of the right label already written. Append the current bit of x XOR the table bit at (p,q). Use the shorter prefix as row and the longer as column, with the left prefix first in a tie. A set bit means a negative sign.

Each table has r rows and 4096/r columns. For r up to 8 use every sign column with first entry positive equally often. Otherwise start with the Walsh matrix with entries (−1) raised to the parity of the binary inner product of the indices. Concatenate copies with rows negated according to each mask in the binary span of the following generators. Row zero is the low bit.

| r | Generators in decimal | Number of copies |
|---|---|---|
| 16 | 9448, 18504, 63072, 61472 | 16 |
| 32 | 2120724770, 877711460 | 4 |
| 64 | none | 1 |

We searched small binary subspaces of row masks, scoring each by the worst attainable absolute column sum. A linear span makes the shifts useful twice, for spreading out the high scores and for reducing the exhaustive verification.

## Why the blocks suffice

For every pair of labels, only its lowest common ancestor in each tree controls its relative order. If the four child boxes of two nodes contain a,b,c,d matches in row-major order, their contribution to agreements minus crossings is ad − bc times the two node signs. This counts just pairs separated at both nodes.

The verifier checks bijectivity and, at every depth sum 12, exactly one match per left child in every box, with the right child prescribed by the table. Hence each box with prefix lengths summing to 13 has one match, including the endpoint cases by bijectivity. For depth sums below 12 all four child counts are equal by subdivision. For sums above 12 at most one match remains. Only complementary depths contribute, each coefficient being exactly the prescribed sign. The 13 blocks have disjoint flip variables, so their maxima add.

For any row signs, the best column signs give the sum of absolute column scores. The program enumerates all row signs through 16 rows. For comparison with the original rule, the verifier repeats the optimization on one unshifted Walsh copy at sizes 16 and 32, obtaining 64 and 160 respectively. Repeating those columns multiplies the maxima by 16 and 4 to give 1024 and 640. For the unshifted 32-row check it uses the same group argument below with six fixed positions (0,1,2,4,8,16) and 2²⁶ orbit representatives.

## The 32-row certificate

The 128 columns together with their negatives form a 256-element group under bitwise XOR. This is checked explicitly. Multiplying row signs by an element of this group permutes the columns up to sign, preserving the objective. The restrictions to positions 0,1,2,3,4,5,8,16 are all distinct, so each orbit contains exactly one word zero on those positions. This leaves 2²⁴ representatives instead of 2³². Split them into 512 low halves and 32,768 high halves, compute the two sets of dot products, then combine all pairs in batches. The maximum is 632.

For 64 rows the columns are orthogonal with squared length 64. Cauchy–Schwarz gives an upper bound of 512. Taking row sign (−1) to the power i₀i₁ + i₂i₃ + i₄i₅, where the i's are the index bits, attains it. All maximizing sign choices are checked by direct bit counts.

## Total and cross-check

The maxima are 4096, 2048, 1536, 1120, 816, 632 and 512. Each except the last occurs twice, giving 21,008 agreements in excess of crossings. The 33,550,336 pairs therefore give (33,550,336 − 21,008)/2 = 16,764,664 minimum crossings. The program also constructs the optimizing layout and counts its inversions directly.

All calculations are integral. Signed 16-bit dot products have magnitude at most 32. Every absolute sum is at most 4096, well inside the signed 32-bit accumulator. The final crossing count uses Python integers.
