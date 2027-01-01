# A 4,096-leaf tanglegram with minimum crossing number 4,188,144

The interval in claim.json is the minimum over **all layouts of this particular matching**. Thus γ(4096) ≥ 4,188,144. This improves the [4,188,136 example of woud420](https://github.com/woud420/left-to-solve-biology/tree/933d7ad12f5bf095f84237870a2f804d3e62ef64/evidence/tanglegram-maximum-crossing-number/woud420-7) by eight. No upper bound on γ(4096) is claimed.

## Construction

Use the perfect trees of height 12, labeled from 0 to 4095 in binary order. The program emits both trees in Newick notation and the matching, indexed from zero. It follows the prefix idea of [NickPlaysCrypto, desk 384](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1) and the complementary-depth block approach of woud420. The signed formulation comes from [Czabarka, Liu and Székely, equation (5)](https://arxiv.org/abs/2307.04309).

The change is to select 16 characters of the binary vector space of dimension seven directly. Searching over sets containing zero and the seven unit vectors gave the following row indices in decimal.

    0 1 2 4 8 16 32 64 57 55 97 35 79 52 45 91

Column j, for 0 ≤ j < 128, has entry (−1) raised to the binary dot product of that row index and j. The two blocks using this table have maximum agreement 416 each, down from 424 each. The other block scores are unchanged. For 32 rows we use two copies of the ordinary 32 by 32 Walsh matrix, with a short independent enumeration below. For one, two, four and eight rows the table simply repeats all columns with the first sign fixed positive equally often.

For each left leaf x, build its right partner y from the most significant bit down. With t bits of y known, put k = 11 − t. Read the k-bit prefix of x and the t-bit prefix of y as integers. Use the shorter as row and the longer as column in the table with 2^min(k,t) rows. Append the next bit after the k-bit prefix of x, toggled for a negative entry. This is deterministic. No search is used in verification.

## Exact minimum

For a pair of internal vertices, write a,b,c,d for the counts in their four child intersections in row-major order. Exactly the leaf pairs separated at both vertices contribute to their joint term in agreements minus crossings, with coefficient ad − bc. Each pair belongs to its two lowest common ancestors exactly once. Flipping either vertex changes the sign of that term, and all vertex signs are free.

For each k+t=11 the verifier checks all matches. Every triple (left prefix, right prefix, next left bit) occurs once because there are 4096 possible triples and 4096 distinct observations. The next right bit satisfies the prescribed rule. Thus the two matches in every such box occupy exactly one diagonal and the coefficient is its table sign. All prefix boxes with length sum 12 have one match, including the endpoint cases by bijectivity. If the sum is larger, there is at most one match. If the parent length sum is below 11, the four child boxes have equal counts by subdivision to sum 12. In either case the determinant is zero.

The remaining twelve blocks use disjoint sets of signs, so their optima add. A fixed row signing gives the sum of the absolute column sums after optimizing each column sign. For up to 16 rows, small_max tries all signings up to global reversal, using bit counts for the dot products.

For 32 rows split a signing into two 16-vectors. Let u and v be their order-16 Walsh transforms. In one copy of the order-32 table the column sums are u+v and u−v. Coordinatewise, |a+b|+|a−b| = 2 max(|a|,|b|). With both copies the score is four times the sum of coordinatewise maxima. The program collects every attainable absolute profile, retaining the coordinate order, by trying all half-signings up to negation. It checks all unordered pairs with repetition of the 2,261 distinct profiles because the two halves are independent and interchangeable.

The six block scores are 2048, 1024, 768, 560, 416 and 320, each twice. There are 8,386,560 pairs. Subtracting the maximum signed score of 10,272 and dividing by two gives 4,188,144. Python integers suffice throughout. There are no numerical or probabilistic error terms. Run python3 -I run.py with Python 3.12 and the standard library. A local replay took about two seconds.

The construction, search and verifier were developed with OpenAI Codex. The earlier works above supply the comparison and framework.
