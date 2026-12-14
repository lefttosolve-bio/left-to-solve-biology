# An optimal DNA forward scheme for (3,7)

For three consecutive 7-mers, the scheme in `run.py` has density **209717/524288**. It satisfies the forward condition on all 1,048,576 ten-letter contexts and charges exactly 419,434. This attains the rotation-class lower bound for this parameter pair.

## Scheme and construction

The scheme is the embedded lookup table. For a nine-letter window, read A, C, G, T as the base-four digits 0, 1, 2, 3 with the first letter most significant. The byte at that index is the offset of the chosen 7-mer, numbered 0, 1 or 2. The base64 text contains a zlib-compressed stream that expands to precisely 262,144 bytes. The expanded table has SHA-256 digest `c352d43c1f3b48095c0c3a48fd0eec14c2f5944dc42690aa669823d6ae513a7b`.

The starting table used a binary seed. In each window we marked the occurrences of the least letter present and looked up that mask. The resulting scheme had 54 excess charges. They occurred on primitive ten-letter circles where the marked positions alternate, giving the mask period two. We opened the windows on these deficient circles and expanded twice by including every window on a circle touching an open window. A finite constraint search chose offsets within that region while fixing the rest of the table. Each affected circle had to satisfy the forward inequality and charge exactly the ceiling of its period divided by three. The repair changed 1,284 entries of the starting table.

## Exact verification

Run `time python3.12 -I run.py`. The program decompresses the embedded bytes and checks their number and range. For every ten-letter context encoded as an integer, division by four indexes its nine-letter prefix, and reduction modulo 262,144 indexes its nine-letter suffix. Leading A's are part of the fixed-length encoding. The verifier stops on any forward violation. It counts a charge when the prefix offset differs from one plus the suffix offset.

An uncharged transition lowers the offset by one, so at most two in succession can be uncharged. A rotation class of period p therefore contributes at least ceil(p/3) charged contexts. For periods 1, 2, 5 and 10 the primitive necklace counts are 4, 6, 204 and 104,754. Multiplying by 1, 1, 2 and 4 gives 419,434 in total. The verifier recomputes this count by removing shorter periods and requires exact equality. Enumeration includes the constant and periodic words. Integer arithmetic and exact fraction reduction give a one-point interval with zero rounding error.

The lower bound is due to Kille, Groot Koerkamp, McAdams, Liu and Treangen, *A near-tight lower bound on the density of forward sampling schemes*, Bioinformatics 41(1), btae736.
